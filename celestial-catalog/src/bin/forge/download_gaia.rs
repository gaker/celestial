//! Download complete Gaia tables or project GaiaSource onto the columns forge reads.

use crate::cli::{Cli, DownloadGaiaArgs};
use crate::gaia_checksums::{self, Check};
use crate::gaia_coverage;
use crate::gaia_listing::RemoteFile;
use crate::gaia_manifest::{
    has_size, load_manifest, plan_downloads, ManifestStore, MANIFEST_FILENAME,
};
use crate::gaia_tables::{GaiaTable, Release};
use crate::http::Downloader;
use anyhow::Context;
use rayon::iter::{ParallelBridge, ParallelIterator};
use std::fs;
use std::path::Path;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::Mutex;

const BYTES_PER_GIB: f64 = 1_073_741_824.0;

struct DownloadJob<'a> {
    http: &'a Downloader,
    table: GaiaTable,
    base_url: &'a str,
    output: &'a Path,
    concurrency: usize,
    complete: bool,
    md5: Option<gaia_checksums::Md5List>,
}

struct Progress {
    total: usize,
    completed: AtomicUsize,
    failed: AtomicUsize,
    bytes: AtomicU64,
}

pub(crate) fn run(args: &DownloadGaiaArgs, cli: &Cli) -> anyhow::Result<()> {
    anyhow::ensure!(args.limit != Some(0), "--limit must be positive");
    fs::create_dir_all(&args.output)?;
    print_plan(args);
    let http = Downloader::new(args.retries)?;
    let remote_files = list_files(&http, args.catalog, args.table, args.limit, cli.verbose)?;
    let complete = args.complete || args.table == GaiaTable::Dr3Neighbourhood;
    check_listing(&remote_files, args)?;
    let path = args.output.join(MANIFEST_FILENAME);
    let manifest = load_manifest(&path)?;
    let planned = plan_downloads(&remote_files, &manifest, &args.output, complete);
    let md5 = if complete && args.catalog == Release::Dr4 && !planned.is_empty() {
        Some(gaia_checksums::fetch(
            &http,
            args.catalog.base_url(),
            args.table,
        )?)
    } else {
        None
    };
    let store = ManifestStore::new(manifest, path);
    let job = DownloadJob {
        http: &http,
        table: args.table,
        base_url: args.catalog.base_url(),
        complete,
        md5,
        output: &args.output,
        concurrency: args.concurrency,
    };
    let to_download = skip_verified_local_files(&job, planned, &store)?;
    if to_download.is_empty() {
        println!("All files already downloaded and verified.");
        return Ok(());
    }
    let skipped = remote_files.len() - to_download.len();
    print_download_plan(skipped, &to_download);
    let progress = download_and_record(&job, &to_download, &store)?;
    print_summary(&progress, skipped)
}

fn print_plan(args: &DownloadGaiaArgs) {
    let mode = if args.complete || args.table == GaiaTable::Dr3Neighbourhood {
        "complete files"
    } else {
        "nine columns"
    };
    println!(
        "=== Gaia {} Download: {:?} ({mode}) ===",
        args.catalog, args.table
    );
    println!("Output: {:?}", args.output);
    println!("Concurrency: {}", args.concurrency);
    if let Some(limit) = args.limit {
        println!("Limit: {} files", limit);
    }
    println!();
}

fn list_files(
    http: &Downloader,
    catalog: Release,
    table: GaiaTable,
    limit: Option<usize>,
    verbose: bool,
) -> anyhow::Result<Vec<RemoteFile>> {
    println!("Listing Gaia {catalog} files...");
    let mut remote_files = catalog.list(http, table, verbose)?;
    anyhow::ensure!(!remote_files.is_empty(), "Empty Gaia listing");
    remote_files.sort_by(|a, b| a.path.cmp(&b.path));
    if let Some(limit) = limit {
        remote_files.truncate(limit);
    }
    let total_size: u64 = remote_files.iter().map(|f| f.size).sum();
    println!(
        "Found {} files ({:.1} GiB before column selection)",
        remote_files.len(),
        total_size as f64 / BYTES_PER_GIB
    );
    Ok(remote_files)
}

// A listing cut short by the server would otherwise download part of the sky without a
// word. A run with --limit downloads part of the sky on purpose.
fn check_listing(files: &[RemoteFile], args: &DownloadGaiaArgs) -> anyhow::Result<()> {
    if args.limit.is_some() {
        return Ok(());
    }
    let names = files
        .iter()
        .map(|f| f.path.rsplit('/').next().unwrap_or(&f.path));
    if args.catalog == Release::Dr3 {
        return crate::dr3::check(names, args.allow_partial_sky);
    }
    let problems = gaia_coverage::find_problems(names, args.table.naming());
    if problems.is_empty() {
        return Ok(());
    }
    let text = gaia_coverage::describe(&problems, "The files in the ESA listing");
    if args.allow_partial_sky {
        eprintln!("Warning: {text}\nContinuing because of --allow-partial-sky.");
        return Ok(());
    }
    anyhow::bail!(
        "{text}\nThe listing may have been cut short, so rerun later. To download the listed \
         files anyway, pass --allow-partial-sky."
    )
}

fn print_download_plan(skipped: usize, to_download: &[&RemoteFile]) {
    println!(
        "Skipping {} already downloaded, {} to download",
        skipped,
        to_download.len()
    );
    println!();
}

// A file of the listed size that the manifest doesn't record, such as one fetched by another
// tool, is hashed and skipped when it matches the release's checksum. A reduced
// download only needs ESA's MD5 list when adopting an existing original.
fn skip_verified_local_files<'a>(
    job: &DownloadJob,
    planned: Vec<&'a RemoteFile>,
    store: &ManifestStore,
) -> anyhow::Result<Vec<&'a RemoteFile>> {
    let (local, absent): (Vec<_>, Vec<_>) = planned
        .into_iter()
        .partition(|f| has_size(&job.output.join(&f.path), f.size));
    if local.is_empty() {
        return Ok(absent);
    }
    if local[0].sha256.is_some() {
        let mut left = absent;
        for file in local {
            let hash = gaia_checksums::sha256(&job.output.join(&file.path))?;
            if Some(&hash) == file.sha256.as_ref() {
                store.record(file)?;
            } else {
                left.push(file);
            }
        }
        return Ok(left);
    }
    let fetched;
    let list = if let Some(list) = &job.md5 {
        list
    } else {
        fetched = gaia_checksums::fetch(job.http, job.base_url, job.table)?;
        &fetched
    };
    println!(
        "Checking {} local files against ESA's MD5 list...",
        local.len()
    );
    let unverified = Mutex::new(absent);
    let checked = AtomicUsize::new(0);
    in_pool(job.concurrency, |s| {
        for file in local {
            let (unverified, checked, list) = (&unverified, &checked, list);
            s.spawn(move |_| {
                let verified = verify_local_file(job, file, list, store);
                let done = checked.fetch_add(1, Ordering::Relaxed) + 1;
                if verified {
                    println!("[{done}] {} matches", file.path);
                } else if let Ok(mut unverified) = unverified.lock() {
                    unverified.push(file);
                }
            });
        }
    })?;
    let mut unverified = unverified
        .into_inner()
        .map_err(|_| anyhow::anyhow!("A thread panicked while checking local files"))?;
    unverified.sort_by(|a, b| a.path.cmp(&b.path));
    Ok(unverified)
}

// Returns whether the file matches and is now recorded in the manifest.
fn verify_local_file(
    job: &DownloadJob,
    file: &RemoteFile,
    list: &gaia_checksums::Md5List,
    store: &ManifestStore,
) -> bool {
    let name = &file.path;
    match list.check(file, &job.output.join(name)) {
        Ok(Check::Matches) => match store.record(file) {
            Ok(()) => true,
            Err(e) => {
                eprintln!("Failed to record {name} in the manifest: {e:#}");
                false
            }
        },
        Ok(Check::Differs) => {
            eprintln!("{name} doesn't match ESA's MD5");
            false
        }
        Ok(Check::NotListed) => {
            eprintln!("{name} isn't in ESA's MD5 list");
            false
        }
        Err(e) => {
            eprintln!("Failed to read {name} ({e})");
            false
        }
    }
}

fn in_pool<'scope>(
    threads: usize,
    work: impl FnOnce(&rayon::Scope<'scope>) + Send,
) -> anyhow::Result<()> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("Failed to build thread pool")?;
    pool.scope(work);
    Ok(())
}

// Records each file in the manifest as soon as it is downloaded and verified, so a run that
// stops early keeps the files it finished. A failed file keeps whatever entry it had.
fn download_and_record(
    job: &DownloadJob,
    files: &[&RemoteFile],
    store: &ManifestStore,
) -> anyhow::Result<Progress> {
    let progress = Progress::new(files.len());
    // Pull files as workers become free. A worker helping another file's
    // parallel range reads must not start a stack of additional files.
    in_pool(job.concurrency, |_| {
        files
            .iter()
            .par_bridge()
            .for_each(|file| match download_one(job, file, store) {
                Ok(bytes) => progress.record_success(file, bytes),
                Err(e) => progress.record_failure(file, &e),
            });
    })?;
    Ok(progress)
}

fn download_one(
    job: &DownloadJob,
    file: &RemoteFile,
    store: &ManifestStore,
) -> anyhow::Result<u64> {
    let url = format!("{}{}", job.base_url, file.key);
    let dest = job.output.join(&file.path);
    if let Some(dir) = dest.parent() {
        fs::create_dir_all(dir).with_context(|| format!("Failed to create {dir:?}"))?;
    }
    if !job.complete {
        anyhow::ensure!(!dest.try_exists()? || crate::gaia::remote::is_reduced(&dest),
            "Refusing to replace {dest:?} with a reduced file. Use --complete to refresh the original");
        let bytes = crate::gaia::remote::download_reduced(job.http, &url, file, &dest)?;
        store.record_reduced(file, &dest)?;
        return Ok(bytes);
    }
    if let Some(expected) = &file.sha256 {
        job.http
            .download_and_check(&url, &dest, Some(file.size), |part| {
                anyhow::ensure!(
                    gaia_checksums::sha256(part)? == *expected,
                    "DR3 SHA-256 mismatch"
                );
                Ok(())
            })?;
    } else {
        let list = job.md5.as_ref().context("Missing DR4 checksum list")?;
        job.http
            .download_and_check(&url, &dest, Some(file.size), |part| {
                anyhow::ensure!(
                    matches!(list.check(file, part)?, Check::Matches),
                    "DR4 file failed ESA's MD5 check"
                );
                Ok(())
            })?;
    }
    store.record(file)?;
    Ok(file.size)
}

impl Progress {
    fn new(total: usize) -> Self {
        Progress {
            total,
            completed: AtomicUsize::new(0),
            failed: AtomicUsize::new(0),
            bytes: AtomicU64::new(0),
        }
    }

    fn record_success(&self, file: &RemoteFile, transferred: u64) {
        let done = self.completed.fetch_add(1, Ordering::Relaxed) + 1;
        let bytes = self.bytes.fetch_add(transferred, Ordering::Relaxed) + transferred;
        println!(
            "[{}/{}] {} ({:.1} MiB) - {:.3} GiB done",
            done,
            self.total,
            file.path,
            transferred as f64 / 1_048_576.0,
            bytes as f64 / BYTES_PER_GIB,
        );
    }

    fn record_failure(&self, file: &RemoteFile, error: &anyhow::Error) {
        self.failed.fetch_add(1, Ordering::Relaxed);
        eprintln!("FAILED {}: {:#}", file.path, error);
    }
}

fn print_summary(progress: &Progress, skipped: usize) -> anyhow::Result<()> {
    let failed = progress.failed.load(Ordering::Relaxed);
    println!("\n=== Summary ===");
    println!("Downloaded: {}", progress.completed.load(Ordering::Relaxed));
    println!("Skipped: {}", skipped);
    println!("Failed: {}", failed);
    if failed > 0 {
        anyhow::bail!("{} downloads failed. Re-run to retry.", failed);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gaia_checksums::tests::{md5_line, md5_list};
    use crate::gaia_manifest::{save_manifest, FileEntry, Manifest};
    use crate::http::tests::downloader;
    use crate::test_server::{Reply, Server};
    use std::time::Duration;

    fn remote(name: &str, etag: &str) -> RemoteFile {
        RemoteFile {
            sha256: None,
            key: format!("Gaia/{name}"),
            path: name.to_string(),
            size: 3,
            etag: etag.to_string(),
        }
    }

    fn job<'a>(http: &'a Downloader, base_url: &'a str, output: &'a Path) -> DownloadJob<'a> {
        DownloadJob {
            http,
            table: GaiaTable::GaiaSource,
            base_url,
            md5: None,
            output,
            complete: true,
            concurrency: 1,
        }
    }

    fn store(manifest: Manifest, path: &Path) -> ManifestStore {
        ManifestStore::new(manifest, path.to_path_buf())
    }

    fn planned(remote: &[RemoteFile], dir: &Path) -> Vec<String> {
        let manifest = load_manifest(&dir.join(MANIFEST_FILENAME)).unwrap();
        let plan = plan_downloads(remote, &manifest, dir, true);
        plan.iter().map(|f| f.path.clone()).collect()
    }

    #[test]
    fn complete_upgrades_reduced_files_and_default_keeps_complete_files() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.parquet");
        let manifest = dir.path().join(MANIFEST_FILENAME);
        let store = store(Manifest::default(), &manifest);
        let files = [remote("a.parquet", "original")];
        let needed = |complete| {
            let saved = load_manifest(&manifest).unwrap();
            !plan_downloads(&files, &saved, dir.path(), complete).is_empty()
        };
        fs::write(&path, b"ab").unwrap();
        store.record_reduced(&files[0], &path).unwrap();
        assert!(!needed(false));
        assert!(needed(true));
        fs::write(&path, b"ac").unwrap();
        assert!(needed(false));
        fs::write(&path, b"abc").unwrap();
        store.record(&files[0]).unwrap();
        assert!(!needed(true));
        assert!(!needed(false));
    }

    #[test]
    fn failed_complete_checksum_keeps_the_reduced_copy() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.parquet");
        let manifest = dir.path().join(MANIFEST_FILENAME);
        let store = store(Manifest::default(), &manifest);
        let mut file = remote("a.parquet", "original");
        file.sha256 = Some("bad".into());
        fs::write(&path, b"ab").unwrap();
        store.record_reduced(&file, &path).unwrap();
        let server = Server::start(vec![Reply::ok(b"abc")]);
        let http = downloader(1000, 0);
        let job = job(&http, &server.url, dir.path());
        let error = download_one(&job, &file, &store).unwrap_err();
        server.join();
        assert!(format!("{error:#}").contains("SHA-256 mismatch"));
        assert_eq!(fs::read(path).unwrap(), b"ab");
        assert!(load_manifest(&manifest).unwrap().files["a.parquet"]
            .reduced
            .is_some());
    }

    // The third request stalls and then fails, as a run stopped by Ctrl-C during its third
    // file would. A run that starts at that moment must skip the two finished files.
    #[test]
    fn test_manifest_records_each_file_as_it_finishes() {
        let dir = tempfile::tempdir().unwrap();
        let files: Vec<RemoteFile> = ["a", "b", "c"]
            .iter()
            .map(|n| remote(&format!("data/region={n}/{n}.parquet"), n))
            .collect();
        let replies = vec![
            Reply::ok(b"abc"),
            Reply::ok(b"abc"),
            Reply::stalled(3, 1, Duration::from_secs(1)),
        ];
        let server = Server::start(replies);
        let http = downloader(5000, 0);
        let manifest_path = dir.path().join(MANIFEST_FILENAME);
        let progress = std::thread::scope(|s| {
            let run = s.spawn(|| {
                let to_download: Vec<&RemoteFile> = files.iter().collect();
                let mut job = job(&http, &server.url, dir.path());
                job.md5 = Some(md5_list(&files, b"abc"));
                let store = store(Manifest::default(), &manifest_path);
                download_and_record(&job, &to_download, &store)
            });
            server.wait_for_requests(3);
            let left = planned(&files, dir.path());
            assert_eq!(left.len(), 1, "{left:?}");
            assert!(!dir.path().join(&left[0]).exists());
            run.join().unwrap().unwrap()
        });
        server.join();
        assert_eq!(progress.failed.load(Ordering::Relaxed), 1);
        assert_eq!(planned(&files, dir.path()).len(), 1);
    }

    // The local copy matches the new size, but downloading the new version failed, so the
    // manifest must keep the old ETag and the next run must download the file again.
    #[test]
    fn test_failed_update_is_not_recorded() {
        let dir = tempfile::tempdir().unwrap();
        let manifest_path = dir.path().join(MANIFEST_FILENAME);
        fs::write(dir.path().join("a.parquet"), b"old").unwrap();
        let mut manifest = Manifest::default();
        let entry = FileEntry {
            etag: "old".to_string(),
            size: 3,
            downloaded: true,
            reduced: None,
        };
        manifest.files.insert("a.parquet".to_string(), entry);
        save_manifest(&manifest, &manifest_path).unwrap();
        let files = [remote("a.parquet", "new")];
        let server = Server::start(vec![Reply::status("503 Service Unavailable")]);
        let http = downloader(1000, 0);
        let to_download: Vec<&RemoteFile> = files.iter().collect();
        let mut job = job(&http, &server.url, dir.path());
        job.md5 = Some(md5_list(&files, b"new"));
        let store = store(manifest, &manifest_path);
        let progress = download_and_record(&job, &to_download, &store).unwrap();
        server.join();
        assert_eq!(progress.failed.load(Ordering::Relaxed), 1);
        let saved = load_manifest(&manifest_path).unwrap();
        assert_eq!(saved.files["a.parquet"].etag, "old");
        assert_eq!(planned(&files, dir.path()), ["a.parquet"]);
    }

    // Writes `on_disk` as a.parquet with no manifest, serves `md5_list`, and returns the files
    // left to download, the number of requests and the files the saved manifest records.
    fn skip_with_local_file(on_disk: &[u8], md5_list: &str) -> (Vec<String>, usize, Vec<String>) {
        let dir = tempfile::tempdir().unwrap();
        fs::write(dir.path().join("a.parquet"), on_disk).unwrap();
        let files = [remote("a.parquet", "e"), remote("b.parquet", "e")];
        let server = Server::start(vec![Reply::ok(md5_list.as_bytes())]);
        let http = downloader(1000, 0);
        let manifest_path = dir.path().join(MANIFEST_FILENAME);
        let store = store(Manifest::default(), &manifest_path);
        let job = job(&http, &server.url, dir.path());
        let left = skip_verified_local_files(&job, files.iter().collect(), &store).unwrap();
        let requests = server.finish();
        let mut recorded: Vec<String> = load_manifest(&manifest_path)
            .unwrap()
            .files
            .into_keys()
            .collect();
        recorded.sort();
        let left = left.iter().map(|f| f.path.clone()).collect();
        (left, requests, recorded)
    }

    #[test]
    fn test_local_file_matching_esa_md5_is_recorded_and_not_downloaded() {
        let list = md5_line("a.parquet", b"abc") + &md5_line("b.parquet", b"xyz");
        let (left, requests, recorded) = skip_with_local_file(b"abc", &list);
        assert_eq!(left, ["b.parquet"]);
        assert_eq!(requests, 1);
        assert_eq!(recorded, ["a.parquet"]);
    }

    #[test]
    fn test_local_file_with_another_md5_is_downloaded() {
        let list = md5_line("a.parquet", b"abc");
        let (left, _, recorded) = skip_with_local_file(b"abd", &list);
        assert_eq!(left, ["a.parquet", "b.parquet"]);
        assert!(recorded.is_empty());
    }

    #[test]
    fn test_local_file_missing_from_the_md5_list_is_downloaded() {
        let list = md5_line("b.parquet", b"abc");
        let (left, _, recorded) = skip_with_local_file(b"abc", &list);
        assert_eq!(left, ["a.parquet", "b.parquet"]);
        assert!(recorded.is_empty());
    }

    // A file of another size is a partial or different file, so it isn't hashed, and with no
    // file to hash the MD5 list isn't fetched.
    #[test]
    fn test_md5_list_is_fetched_only_for_files_of_the_listed_size() {
        let list = md5_line("a.parquet", b"abcd");
        let (left, requests, recorded) = skip_with_local_file(b"abcd", &list);
        assert_eq!(left, ["a.parquet", "b.parquet"]);
        assert_eq!(requests, 0);
        assert!(recorded.is_empty());
    }

    fn args(limit: Option<usize>, allow_partial_sky: bool) -> DownloadGaiaArgs {
        DownloadGaiaArgs {
            complete: true,
            catalog: Release::Dr4,
            table: GaiaTable::GaiaSource,
            output: "unused".into(),
            concurrency: 1,
            limit,
            retries: 0,
            allow_partial_sky,
        }
    }

    fn listing(regions: &str) -> Vec<RemoteFile> {
        let paths = regions
            .chars()
            .map(|r| format!("data/region={r}/sector_001/GaiaSource_{r}_001_001.parquet"));
        paths.map(|path| remote(&path, "e")).collect()
    }

    #[test]
    fn test_listing_that_covers_the_sky_passes() {
        let files = listing("0123456789AB");
        check_listing(&files, &args(None, false)).unwrap();
    }

    #[test]
    fn test_listing_with_a_gap_is_an_error() {
        let files = listing("012456789AB");
        let err = format!(
            "{:#}",
            check_listing(&files, &args(None, false)).unwrap_err()
        );
        assert!(err.contains("pixels 12288-16383 have no region"), "{err}");
        assert!(err.contains("--allow-partial-sky"), "{err}");
    }

    #[test]
    fn test_listing_with_a_gap_passes_with_limit_or_allow_partial_sky() {
        let files = listing("0");
        check_listing(&files, &args(Some(1), false)).unwrap();
        check_listing(&files, &args(None, true)).unwrap();
    }
}
