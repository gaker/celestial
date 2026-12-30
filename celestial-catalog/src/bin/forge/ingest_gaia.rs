//! Gaia catalog ingestion

use crate::cli::{Cli, IngestGaiaArgs};
use crate::gaia::{GaiaReader, RowCounts};
use crate::gaia_coverage::{self, GAIA_SOURCE_FILES};
use crate::gaia_listing::RemoteFile;
use crate::gaia_parts::{collect_part_files, concatenate, part_path, read_part_header, write_part};
use crate::gaia_tables::{GaiaTable, Release};
use crate::http::Downloader;
use crate::intermediate;
use anyhow::Context;
use indicatif::{ProgressBar, ProgressStyle};
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::Write;
use std::path::{Path, PathBuf};

const FAILED_LOG: &str = "failed_files.log";

enum Input<'a> {
    Local(PathBuf),
    Remote(&'a Downloader, RemoteFile),
}

impl Input<'_> {
    fn path(&self) -> &Path {
        match self {
            Self::Local(path) => path,
            Self::Remote(_, file) => Path::new(&file.path),
        }
    }

    fn open(&self, mag_limit: f32, catalog: Release) -> anyhow::Result<GaiaReader> {
        match self {
            Self::Local(path) => GaiaReader::open(path, mag_limit, catalog),
            Self::Remote(http, file) => {
                let url = format!("{}{}", catalog.base_url(), file.key);
                GaiaReader::open_remote(http, &url, file, mag_limit, catalog)
            }
        }
    }
}

pub(crate) fn run(args: &IngestGaiaArgs, cli: &Cli) -> anyhow::Result<()> {
    validate_args(args)?;
    let http;
    let files = if let Some(path) = &args.path {
        let paths = gaia_coverage::find_files(path, GAIA_SOURCE_FILES)?;
        anyhow::ensure!(
            !paths.is_empty(),
            "No GaiaSource_*.parquet files found in {path:?} or its subdirectories"
        );
        paths.into_iter().map(Input::Local).collect()
    } else {
        http = Downloader::new(3)?;
        let mut listing = args
            .catalog
            .list(&http, GaiaTable::GaiaSource, cli.verbose)?;
        anyhow::ensure!(
            !listing.is_empty(),
            "No GaiaSource files in the remote listing"
        );
        listing.sort_by(|a, b| a.path.cmp(&b.path));
        if let Some(limit) = args.limit {
            listing.truncate(limit.get());
        }
        listing
            .into_iter()
            .map(|file| Input::Remote(&http, file))
            .collect()
    };
    ingest_inputs(files, args, cli)
}

fn ingest_inputs(
    mut files: Vec<Input<'_>>,
    args: &IngestGaiaArgs,
    cli: &Cli,
) -> anyhow::Result<()> {
    check_sky_coverage(&files, args)?;
    print_plan(args, files.len());
    let existing = checked_parts(&files, args)?;
    let count = files.len();
    files.retain(|file| {
        !part_path(file.path(), &args.output)
            .is_some_and(|path| existing.binary_search(&path).is_ok())
    });
    println!(
        "Files to process: {} (skipping {} already done)",
        files.len(),
        count - files.len()
    );
    let failed = process_files(&files, args, cli)?;
    finish(args, failed)
}

// Pin the objects behind completed parts, even across interrupted runs. A new
// listing may reuse a name for a different version of the file.
fn checked_parts(files: &[Input<'_>], args: &IngestGaiaArgs) -> anyhow::Result<Vec<PathBuf>> {
    let parts = collect_part_files(&args.output)?;
    for part in &parts {
        read_part_header(part, args.mag_limit, args.catalog)?;
    }
    let manifest = args.output.join("gaia_remote_sources.json");
    if !args.remote {
        if manifest.try_exists()? {
            anyhow::ensure!(
                parts.is_empty(),
                "Remote parts in {:?}. Resume with --remote or choose another output directory",
                args.output
            );
            fs::remove_file(manifest)?;
        }
        return Ok(parts);
    }

    let mut sources = BTreeMap::new();
    for input in files {
        if let Input::Remote(_, file) = input {
            anyhow::ensure!(!file.etag.is_empty(), "No ETag for {}", file.key);
            let path = part_path(input.path(), Path::new("")).context("Invalid GaiaSource name")?;
            sources.insert(path, (file.size, file.etag.clone()));
        }
    }
    if !parts.is_empty() {
        let file = File::open(&manifest).with_context(|| {
            format!(
                "Cannot verify existing parts without {manifest:?}. Use another output directory"
            )
        })?;
        let previous: BTreeMap<PathBuf, (u64, String)> =
            serde_json::from_reader(file).with_context(|| format!("Cannot read {manifest:?}"))?;
        for part in &parts {
            let name = Path::new(part.file_name().context("Missing part name")?);
            anyhow::ensure!(sources.contains_key(name) && sources.get(name) == previous.get(name),
                "The remote source for {part:?} changed or is missing from the selection. Use another output directory");
        }
    }
    intermediate::write_via_temp(&manifest, |writer| {
        serde_json::to_writer(writer, &sources)?;
        Ok(())
    })?;
    Ok(parts)
}

// Concatenates the part files unless --no-concat was given. A failed file has no part file,
// so concatenating after a failure would build an incomplete catalog.
fn finish(args: &IngestGaiaArgs, failed: usize) -> anyhow::Result<()> {
    let log_path = args.output.join(FAILED_LOG);
    if failed == 0 {
        remove_stale_log(&log_path)?;
    }
    if failed > 0 && args.remote {
        anyhow::bail!(
            "{failed} remote files failed, listed in {log_path:?}. Rerun to retry the missing parts"
        );
    }
    if args.no_concat {
        println!("Skipping concatenation (--no-concat)");
        return Ok(());
    }
    if failed > 0 {
        anyhow::bail!(
            "{failed} input files failed, listed in {log_path:?}; gaia_ingest.bin was not \
             built. To build it, fix or remove those files and rerun; files that already have \
             a part file are skipped"
        );
    }
    concatenate(
        &args.output,
        args.mag_limit,
        args.allow_partial_sky,
        args.catalog,
    )
}

// Runs before any file is read, so a missing file stops the run at once. With --no-concat
// the run writes only part files, and the run that joins them checks the part files.
fn check_sky_coverage(files: &[Input<'_>], args: &IngestGaiaArgs) -> anyhow::Result<()> {
    let allow_gaps = if args.allow_partial_sky {
        Some("--allow-partial-sky")
    } else if args.no_concat {
        Some("--no-concat")
    } else {
        None
    };
    let names = files
        .iter()
        .filter_map(|input| input.path().file_name()?.to_str());
    if args.catalog == Release::Dr3 {
        return crate::dr3::check(names, allow_gaps.is_some());
    }
    let source = args
        .path
        .as_ref()
        .map_or_else(|| "ESA's listing".to_string(), |p| format!("{p:?}"));
    gaia_coverage::check(
        &gaia_coverage::find_problems(names, GAIA_SOURCE_FILES),
        &format!("The GaiaSource files in {source}"),
        allow_gaps,
        "Add or remove files until they cover the sky once, then rerun.",
    )
}

// A failed_files.log left by an earlier run lists files that have since succeeded.
fn remove_stale_log(path: &Path) -> anyhow::Result<()> {
    match fs::remove_file(path) {
        Ok(()) => println!("Removed {path:?} from an earlier run"),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
        Err(e) => return Err(e).with_context(|| format!("Failed to remove {path:?}")),
    }
    Ok(())
}

fn validate_args(args: &IngestGaiaArgs) -> anyhow::Result<()> {
    if let Some(path) = &args.path {
        anyhow::ensure!(path.is_dir(), "Gaia path is not a directory: {path:?}");
    }
    if !args.mag_limit.is_finite() {
        anyhow::bail!("Magnitude limit {} is not finite", args.mag_limit);
    }
    fs::create_dir_all(&args.output)?;
    Ok(())
}

fn print_plan(args: &IngestGaiaArgs, file_count: usize) {
    println!("=== Gaia {} Ingestion ===", args.catalog);
    if let Some(path) = &args.path {
        println!("Input directory: {path:?}");
    } else {
        println!(
            "Reading GaiaSource columns from {}",
            args.catalog.base_url()
        );
    }
    println!("Files found: {}", file_count);
    println!("Magnitude limit: {:.1}", args.mag_limit);
    println!("Output directory: {:?}", args.output);
    println!("Threads: {}", resolve_threads(args));
    println!();
}

fn resolve_threads(args: &IngestGaiaArgs) -> usize {
    if args.threads != 0 {
        return args.threads;
    }
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
    if args.remote {
        cores.min(4)
    } else {
        cores
    }
}

// Returns the number of files that failed. Every file failing is an error.
fn process_files(files: &[Input<'_>], args: &IngestGaiaArgs, cli: &Cli) -> anyhow::Result<usize> {
    if files.is_empty() {
        return Ok(0);
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(resolve_threads(args))
        .build()
        .context("Failed to build the thread pool")?;
    let pb = create_progress_bar(files.len() as u64)?;
    let results: Vec<_> = pool.install(|| {
        files
            .iter()
            .par_bridge()
            .map(|file| {
                let result = process_single_file(file, args, cli);
                pb.inc(1);
                (file.path(), result)
            })
            .collect()
    });
    pb.finish_with_message("Done");
    let (counts, failed) = tally(results);
    write_failed_log(&args.output, &failed)?;
    print_summary(files.len(), &counts, failed.len());
    if failed.len() == files.len() {
        anyhow::bail!("All files failed to process");
    }
    Ok(failed.len())
}

type FileResult = anyhow::Result<RowCounts>;

fn tally(results: Vec<(&Path, FileResult)>) -> (RowCounts, Vec<(&Path, String)>) {
    let mut counts = RowCounts::default();
    let mut failed = Vec::new();
    for (path, result) in results {
        match result {
            Ok(file_counts) => counts.add(file_counts),
            Err(e) => failed.push((path, format!("{e:#}"))),
        }
    }
    failed.sort_unstable_by_key(|(path, _)| *path);
    (counts, failed)
}

fn write_failed_log(output_dir: &Path, failed: &[(&Path, String)]) -> anyhow::Result<()> {
    if failed.is_empty() {
        return Ok(());
    }
    let log_path = output_dir.join(FAILED_LOG);
    let mut file = File::create(&log_path)?;
    for (path, error) in failed {
        writeln!(file, "{}\t{}", path.display(), error)?;
    }
    println!("Failed files logged to: {:?}", log_path);
    Ok(())
}

fn create_progress_bar(total: u64) -> anyhow::Result<ProgressBar> {
    let style = ProgressStyle::default_bar()
        .template("{spinner:.green} [{bar:40.cyan/blue}] {pos}/{len} ({eta})")?
        .progress_chars("#>-");
    Ok(ProgressBar::new(total).with_style(style))
}

fn process_single_file(input: &Input<'_>, args: &IngestGaiaArgs, cli: &Cli) -> FileResult {
    let path = input.path();
    let result = ingest_file(input, &args.output, args.mag_limit, args.catalog);
    match &result {
        Err(e) => eprintln!("\nWarning: {}: {e:#}", path.display()),
        Ok(counts) if cli.verbose => eprintln!("\n{}: {counts:?}", path.display()),
        Ok(_) => {}
    }
    result
}

fn ingest_file(
    file: &Input<'_>,
    output_dir: &Path,
    mag_limit: f32,
    catalog: Release,
) -> FileResult {
    let input = file.path();
    let output = part_path(input, output_dir).with_context(|| {
        format!(
            "{input:?} is not named GaiaSource_<region>_<sector>_<n>.parquet, so it has no \
             part file name"
        )
    })?;
    write_part(file.open(mag_limit, catalog)?, &output, mag_limit)
}

fn print_summary(file_count: usize, counts: &RowCounts, failed: usize) {
    let fainter = counts.read - counts.kept - counts.bad_magnitude - counts.bad_position;
    println!();
    println!("=== Summary ===");
    println!("Files processed: {}", file_count);
    println!("Rows read: {}", counts.read);
    println!("Stars kept: {}", counts.kept);
    println!("Rows fainter than the limit: {}", fainter);
    println!(
        "Rows skipped, missing or invalid magnitude: {}",
        counts.bad_magnitude
    );
    println!(
        "Rows skipped, missing or invalid source_id, ra or dec: {}",
        counts.bad_position
    );
    if failed > 0 {
        println!("Files with errors: {}", failed);
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::cli::Commands;
    use crate::gaia::tests::{row, write_parquet};
    use crate::intermediate::{self, Kind};

    // Writes file `n` of `region` where ESA's layout puts it: data/region=<region>/sector_001/.
    pub(crate) fn write_source_file(input: &Path, region: &str, n: u32, source: Source) {
        let dir = input.join(format!("data/region={region}/sector_001"));
        fs::create_dir_all(&dir).unwrap();
        let path = dir.join(format!("GaiaSource_{region}_001_{n:03}.parquet"));
        match source {
            Source::Rows(rows) => write_parquet(&path, rows),
            Source::Bytes(bytes) => fs::write(&path, bytes).unwrap(),
        }
    }

    pub(crate) enum Source<'a> {
        Rows(&'a [crate::gaia::tests::TestRow]),
        Bytes(&'a [u8]),
    }

    // The inputs of most tests cover a patch of the sky, so this passes --allow-partial-sky.
    pub(crate) fn ingest(input: &Path, output: &Path, no_concat: bool) -> anyhow::Result<()> {
        ingest_with(input, output, no_concat, true)
    }

    fn ingest_with(
        input: &Path,
        output: &Path,
        no_concat: bool,
        allow_partial_sky: bool,
    ) -> anyhow::Result<()> {
        let args = || IngestGaiaArgs {
            catalog: Release::Dr4,
            path: Some(input.to_path_buf()),
            remote: false,
            limit: None,
            mag_limit: 18.5,
            output: output.to_path_buf(),
            no_concat,
            allow_partial_sky,
            threads: 2,
        };
        let cli = Cli {
            verbose: false,
            command: Commands::IngestGaia(args()),
        };
        run(&args(), &cli)
    }

    #[test]
    fn remote_resume_checks_the_source_and_part_header() {
        let dir = tempfile::tempdir().unwrap();
        let output = dir.path().join("out");
        let mut args = IngestGaiaArgs {
            catalog: Release::Dr4,
            path: None,
            remote: true,
            limit: None,
            mag_limit: 18.5,
            output: output.clone(),
            no_concat: true,
            allow_partial_sky: false,
            threads: 1,
        };
        validate_args(&args).unwrap();
        let http = Downloader::new(0).unwrap();
        let input = |etag: &str| {
            Input::Remote(
                &http,
                RemoteFile {
                    sha256: None,
                    key:
                        "Gaia/gdr4/GaiaSource/data/region=0/sector_001/GaiaSource_0_001_001.parquet"
                            .into(),
                    path: "data/region=0/sector_001/GaiaSource_0_001_001.parquet".into(),
                    etag: etag.into(),
                    size: 1000,
                },
            )
        };
        let files = [input("first")];
        let part = part_path(files[0].path(), &output).unwrap();
        assert!(checked_parts(&files, &args).unwrap().is_empty());
        let path = dir.path().join("input.parquet");
        write_parquet(&path, &[row(42, 10.0, 20.0, 13.0)]);
        write_part(
            GaiaReader::open(&path, 18.5, Release::Dr4).unwrap(),
            &part,
            18.5,
        )
        .unwrap();
        assert!(checked_parts(&[input("new")], &args).is_err());
        assert!(checked_parts(&[], &args).is_err());
        assert_eq!(
            checked_parts(&files, &args).unwrap(),
            std::slice::from_ref(&part)
        );
        args.mag_limit = 14.0;
        assert!(checked_parts(&files, &args).is_err());
        args.mag_limit = 18.5;
        fs::write(part, b"truncated").unwrap();
        assert!(checked_parts(&files, &args).is_err());
    }

    fn setup() -> (tempfile::TempDir, PathBuf, PathBuf) {
        let dir = tempfile::tempdir().unwrap();
        let (input, output) = (dir.path().join("in"), dir.path().join("out"));
        write_source_file(&input, "0", 1, Source::Rows(&[row(1, 10.0, 20.0, 12.0)]));
        write_source_file(&input, "1", 1, Source::Bytes(b"not parquet"));
        (dir, input, output)
    }

    #[test]
    fn test_failed_file_error_says_how_to_unblock_the_run() {
        let (_dir, input, output) = setup();
        let err = format!("{:#}", ingest(&input, &output, false).unwrap_err());
        assert!(err.contains("fix or remove those files and rerun"), "{err}");
        assert!(!err.contains("--no-concat"), "{err}");
    }

    #[test]
    fn test_successful_run_deletes_a_stale_failed_files_log() {
        let (_dir, input, output) = setup();
        assert!(ingest(&input, &output, false).is_err());
        fs::remove_dir_all(input.join("data/region=1")).unwrap();
        ingest(&input, &output, false).unwrap();
        assert!(!output.join("failed_files.log").exists());
    }

    #[test]
    fn test_failed_file_stops_concatenation_and_keeps_parts() {
        let (_dir, input, output) = setup();
        let err = format!("{:#}", ingest(&input, &output, false).unwrap_err());
        assert!(err.contains("1 input files failed"), "{err}");
        assert!(!output.join("gaia_ingest.bin").exists());
        assert!(output.join("gaia_part_0_001_001.bin").exists());
        assert!(output.join("failed_files.log").exists());
    }

    #[test]
    fn test_no_concat_keeps_parts_after_a_failed_file() {
        let (_dir, input, output) = setup();
        ingest(&input, &output, true).unwrap();
        assert!(!output.join("gaia_ingest.bin").exists());
        assert!(output.join("gaia_part_0_001_001.bin").exists());
    }

    #[test]
    fn test_no_source_files_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in");
        fs::create_dir_all(input.join("data")).unwrap();
        fs::write(input.join("data/GaiaSource_0_001_001.parquet.part"), b"").unwrap();
        let err = format!(
            "{:#}",
            ingest(&input, &dir.path().join("out"), false).unwrap_err()
        );
        assert!(err.contains("No GaiaSource_*.parquet files found"), "{err}");
    }

    // The sky as the 12 base regions, without regions 3 and 7, one file each.
    fn write_sky_without_two_regions(input: &Path) {
        let rows = [row(1, 10.0, 20.0, 12.0)];
        for region in ["0", "1", "2", "4", "5", "6", "8", "9", "A", "B"] {
            write_source_file(input, region, 1, Source::Rows(&rows));
        }
    }

    #[test]
    fn test_missing_regions_fail_the_run_before_any_file_is_read() {
        let dir = tempfile::tempdir().unwrap();
        let (input, output) = (dir.path().join("in"), dir.path().join("out"));
        write_sky_without_two_regions(&input);
        let err = format!(
            "{:#}",
            ingest_with(&input, &output, false, false).unwrap_err()
        );
        assert!(err.contains("pixels 12288-16383 have no region"), "{err}");
        assert!(err.contains("pixels 28672-32767 have no region"), "{err}");
        assert!(err.contains("--allow-partial-sky"), "{err}");
        let written: Vec<_> = fs::read_dir(&output).unwrap().collect();
        assert!(written.is_empty(), "{written:?}");
    }

    #[test]
    fn test_overlapping_regions_fail_the_run() {
        let dir = tempfile::tempdir().unwrap();
        let (input, output) = (dir.path().join("in"), dir.path().join("out"));
        let rows = [row(1, 10.0, 20.0, 12.0)];
        for region in "0123456789AB".chars() {
            write_source_file(&input, &region.to_string(), 1, Source::Rows(&rows));
        }
        write_source_file(&input, "0013", 1, Source::Rows(&rows));
        let err = format!(
            "{:#}",
            ingest_with(&input, &output, false, false).unwrap_err()
        );
        let expected = "region 0013 overlaps region 0 in pixels 00448-00511";
        assert!(err.contains(expected), "{err}");
        assert!(!output.join("gaia_ingest.bin").exists());
    }

    // Two copies of one file would write one part file from two threads, and overlapping
    // regions would put their stars in the catalog twice.
    #[test]
    fn test_repeated_or_overlapping_files_fail_even_for_a_partial_sky() {
        let rows = [row(1, 10.0, 20.0, 12.0)];
        let cases = [
            (
                "copy",
                "0",
                "region 0 sector 001 file 001 appears more than once",
            ),
            (
                "",
                "0013",
                "region 0013 overlaps region 0 in pixels 00448-00511",
            ),
        ];
        for (subdir, region, expected) in cases {
            let dir = tempfile::tempdir().unwrap();
            let (input, output) = (dir.path().join("in"), dir.path().join("out"));
            write_source_file(&input, "0", 1, Source::Rows(&rows));
            write_source_file(&input.join(subdir), region, 1, Source::Rows(&rows));
            for no_concat in [false, true] {
                let err = format!(
                    "{:#}",
                    ingest_with(&input, &output, no_concat, true).unwrap_err()
                );
                assert!(err.contains(expected), "{err}");
                assert!(!err.contains("pass --allow-partial-sky"), "{err}");
                let written: Vec<_> = fs::read_dir(&output).unwrap().collect();
                assert!(written.is_empty(), "{written:?}");
            }
        }
    }

    #[test]
    fn test_files_that_tile_the_sky_are_ingested() {
        let dir = tempfile::tempdir().unwrap();
        let (input, output) = (dir.path().join("in"), dir.path().join("out"));
        let rows = [row(1, 10.0, 20.0, 12.0)];
        write_source_file(&input, "0", 2, Source::Rows(&rows));
        for region in "0123456789AB".chars() {
            write_source_file(&input, &region.to_string(), 1, Source::Rows(&rows));
        }
        ingest_with(&input, &output, false, false).unwrap();
        let (header, _) = intermediate::open(&output, Kind::Gaia).unwrap();
        assert_eq!(header.records, 13);
    }

    #[test]
    fn test_allow_partial_sky_builds_from_files_with_gaps() {
        let dir = tempfile::tempdir().unwrap();
        let (input, output) = (dir.path().join("in"), dir.path().join("out"));
        write_sky_without_two_regions(&input);
        ingest_with(&input, &output, false, true).unwrap();
        let (header, _) = intermediate::open(&output, Kind::Gaia).unwrap();
        assert_eq!(header.records, 10);
    }

    // With --no-concat the run writes part files only. The run that joins them checks the
    // part files, and with the two regions still missing it fails.
    #[test]
    fn test_no_concat_writes_parts_and_the_joining_run_checks_them() {
        let dir = tempfile::tempdir().unwrap();
        let (input, output) = (dir.path().join("in"), dir.path().join("out"));
        write_sky_without_two_regions(&input);
        ingest_with(&input, &output, true, false).unwrap();
        assert!(output.join("gaia_part_B_001_001.bin").exists());
        let err = concatenate(&output, 18.5, false, Release::Dr4).unwrap_err();
        let err = format!("{err:#}");
        assert!(err.contains("The part files in"), "{err}");
        assert!(err.contains("pixels 12288-16383 have no region"), "{err}");
        assert!(!output.join("gaia_ingest.bin").exists());
    }

    #[test]
    fn test_rerun_after_fixing_the_file_concatenates_every_part() {
        let (_dir, input, output) = setup();
        assert!(ingest(&input, &output, false).is_err());
        write_source_file(&input, "1", 1, Source::Rows(&[row(2, 11.0, 21.0, 13.0)]));
        ingest(&input, &output, false).unwrap();
        let (header, mut reader) = intermediate::open(&output, Kind::Gaia).unwrap();
        assert_eq!(header.records, 2);
        let ids = [0, 1].map(|_| intermediate::read_record(&mut reader).unwrap().source_id);
        assert_eq!(ids, [1, 2]);
        assert!(!output.join("gaia_part_0_001_001.bin").exists());
    }
}
