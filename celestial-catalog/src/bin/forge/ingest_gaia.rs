//! Gaia DR4 catalog ingestion

use crate::cli::{Cli, IngestGaiaArgs};
use crate::gaia::{GaiaReader, RowCounts};
use crate::gaia_coverage::{self, GAIA_SOURCE_FILES};
use crate::gaia_parts::{concatenate, part_exists, part_path, write_part};
use anyhow::Context;
use indicatif::{ProgressBar, ProgressStyle};
use rayon::prelude::*;
use std::fs::{self, File};
use std::io::Write;
use std::path::{Path, PathBuf};

const FAILED_LOG: &str = "failed_files.log";

pub(crate) fn run(args: &IngestGaiaArgs, cli: &Cli) -> anyhow::Result<()> {
    validate_args(args)?;
    let files = gaia_coverage::find_files(&args.path, GAIA_SOURCE_FILES)?;
    if files.is_empty() {
        anyhow::bail!(
            "No GaiaSource_*.parquet files found in {:?} or its subdirectories",
            args.path
        );
    }
    check_sky_coverage(&files, args)?;
    print_plan(args, files.len());
    let pending: Vec<PathBuf> = files
        .iter()
        .filter(|f| !part_exists(f, &args.output))
        .cloned()
        .collect();
    println!(
        "Files to process: {} (skipping {} already done)",
        pending.len(),
        files.len() - pending.len()
    );
    let failed = process_files(&pending, args, cli)?;
    finish(args, failed)
}

// Concatenates the part files unless --no-concat was given. A failed file has no part file,
// so concatenating after a failure would build an incomplete catalog.
fn finish(args: &IngestGaiaArgs, failed: usize) -> anyhow::Result<()> {
    let log_path = args.output.join(FAILED_LOG);
    if failed == 0 {
        remove_stale_log(&log_path)?;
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
    concatenate(&args.output, args.mag_limit, args.allow_partial_sky)
}

// Runs before any file is read, so a missing file stops the run at once. With --no-concat
// the run writes only part files, and the run that joins them checks the part files.
fn check_sky_coverage(files: &[PathBuf], args: &IngestGaiaArgs) -> anyhow::Result<()> {
    let allow_gaps = if args.allow_partial_sky {
        Some("--allow-partial-sky")
    } else if args.no_concat {
        Some("--no-concat")
    } else {
        None
    };
    gaia_coverage::check(
        &gaia_coverage::find_path_problems(files, GAIA_SOURCE_FILES),
        &format!("The GaiaSource files in {:?}", args.path),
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
    if !args.path.is_dir() {
        anyhow::bail!("Gaia path is not a directory: {:?}", args.path);
    }
    if !args.mag_limit.is_finite() {
        anyhow::bail!("Magnitude limit {} is not finite", args.mag_limit);
    }
    fs::create_dir_all(&args.output)?;
    Ok(())
}

fn print_plan(args: &IngestGaiaArgs, file_count: usize) {
    println!("=== Gaia DR4 Ingestion ===");
    println!("Input directory: {:?}", args.path);
    println!("Files found: {}", file_count);
    println!("Magnitude limit: {:.1}", args.mag_limit);
    println!("Output directory: {:?}", args.output);
    println!("Threads: {}", resolve_threads(args.threads));
    println!();
}

fn resolve_threads(threads: usize) -> usize {
    if threads == 0 {
        std::thread::available_parallelism().map_or(1, |n| n.get())
    } else {
        threads
    }
}

// Returns the number of files that failed. Every file failing is an error.
fn process_files(files: &[PathBuf], args: &IngestGaiaArgs, cli: &Cli) -> anyhow::Result<usize> {
    if files.is_empty() {
        return Ok(0);
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(resolve_threads(args.threads))
        .build()
        .context("Failed to build the thread pool")?;
    let pb = create_progress_bar(files.len() as u64)?;
    let results: Vec<_> = pool.install(|| {
        files
            .par_iter()
            .map(|file| {
                let result = process_single_file(file, args, cli);
                pb.inc(1);
                result
            })
            .collect()
    });
    pb.finish_with_message("Done");
    let (counts, failed) = tally(files, results);
    write_failed_log(&args.output, &failed)?;
    print_summary(files.len(), &counts, failed.len());
    if failed.len() == files.len() {
        anyhow::bail!("All files failed to process");
    }
    Ok(failed.len())
}

type FileResult = anyhow::Result<RowCounts>;

fn tally(files: &[PathBuf], results: Vec<FileResult>) -> (RowCounts, Vec<(&Path, String)>) {
    let mut counts = RowCounts::default();
    let mut failed = Vec::new();
    for (file, result) in files.iter().zip(results) {
        match result {
            Ok(file_counts) => counts.add(file_counts),
            Err(e) => failed.push((file.as_path(), format!("{e:#}"))),
        }
    }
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

fn process_single_file(path: &Path, args: &IngestGaiaArgs, cli: &Cli) -> FileResult {
    let result = ingest_file(path, &args.output, args.mag_limit);
    match &result {
        Err(e) => eprintln!("\nWarning: {}: {e:#}", path.display()),
        Ok(counts) if cli.verbose => eprintln!("\n{}: {counts:?}", path.display()),
        Ok(_) => {}
    }
    result
}

fn ingest_file(input: &Path, output_dir: &Path, mag_limit: f32) -> FileResult {
    let output = part_path(input, output_dir).with_context(|| {
        format!(
            "{input:?} is not named GaiaSource_<region>_<sector>_<n>.parquet, so it has no \
             part file name"
        )
    })?;
    write_part(GaiaReader::open(input, mag_limit)?, &output, mag_limit)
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
            path: input.to_path_buf(),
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
        let err = concatenate(&output, 18.5, false).unwrap_err();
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
