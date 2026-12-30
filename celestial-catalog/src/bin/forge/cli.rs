//! CLI argument definitions for forge

use crate::gaia_tables::GaiaTable;
use clap::{Parser, Subcommand};
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "forge")]
#[command(about = "Astronomical catalog data pipeline")]
#[command(version)]
pub(crate) struct Cli {
    /// Enable verbose output
    #[arg(short, long, global = true)]
    pub(crate) verbose: bool,

    #[command(subcommand)]
    pub(crate) command: Commands,
}

#[derive(Subcommand)]
pub(crate) enum Commands {
    /// Download a Gaia DR4 table from the ESA CDN
    DownloadGaia(DownloadGaiaArgs),

    /// Ingest Gaia DR4 GaiaSource parquet files
    IngestGaia(IngestGaiaArgs),

    /// Ingest Hipparcos catalog with epoch propagation to J2017.5
    IngestHipparcos(IngestHipparcosArgs),

    /// Merge ingested catalogs with cross-match deduplication
    Merge(MergeArgs),

    /// Build HEALPix-indexed binary catalog
    BuildIndex(BuildIndexArgs),
}

#[derive(Parser)]
pub(crate) struct DownloadGaiaArgs {
    /// Table to download: gaia-source (581 GB) for ingest-gaia, or dr3-neighbourhood (28 GB)
    /// for ingest-hipparcos
    #[arg(long, value_enum, default_value = "gaia-source")]
    pub(crate) table: GaiaTable,

    /// Output directory. Files are saved in ESA's layout, data/region=<region>/sector_<sector>/
    #[arg(long)]
    pub(crate) output: PathBuf,

    /// Maximum concurrent downloads
    #[arg(long, default_value = "4")]
    pub(crate) concurrency: usize,

    /// Download only the first N files (for testing)
    #[arg(long)]
    pub(crate) limit: Option<usize>,

    /// Retry failed downloads up to N times
    #[arg(long, default_value = "3")]
    pub(crate) retries: u32,

    /// Download even when the listing's files leave part of the sky uncovered
    #[arg(long)]
    pub(crate) allow_partial_sky: bool,
}

#[derive(Parser)]
#[command(group(clap::ArgGroup::new("input").required(true).args(["path", "remote"])))]
pub(crate) struct IngestGaiaArgs {
    /// Directory searched, with its subdirectories, for GaiaSource_*.parquet files
    #[arg(long)]
    pub(crate) path: Option<PathBuf>,

    #[arg(
        long,
        help = "Read only the required GaiaSource columns from ESA. Use download-gaia to keep full Parquet files"
    )]
    pub(crate) remote: bool,

    #[arg(
        long,
        conflicts_with = "path",
        help = "Read the first N remote files (use with --allow-partial-sky or --no-concat)"
    )]
    pub(crate) limit: Option<std::num::NonZeroUsize>,

    /// Magnitude limit (keep stars brighter than this)
    #[arg(long, default_value = "15.0")]
    pub(crate) mag_limit: f32,

    /// Output working directory for intermediate files
    #[arg(long)]
    pub(crate) output: PathBuf,

    /// Skip final concatenation (for incremental ingestion)
    #[arg(long)]
    pub(crate) no_concat: bool,

    /// Build gaia_ingest.bin even when the files leave part of the sky uncovered
    #[arg(long)]
    pub(crate) allow_partial_sky: bool,

    /// Worker threads (0 = all cores locally, up to four workers remotely)
    #[arg(short, long, default_value = "0")]
    pub(crate) threads: usize,
}

#[derive(Parser)]
pub(crate) struct IngestHipparcosArgs {
    /// Working directory for source data (hip2.dat, crossmatch CSV).
    /// Files are downloaded automatically if not present.
    #[arg(long)]
    pub(crate) workdir: PathBuf,

    /// Directory searched, with its subdirectories, for the Gaia DR4 Dr3Neighbourhood files
    /// (forge download-gaia --table dr3-neighbourhood)
    #[arg(long)]
    pub(crate) dr3_neighbourhood: PathBuf,

    /// Link Hipparcos stars even when the Dr3Neighbourhood files leave part of the sky
    /// uncovered
    #[arg(long)]
    pub(crate) allow_partial_sky: bool,

    /// Magnitude limit (keep stars brighter than this)
    #[arg(long, default_value = "7.0")]
    pub(crate) mag_limit: f32,

    /// Output working directory for ingested binary
    #[arg(long)]
    pub(crate) output: PathBuf,
}

#[derive(Parser)]
pub(crate) struct MergeArgs {
    /// Working directory containing ingested catalogs
    #[arg(long)]
    pub(crate) workdir: PathBuf,
}

#[derive(Parser)]
pub(crate) struct BuildIndexArgs {
    /// Working directory containing merged catalog
    #[arg(long)]
    pub(crate) workdir: PathBuf,

    /// HEALPix order (nside = 2^order), at most 10
    #[arg(long, default_value = "8", value_parser = parse_healpix_order)]
    pub(crate) healpix_order: u32,

    /// Output binary catalog file
    #[arg(long)]
    pub(crate) output: PathBuf,

    /// Maximum stars per HEALPix cell (brightest kept, rest discarded)
    #[arg(long)]
    pub(crate) max_per_cell: Option<u32>,
}

fn parse_healpix_order(text: &str) -> Result<u32, String> {
    let order = text.parse::<u32>().map_err(|e| e.to_string())?;
    crate::build_index::check_build_order(order)?;
    Ok(order)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaia_ingest_requires_one_source_and_limits_remote_files_only() {
        let parse = |args: &[&str]| {
            Cli::try_parse_from(
                ["forge", "ingest-gaia", "--output", "out"]
                    .into_iter()
                    .chain(args.iter().copied()),
            )
        };
        assert!(parse(&["--path", "input"]).is_ok());
        assert!(parse(&["--remote"]).is_ok());
        assert!(parse(&["--remote", "--limit", "1", "--no-concat"]).is_ok());
        assert!(parse(&[]).is_err());
        assert!(parse(&["--limit", "1"]).is_err());
        assert!(parse(&["--path", "input", "--remote"]).is_err());
        assert!(parse(&["--path", "input", "--limit", "1"]).is_err());
        assert!(parse(&["--remote", "--limit", "0"]).is_err());
    }
}
