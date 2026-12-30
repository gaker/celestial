//! Forge: astronomical catalog data pipeline CLI
//!
//! Ingests raw catalog data (Gaia DR3 or DR4, Hipparcos) and produces
//! a unified HEALPix-indexed binary catalog.

mod build_index;
mod cli;
mod download_gaia;
mod dr3;
mod dr3_neighbourhood;
mod gaia;
mod gaia_checksums;
mod gaia_coverage;
mod gaia_listing;
mod gaia_manifest;
mod gaia_parts;
mod gaia_tables;
mod hip2;
mod http;
mod ingest_gaia;
mod ingest_hipparcos;
mod intermediate;
mod merge;
mod merge_report;
mod parquet_columns;
#[cfg(test)]
mod pipeline_tests;
mod position_match;
#[cfg(test)]
mod test_server;

use clap::Parser;
use cli::{Cli, Commands};

fn main() -> anyhow::Result<()> {
    let cli = Cli::parse();

    if cli.verbose {
        eprintln!("Verbose mode enabled");
    }

    match &cli.command {
        Commands::DownloadGaia(args) => download_gaia::run(args, &cli),
        Commands::IngestGaia(args) => ingest_gaia::run(args, &cli),
        Commands::IngestHipparcos(args) => ingest_hipparcos::run(args, &cli),
        Commands::Merge(args) => merge::run(args, &cli),
        Commands::BuildIndex(args) => build_index::run(args, &cli),
    }
}
