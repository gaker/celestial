// Statistics and sample records that merge prints when it finishes.

use crate::intermediate::{self, Kind};
use crate::position_match::PositionMatches;
use celestial_catalog::query::catalog::{StarRecord, FLAG_SOURCE_HIPPARCOS};
use std::fs::File;
use std::io::BufReader;
use std::path::Path;

#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct MergeStats {
    pub(crate) hipparcos_count: u64,
    pub(crate) hipparcos_replaced: u64,
    pub(crate) gaia_scanned: u64,
    pub(crate) gaia_skipped: u64,
    pub(crate) gaia_kept: u64,
    pub(crate) position: PositionMatches,
}

pub(crate) fn print_stats(stats: &MergeStats, shared_sources: usize) {
    let hipparcos_kept = stats.hipparcos_count - stats.hipparcos_replaced;
    println!();
    println!("=== Merge Statistics ===");
    println!("Hipparcos stars loaded: {}", stats.hipparcos_count);
    println!(
        "Hipparcos stars replaced by a Gaia record with parallax and proper motion: {}",
        stats.hipparcos_replaced
    );
    println!(
        "Gaia sources matched by more than one Hipparcos star (Gaia record dropped): {}",
        shared_sources
    );
    print_position_stats(&stats.position);
    println!("Gaia stars scanned: {}", stats.gaia_scanned);
    println!("Gaia stars skipped (duplicates): {}", stats.gaia_skipped);
    println!("Gaia stars kept: {}", stats.gaia_kept);
    println!("Total merged: {}", hipparcos_kept + stats.gaia_kept);
}

fn print_position_stats(position: &PositionMatches) {
    let gaia_kept = position.hipparcos_replaced.len() as u64;
    let hipparcos_kept = position.gaia_dropped.len() as u64 - position.contested;
    println!(
        "Hipparcos stars without a cross-match, paired by position: {}",
        gaia_kept + hipparcos_kept
    );
    println!("  Gaia record kept: {gaia_kept}, Hipparcos record kept: {hipparcos_kept}");
    println!(
        "  With two or more Gaia records in range (nearest taken): {}",
        position.ambiguous
    );
    println!(
        "  Gaia records picked by more than one Hipparcos star (Gaia record dropped): {}",
        position.contested
    );
}

pub(crate) fn print_samples(dir: &Path) -> anyhow::Result<()> {
    let (header, mut reader) = intermediate::open(dir, Kind::Merged)?;
    println!();
    println!("=== Validation (sample records) ===");
    println!("Total stars in merged catalog: {}", header.records);
    println!(
        "Epoch: J{}, magnitude limit: {:.2}",
        header.epoch, header.mag_limit
    );
    println!();
    println!("Hipparcos-flagged records:");
    print_matching(&mut reader, header.records.min(10_000), true)?;
    let (_, mut reader) = intermediate::open(dir, Kind::Merged)?;
    println!();
    println!("Gaia records (no Hipparcos flag):");
    print_matching(&mut reader, header.records.min(100_000), false)
}

// Prints the first three of `limit` records whose Hipparcos flag equals `hipparcos`.
fn print_matching(reader: &mut BufReader<File>, limit: u64, hipparcos: bool) -> anyhow::Result<()> {
    let mut found = 0;
    for index in 0..limit {
        let record = intermediate::read_record(reader)?;
        if (record.flags & FLAG_SOURCE_HIPPARCOS != 0) == hipparcos {
            print_record(index, &record);
            found += 1;
            if found >= 3 {
                break;
            }
        }
    }
    Ok(())
}

fn print_record(index: u64, record: &StarRecord) {
    println!(
        "  [{}] source_id={}, RA={:.6}, Dec={:.6}, mag={:.2}, flags=0x{:04x}",
        index, record.source_id, record.ra, record.dec, record.mag, record.flags
    );
}
