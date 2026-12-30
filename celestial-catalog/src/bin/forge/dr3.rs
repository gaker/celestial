// One Parquet file per ESA DR3 ECSV file. Pin both the listing and the
// byte ranges to the same revision of the Astro Legacy Archive mirror.
use crate::gaia_listing::RemoteFile;
use crate::http::Downloader;
use anyhow::{ensure, Context};
use serde::Deserialize;
use std::collections::HashSet;

const REVISION: &str = "c951dd465b2d2552cd0c499461a700200cf58771";
pub(crate) const BASE: &str =
    "https://huggingface.co/datasets/astro-legacy-archive/gaia-dr3-source/resolve/";
pub(crate) const TREE: &str =
    "https://huggingface.co/api/datasets/astro-legacy-archive/gaia-dr3-source/tree/";
const PIXELS: u32 = 12 * 256 * 256;

#[derive(Deserialize)]
struct Entry {
    path: String,
    size: u64,
    #[serde(rename = "xetHash")]
    etag: String,
    lfs: Lfs,
}

#[derive(Deserialize)]
struct Lfs {
    oid: String,
}

pub(crate) fn list(http: &Downloader) -> anyhow::Result<Vec<RemoteFile>> {
    let tree = format!("{TREE}{REVISION}/data?");
    let mut url = format!("{tree}limit=1000");
    let mut seen = HashSet::new();
    let mut files = Vec::new();
    loop {
        ensure!(
            url.starts_with(&tree) && seen.insert(url.clone()),
            "Invalid or repeated DR3 page URL"
        );
        let (bytes, link) = http.listing_page(&url)?;
        let entries: Vec<Entry> = serde_json::from_slice(&bytes)?;
        for entry in entries {
            let name = entry
                .path
                .strip_prefix("data/")
                .context("Unexpected DR3 path")?;
            ensure!(
                name.starts_with("GaiaSource_"),
                "Unexpected DR3 file {name}"
            );
            parse_name(name)?;
            files.push(RemoteFile {
                key: format!("{REVISION}/{}", entry.path),
                path: name.to_string(),
                size: entry.size,
                etag: entry.etag,
                sha256: Some(entry.lfs.oid),
            });
        }
        let Some(next) = link
            .as_deref()
            .and_then(|l| l.split(',').find(|p| p.contains("rel=\"next\"")))
        else {
            break;
        };
        url = next
            .trim()
            .strip_prefix('<')
            .and_then(|s| s.split_once('>'))
            .context("Invalid DR3 next link")?
            .0
            .to_owned();
    }
    ensure!(
        files.len() == 3386,
        "Incomplete DR3 listing: expected 3386 files, got {}",
        files.len()
    );
    check(files.iter().map(|f| f.path.as_str()), false)?;
    Ok(files)
}

// DR3 filenames give inclusive ranges of order-8 NEST pixels.
pub(crate) fn parse_name(name: &str) -> anyhow::Result<(u32, u32)> {
    let span = name
        .strip_prefix("GaiaSource_")
        .and_then(|s| s.strip_suffix(".parquet"))
        .or_else(|| {
            name.strip_prefix("gaia_part_")
                .and_then(|s| s.strip_suffix(".bin"))
        })
        .with_context(|| format!("Invalid DR3 name {name}"))?;
    let (a, b) = span.split_once('-').context("Missing DR3 pixel range")?;
    for field in [a, b] {
        ensure!(
            field.len() == 6 && field.bytes().all(|c| c.is_ascii_digit()),
            "Invalid DR3 pixel range {name}"
        );
    }
    let (a, b) = (a.parse()?, b.parse()?);
    ensure!(a <= b && b < PIXELS, "Invalid DR3 pixel range {name}");
    Ok((a, b))
}

pub(crate) fn check<'a>(names: impl Iterator<Item = &'a str>, partial: bool) -> anyhow::Result<()> {
    let mut ranges = names.map(parse_name).collect::<anyhow::Result<Vec<_>>>()?;
    ranges.sort_unstable();
    let mut next = 0;
    for (a, b) in ranges {
        ensure!(a >= next, "Repeated or overlapping DR3 range at pixel {a}");
        ensure!(partial || a == next, "Missing DR3 coverage at pixel {next}");
        next = b + 1;
    }
    ensure!(
        partial || next == PIXELS,
        "Missing DR3 coverage at pixel {next}. Use --allow-partial-sky for a partial catalog"
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coverage_accepts_out_of_order_files_and_rejects_overlaps_even_for_partial_sky() {
        let first = "GaiaSource_000000-003111.parquet";
        let last = "GaiaSource_003112-786431.parquet";
        check([last, first].into_iter(), false).unwrap();
        check(["gaia_part_000000-786431.bin"].into_iter(), false).unwrap();
        for files in [[first], [last]] {
            assert!(check(files.into_iter(), false).is_err());
            check(files.into_iter(), true).unwrap();
        }
        for other in [first, "GaiaSource_003111-786431.parquet"] {
            assert!(check([first, other].into_iter(), true).is_err());
        }
    }

    #[test]
    fn invalid_dr3_filenames_are_rejected() {
        for name in [
            "../GaiaSource_000000-003111.parquet",
            "GaiaSource_000000-786432.parquet",
            "GaiaSource_002000-000001.parquet",
            "GaiaSource_000000-0x3111.parquet",
            "GaiaSource_00000-003111.parquet",
            "GaiaSource_000_001_001.parquet",
        ] {
            assert!(parse_name(name).is_err(), "{name}");
        }
    }
}
