// Checks that a set of Gaia DR4 files covers the whole sky once. ESA splits GaiaSource into
// 1,788 regions. A region is a HEALPix NEST pixel of order 2 to 6, named by its base pixel as
// one hex digit (0 to B) followed by one base-4 digit per order: region 0013 is pixel
// 0·64 + 0·16 + 1·4 + 3 of order 3. GaiaSource_<region>_<sector>_<n>.parquet is file n of the
// region, numbered from 001. Each ingest-gaia part file, gaia_part_<region>_<sector>_<n>.bin,
// keeps its input file's name.
//
// The check finds regions that overlap or leave a gap, and files missing from the middle of
// a region's numbering. A region's last file can be missing without a gap in the numbering,
// so only the download manifest catches that.

use anyhow::Context;
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

// Every region is within order 6, so ranges are in order-6 pixels.
const ORDER: u32 = 6;
const LAST_PIXEL: u32 = 12 * (1 << (2 * ORDER)) - 1;
// More problems than this are summarised by count.
const MAX_LISTED: usize = 20;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct PixelRange {
    first: u32,
    last: u32,
}

// The order-6 pixels of the region named `name`, or None when the name is not a region.
fn region_range(name: &str) -> Option<PixelRange> {
    let mut digits = name.chars();
    let mut pixel = match digits.next()? {
        base @ ('0'..='9' | 'A' | 'B') => base.to_digit(16)?,
        _ => return None,
    };
    let mut order = 0;
    for digit in digits {
        // Checked first, so a long name can't overflow the pixel.
        order += 1;
        if order > ORDER {
            return None;
        }
        pixel = pixel * 4 + digit.to_digit(4)?;
    }
    let shift = 2 * (ORDER - order);
    Some(PixelRange {
        first: pixel << shift,
        last: ((pixel + 1) << shift) - 1,
    })
}

// The parts of a file name of the form `{prefix}<region>_<sector>_<n>{suffix}`.
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct FileName<'a> {
    pub(crate) region: &'a str,
    sector: u32,
    number: u32,
}

pub(crate) fn parse_name<'a>(name: &'a str, naming: Naming) -> Option<FileName<'a>> {
    let mut fields = name
        .strip_prefix(naming.prefix)?
        .strip_suffix(naming.suffix)?
        .split('_');
    let three_digits = |text: &str| {
        let all_digits = text.len() == 3 && text.bytes().all(|b| b.is_ascii_digit());
        all_digits.then(|| text.parse::<u32>().ok()).flatten()
    };
    let region = fields.next()?;
    region_range(region)?;
    let file = FileName {
        region,
        sector: three_digits(fields.next()?)?,
        number: three_digits(fields.next()?).filter(|&n| n > 0)?,
    };
    fields.next().is_none().then_some(file)
}

// Whether `path` is a GaiaSource file where ESA's layout puts it:
// data/region=<region>/sector_<sector>/GaiaSource_<region>_<sector>_<n>.parquet.
pub(crate) fn is_layout_path(path: &str, naming: Naming) -> bool {
    let parts: Vec<&str> = path.split('/').collect();
    let [data, region_dir, sector_dir, name] = parts[..] else {
        return false;
    };
    let Some(file) = parse_name(name, naming) else {
        return false;
    };
    data == "data"
        && region_dir.strip_prefix("region=") == Some(file.region)
        && sector_dir == format!("sector_{:03}", file.sector)
}

// The naming scheme of one kind of file: Gaia source files or ingest-gaia part files.
#[derive(Clone, Copy)]
pub(crate) struct Naming {
    pub(crate) prefix: &'static str,
    pub(crate) suffix: &'static str,
}

pub(crate) const GAIA_SOURCE_FILES: Naming = Naming {
    prefix: "GaiaSource_",
    suffix: ".parquet",
};

pub(crate) const DR3_NEIGHBOURHOOD_FILES: Naming = Naming {
    prefix: "Dr3Neighbourhood_",
    suffix: ".parquet",
};

pub(crate) const PART_FILES: Naming = Naming {
    prefix: "gaia_part_",
    suffix: ".bin",
};

// One line per problem with a set of files. An empty set means the files cover the sky once.
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct Problems {
    // A file whose name is not a region file, a file listed twice, or a region that overlaps
    // an earlier one. A partial sky can't have these either.
    pub(crate) conflicts: Vec<String>,
    // A gap in a region's file numbers, or pixels that no region covers.
    pub(crate) gaps: Vec<String>,
}

impl Problems {
    pub(crate) fn is_empty(&self) -> bool {
        self.conflicts.is_empty() && self.gaps.is_empty()
    }

    fn lines(&self) -> impl Iterator<Item = &String> {
        self.conflicts.iter().chain(&self.gaps)
    }
}

pub(crate) fn find_problems<'a>(
    names: impl IntoIterator<Item = &'a str>,
    naming: Naming,
) -> Problems {
    let mut problems = Problems::default();
    let mut regions: BTreeMap<&str, Vec<(u32, u32)>> = BTreeMap::new();
    for name in names {
        match parse_name(name, naming) {
            Some(file) => regions
                .entry(file.region)
                .or_default()
                .push((file.sector, file.number)),
            None => problems.conflicts.push(format!(
                "{name} is not named {}<region>_<sector>_<n>{} with a region of order 6 or \
                 less",
                naming.prefix, naming.suffix
            )),
        }
    }
    let mut ranges = Vec::new();
    for (region, files) in &mut regions {
        numbering_problems(region, files, &mut problems);
        if let Some(range) = region_range(region) {
            ranges.push((range, *region));
        }
    }
    ranges.sort();
    range_problems(&ranges, &mut problems);
    problems
}

// Each sector of a region numbers its files 001, 002, ... with no repeat and no gap.
fn numbering_problems(region: &str, files: &mut [(u32, u32)], problems: &mut Problems) {
    files.sort_unstable();
    let mut expected = (0, 1);
    for &(sector, number) in files.iter() {
        if sector != expected.0 {
            expected = (sector, 1);
        }
        if number < expected.1 {
            problems.conflicts.push(format!(
                "region {region} sector {sector:03} file {number:03} appears more than once"
            ));
            continue;
        }
        if number > expected.1 {
            problems.gaps.push(format!(
                "region {region} sector {sector:03} has no file {:03}-{:03}",
                expected.1,
                number - 1
            ));
        }
        expected.1 = number + 1;
    }
}

// `ranges` is sorted. `covered_to` is one past the last pixel covered so far, and `widest` is
// the region that reaches furthest.
fn range_problems(ranges: &[(PixelRange, &str)], problems: &mut Problems) {
    let mut covered_to = 0u32;
    let mut widest = "";
    for &(range, region) in ranges {
        if range.first > covered_to {
            problems.gaps.push(gap(covered_to, range.first - 1));
        } else if range.first < covered_to {
            let end = range.last.min(covered_to - 1);
            problems.conflicts.push(format!(
                "region {region} overlaps region {widest} in pixels {:05}-{end:05}",
                range.first
            ));
        }
        if range.last + 1 > covered_to {
            (covered_to, widest) = (range.last + 1, region);
        }
    }
    if covered_to <= LAST_PIXEL {
        problems.gaps.push(gap(covered_to, LAST_PIXEL));
    }
}

fn gap(first: u32, last: u32) -> String {
    format!("pixels {first:05}-{last:05} have no region")
}

// The files under `dir` with `naming`'s prefix and suffix, sorted by file name. ESA's layout
// puts each file in data/region=<region>/sector_<sector>/, so the search descends into
// subdirectories. It does not follow links to directories, so a link loop can't trap it.
pub(crate) fn find_files(dir: &Path, naming: Naming) -> anyhow::Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    let mut dirs = vec![dir.to_path_buf()];
    while let Some(dir) = dirs.pop() {
        let entries = fs::read_dir(&dir).with_context(|| format!("Failed to list {dir:?}"))?;
        for entry in entries {
            let entry = entry?;
            let path = entry.path();
            let name = entry.file_name();
            let name = name.to_string_lossy();
            if entry.file_type()?.is_dir() {
                dirs.push(path);
            } else if name.starts_with(naming.prefix) && name.ends_with(naming.suffix) {
                files.push(path);
            }
        }
    }
    files.sort_by(|a, b| a.file_name().cmp(&b.file_name()));
    Ok(files)
}

// As find_problems, for the file names of `paths`.
pub(crate) fn find_path_problems(paths: &[PathBuf], naming: Naming) -> Problems {
    let names: Vec<String> = paths
        .iter()
        .map(|p| {
            p.file_name()
                .unwrap_or_default()
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    find_problems(names.iter().map(String::as_str), naming)
}

// Formats the problems for an error or warning about the files in `what`.
pub(crate) fn describe(problems: &Problems, what: &str) -> String {
    let mut text = format!(
        "{what} do not cover the sky once. Each file holds part of a HEALPix region, and the \
         1,788 Gaia DR4 regions cover the order-6 pixels 00000-{LAST_PIXEL} once each:"
    );
    for problem in problems.lines().take(MAX_LISTED) {
        text.push_str("\n  ");
        text.push_str(problem);
    }
    let count = problems.lines().count();
    if count > MAX_LISTED {
        text.push_str(&format!("\n  and {} more", count - MAX_LISTED));
    }
    text
}

// Fails when the files have a problem. When `allow_gaps` names the flag the run was given,
// gaps print a warning instead, but conflicts still fail. `fix` says how to correct the files.
pub(crate) fn check(
    problems: &Problems,
    what: &str,
    allow_gaps: Option<&str>,
    fix: &str,
) -> anyhow::Result<()> {
    if problems.is_empty() {
        return Ok(());
    }
    let text = describe(problems, what);
    let only_gaps = problems.conflicts.is_empty();
    match allow_gaps {
        Some(flag) if only_gaps => {
            eprintln!("Warning: {text}\nContinuing because of {flag}.");
            Ok(())
        }
        Some(flag) => anyhow::bail!(
            "{text}\n{fix} {flag} allows missing files, not repeated or overlapping ones."
        ),
        None if only_gaps => anyhow::bail!(
            "{text}\n{fix} To build a catalog of part of the sky, pass --allow-partial-sky."
        ),
        None => anyhow::bail!("{text}\n{fix}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // The 12 base pixels as order-0 regions, with one file each, cover the sky.
    fn base_regions() -> Vec<String> {
        "0123456789AB"
            .chars()
            .map(|c| format!("GaiaSource_{c}_001_001.parquet"))
            .collect()
    }

    fn problems(names: &[String]) -> Vec<String> {
        let found = find_problems(names.iter().map(String::as_str), GAIA_SOURCE_FILES);
        found.lines().cloned().collect()
    }

    // Region 0 at orders 1 to 6: the first pixel of each order's base pixel 0.
    #[test]
    fn test_region_names_map_to_order_6_pixels() {
        let range = |first, last| Some(PixelRange { first, last });
        assert_eq!(region_range("0"), range(0, 4095));
        assert_eq!(region_range("B"), range(45056, 49151));
        assert_eq!(region_range("0013"), range(448, 511));
        assert_eq!(region_range("B333333"), range(49151, 49151));
        assert_eq!(region_range("C"), None);
        assert_eq!(region_range("b"), None);
        assert_eq!(region_range("04"), None);
        assert_eq!(region_range("00000000"), None);
        assert_eq!(region_range(""), None);
    }

    #[test]
    fn test_regions_of_mixed_order_that_tile_the_sky_have_no_problems() {
        let mut names = base_regions();
        names.remove(0);
        for sub in [
            "00", "01", "02", "030", "031", "032", "0330", "0331", "0332", "0333",
        ] {
            names.push(format!("GaiaSource_{sub}_001_001.parquet"));
        }
        names.push("GaiaSource_0333_001_002.parquet".into());
        assert_eq!(problems(&names), Vec::<String>::new());
    }

    #[test]
    fn test_a_missing_region_is_a_pixel_gap() {
        let mut names = base_regions();
        names.remove(3);
        assert_eq!(problems(&names), ["pixels 12288-16383 have no region"]);
        assert_eq!(problems(&[]), ["pixels 00000-49151 have no region"]);
    }

    #[test]
    fn test_overlapping_regions_are_named() {
        let mut names = base_regions();
        names.push("GaiaSource_0013_001_001.parquet".into());
        assert_eq!(
            problems(&names),
            ["region 0013 overlaps region 0 in pixels 00448-00511"]
        );
    }

    #[test]
    fn test_gaps_and_repeats_in_a_region_numbering_are_problems() {
        let mut names = base_regions();
        for n in ["003", "004", "007"] {
            names.push(format!("GaiaSource_5_001_{n}.parquet"));
        }
        names.push("GaiaSource_2_001_001.parquet".into());
        let expected = Problems {
            conflicts: vec!["region 2 sector 001 file 001 appears more than once".into()],
            gaps: vec![
                "region 5 sector 001 has no file 002-002".into(),
                "region 5 sector 001 has no file 005-006".into(),
            ],
        };
        let found = find_problems(names.iter().map(String::as_str), GAIA_SOURCE_FILES);
        assert_eq!(found, expected);
    }

    // Each sector numbers its files from 001.
    #[test]
    fn test_numbering_restarts_in_each_sector() {
        let mut names = base_regions();
        for (sector, n) in [
            ("001", "002"),
            ("002", "001"),
            ("002", "002"),
            ("003", "002"),
        ] {
            names.push(format!("GaiaSource_5_{sector}_{n}.parquet"));
        }
        assert_eq!(
            problems(&names),
            ["region 5 sector 003 has no file 001-001"]
        );
    }

    #[test]
    fn test_names_that_are_not_region_files_are_problems() {
        let names = [
            "GaiaSource_C_001_001.parquet",
            "GaiaSource_0_001_000.parquet",
            "GaiaSource_0_01_001.parquet",
            "GaiaSource_0_001_001_002.parquet",
            "GaiaSource_0_001.parquet",
            "GaiaSource_000000-003111.csv.gz",
        ];
        let found = find_problems(names, GAIA_SOURCE_FILES);
        assert_eq!(found.conflicts.len(), 6, "{found:?}");
        assert!(
            found.conflicts[5].starts_with("GaiaSource_000000-003111.csv.gz is not named"),
            "{found:?}"
        );
        assert_eq!(found.gaps, ["pixels 00000-49151 have no region"]);
    }

    #[test]
    fn test_layout_paths_name_the_region_and_sector_twice() {
        assert!(is_layout_path(
            "data/region=0013/sector_001/GaiaSource_0013_001_002.parquet",
            GAIA_SOURCE_FILES
        ));
        for path in [
            "data/region=0012/sector_001/GaiaSource_0013_001_002.parquet",
            "data/region=0013/sector_002/GaiaSource_0013_001_002.parquet",
            "data/region=0013/GaiaSource_0013_001_002.parquet",
            "../region=0013/sector_001/GaiaSource_0013_001_002.parquet",
            "data/region=0013/sector_001/../GaiaSource_0013_001_002.parquet",
            "/data/region=0013/sector_001/GaiaSource_0013_001_002.parquet",
            "GaiaSource_0013_001_002.parquet",
        ] {
            assert!(!is_layout_path(path, GAIA_SOURCE_FILES), "{path}");
        }
    }

    #[test]
    fn test_part_file_names_use_the_same_regions() {
        let names: Vec<String> = "0123456789AB"
            .chars()
            .map(|c| format!("gaia_part_{c}_001_001.bin"))
            .collect();
        assert!(find_problems(names.iter().map(String::as_str), PART_FILES).is_empty());
    }

    #[test]
    fn test_long_problem_lists_are_cut_to_20_lines() {
        let names: Vec<String> = (0..30)
            .map(|i| format!("GaiaSource_0_001_{:03}.parquet", 2 * i + 1))
            .collect();
        let mut names = names;
        names.extend(base_regions().into_iter().skip(1));
        let found = find_problems(names.iter().map(String::as_str), GAIA_SOURCE_FILES);
        assert_eq!(found.gaps.len(), 29);
        let text = describe(&found, "The files");
        assert_eq!(text.lines().count(), 22);
        assert!(text.ends_with("and 9 more"), "{text}");
    }
}
