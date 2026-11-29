// Checks that a set of Gaia DR3 files covers the whole sky once. GaiaSource_AAAAAA-BBBBBB.csv.gz
// holds the sources in HEALPix level-8 (NEST) pixels AAAAAA to BBBBBB, inclusive, and the
// 3,386 DR3 files cover pixels 0 to 786431 with no gap and no overlap. A missing file leaves a
// gap in that range. Each ingest-gaia part file, gaia_part_AAAAAA-BBBBBB.bin, keeps its input
// file's range.

use std::path::PathBuf;

const LAST_PIXEL: u32 = 12 * 256 * 256 - 1;
// More problems than this are summarised by count.
const MAX_LISTED: usize = 20;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct PixelRange {
    first: u32,
    last: u32,
}

// The pixel range in a file name of the form `{prefix}AAAAAA-BBBBBB{suffix}`, or None when the
// name has another form or the range is empty or past the last pixel.
fn parse_range(name: &str, prefix: &str, suffix: &str) -> Option<PixelRange> {
    let (first, last) = name
        .strip_prefix(prefix)?
        .strip_suffix(suffix)?
        .split_once('-')?;
    let pixel = |text: &str| {
        let all_digits = text.len() == 6 && text.bytes().all(|b| b.is_ascii_digit());
        all_digits.then(|| text.parse::<u32>().ok()).flatten()
    };
    let range = PixelRange {
        first: pixel(first)?,
        last: pixel(last)?,
    };
    (range.first <= range.last && range.last <= LAST_PIXEL).then_some(range)
}

// The naming scheme of one kind of file: Gaia source files or ingest-gaia part files.
#[derive(Clone, Copy)]
pub(crate) struct Naming {
    prefix: &'static str,
    suffix: &'static str,
}

pub(crate) const SOURCE_FILES: Naming = Naming {
    prefix: "GaiaSource_",
    suffix: ".csv.gz",
};

pub(crate) const PART_FILES: Naming = Naming {
    prefix: "gaia_part_",
    suffix: ".bin",
};

// Returns one line per problem: a file whose name has no range, a range that overlaps an
// earlier file's, or pixels that no file covers. An empty list means the files cover the sky.
pub(crate) fn find_problems<'a>(
    names: impl IntoIterator<Item = &'a str>,
    naming: Naming,
) -> Vec<String> {
    let mut problems = Vec::new();
    let mut ranges = Vec::new();
    for name in names {
        match parse_range(name, naming.prefix, naming.suffix) {
            Some(range) => ranges.push((range, name)),
            None => problems.push(format!(
                "{name} is not named {}AAAAAA-BBBBBB{} with a pixel range in 0-{LAST_PIXEL}",
                naming.prefix, naming.suffix
            )),
        }
    }
    ranges.sort();
    problems.extend(range_problems(&ranges));
    problems
}

// `ranges` is sorted. `covered_to` is one past the last pixel covered so far, and `widest` is
// the file that reaches furthest.
fn range_problems(ranges: &[(PixelRange, &str)]) -> Vec<String> {
    let mut problems = Vec::new();
    let mut covered_to = 0u32;
    let mut widest = "";
    for &(range, name) in ranges {
        if range.first > covered_to {
            problems.push(gap(covered_to, range.first - 1));
        } else if range.first < covered_to {
            let end = range.last.min(covered_to - 1);
            problems.push(format!(
                "{name} overlaps {widest} in pixels {:06}-{end:06}",
                range.first
            ));
        }
        if range.last + 1 > covered_to {
            (covered_to, widest) = (range.last + 1, name);
        }
    }
    if covered_to <= LAST_PIXEL {
        problems.push(gap(covered_to, LAST_PIXEL));
    }
    problems
}

fn gap(first: u32, last: u32) -> String {
    format!("pixels {first:06}-{last:06} have no file")
}

// As find_problems, for the file names of `paths`.
pub(crate) fn find_path_problems(paths: &[PathBuf], naming: Naming) -> Vec<String> {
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
pub(crate) fn describe(problems: &[String], what: &str) -> String {
    let mut text = format!(
        "{what} do not cover the sky once. GaiaSource_AAAAAA-BBBBBB.csv.gz holds HEALPix \
         level-8 pixels AAAAAA to BBBBBB, and the 3,386 Gaia DR3 files cover pixels \
         000000-{LAST_PIXEL} once each:"
    );
    for problem in problems.iter().take(MAX_LISTED) {
        text.push_str("\n  ");
        text.push_str(problem);
    }
    if problems.len() > MAX_LISTED {
        text.push_str(&format!("\n  and {} more", problems.len() - MAX_LISTED));
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    fn source_problems(ranges: &[&str]) -> Vec<String> {
        let names: Vec<String> = ranges
            .iter()
            .map(|r| format!("GaiaSource_{r}.csv.gz"))
            .collect();
        find_problems(names.iter().map(String::as_str), SOURCE_FILES)
    }

    #[test]
    fn test_files_that_tile_the_sky_have_no_problems() {
        let ranges = ["000000-003111", "003112-786430", "786431-786431"];
        assert!(source_problems(&ranges).is_empty());
    }

    // The tiling around the four DR3 files missing from a real download: 467168-467184,
    // 467185-467207, 467355-467377 and 467378-467400. Adjacent missing files give one gap.
    #[test]
    fn test_missing_files_are_reported_as_pixel_gaps() {
        let ranges = ["000000-467167", "467208-467354", "467401-786431"];
        let expected = [
            "pixels 467168-467207 have no file",
            "pixels 467355-467400 have no file",
        ];
        assert_eq!(source_problems(&ranges), expected);
    }

    #[test]
    fn test_gaps_at_both_ends_are_reported() {
        let expected = [
            "pixels 000000-000009 have no file",
            "pixels 000021-786431 have no file",
        ];
        assert_eq!(source_problems(&["000010-000020"]), expected);
        assert_eq!(source_problems(&[]), ["pixels 000000-786431 have no file"]);
    }

    #[test]
    fn test_overlaps_name_both_files() {
        let ranges = ["000000-500000", "000100-000200", "400000-786431"];
        let expected = [
            "GaiaSource_000100-000200.csv.gz overlaps GaiaSource_000000-500000.csv.gz in \
             pixels 000100-000200",
            "GaiaSource_400000-786431.csv.gz overlaps GaiaSource_000000-500000.csv.gz in \
             pixels 400000-500000",
        ];
        assert_eq!(source_problems(&ranges), expected);
    }

    #[test]
    fn test_names_without_a_valid_range_are_problems() {
        let names = [
            "GaiaSource_000000-786431.csv.gz",
            "GaiaSource_000000-786432.csv.gz",
            "GaiaSource_000020-000010.csv.gz",
            "GaiaSource_0-786431.csv.gz",
            "GaiaSource_+00000-786431.csv.gz",
            "extra.csv.gz",
        ];
        let problems = find_problems(names, SOURCE_FILES);
        assert_eq!(problems.len(), 5, "{problems:?}");
        assert!(
            problems[4].starts_with("extra.csv.gz is not named"),
            "{problems:?}"
        );
    }

    #[test]
    fn test_part_file_names_use_the_same_ranges() {
        let names = ["gaia_part_000000-400000.bin", "gaia_part_400001-786431.bin"];
        assert!(find_problems(names, PART_FILES).is_empty());
    }

    #[test]
    fn test_long_problem_lists_are_cut_to_20_lines() {
        let ranges: Vec<String> = (0..30)
            .map(|i| format!("{:06}-{:06}", 2 * i, 2 * i))
            .collect();
        let ranges: Vec<&str> = ranges.iter().map(String::as_str).collect();
        let problems = source_problems(&ranges);
        assert_eq!(problems.len(), 30);
        let text = describe(&problems, "The files");
        assert_eq!(text.lines().count(), 22);
        assert!(text.ends_with("and 10 more"), "{text}");
    }
}
