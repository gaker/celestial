// Links Gaia DR3 sources to Gaia DR4 sources through ESA's Dr3Neighbourhood table. Each row
// pairs a DR4 source_id with a DR3 dr3_source_id near it, and probable_match marks the DR4
// source that ESA takes as the same star. EDR3 and DR3 share source IDs, so the EDR3 IDs of
// Hipparcos2BestNeighbour look up directly.
//
// Measured on the whole table for the 99,525 HIP stars with an EDR3 best neighbour: 96,313
// have exactly one probable match, 3,176 have rows but none marked probable, 36 have no row,
// and none has two probable matches.

use crate::gaia_coverage::{self, DR3_NEIGHBOURHOOD_FILES};
use crate::parquet_columns::{self, read_column};
use anyhow::Context;
use parquet::basic::Type as PhysicalType;
use parquet::data_type::{BoolType, Int64Type};
use parquet::file::reader::FileReader;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

const COLUMNS: [(&str, PhysicalType); 3] = [
    ("source_id", PhysicalType::INT64),
    ("dr3_source_id", PhysicalType::INT64),
    ("probable_match", PhysicalType::BOOLEAN),
];

#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct Links {
    // The DR4 source of each wanted DR3 source that has exactly one probable match.
    pub(crate) dr4_by_dr3: HashMap<i64, i64>,
    // Wanted DR3 sources with rows, none of them a probable match.
    pub(crate) no_probable_match: u64,
    // Wanted DR3 sources whose probable matches are two or more DR4 sources. None is linked.
    pub(crate) several_probable_matches: u64,
    // Wanted DR3 sources with no row.
    pub(crate) no_row: u64,
}

// A row of a wanted DR3 source: its DR4 source and whether that is the probable match.
struct Row {
    dr3: i64,
    dr4: i64,
    probable: bool,
}

// Reads every Dr3Neighbourhood file under `dir` and links the `wanted` DR3 sources. Files
// that leave part of the sky uncovered are an error unless `allow_partial_sky` is set, since
// a missing file silently drops the links of its region.
pub(crate) fn find_links(
    dir: &Path,
    wanted: &HashSet<i64>,
    allow_partial_sky: bool,
) -> anyhow::Result<Links> {
    let files = gaia_coverage::find_files(dir, DR3_NEIGHBOURHOOD_FILES)?;
    if files.is_empty() {
        anyhow::bail!(
            "No {}*{} files found in {dir:?} or its subdirectories. Download them with \
             forge download-gaia --table dr3-neighbourhood",
            DR3_NEIGHBOURHOOD_FILES.prefix,
            DR3_NEIGHBOURHOOD_FILES.suffix
        );
    }
    check_coverage(dir, &files, allow_partial_sky)?;
    println!(
        "Reading {} Dr3Neighbourhood files for {} DR3 sources...",
        files.len(),
        wanted.len()
    );
    let rows: Vec<Vec<Row>> = files
        .par_iter()
        .map(|path| read_rows(path, wanted).with_context(|| format!("Failed to read {path:?}")))
        .collect::<anyhow::Result<_>>()?;
    Ok(link(wanted, rows.into_iter().flatten()))
}

fn check_coverage(dir: &Path, files: &[PathBuf], allow_partial_sky: bool) -> anyhow::Result<()> {
    gaia_coverage::check(
        &gaia_coverage::find_path_problems(files, DR3_NEIGHBOURHOOD_FILES),
        &format!("The Dr3Neighbourhood files in {dir:?}"),
        allow_partial_sky.then_some("--allow-partial-sky"),
        "Remove repeated or overlapping files, download missing ones with forge download-gaia \
         --table dr3-neighbourhood, then rerun.",
    )
}

fn read_rows(path: &Path, wanted: &HashSet<i64>) -> anyhow::Result<Vec<Row>> {
    let file = parquet_columns::open(path)?;
    let [dr4_index, dr3_index, probable_index] =
        parquet_columns::find_columns(file.metadata(), &COLUMNS)?;
    let mut rows = Vec::new();
    for i in 0..file.num_row_groups() {
        let group = file.get_row_group(i)?;
        let group = group.as_ref();
        let count = parquet_columns::row_count(group)?;
        let dr3 = read_column::<Int64Type>(group, dr3_index, count)?;
        let dr4 = read_column::<Int64Type>(group, dr4_index, count)?;
        let probable = read_column::<BoolType>(group, probable_index, count)?;
        for ((dr3, dr4), probable) in dr3.into_iter().zip(dr4).zip(probable) {
            let (Some(dr3), Some(dr4)) = (dr3, dr4) else {
                continue;
            };
            if wanted.contains(&dr3) {
                rows.push(Row {
                    dr3,
                    dr4,
                    probable: probable == Some(true),
                });
            }
        }
    }
    Ok(rows)
}

fn link(wanted: &HashSet<i64>, rows: impl Iterator<Item = Row>) -> Links {
    let mut probable: HashMap<i64, HashSet<i64>> = HashMap::new();
    let mut with_rows = HashSet::new();
    for row in rows {
        with_rows.insert(row.dr3);
        if row.probable {
            probable.entry(row.dr3).or_default().insert(row.dr4);
        }
    }
    let mut links = Links::default();
    for (dr3, dr4) in probable {
        let mut dr4 = dr4.into_iter();
        match (dr4.next(), dr4.next()) {
            (Some(only), None) => {
                links.dr4_by_dr3.insert(dr3, only);
            }
            _ => links.several_probable_matches += 1,
        }
    }
    let with_probable = links.dr4_by_dr3.len() as u64 + links.several_probable_matches;
    links.no_probable_match = with_rows.len() as u64 - with_probable;
    links.no_row = wanted.len() as u64 - with_rows.len() as u64;
    links
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::parquet_columns::tests::{create_writer, write_column};
    use parquet::data_type::FloatType;
    use std::fs;

    const SCHEMA: &str = "message dr3_neighbourhood {
        OPTIONAL INT64 source_id;
        OPTIONAL INT64 dr3_source_id;
        OPTIONAL FLOAT angular_distance;
        OPTIONAL BOOLEAN probable_match;
    }";

    // Writes Dr3Neighbourhood file 1 of `region` in ESA's layout under `dir`, one row per
    // (DR4 source, DR3 source, probable_match).
    pub(crate) fn write_neighbourhood(dir: &Path, region: &str, rows: &[(i64, i64, bool)]) {
        let rows: Vec<_> = rows
            .iter()
            .map(|&(dr4, dr3, probable)| (Some(dr4), Some(dr3), Some(probable)))
            .collect();
        write_rows(dir, region, &rows);
    }

    // As write_neighbourhood, where None is a null value.
    fn write_rows(dir: &Path, region: &str, rows: &[(Option<i64>, Option<i64>, Option<bool>)]) {
        let sub = dir.join(format!("data/region={region}/sector_001"));
        fs::create_dir_all(&sub).unwrap();
        let path = sub.join(format!("Dr3Neighbourhood_{region}_001_001.parquet"));
        let mut writer = create_writer(&path, SCHEMA);
        let mut group = writer.next_row_group().unwrap();
        write_column::<Int64Type>(&mut group, rows.iter().map(|r| r.0));
        write_column::<Int64Type>(&mut group, rows.iter().map(|r| r.1));
        write_column::<FloatType>(&mut group, rows.iter().map(|_| Some(0.5)));
        write_column::<BoolType>(&mut group, rows.iter().map(|r| r.2));
        group.close().unwrap();
        writer.close().unwrap();
    }

    #[test]
    fn test_each_dr3_source_links_to_its_one_probable_match() {
        let dir = tempfile::tempdir().unwrap();
        write_neighbourhood(
            dir.path(),
            "0",
            &[
                (100, 10, true),
                (101, 10, false),
                (200, 20, false),
                (900, 90, true),
            ],
        );
        write_neighbourhood(dir.path(), "1", &[(300, 30, true), (301, 30, true)]);
        let wanted = HashSet::from([10, 20, 30, 40]);
        let links = find_links(dir.path(), &wanted, true).unwrap();
        let expected = Links {
            dr4_by_dr3: HashMap::from([(10, 100)]),
            no_probable_match: 1,
            several_probable_matches: 1,
            no_row: 1,
        };
        assert_eq!(links, expected);
    }

    // A row without both IDs is skipped, and a null probable_match is not a probable match.
    #[test]
    fn test_null_values_link_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let rows = [
            (None, Some(10), Some(true)),
            (Some(100), None, Some(true)),
            (Some(200), Some(20), None),
        ];
        write_rows(dir.path(), "0", &rows);
        let wanted = HashSet::from([10, 20]);
        let links = find_links(dir.path(), &wanted, true).unwrap();
        let expected = Links {
            dr4_by_dr3: HashMap::new(),
            no_probable_match: 1,
            several_probable_matches: 0,
            no_row: 1,
        };
        assert_eq!(links, expected);
    }

    #[test]
    fn test_a_repeated_row_is_one_probable_match() {
        let row = || Row {
            dr3: 10,
            dr4: 100,
            probable: true,
        };
        let links = link(&HashSet::from([10]), [row(), row()].into_iter());
        assert_eq!(links.dr4_by_dr3, HashMap::from([(10, 100)]));
        assert_eq!(links.several_probable_matches, 0);
    }

    #[test]
    fn test_a_repeated_file_is_an_error_even_for_a_partial_sky() {
        let dir = tempfile::tempdir().unwrap();
        write_neighbourhood(dir.path(), "0", &[(100, 10, true)]);
        write_neighbourhood(&dir.path().join("copy"), "0", &[(100, 10, true)]);
        let wanted = HashSet::from([10]);
        let err = format!("{:#}", find_links(dir.path(), &wanted, true).unwrap_err());
        let expected = "region 0 sector 001 file 001 appears more than once";
        assert!(err.contains(expected), "{err}");
    }

    #[test]
    fn test_missing_regions_are_an_error_unless_partial_sky_is_allowed() {
        let dir = tempfile::tempdir().unwrap();
        write_neighbourhood(dir.path(), "0", &[(100, 10, true)]);
        let wanted = HashSet::from([10]);
        let err = format!("{:#}", find_links(dir.path(), &wanted, false).unwrap_err());
        assert!(err.contains("pixels 04096-49151 have no region"), "{err}");
        assert!(err.contains("--table dr3-neighbourhood"), "{err}");
    }

    #[test]
    fn test_directory_without_files_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let err = format!(
            "{:#}",
            find_links(dir.path(), &HashSet::new(), true).unwrap_err()
        );
        assert!(err.contains("No Dr3Neighbourhood_*.parquet files"), "{err}");
    }
}
