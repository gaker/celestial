// hip2.dat lines and Gaia parquet rows through ingest-hipparcos, ingest-gaia, merge and
// build-index, then Catalog::open.

use crate::cli::{BuildIndexArgs, Cli, Commands, IngestHipparcosArgs};
use crate::dr3_neighbourhood::tests::write_neighbourhood;
use crate::gaia::tests::{position_only, row, TestRow};
use crate::hip2::tests::hip2_line;
use crate::ingest_gaia::tests::{ingest, write_source_file, Source};
use crate::intermediate::{self, Kind};
use crate::merge::tests::merge;
use crate::{build_index, ingest_hipparcos};
use celestial_catalog::query::catalog::{
    Catalog, FLAG_GAIA_FULL_ASTROMETRY, FLAG_HAS_PARALLAX, FLAG_HAS_PROPER_MOTION,
    FLAG_RUWE_SUSPECT, FLAG_SOURCE_HIPPARCOS,
};
use std::path::Path;

// HIP numbers to EDR3 sources 10, 20 and 30, which Dr3Neighbourhood links to the DR4
// sources 1000, 2000 and 3000.
const CROSSMATCH: &str = "source_id,original_ext_source_id,angular_distance,\
number_of_neighbours,xm_flag
10,32349,1.0,1,0
20,91262,1.0,1,0
30,11767,1.0,1,0
";
const NEIGHBOURHOOD: [(i64, i64, bool); 4] = [
    (1000, 10, true),
    (2000, 20, true),
    (2999, 20, false),
    (3000, 30, true),
];

fn cli() -> Cli {
    Cli {
        verbose: false,
        command: Commands::Merge(crate::cli::MergeArgs {
            workdir: "unused".into(),
        }),
    }
}

// Sirius matches a position-only Gaia record, and Vega and Polaris match records with full
// astrometry. Alpha Centauri A has no match.
fn write_hipparcos_inputs(dir: &Path) {
    let lines = [
        hip2_line(
            32349,
            [
                "1.7678185359",
                "-0.2916993748",
                "379.21",
                "-546.01",
                "-1223.07",
            ],
            "-1.0876",
        ),
        hip2_line(
            91262,
            ["4.8735545728", "0.6768909262", "130.23", "200.94", "286.23"],
            "0.0868",
        ),
        hip2_line(
            71683,
            [
                "3.8383352142",
                "-1.0617735850",
                "754.81",
                "-3679.25",
                "473.67",
            ],
            "0.1373",
        ),
        hip2_line(
            11767,
            ["0.6622851337", "1.5579531082", "7.54", "44.48", "-11.85"],
            "2.1077",
        ),
    ];
    std::fs::write(dir.join("hip2.dat"), lines.join("\n") + "\n").unwrap();
    std::fs::write(dir.join("Hipparcos2BestNeighbour.csv"), CROSSMATCH).unwrap();
}

fn write_gaia_inputs(dir: &Path) {
    let rows = [
        position_only(1000, 101.287, -16.716, 8.5),
        row(2000, 279.2347, 38.7836, 0.5),
        row(3000, 37.9546, 89.2641, 1.9),
        TestRow {
            ruwe: Some(2.0),
            ..row(4000, 200.0, -40.0, 12.0)
        },
        TestRow {
            ra: None,
            ..row(5000, 200.0, -40.0, 12.0)
        },
    ];
    write_source_file(dir, "0", 1, Source::Rows(&rows));
}

fn run_pipeline(dir: &Path) -> Catalog {
    let hip_args = IngestHipparcosArgs {
        workdir: dir.join("hip"),
        catalog: crate::gaia_tables::Release::Dr4,
        dr3_neighbourhood: Some(dir.join("dr3")),
        allow_partial_sky: true,
        mag_limit: 7.0,
        output: dir.join("work"),
    };
    std::fs::create_dir(&hip_args.workdir).unwrap();
    write_neighbourhood(
        hip_args.dr3_neighbourhood.as_deref().unwrap(),
        "0",
        &NEIGHBOURHOOD,
    );
    write_hipparcos_inputs(&hip_args.workdir);
    write_gaia_inputs(&dir.join("gaia"));
    ingest_hipparcos::run(&hip_args, &cli()).unwrap();
    ingest(&dir.join("gaia"), &dir.join("work"), false).unwrap();
    finish_pipeline(dir)
}

fn finish_pipeline(dir: &Path) -> Catalog {
    merge(&dir.join("work")).unwrap();
    let build_args = BuildIndexArgs {
        workdir: dir.join("work"),
        healpix_order: 3,
        output: dir.join("catalog.bin"),
        max_per_cell: None,
    };
    build_index::run(&build_args, &cli()).unwrap();
    Catalog::open(&build_args.output).unwrap()
}

#[test]
fn test_hip2_and_gaia_rows_build_the_expected_catalog() {
    let dir = tempfile::tempdir().unwrap();
    let catalog = run_pipeline(dir.path());
    let mut stars: Vec<(i64, f64, f64, f32, u16)> = (0..catalog.header().npix)
        .flat_map(|pixel| catalog.stars_in_pixel(pixel).to_vec())
        .map(|s| (s.source_id, s.ra, s.dec, s.mag, s.flags))
        .collect();
    stars.sort_by_key(|s| s.0);
    let hip = FLAG_SOURCE_HIPPARCOS | FLAG_HAS_PROPER_MOTION | FLAG_HAS_PARALLAX;
    let gaia = FLAG_HAS_PROPER_MOTION | FLAG_HAS_PARALLAX | FLAG_GAIA_FULL_ASTROMETRY;
    let expected = [
        (-71683, 219.86536271398137, -60.83168012233422, 0.1373, hip),
        (1000, 101.28438393198812, -16.722061239765043, -1.0876, hip),
        (2000, 279.2347, 38.7836, 0.5, gaia),
        (3000, 37.9546, 89.2641, 1.9, gaia),
        (4000, 200.0, -40.0, 12.0, gaia | FLAG_RUWE_SUSPECT),
    ];
    assert_eq!(stars, expected);
    assert_eq!(catalog.header().total_stars, 5);
    assert_eq!(catalog.header().mag_limit, 18.5);
}

#[test]
fn dr3_uses_edr3_links_directly_at_j2016() {
    use crate::gaia_tables::Release;
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let hip = dir.join("hip");
    let gaia = dir.join("gaia");
    std::fs::create_dir(&hip).unwrap();
    std::fs::create_dir(&gaia).unwrap();
    write_hipparcos_inputs(&hip);
    let rows = [
        position_only(10, 101.287, -16.716, 8.5),
        row(20, 279.2347, 38.7836, 0.5),
        row(30, 37.9546, 89.2641, 1.9),
    ]
    .map(|r| TestRow {
        ref_epoch: Some(2016.0),
        ..r
    });
    crate::gaia::tests::write_parquet(&gaia.join("GaiaSource_000000-786431.parquet"), &rows);
    ingest_hipparcos::run(
        &IngestHipparcosArgs {
            workdir: hip,
            catalog: Release::Dr3,
            dr3_neighbourhood: None,
            allow_partial_sky: false,
            mag_limit: 7.0,
            output: dir.join("work"),
        },
        &cli(),
    )
    .unwrap();
    crate::ingest_gaia::run(
        &crate::cli::IngestGaiaArgs {
            catalog: Release::Dr3,
            path: Some(gaia),
            remote: false,
            limit: None,
            mag_limit: 18.5,
            output: dir.join("work"),
            no_concat: false,
            allow_partial_sky: false,
            threads: 1,
        },
        &cli(),
    )
    .unwrap();
    let catalog = finish_pipeline(dir);
    assert_eq!(catalog.header().epoch, 2016.0);
    let mut stars: Vec<_> = (0..catalog.header().npix)
        .flat_map(|pixel| catalog.stars_in_pixel(pixel).iter())
        .map(|s| (s.source_id, s.flags & FLAG_SOURCE_HIPPARCOS != 0))
        .collect();
    stars.sort_unstable();
    assert_eq!(
        stars,
        [(-71683, true), (10, true), (20, false), (30, false)]
    );
}

// HIP 5 and HIP 6 both match Gaia source 1005, and HIP 7 alone matches 1007.
fn merge_shared_match(dir: &Path, shared: TestRow) -> Vec<(i64, u16)> {
    let hipdir = dir.join("hip");
    std::fs::create_dir(&hipdir).unwrap();
    let astrometry = |ra| [ra, "0.2000000000", "10.00", "5.00", "-5.00"];
    let lines = [
        hip2_line(5, astrometry("0.5000000000"), "7.0000"),
        hip2_line(6, astrometry("0.6000000000"), "7.1000"),
        hip2_line(7, astrometry("0.7000000000"), "7.2000"),
    ];
    std::fs::write(hipdir.join("hip2.dat"), lines.join("\n") + "\n").unwrap();
    let crossmatch = "source_id,original_ext_source_id\n15,5\n15,6\n17,7\n";
    std::fs::write(hipdir.join("Hipparcos2BestNeighbour.csv"), crossmatch).unwrap();
    write_neighbourhood(&dir.join("dr3"), "0", &[(1005, 15, true), (1007, 17, true)]);
    let hip_args = IngestHipparcosArgs {
        workdir: hipdir,
        catalog: crate::gaia_tables::Release::Dr4,
        dr3_neighbourhood: Some(dir.join("dr3")),
        allow_partial_sky: true,
        mag_limit: 9.0,
        output: dir.join("work"),
    };
    ingest_hipparcos::run(&hip_args, &cli()).unwrap();
    let rows = [shared, position_only(1007, 40.1, 11.4, 7.2)];
    write_source_file(&dir.join("gaia"), "0", 1, Source::Rows(&rows));
    ingest(&dir.join("gaia"), &dir.join("work"), false).unwrap();
    merge(&dir.join("work")).unwrap();
    let (header, mut reader) = intermediate::open(&dir.join("work"), Kind::Merged).unwrap();
    (0..header.records)
        .map(|_| intermediate::read_record(&mut reader).unwrap())
        .map(|s| (s.source_id, s.flags & FLAG_SOURCE_HIPPARCOS))
        .collect()
}

fn assert_shared_match_keeps_both_hipparcos_records(shared: TestRow) {
    let dir = tempfile::tempdir().unwrap();
    let hip = FLAG_SOURCE_HIPPARCOS;
    let expected = [(-5, hip), (-6, hip), (1007, hip)];
    assert_eq!(merge_shared_match(dir.path(), shared), expected);
}

#[test]
fn test_two_hip_stars_on_a_source_with_full_astrometry_keep_their_records() {
    assert_shared_match_keeps_both_hipparcos_records(row(1005, 28.6, 11.4, 7.0));
}

#[test]
fn test_two_hip_stars_on_a_position_only_source_get_unique_ids() {
    assert_shared_match_keeps_both_hipparcos_records(position_only(1005, 28.6, 11.4, 7.0));
}
