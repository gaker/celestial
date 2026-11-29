// Our FLIST files against the FLIST files the reference program wrote, which
// are copied to tests/data/flist/ under their paths in the source tree. Each
// case reads the INDAT file, sets the refraction, loads the model, masks the
// observations the reference file leaves out, and writes our FLIST with the
// FLIST command. The observation number and flag, the azimuth and the zenith
// distance must be the same text. The star's hour angle and declination must
// agree within PLACE_LIMIT on the sky, and the five residuals within the
// case's tolerance, which is at least the 0.0005" print rounding of both
// files. Places and residuals are compared in whole units of their last
// printed digit, so a difference at the limit passes.

use std::path::{Path, PathBuf};

use celestial_pointing::session::Session;

use crate::common::{data_path, dispatch};
use crate::flist_cases::{Case, ModelSource, RefractionSource};

const RESIDUALS: [&str; 5] = ["dX", "dD", "dS", "dZ", "dR"];
// The columns of a record, by byte range: number and flag, then the star's
// hour angle, declination, azimuth and zenith distance. The residuals
// follow and can run together.
const NUMBER: std::ops::Range<usize> = 0..5;
const HOUR_ANGLE: std::ops::Range<usize> = 6..20;
const DECLINATION: std::ops::Range<usize> = 21..34;
const AZIMUTH: std::ops::Range<usize> = 34..43;
const ZENITH_DISTANCE: std::ops::Range<usize> = 43..51;
const RESIDUALS_START: usize = 51;
// Arcseconds on the sky; the hour angle is printed to 0.0001s = 0.0015" at
// the equator and the declination to 0.001".
const PLACE_LIMIT: f64 = 0.002;
const ARCSEC_PER_HOUR_ANGLE_UNIT: f64 = 0.0015;
// Absorbs only the rounding of the product with cos(dec), so that a
// difference of exactly PLACE_LIMIT passes.
const PRODUCT_ROUNDING: f64 = 1e-9;
const RESIDUAL_UNITS_PER_ARCSEC: f64 = 1000.0;

pub fn flist_path(relative: &str) -> PathBuf {
    data_path(&format!("flist/{relative}"))
}

// A record's fields as text: number and flag, hour angle, declination,
// azimuth, zenith distance, then the five residuals.
struct Record {
    number: usize,
    places: [String; 5],
    residuals: [String; 5],
}

fn records(text: &str, source: &str) -> Vec<Record> {
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.last(), Some(&"END"), "{source}: last record is END");
    lines[..lines.len() - 1]
        .iter()
        .map(|line| record(line, source))
        .collect()
}

fn record(line: &str, source: &str) -> Record {
    let field = |range: std::ops::Range<usize>| {
        line.get(range)
            .unwrap_or_else(|| panic!("{source}: short record {line:?}"))
            .to_string()
    };
    let residuals: Vec<String> = residual_fields(&line[RESIDUALS_START..]);
    let residuals: [String; 5] = residuals
        .try_into()
        .unwrap_or_else(|r| panic!("{source}: {r:?} are not five residuals in {line:?}"));
    Record {
        number: field(0..4).trim().parse().expect("observation number"),
        places: [
            field(NUMBER),
            field(HOUR_ANGLE),
            field(DECLINATION),
            field(AZIMUTH),
            field(ZENITH_DISTANCE),
        ],
        residuals,
    }
}

// Splits "  -15.943-1006.872  123.456" into its numbers. Every residual has
// exactly three decimals, so numbers that run together still split.
fn residual_fields(text: &str) -> Vec<String> {
    let mut fields = Vec::new();
    let mut rest = text.trim_start();
    while !rest.is_empty() {
        let point = rest.find('.').expect("residual has a decimal point");
        let end = point + 4;
        fields.push(rest[..end].to_string());
        rest = rest[end..].trim_start();
    }
    fields
}

// The numbers 1 to `count` that `reference` does not list.
fn inactive(reference: &[Record], count: usize) -> Vec<usize> {
    let listed: Vec<usize> = reference.iter().map(|r| r.number).collect();
    (1..=count).filter(|n| !listed.contains(n)).collect()
}

fn run(session: &mut Session, line: &str, case: &Case) {
    if let Err(e) = dispatch(session, line) {
        panic!("{}: {line}: {e}", case.flist);
    }
}

// Runs the case's commands and returns our FLIST text and the masked
// numbers.
fn our_flist(case: &Case, reference: &[Record]) -> (String, Vec<usize>) {
    let mut session = Session::default();
    let indat = flist_path(&case.indat);
    run(&mut session, &format!("INDAT {}", indat.display()), case);
    match case.refraction {
        RefractionSource::Weather => run(&mut session, "REFMODEL HS", case),
        RefractionSource::Constants(a, b) => run(&mut session, &format!("REFRACT {a} {b}"), case),
    }
    match &case.model {
        ModelSource::Inmod(model) => {
            let path = flist_path(model.as_str());
            run(&mut session, &format!("INMOD {}", path.display()), case);
        }
        ModelSource::Fit(terms) => run(&mut session, &format!("USE {terms}"), case),
    }
    let count = session.observations().expect("observations").len();
    let masked = inactive(reference, count);
    if !masked.is_empty() {
        let numbers: Vec<String> = masked.iter().map(usize::to_string).collect();
        run(&mut session, &format!("MASK {}", numbers.join(" ")), case);
    }
    if let ModelSource::Fit(_) = case.model {
        run(&mut session, "FIT", case);
    }
    let path = std::env::temp_dir().join(format!(
        "celestial-pointing-flist-{}-{}",
        std::process::id(),
        case.flist.replace('/', "_")
    ));
    run(&mut session, &format!("FLIST {}", path.display()), case);
    let text = std::fs::read_to_string(&path).expect("our FLIST file");
    std::fs::remove_file(&path).expect("removing our FLIST file");
    (text, masked)
}

// Printed decimal text as a whole number of units of its last digit, so
// "-1798.640" is -1798640.
fn units(text: &str) -> i64 {
    text.trim()
        .replace('.', "")
        .parse()
        .unwrap_or_else(|_| panic!("not a number: {text:?}"))
}

// "+hh mm ss.ssss" or "+dd mm ss.sss" in units of the last printed digit of
// the seconds.
fn sexagesimal_units(text: &str) -> i64 {
    let fields: Vec<&str> = text[1..].split(' ').collect();
    let per_second = 10_i64.pow(fields[2].split('.').nth(1).map_or(0, str::len) as u32);
    let whole = units(fields[0]) * 3600 + units(fields[1]) * 60;
    let magnitude = whole * per_second + units(fields[2]);
    if text.starts_with('-') {
        -magnitude
    } else {
        magnitude
    }
}

// The difference between two hour-angle (`field` 1) or declination (2)
// fields on the sky, in arcseconds; zero for the other fields.
fn place_sky(field: usize, ours: &str, theirs: &str, places: &[String; 5]) -> f64 {
    let diff = (sexagesimal_units(ours) - sexagesimal_units(theirs)).abs() as f64;
    match field {
        1 => {
            let dec = sexagesimal_units(&places[2]) as f64 / RESIDUAL_UNITS_PER_ARCSEC / 3600.0;
            diff * ARCSEC_PER_HOUR_ANGLE_UNIT
                * libm::cos(dec * celestial_core::constants::DEG_TO_RAD)
        }
        2 => diff / RESIDUAL_UNITS_PER_ARCSEC,
        _ => 0.0,
    }
}

// The comparison of one case: the largest residual difference, where it is,
// and how many fields differ as text, by kind.
#[derive(Default)]
struct Comparison {
    largest: f64,
    at: String,
    place_text: usize,
    // The largest star-place difference on the sky, in arcseconds.
    place_sky: f64,
    // Number and flag, azimuth and zenith distance fields that differ.
    horizon_text: usize,
    residual_text: usize,
    over_tolerance: usize,
}

fn compare(case: &Case, ours: &[Record], reference: &[Record]) -> Comparison {
    assert_eq!(ours.len(), reference.len(), "{}: record count", case.flist);
    let mut comparison = Comparison::default();
    for (our, theirs) in ours.iter().zip(reference) {
        if case.rows_only {
            comparison.horizon_text += usize::from(our.places[0] != theirs.places[0]);
            continue;
        }
        compare_places(case, our, theirs, &mut comparison);
        for (k, (a, b)) in our.residuals.iter().zip(&theirs.residuals).enumerate() {
            comparison.residual_text += usize::from(a != b);
            let diff_units = (units(a) - units(b)).abs();
            let diff = diff_units as f64 / RESIDUAL_UNITS_PER_ARCSEC;
            if diff_units as f64 > case.tolerance * RESIDUAL_UNITS_PER_ARCSEC {
                comparison.over_tolerance += 1;
            }
            if diff > comparison.largest {
                comparison.largest = diff;
                comparison.at = format!("{} obs {}", RESIDUALS[k], theirs.number);
            }
        }
    }
    comparison
}

// The number and flag, azimuth and zenith distance as text; the hour angle
// and declination as angles on the sky.
fn compare_places(case: &Case, our: &Record, theirs: &Record, comparison: &mut Comparison) {
    for (k, (a, b)) in our.places.iter().zip(&theirs.places).enumerate() {
        if a == b {
            continue;
        }
        if k == 1 || k == 2 {
            comparison.place_text += 1;
            let sky = place_sky(k, a, b, &theirs.places);
            comparison.place_sky = comparison.place_sky.max(sky);
            if sky > PLACE_LIMIT + PRODUCT_ROUNDING {
                comparison.over_tolerance += 1;
                println!(
                    "{}: obs {} field {k}: ours {a:?}, reference {b:?}, {sky:.5}\" apart",
                    case.flist, theirs.number
                );
            }
        } else {
            comparison.horizon_text += 1;
            println!(
                "{}: obs {} field {k}: ours {a:?}, reference {b:?}",
                case.flist, theirs.number
            );
        }
    }
}

// Compares every case, printing one line each, then fails if any case has a
// different number, flag, azimuth or zenith distance, or a star place or
// residual beyond its limit.
pub fn check_cases(cases: &[Case]) {
    let mut failed = Vec::new();
    for case in cases {
        let path = flist_path(&case.flist);
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("reading {}: {e}", path.display()));
        let reference = records(&text, &case.flist);
        let (ours, masked) = our_flist(case, &reference);
        let comparison = compare(case, &records(&ours, "ours"), &reference);
        println!(
            "{}: {} records, masked {masked:?}; max |diff| {:.4}\" at {} (tolerance {}\"); \
             text differs: {} place (largest {:.5}\" on the sky), {} number/flag/az/zd, \
             {} of {} residuals",
            case.flist,
            reference.len(),
            comparison.largest,
            comparison.at,
            case.tolerance,
            comparison.place_text,
            comparison.place_sky,
            comparison.horizon_text,
            comparison.residual_text,
            5 * reference.len(),
        );
        if comparison.horizon_text + comparison.over_tolerance > 0 {
            failed.push(case.flist.as_str());
        }
    }
    assert!(
        failed.is_empty(),
        "cases that differ, see output: {failed:?}"
    );
}

// Whether `path` holds an FLIST file: records in the FLIST layout ending in
// END.
pub fn is_flist(path: &Path) -> bool {
    let Ok(text) = std::fs::read_to_string(path) else {
        return false;
    };
    let Some(first) = text.lines().next() else {
        return false;
    };
    let bytes = first.as_bytes();
    text.ends_with("\nEND\n")
        && bytes.len() >= 96
        && bytes[5] == b' '
        && matches!(bytes[6], b'+' | b'-')
        && matches!(bytes[21], b'+' | b'-')
        && first
            .get(0..4)
            .is_some_and(|n| n.trim().parse::<usize>().is_ok())
}
