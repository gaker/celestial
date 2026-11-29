use std::collections::HashMap;

use celestial_pointing::frames::{MountReading, ObservedPlace, VerticalAnchor};
use celestial_pointing::model::{Model, ModelTerm};

use crate::common::{assert_all_within, number, MaxDiff, Reference};

const SIGN_TEST_ARCSEC: f64 = 1000.0;

const SINGLE_PARAMS: [&str; 7] = ["IH", "ID", "FLOP", "CH", "NP", "MA", "ME"];

// Where each case computes the FLOP shift.
#[derive(Clone, Copy)]
enum VerticalAt {
    Star,
    FixedPoint,
}

// One basic term per parameter with a factor of 1, so each coefficient is
// that basic parameter.
fn model(terms: &[(&str, f64)]) -> Model {
    let terms = terms
        .iter()
        .map(|&(name, value)| ModelTerm {
            name: name.to_string(),
            value,
            fixed: false,
            parallel: false,
            sigma: None,
        })
        .collect();
    Model::new(terms).expect("basic terms")
}

// Parses "fitted6 = IH v ID v ... arcsec" from the header.
fn fitted6(reference: &Reference) -> Model {
    let line = reference
        .header
        .iter()
        .find(|l| l.starts_with("cases:"))
        .expect("cases header");
    let start = line.find("fitted6 = ").expect("fitted6 case") + "fitted6 = ".len();
    let words: Vec<&str> = line[start..].split_whitespace().collect();
    let terms: Vec<(&str, f64)> = words
        .chunks(2)
        .take_while(|p| p.len() == 2)
        .map(|pair| (pair[0], number(pair[1])))
        .collect();
    model(&terms)
}

// The observed star place of each observation, by number.
fn star_places(dataset: &str) -> HashMap<String, (f64, f64)> {
    let astrometry = Reference::read(&format!("{dataset}__astrometry"));
    astrometry
        .rows
        .iter()
        .map(|row| {
            let place = (
                astrometry.value(row, "h_observed"),
                astrometry.value(row, "d_observed"),
            );
            (row[0].clone(), place)
        })
        .collect()
}

fn check(dataset: &str) {
    let reference = Reference::read(&format!("{dataset}__geometry"));
    let latitude = reference.header_value("<NAME>=1000", "latitude");
    let stars = star_places(dataset);
    let mut cases = vec![
        ("zero".to_string(), model(&[]), VerticalAt::Star),
        ("fitted6".to_string(), fitted6(&reference), VerticalAt::Star),
    ];
    for name in SINGLE_PARAMS {
        let single = model(&[(name, SIGN_TEST_ARCSEC)]);
        cases.push((format!("{name}=1000"), single, VerticalAt::Star));
    }
    let flop = model(&[("FLOP", SIGN_TEST_ARCSEC)]);
    cases.push(("FLOP=1000fixedpoint".into(), flop, VerticalAt::FixedPoint));
    let mut diffs: Vec<(String, MaxDiff)> = Vec::new();
    for (label, evaluated, vertical_at) in &cases {
        let mut h = MaxDiff::angle();
        let mut d = MaxDiff::angle();
        for row in &reference.rows {
            let h_mech = reference.value(row, "h_mech");
            let d_mech = reference.value(row, "d_mech");
            let at = match vertical_at {
                VerticalAt::Star => {
                    let (h, d) = stars[&row[0]];
                    VerticalAnchor::ObservedStar(ObservedPlace::new(h, d).expect("finite star"))
                }
                VerticalAt::FixedPoint => VerticalAnchor::FixedPoint,
            };
            let reading = MountReading::new(h_mech, d_mech).expect("valid reading");
            let sky = evaluated
                .mount_to_sky(reading, at, latitude)
                .expect("finite input");
            let (sky_h, sky_d) = (sky.h(), sky.d());
            h.add(&row[0], sky_h, reference.value(row, &format!("{label}_h")));
            d.add(&row[0], sky_d, reference.value(row, &format!("{label}_d")));
        }
        diffs.push((format!("{label}_h"), h));
        diffs.push((format!("{label}_d"), d));
    }
    assert_all_within(&format!("{dataset} geometry"), &diffs);
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_geometry_matches_reference() {
    check("cgxl");
}

#[test]
#[ignore = "reads local data under tests/data"]
fn paramount_geometry_matches_reference() {
    check("paramount");
}
