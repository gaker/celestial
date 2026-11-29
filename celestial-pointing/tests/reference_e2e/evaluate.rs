use std::collections::HashMap;

use celestial_core::constants::ARCSEC_TO_RAD;
use celestial_pointing::frames::{MountReading, ObservedPlace, VerticalAnchor};
use celestial_pointing::model::{Model, ModelTerm};
use celestial_pointing::outmod::read_outmod;
use celestial_pointing::test_support::{sky_to_mount_iterations, term_increments};

use crate::common::{assert_all_within, data_path, number, MaxDiff, Reference};

const PARAM_COLUMNS: [&str; 7] = ["IH", "ID", "FLOP", "CH", "NP", "MA", "ME"];

fn automodel() -> Vec<ModelTerm> {
    read_outmod(&data_path("outmods/cgxl-automodel.dat"))
        .expect("automodel OUTMOD parses")
        .terms
}

// The fitted coefficients from the "term" header lines of a fit reference file.
pub fn fitted_terms(reference: &Reference) -> Vec<ModelTerm> {
    reference
        .header
        .iter()
        .filter_map(|line| line.strip_prefix("term "))
        .map(|line| {
            let words: Vec<&str> = line.split_whitespace().collect();
            let flags = words[0].as_bytes();
            ModelTerm {
                name: words[1].to_string(),
                value: number(words[2]),
                fixed: flags[1] == b'=',
                parallel: flags[0] == b'&',
                sigma: None,
            }
        })
        .collect()
}

fn cgxl_latitude() -> f64 {
    Reference::read("cgxl__geometry").header_value("<NAME>=1000", "latitude")
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_term_increments_match_reference() {
    let geometry = Reference::read("cgxl__geometry");
    let latitude = cgxl_latitude();
    let readings: HashMap<String, MountReading> = geometry
        .rows
        .iter()
        .map(|row| {
            let h_mech = geometry.value(row, "h_mech");
            let d_mech = geometry.value(row, "d_mech");
            let reading = MountReading::new(h_mech, d_mech).expect("valid reading");
            (row[0].clone(), reading)
        })
        .collect();
    let terms = automodel();
    let model = Model::new(terms.clone()).expect("automodel terms parse");
    let reference = Reference::read("cgxl__terms");
    let mut by_obs: HashMap<String, Vec<(&str, f64)>> = HashMap::new();
    let mut diffs: Vec<(String, MaxDiff)> = terms
        .iter()
        .map(|t| (t.name.clone(), MaxDiff::arcsec()))
        .collect();
    let mut seen: HashMap<String, usize> = HashMap::new();
    for row in &reference.rows {
        let obs = &row[0];
        let increments = by_obs.entry(obs.clone()).or_insert_with(|| {
            term_increments(&model, readings[obs], latitude).expect("evaluates")
        });
        let index = seen.entry(obs.clone()).or_insert(0);
        assert_eq!(terms[*index].name, row[1]);
        let (param, increment) = increments[*index];
        for column in PARAM_COLUMNS {
            let ours = if param == column {
                increment / ARCSEC_TO_RAD
            } else {
                0.0
            };
            diffs[*index].1.add(
                &format!("{obs} {column}"),
                ours,
                reference.value(row, column),
            );
        }
        *index += 1;
    }
    assert_all_within("cgxl terms", &diffs);
}

fn check_evaluate(model: &str, terms: &[ModelTerm]) {
    let reference = Reference::read("cgxl__evaluate");
    let latitude = cgxl_latitude();
    let evaluated = Model::new(terms.to_vec()).expect("terms parse");
    let names = ["sky_h", "sky_d", "mount_h", "mount_d", "iterations"];
    let mut diffs: Vec<(String, MaxDiff)> = names
        .iter()
        .map(|n| {
            let diff = if *n == "iterations" {
                MaxDiff::exact()
            } else {
                MaxDiff::angle()
            };
            (format!("{model}_{n}"), diff)
        })
        .collect();
    for row in &reference.rows {
        let h_mech = reference.value(row, "h_mech");
        let d_mech = reference.value(row, "d_mech");
        let reading = MountReading::new(h_mech, d_mech).expect("valid reading");
        let sky = evaluated
            .mount_to_sky(reading, VerticalAnchor::FixedPoint, latitude)
            .expect("evaluates");
        // Inverts the reference sky place, so only the inverse is compared.
        let sky_h = reference.value(row, &format!("{model}_sky_h"));
        let sky_d = reference.value(row, &format!("{model}_sky_d"));
        let target = ObservedPlace::new(sky_h, sky_d).expect("finite sky place");
        let (mount, iterations) =
            sky_to_mount_iterations(&evaluated, target, reading.pier_side(), latitude)
                .expect("converges");
        let ours = [sky.h(), sky.d(), mount.h(), mount.d(), iterations as f64];
        for (k, (name, diff)) in diffs.iter_mut().enumerate() {
            let column = name.as_str();
            diff.add(&row[0], ours[k], reference.value(row, column));
        }
    }
    assert_all_within("cgxl evaluate", &diffs);
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_evaluate_6term_matches_reference() {
    let terms = fitted_terms(&Reference::read("cgxl__cgxl-outmod"));
    check_evaluate("6term", &terms);
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_evaluate_automodel_matches_reference() {
    check_evaluate("automodel", &automodel());
}
