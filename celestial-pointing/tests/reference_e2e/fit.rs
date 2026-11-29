use celestial_pointing::fit::{fit, FitOptions};
use celestial_pointing::model::{Model, ModelTerm};

use crate::common::{
    assert_all_within, number, MaxDiff, Reference, FIT_COEFFICIENT_TOLERANCE,
    FIT_ITERATION_TOLERANCE, FIT_SIGMA_TOLERANCE, FIT_SINGULAR_VALUE_TOLERANCE,
};
use crate::evaluate::fitted_terms;
use crate::listing::reference_set;

// Fits from zero for floating terms and the reference value for fixed ones,
// as the reference fit did, and compares the fitted results.
fn check_fit(dataset: &str, termset: &str) {
    let reference = Reference::read(&format!("{dataset}__{termset}"));
    let reduced = reference_set(dataset, &reference);
    let expected = fitted_terms(&reference);
    let start: Vec<ModelTerm> = expected
        .iter()
        .map(|t| ModelTerm {
            value: if t.fixed { t.value } else { 0.0 },
            ..t.clone()
        })
        .collect();
    let start = Model::new(start).expect("starting model is valid");
    let result = fit(&reduced, &start, &FitOptions::default()).expect("fit converges");
    let mut value = MaxDiff::within(FIT_COEFFICIENT_TOLERANCE);
    let mut sigma = MaxDiff::within(FIT_SIGMA_TOLERANCE);
    for ((ours, theirs), line) in result
        .model
        .terms()
        .iter()
        .zip(&expected)
        .zip(term_lines(&reference))
    {
        assert_eq!(ours.name, theirs.name);
        value.add(&ours.name, ours.value, theirs.value);
        match (ours.sigma, line.last().map(String::as_str)) {
            (None, Some("fixed")) => {}
            (Some(s), Some(text)) => sigma.add(&ours.name, s, number(text)),
            other => panic!("sigma mismatch for {}: {other:?}", ours.name),
        }
    }
    let mut rms = MaxDiff::arcsec();
    rms.add("rms", result.rms, reference.header_value("rms ", "rms"));
    let mut psd = MaxDiff::arcsec();
    psd.add("psd", result.psd, reference.header_value("rms ", "psd"));
    let mut iterations = MaxDiff::within(FIT_ITERATION_TOLERANCE);
    iterations.add(
        "iterations",
        result.iterations as f64,
        reference.header_value("rms ", "iterations"),
    );
    let mut singular = MaxDiff::relative(FIT_SINGULAR_VALUE_TOLERANCE);
    let expected_singular = singular_values(&reference);
    assert_eq!(result.singular_values.len(), expected_singular.len());
    for (k, (ours, theirs)) in result
        .singular_values
        .iter()
        .zip(expected_singular)
        .enumerate()
    {
        singular.add(&format!("s{k}"), *ours, theirs);
    }
    assert_all_within(
        &format!("{dataset} {termset} fit"),
        &[
            ("value", value),
            ("sigma", sigma),
            ("rms", rms),
            ("psd", psd),
            ("iterations", iterations),
            ("singular_values", singular),
        ],
    );
}

fn term_lines(reference: &Reference) -> Vec<Vec<String>> {
    reference
        .header
        .iter()
        .filter_map(|line| line.strip_prefix("term "))
        .map(|line| line.split_whitespace().map(str::to_string).collect())
        .collect()
}

fn singular_values(reference: &Reference) -> Vec<f64> {
    reference
        .header
        .iter()
        .find_map(|line| line.strip_prefix("singular_values"))
        .expect("singular_values header")
        .split_whitespace()
        .map(number)
        .collect()
}

macro_rules! fit_tests {
    ($($name:ident: $dataset:expr, $termset:expr;)*) => {$(
        #[test]
        #[ignore = "reads local data under tests/data"]
        fn $name() {
            check_fit($dataset, $termset);
        }
    )*};
}

fit_tests! {
    cgxl_outmod_fit_matches_reference: "cgxl", "cgxl-outmod";
    cgxl_automodel_fit_matches_reference: "cgxl", "cgxl-automodel";
    cgxl_suggested_harmonics_fit_matches_reference: "cgxl", "cgxl-with-suggested-harmonics";
    cgxl_daf_fit_matches_reference: "cgxl", "cgxl-daf";
    cgxl_dcec_fit_matches_reference: "cgxl", "cgxl-dcec";
    cgxl_dces_fit_matches_reference: "cgxl", "cgxl-dces";
    cgxl_hdsd1_fit_matches_reference: "cgxl", "cgxl-HDSD1";
    cgxl_hdsd2_fit_matches_reference: "cgxl", "cgxl-HDSD2";
    cgxl_hdsh_fit_matches_reference: "cgxl", "cgxl-hdsh";
    cgxl_hdsh1_hdch1_fit_matches_reference: "cgxl", "cgxl-HDSH1-HDCH1";
    cgxl_hpch_fit_matches_reference: "cgxl", "cgxl-HPCH";
    cgxl_tf_fit_matches_reference: "cgxl", "cgxl-tf";
    cgxl_dnp_fit_matches_reference: "cgxl", "cgxl-DNP";
    cgxl_fo_fit_matches_reference: "cgxl", "cgxl-FO";
    cgxl_hces_fit_matches_reference: "cgxl", "cgxl-HCES";
    cgxl_hcec_fit_matches_reference: "cgxl", "cgxl-hcec";
    gem28_fit_matches_reference: "gem-28", "gem-28";
    warp_astron_fit_matches_reference: "warp-astron", "warp-astron";
    paramount_6term_fit_matches_reference: "paramount", "paramount-6term";
    paramount_automodel_fit_matches_reference: "paramount", "paramount-auto";
}
