use celestial_pointing::fit::{fit, FitOptions};
use celestial_pointing::model::{Model, ModelTerm};
use celestial_pointing::quality::{jackknife_psd, leave_one_out_residuals};

use crate::common::{assert_all_within, MaxDiff, Reference, FIT_COEFFICIENT_TOLERANCE};
use crate::evaluate::fitted_terms;
use crate::listing::reference_set;

// Fits as the reference fit did, then compares the leave-one-out residuals,
// which inherit the fit's coefficient differences, and the jackknife PSD.
fn check_leave_one_out(dataset: &str, termset: &str) {
    let fit_reference = Reference::read(&format!("{dataset}__{termset}"));
    let reference = Reference::read(&format!("{dataset}__{termset}__loo"));
    let reduced = reference_set(dataset, &fit_reference);
    let start: Vec<ModelTerm> = fitted_terms(&fit_reference)
        .into_iter()
        .map(|t| ModelTerm {
            value: if t.fixed { t.value } else { 0.0 },
            ..t
        })
        .collect();
    let start = Model::new(start).expect("starting model is valid");
    let options = FitOptions::default();
    let result = fit(&reduced, &start, &options).expect("fit converges");
    let loo = leave_one_out_residuals(&reduced, &result, &options).expect("leave-one-out");
    assert_eq!(loo.len(), reference.rows.len());
    let mut x = MaxDiff::within(FIT_COEFFICIENT_TOLERANCE);
    let mut d = MaxDiff::within(FIT_COEFFICIENT_TOLERANCE);
    for (ours, row) in loo.iter().zip(&reference.rows) {
        let label = &row[reference.column("num")];
        assert_eq!(&ours.number.to_string(), label);
        x.add(label, ours.x, reference.value(row, "loo_dX"));
        d.add(label, ours.d, reference.value(row, "loo_dD"));
    }
    let mut psd = MaxDiff::arcsec();
    psd.add(
        "jackknife_psd",
        jackknife_psd(&loo).expect("observations"),
        reference.header_value("jackknife_psd", "jackknife_psd"),
    );
    assert_all_within(
        &format!("{dataset} {termset} leave-one-out"),
        &[("loo_dX", x), ("loo_dD", d), ("jackknife_psd", psd)],
    );
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_outmod_leave_one_out_matches_reference() {
    check_leave_one_out("cgxl", "cgxl-outmod");
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_automodel_leave_one_out_matches_reference() {
    check_leave_one_out("cgxl", "cgxl-automodel");
}

#[test]
#[ignore = "reads local data under tests/data"]
fn paramount_automodel_leave_one_out_matches_reference() {
    check_leave_one_out("paramount", "paramount-auto");
}
