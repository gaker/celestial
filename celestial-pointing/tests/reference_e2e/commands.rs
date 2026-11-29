use celestial_pointing::commands::{CommandOutput, FitReport};
use celestial_pointing::outmod::{format_outmod, OutmodFile};
use celestial_pointing::session::Session;

use crate::common::{
    assert_all_within, data_path, dispatch, number, MaxDiff, Reference, FIT_COEFFICIENT_TOLERANCE,
    FIT_SIGMA_TOLERANCE,
};
use crate::evaluate::fitted_terms;

fn run(session: &mut Session, line: &str) -> CommandOutput {
    dispatch(session, line).unwrap_or_else(|e| panic!("{line}: {e}"))
}

// The reference fit's terms and statistics as an OUTMOD file.
fn reference_outmod(reference: &Reference) -> OutmodFile {
    let sigmas = reference
        .header
        .iter()
        .filter_map(|line| line.strip_prefix("term "))
        .map(|line| line.split_whitespace().last().map(String::from));
    let terms = fitted_terms(reference)
        .into_iter()
        .zip(sigmas)
        .map(|(mut term, sigma)| {
            term.sigma = sigma.filter(|s| s != "fixed").map(|s| number(&s));
            term
        })
        .collect();
    OutmodFile {
        caption: "ASCOM Mount".into(),
        method: "T".into(),
        count: reference.rows.len(),
        rms: reference.header_value("rms ", "rms"),
        refraction_a: reference.header_value("fit ", "A"),
        refraction_b: reference.header_value("fit ", "B"),
        terms,
        sampled_psd: None,
    }
}

// Runs INDAT, INMOD, REFRACT, FIT and OUTMOD, compares the fit with the
// reference within the fit tolerances, and compares the written file with
// the reference fit written the same way.
#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_outmod_session_matches_reference_fit() {
    let reference = Reference::read("cgxl__cgxl-outmod");
    let expected = reference_outmod(&reference);
    let mut session = Session::default();
    run(
        &mut session,
        &format!("INDAT {}", data_path("cgx-l-data.dat").display()),
    );
    run(
        &mut session,
        &format!("INMOD {}", data_path("outmods/cgxl-outmod.dat").display()),
    );
    run(
        &mut session,
        &format!(
            "REFRACT {} {}",
            expected.refraction_a, expected.refraction_b
        ),
    );
    let CommandOutput::Fit(FitReport { fit: result, .. }) = run(&mut session, "FIT") else {
        panic!("FIT returns a fit");
    };
    let path = std::env::temp_dir().join(format!(
        "celestial-pointing-{}-cgxl-outmod.dat",
        std::process::id()
    ));
    run(&mut session, &format!("OUTMOD {}", path.display()));
    let written = std::fs::read_to_string(&path).expect("OUTMOD wrote the file");
    std::fs::remove_file(&path).expect("temp file removed");

    let mut value = MaxDiff::within(FIT_COEFFICIENT_TOLERANCE);
    let mut sigma = MaxDiff::within(FIT_SIGMA_TOLERANCE);
    for (ours, theirs) in result.model.terms().iter().zip(&expected.terms) {
        assert_eq!(ours.name, theirs.name);
        value.add(&ours.name, ours.value, theirs.value);
        if let (Some(a), Some(b)) = (ours.sigma, theirs.sigma) {
            sigma.add(&ours.name, a, b);
        }
    }
    let mut rms = MaxDiff::arcsec();
    rms.add("rms", result.rms, expected.rms);
    let mut psd = MaxDiff::arcsec();
    psd.add("psd", result.psd, reference.header_value("rms ", "psd"));
    assert_all_within(
        "cgxl cgxl-outmod session",
        &[
            ("value", value),
            ("sigma", sigma),
            ("rms", rms),
            ("psd", psd),
        ],
    );
    assert_eq!(
        written,
        format_outmod(&expected).expect("reference formats")
    );
}
