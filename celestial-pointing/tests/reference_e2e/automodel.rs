use celestial_core::constants::ARCSEC_TO_RAD;
use celestial_pointing::astrometry::RefractionModelKind;
use celestial_pointing::automodel::AutomodelResult;
use celestial_pointing::commands::CommandOutput;
use celestial_pointing::observation::ObsId;
use celestial_pointing::session::{RefractionSource, Session};

use crate::common::{
    assert_all_within, data_path, dispatch, number, MaxDiff, FIT_COEFFICIENT_TOLERANCE,
    FIT_SIGMA_TOLERANCE,
};

// A term line: parallel and fixed flags, name, value and sigma in arcsec,
// with no sigma for a fixed term.
struct ExpectedTerm {
    parallel: bool,
    fixed: bool,
    name: String,
    value: f64,
    sigma: Option<f64>,
}

struct Expected {
    refraction_a: f64,
    refraction_b: f64,
    log: Vec<String>,
    masked: Vec<usize>,
    terms: Vec<ExpectedTerm>,
    rms: f64,
    psd: f64,
    observations: usize,
}

impl Expected {
    fn read(name: &str) -> Self {
        let path = data_path(&format!("reference/{name}.txt"));
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("reading {}: {e}", path.display()));
        let mut expected = Self {
            refraction_a: f64::NAN,
            refraction_b: f64::NAN,
            log: Vec::new(),
            masked: Vec::new(),
            terms: Vec::new(),
            rms: f64::NAN,
            psd: f64::NAN,
            observations: 0,
        };
        let mut refraction_found = false;
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix("# refraction A ") {
                let words: Vec<&str> = rest.split_whitespace().collect();
                assert_eq!(words.get(1), Some(&"B"), "refraction line {line:?}");
                expected.refraction_a = number(words[0]);
                expected.refraction_b = number(words[2]);
                refraction_found = true;
            } else if line.starts_with('#') {
            } else if let Some(rest) = line.strip_prefix("log ") {
                expected.log.push(rest.to_string());
            } else if let Some(rest) = line.strip_prefix("masked") {
                expected.masked = rest
                    .split_whitespace()
                    .map(|n| n.parse().expect("masked number"))
                    .collect();
            } else if let Some(rest) = line.strip_prefix("term '") {
                expected.terms.push(term_line(rest));
            } else if let Some(rest) = line.strip_prefix("rms ") {
                expected.rms = number(rest);
            } else if let Some(rest) = line.strip_prefix("psd ") {
                expected.psd = number(rest);
            } else if let Some(rest) = line.strip_prefix("observations ") {
                expected.observations = rest.parse().expect("observation count");
            } else {
                panic!("unexpected line {line:?} in {}", path.display());
            }
        }
        assert!(
            refraction_found,
            "{} has no \"# refraction A <value> B <value> arcsec\" header line",
            path.display()
        );
        expected
    }
}

fn term_line(rest: &str) -> ExpectedTerm {
    let flags = rest.as_bytes();
    let words: Vec<&str> = rest[3..].split_whitespace().collect();
    ExpectedTerm {
        parallel: flags[0] == b'&',
        fixed: flags[1] == b'=',
        name: words[0].to_string(),
        value: number(words[1]),
        sigma: (words[2] != "-").then(|| number(words[2])),
    }
}

// How the automodel run gets its refraction constants.
#[derive(Clone, Copy)]
enum RefractionSetup {
    // REFRACT with the reference's constants.
    Reference,
    // REFMODEL HS and the INDAT weather.
    HohenkerkSinclairWeather,
}

// Fit tolerances for a run with weather constants, in arcseconds. A may
// differ from the reference by up to WEATHER_A_TOLERANCE (4.1e-4"); on cgx-l
// a 1.3e-5" difference in A moved term values by 2.4e-5" and sigmas, rms and
// psd by 2.6e-7". These limits scale those ratios to the full A limit.
const WEATHER_FIT_VALUE_TOLERANCE: f64 = 1e-3;
const WEATHER_FIT_STATISTIC_TOLERANCE: f64 = 1e-5;

impl RefractionSetup {
    // (term value, sigma, rms and psd) tolerances.
    fn tolerances(self) -> (MaxDiff, MaxDiff, MaxDiff, MaxDiff) {
        match self {
            Self::Reference => (
                MaxDiff::within(FIT_COEFFICIENT_TOLERANCE),
                MaxDiff::within(FIT_SIGMA_TOLERANCE),
                MaxDiff::arcsec(),
                MaxDiff::arcsec(),
            ),
            Self::HohenkerkSinclairWeather => (
                MaxDiff::within(WEATHER_FIT_VALUE_TOLERANCE),
                MaxDiff::within(WEATHER_FIT_STATISTIC_TOLERANCE),
                MaxDiff::within(WEATHER_FIT_STATISTIC_TOLERANCE),
                MaxDiff::within(WEATHER_FIT_STATISTIC_TOLERANCE),
            ),
        }
    }
}

// Runs INDAT, the refraction setup, and FAUTO with default options except
// CROSS.
fn run_automodel(
    expected: &Expected,
    data: &str,
    cross: bool,
    setup: RefractionSetup,
) -> (AutomodelResult, Session) {
    let mut session = Session::default();
    let refraction = match setup {
        RefractionSetup::Reference => format!(
            "REFRACT {} {}",
            expected.refraction_a, expected.refraction_b
        ),
        RefractionSetup::HohenkerkSinclairWeather => "REFMODEL HS".to_string(),
    };
    let lines = [
        format!("INDAT {}", data_path(data).display()),
        refraction,
        format!("FAUTO{}", if cross { " CROSS" } else { "" }),
    ];
    let mut output = CommandOutput::None;
    for line in &lines {
        output = dispatch(&mut session, line).unwrap_or_else(|e| panic!("{line}: {e}"));
    }
    let CommandOutput::Automodel(result) = output else {
        panic!("FAUTO returns the automodel result");
    };
    (result, session)
}

// The 1-based numbers among the observations kept on reading, which the
// reference uses, of the observations `ids`.
fn observation_numbers(session: &Session, ids: &[ObsId]) -> Vec<usize> {
    let observations = session.observations().expect("observations loaded");
    ids.iter()
        .map(|id| {
            let index = observations.iter().position(|obs| obs.id == *id);
            index.expect("masked observation kept on reading") + 1
        })
        .collect()
}

fn check_automodel(name: &str, data: &str, cross: bool, setup: RefractionSetup) {
    let expected = Expected::read(name);
    let (result, session) = run_automodel(&expected, data, cross, setup);
    assert_eq!(result.log, expected.log, "{name}: log lines");
    let masked = observation_numbers(&session, &result.masked);
    assert_eq!(masked, expected.masked, "{name}: masked");
    let mask: Vec<ObsId> = session.mask().iter().copied().collect();
    assert_eq!(
        observation_numbers(&session, &mask),
        expected.masked,
        "{name}: session mask"
    );
    assert_eq!(
        session.terms(),
        result.fit.model.terms(),
        "{name}: session terms"
    );
    let fit = &result.fit;
    let ours: Vec<(&str, bool, bool)> = fit
        .model
        .terms()
        .iter()
        .map(|t| (t.name.as_str(), t.parallel, t.fixed))
        .collect();
    let theirs: Vec<(&str, bool, bool)> = expected
        .terms
        .iter()
        .map(|t| (t.name.as_str(), t.parallel, t.fixed))
        .collect();
    assert_eq!(ours, theirs, "{name}: terms");
    let (mut value, mut sigma, mut rms, mut psd) = setup.tolerances();
    for (ours, theirs) in fit.model.terms().iter().zip(&expected.terms) {
        value.add(&ours.name, ours.value, theirs.value);
        match (ours.sigma, theirs.sigma) {
            (None, None) => {}
            (Some(s), Some(t)) => sigma.add(&ours.name, s, t),
            other => panic!("{name}: sigma mismatch for {}: {other:?}", ours.name),
        }
    }
    rms.add("rms", fit.rms, expected.rms);
    psd.add("psd", fit.psd, expected.psd);
    assert_eq!(
        fit.residual_x.len(),
        expected.observations,
        "{name}: observations"
    );
    assert_all_within(
        name,
        &[
            ("value", value),
            ("sigma", sigma),
            ("rms", rms),
            ("psd", psd),
        ],
    );
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_automodel_search_matches_reference() {
    check_automodel(
        "cgxl__automodel-search",
        "cgx-l-data.dat",
        false,
        RefractionSetup::Reference,
    );
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_automodel_search_with_cross_harmonics_matches_reference() {
    check_automodel(
        "cgxl__automodel-search-cross",
        "cgx-l-data.dat",
        true,
        RefractionSetup::Reference,
    );
}

#[test]
#[ignore = "reads local data under tests/data"]
fn paramount_automodel_search_matches_reference() {
    check_automodel(
        "paramount__automodel-search",
        "paramount.dat",
        false,
        RefractionSetup::Reference,
    );
}

#[test]
#[ignore = "reads local data under tests/data"]
fn warp_automodel_search_matches_reference() {
    check_automodel(
        "warp__automodel-search",
        "warp-astron.dat",
        false,
        RefractionSetup::Reference,
    );
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_automodel_search_with_weather_refraction_matches_reference() {
    check_automodel(
        "cgxl__automodel-search",
        "cgx-l-data.dat",
        false,
        RefractionSetup::HohenkerkSinclairWeather,
    );
}

// The limits of the Hohenkerk & Sinclair ray trace against the reference
// implementation in celestial-coords (2e-9 rad in A, 1e-10 rad in B), in
// arcseconds. Both quadratures stop at 1e-8 rad on the integral.
const WEATHER_A_TOLERANCE: f64 = 2e-9 / ARCSEC_TO_RAD;
const WEATHER_B_TOLERANCE: f64 = 1e-10 / ARCSEC_TO_RAD;

// A and B from the INDAT weather under REFMODEL HS against the header of the
// automodel reference, which took them from the same weather.
#[test]
#[ignore = "reads local data under tests/data"]
fn weather_refraction_matches_reference_headers() {
    let mut a = MaxDiff::within(WEATHER_A_TOLERANCE);
    let mut b = MaxDiff::within(WEATHER_B_TOLERANCE);
    let datasets = [
        ("cgxl__automodel-search", "cgx-l-data.dat"),
        ("paramount__automodel-search", "paramount.dat"),
        ("warp__automodel-search", "warp-astron.dat"),
    ];
    for (name, data) in datasets {
        let expected = Expected::read(name);
        let mut session = Session::default();
        for line in [
            format!("INDAT {}", data_path(data).display()),
            "REFMODEL HS".to_string(),
        ] {
            dispatch(&mut session, &line).unwrap_or_else(|e| panic!("{line}: {e}"));
        }
        let refraction = session
            .refraction()
            .unwrap_or_else(|e| panic!("{data}: {e}"))
            .unwrap_or_else(|| panic!("{data}: the run record has no usable weather"));
        assert_eq!(
            refraction.source,
            RefractionSource::Weather(RefractionModelKind::HohenkerkSinclair)
        );
        println!(
            "{data}: A {:e} B {:e} arcsec from the reference",
            refraction.constants.a / ARCSEC_TO_RAD - expected.refraction_a,
            refraction.constants.b / ARCSEC_TO_RAD - expected.refraction_b
        );
        a.add(
            data,
            refraction.constants.a / ARCSEC_TO_RAD,
            expected.refraction_a,
        );
        b.add(
            data,
            refraction.constants.b / ARCSEC_TO_RAD,
            expected.refraction_b,
        );
    }
    assert_all_within("weather refraction", &[("A arcsec", a), ("B arcsec", b)]);
}
