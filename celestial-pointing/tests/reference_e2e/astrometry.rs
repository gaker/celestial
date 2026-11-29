use celestial_core::constants::ARCSEC_TO_RAD;
use celestial_pointing::astrometry::Refraction;
use celestial_pointing::frames::ApparentPlace;
use celestial_pointing::test_support::read_indat;

use crate::common::{assert_all_within, data_path, MaxDiff, Reference};

fn reference_refraction(reference: &Reference) -> Refraction {
    let a = reference.header_value("refraction", "A") * ARCSEC_TO_RAD;
    let b = reference.header_value("refraction", "B") * ARCSEC_TO_RAD;
    Refraction::new(a, b).expect("finite refraction constants")
}

// Starts from the reference hour angle and declination, so only this stage is compared.
fn check_stage(dataset: &str) {
    let reference = Reference::read(&format!("{dataset}__astrometry"));
    let refraction = reference_refraction(&reference);
    let latitude = reference.header_value("refraction", "latitude");
    let mut h = MaxDiff::angle();
    let mut d = MaxDiff::angle();
    for row in &reference.rows {
        let ha = reference.value(row, "ha");
        let dec = reference.value(row, "dec");
        let star = ApparentPlace::new(ha, dec).expect("finite star place");
        let observed = star.observed(latitude, &refraction).expect("reduces");
        let (h_obs, d_obs) = (observed.h(), observed.d());
        h.add(&row[0], h_obs, reference.value(row, "h_observed"));
        d.add(&row[0], d_obs, reference.value(row, "d_observed"));
    }
    assert_all_within(
        &format!("{dataset} astrometry"),
        &[("h_observed", h), ("d_observed", d)],
    );
}

// Starts from the INDAT file, so parsing differences carry through.
fn check_from_indat(dataset: &str, file: &str) {
    let reference = Reference::read(&format!("{dataset}__astrometry"));
    let refraction = reference_refraction(&reference);
    let data = read_indat(&data_path(file)).expect("INDAT file parses");
    let mut h = MaxDiff::angle();
    let mut d = MaxDiff::angle();
    for (obs, row) in data.records.iter().zip(&reference.rows) {
        let star = ApparentPlace::new(obs.sidereal_time - obs.star_ra, obs.star_dec)
            .expect("finite star place");
        let observed = star.observed(data.latitude, &refraction).expect("reduces");
        let (h_obs, d_obs) = (observed.h(), observed.d());
        h.add(&row[0], h_obs, reference.value(row, "h_observed"));
        d.add(&row[0], d_obs, reference.value(row, "d_observed"));
    }
    assert_all_within(
        &format!("{dataset} indat+astrometry"),
        &[("h_observed", h), ("d_observed", d)],
    );
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_astrometry_matches_reference() {
    check_stage("cgxl");
}

#[test]
#[ignore = "reads local data under tests/data"]
fn paramount_astrometry_matches_reference() {
    check_stage("paramount");
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_astrometry_from_indat_matches_reference() {
    check_from_indat("cgxl", "cgx-l-data.dat");
}

#[test]
#[ignore = "reads local data under tests/data"]
fn paramount_astrometry_from_indat_matches_reference() {
    check_from_indat("paramount", "paramount.dat");
}
