use celestial_core::constants::ARCSEC_TO_RAD;
use celestial_pointing::astrometry::{Refraction, RunRefraction};
use celestial_pointing::listing::{residual_listing, ListingRow};
use celestial_pointing::model::Model;
use celestial_pointing::observation::{ObservationSet, ReducedSet};
use celestial_pointing::test_support::mechanical_zenith_distance;

use crate::common::{assert_all_within, data_path, MaxDiff, Reference};
use crate::evaluate::fitted_terms;

fn indat_file(dataset: &str) -> &'static str {
    match dataset {
        "cgxl" => "cgx-l-data.dat",
        "gem-28" => "gem-28.dat",
        "warp-astron" => "warp-astron.dat",
        "paramount" => "paramount.dat",
        _ => panic!("no INDAT file for dataset {dataset}"),
    }
}

// Parses "mask [14]" or "mask []" from the first header line.
fn mask(reference: &Reference) -> Vec<usize> {
    let line = &reference.header[0];
    let start = line.find("mask [").expect("mask field") + "mask [".len();
    let end = start + line[start..].find(']').expect("closing bracket");
    line[start..end]
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse().expect("mask number"))
        .collect()
}

// The observations of an INDAT file with the given refraction.
pub fn observation_set(file: &str, refraction: RunRefraction) -> ObservationSet {
    ObservationSet::read_indat(&data_path(file), refraction).expect("INDAT parses")
}

// The fit's observations, with the reference's refraction constants and mask.
pub fn reference_set(dataset: &str, reference: &Reference) -> ReducedSet {
    let refraction = Refraction::new(
        reference.header_value("fit ", "A") * ARCSEC_TO_RAD,
        reference.header_value("fit ", "B") * ARCSEC_TO_RAD,
    )
    .expect("finite refraction");
    let reduced = observation_set(indat_file(dataset), RunRefraction::Constants(refraction))
        .reduce()
        .expect("reduces");
    let ids = reduced.ids();
    let masked: Vec<_> = mask(reference).iter().map(|n| ids[n - 1]).collect();
    reduced.masked(&masked).expect("masks")
}

// Compares each row's star place and residuals with the reference's columns.
fn listing_diffs(rows: &[ListingRow], reference: &Reference) -> Vec<(String, MaxDiff)> {
    assert_eq!(rows.len(), reference.rows.len());
    let names = ["h_star", "d_star", "dX", "dD", "dS", "dZ", "dR"];
    let mut diffs: Vec<(String, MaxDiff)> = names
        .iter()
        .map(|n| {
            let diff = if n.ends_with("_star") {
                MaxDiff::angle()
            } else {
                MaxDiff::arcsec()
            };
            (n.to_string(), diff)
        })
        .collect();
    for (row, reference_row) in rows.iter().zip(&reference.rows) {
        assert_eq!(row.number.to_string(), reference_row[0]);
        let ours = [
            row.h_star, row.d_star, row.dx, row.dd, row.ds, row.dz, row.dr,
        ];
        for (k, (name, diff)) in diffs.iter_mut().enumerate() {
            diff.add(
                &reference_row[0],
                ours[k],
                reference.value(reference_row, name),
            );
        }
    }
    diffs
}

// Lists residuals at the reference's fitted coefficients, so everything but
// the least-squares solve is compared. The RMS is the root mean square of
// tan(dR), from the chord dR.
fn check_fit_listing(dataset: &str, termset: &str) {
    let reference = Reference::read(&format!("{dataset}__{termset}"));
    let reduced = reference_set(dataset, &reference);
    let rows = residual_listing(
        &reduced,
        &Model::new(fitted_terms(&reference)).expect("model is valid"),
    )
    .expect("lists");
    for (row, reference_row) in rows.iter().zip(&reference.rows) {
        assert_eq!(row.beyond_pole, reference_row[1] == "1");
    }
    let mut diffs = listing_diffs(&rows, &reference);
    // The fit's RMS is the RMS of tan(arc), and dR is the chord 2 sin(arc / 2).
    let sum: f64 = rows
        .iter()
        .map(|r| {
            let arc = 2.0 * libm::asin(r.dr * ARCSEC_TO_RAD / 2.0);
            let tan = libm::tan(arc) / ARCSEC_TO_RAD;
            tan * tan
        })
        .sum();
    let mut rms = MaxDiff::arcsec();
    rms.add(
        "rms",
        (sum / rows.len() as f64).sqrt(),
        reference.header_value("rms ", "rms"),
    );
    diffs.push(("rms".to_string(), rms));
    assert_all_within(&format!("{dataset} {termset} listing"), &diffs);
}

macro_rules! listing_tests {
    ($($name:ident: $dataset:expr, $termset:expr;)*) => {$(
        #[test]
        #[ignore = "reads local data under tests/data"]
        fn $name() {
            check_fit_listing($dataset, $termset);
        }
    )*};
}

listing_tests! {
    cgxl_outmod_listing_matches_reference: "cgxl", "cgxl-outmod";
    cgxl_automodel_listing_matches_reference: "cgxl", "cgxl-automodel";
    cgxl_suggested_harmonics_listing_matches_reference: "cgxl", "cgxl-with-suggested-harmonics";
    cgxl_daf_listing_matches_reference: "cgxl", "cgxl-daf";
    cgxl_dcec_listing_matches_reference: "cgxl", "cgxl-dcec";
    cgxl_dces_listing_matches_reference: "cgxl", "cgxl-dces";
    cgxl_hdsd1_listing_matches_reference: "cgxl", "cgxl-HDSD1";
    cgxl_hdsd2_listing_matches_reference: "cgxl", "cgxl-HDSD2";
    cgxl_hdsh_listing_matches_reference: "cgxl", "cgxl-hdsh";
    cgxl_hdsh1_hdch1_listing_matches_reference: "cgxl", "cgxl-HDSH1-HDCH1";
    cgxl_hpch_listing_matches_reference: "cgxl", "cgxl-HPCH";
    cgxl_tf_listing_matches_reference: "cgxl", "cgxl-tf";
    cgxl_dnp_listing_matches_reference: "cgxl", "cgxl-DNP";
    cgxl_fo_listing_matches_reference: "cgxl", "cgxl-FO";
    cgxl_hces_listing_matches_reference: "cgxl", "cgxl-HCES";
    cgxl_hcec_listing_matches_reference: "cgxl", "cgxl-hcec";
    cgxl_chain_flop_hces_listing_matches_reference: "cgxl", "chain-flop-hces";
    cgxl_chain_flop_hdsd_listing_matches_reference: "cgxl", "chain-flop-hdsd";
    cgxl_chain_flop_par_hces_listing_matches_reference: "cgxl", "chain-flop-par-hces";
    cgxl_chain_hces_early_listing_matches_reference: "cgxl", "chain-hces-early";
    cgxl_chain_hces_flop_listing_matches_reference: "cgxl", "chain-hces-flop";
    cgxl_chain_mame_hces_listing_matches_reference: "cgxl", "chain-mame-hces";
    cgxl_chain_mema_hces_listing_matches_reference: "cgxl", "chain-mema-hces";
    cgxl_chain_tf_hces_listing_matches_reference: "cgxl", "chain-tf-hces";
    cgxl_seq_big_listing_matches_reference: "cgxl", "seq-big";
    cgxl_seq_chnp_hces_listing_matches_reference: "cgxl", "seq-chnp-hces";
    cgxl_seq_np_hdsd_listing_matches_reference: "cgxl", "seq-np-hdsd";
    cgxl_seq_npch_hces_listing_matches_reference: "cgxl", "seq-npch-hces";
    cgxl_harm_in_ca_listing_matches_reference: "cgxl", "harm-in-ca";
    cgxl_harm_in_ce_listing_matches_reference: "cgxl", "harm-in-ce";
    cgxl_harm_in_cq_listing_matches_reference: "cgxl", "harm-in-cq";
    cgxl_harm_in_cz_listing_matches_reference: "cgxl", "harm-in-cz";
    cgxl_harm_in_sa_listing_matches_reference: "cgxl", "harm-in-sa";
    cgxl_harm_in_se_listing_matches_reference: "cgxl", "harm-in-se";
    cgxl_harm_in_sq_listing_matches_reference: "cgxl", "harm-in-sq";
    cgxl_harm_in_sz_listing_matches_reference: "cgxl", "harm-in-sz";
    cgxl_harm_l_chain_listing_matches_reference: "cgxl", "harm-l-chain";
    cgxl_harm_l_last_listing_matches_reference: "cgxl", "harm-l-last";
    cgxl_harm_px_chain_listing_matches_reference: "cgxl", "harm-px-chain";
    cgxl_harm_u_chain_listing_matches_reference: "cgxl", "harm-u-chain";
    cgxl_harm_u_last_listing_matches_reference: "cgxl", "harm-u-last";
    cgxl_harm_z_chain_listing_matches_reference: "cgxl", "harm-z-chain";
    cgxl_harm_z_last_listing_matches_reference: "cgxl", "harm-z-last";
    gem28_listing_matches_reference: "gem-28", "gem-28";
    warp_astron_listing_matches_reference: "warp-astron", "warp-astron";
    paramount_6term_listing_matches_reference: "paramount", "paramount-6term";
    paramount_automodel_listing_matches_reference: "paramount", "paramount-auto";
}

// Lists the residuals of a fixed model on a synthetic INDAT, with the
// reference's refraction constants, and compares the zenith distance of each
// mount reading, where the vertical terms' tan Z is taken.
fn check_synthetic_listing(data: &str, model: &str) {
    let reference = Reference::read(&format!("{data}__{model}"));
    let refraction = Refraction::new(
        reference.header_value("fixed model ", "A") * ARCSEC_TO_RAD,
        reference.header_value("fixed model ", "B") * ARCSEC_TO_RAD,
    )
    .expect("finite refraction");
    let set = observation_set(
        &format!("synthetic/{data}.dat"),
        RunRefraction::Constants(refraction),
    );
    let reduced = set.reduce().expect("reduces");
    let rows = residual_listing(
        &reduced,
        &Model::new(fitted_terms(&reference)).expect("model is valid"),
    )
    .expect("lists");
    let mut diffs = listing_diffs(&rows, &reference);
    let mut zd_work = MaxDiff::angle();
    for (obs, reference_row) in set.observations.iter().zip(&reference.rows) {
        let zd = mechanical_zenith_distance(obs.reading, set.run.latitude).expect("valid reading");
        zd_work.add(
            &reference_row[0],
            zd,
            reference.value(reference_row, "zd_work"),
        );
    }
    diffs.push(("zd_work".to_string(), zd_work));
    assert_all_within(&format!("{data} {model} listing"), &diffs);
}

#[test]
#[ignore = "reads local data under tests/data"]
fn tx10_tx_listing_matches_reference() {
    check_synthetic_listing("tx10", "tx600");
}

#[test]
#[ignore = "reads local data under tests/data"]
fn tx10_tx10_listing_matches_reference() {
    check_synthetic_listing("tx10", "tx10-600");
}
