use celestial_pointing::astrometry::{Refraction, RunRefraction};
use celestial_pointing::observation::star_elevation;
use celestial_pointing::test_support::read_indat;

use crate::common::{assert_all_within, data_path, MaxDiff, Reference};
use crate::listing::observation_set;

// Compares the stars kept on reading, their numbers after rejection, and their
// unrefracted elevations and declinations with the reference.
fn check_reading(name: &str) {
    let reference = Reference::read(&format!("{name}__reading"));
    let file = format!("synthetic/{name}.dat");
    let data = read_indat(&data_path(&file)).expect("INDAT parses");
    let observations = data.observations;
    let latitude = data.latitude;
    let refraction = Refraction::new(0.0, 0.0).expect("finite refraction");
    let reduced = observation_set(&file, RunRefraction::Constants(refraction))
        .reduce()
        .expect("reduces");
    assert_eq!(observations.len(), reference.rows.len());
    let mut elevation = MaxDiff::angle();
    let mut declination = MaxDiff::angle();
    let mut expected_rejected = Vec::new();
    let mut expected_numbers = Vec::new();
    for (obs, row) in observations.iter().zip(&reference.rows) {
        let number = reference.value(row, "indat_number") as usize;
        assert_eq!(obs.id.0, number);
        let ours = star_elevation(&obs.star, latitude).expect("elevation");
        elevation.add(
            &format!("row {number}"),
            ours,
            reference.value(row, "el_rad"),
        );
        declination.add(
            &format!("row {number}"),
            obs.star.d(),
            reference.value(row, "dec_rad"),
        );
        match row[reference.column("kept")].as_str() {
            "1" => {
                let listing = row[reference.column("listing_number")].parse::<usize>();
                expected_numbers.push((listing.expect("listing number"), number));
            }
            _ => expected_rejected.push(number),
        }
    }
    // The set is not masked, so each observation's number is its position.
    let numbers: Vec<(usize, usize)> = reduced
        .ids()
        .iter()
        .enumerate()
        .map(|(index, id)| (index + 1, id.0))
        .collect();
    let rejected: Vec<usize> = reduced.rejected().iter().map(|id| id.0).collect();
    assert_eq!(rejected, expected_rejected, "{name} rejected rows");
    assert_eq!(numbers, expected_numbers, "{name} kept rows");
    assert_all_within(
        &format!("{name} reading"),
        &[("el_rad", elevation), ("dec_rad", declination)],
    );
}

macro_rules! reading_tests {
    ($($test:ident: $name:expr;)*) => {$(
        #[test]
        #[ignore = "reads local data under tests/data"]
        fn $test() {
            check_reading($name);
        }
    )*};
}

reading_tests! {
    edge_reading_matches_reference: "edge";
    edge_low_reading_matches_reference: "edge-low";
    edge_allsky_reading_matches_reference: "edge-allsky";
    zenith_reading_matches_reference: "zenith";
    pole_reading_matches_reference: "pole";
    pole_edge_reading_matches_reference: "pole-edge";
    edge_mount_reading_matches_reference: "edge-mount";
    tx_low_reading_matches_reference: "tx-low";
}
