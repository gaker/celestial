use crate::common::{assert_all_within, data_path, number, MaxDiff, Reference};
use celestial_pointing::test_support::read_indat;

fn check_dataset(dataset: &str, file: &str) {
    let data = read_indat(&data_path(file)).expect("INDAT file parses");
    let reference = Reference::read(&format!("{dataset}__indat"));
    assert_eq!(data.records.len(), reference.rows.len());
    let names = ["star_ra", "star_dec", "tel_ra", "tel_dec", "sidereal_time"];
    let mut diffs: Vec<(&str, MaxDiff)> = names.iter().map(|n| (*n, MaxDiff::angle())).collect();
    for (obs, row) in data.records.iter().zip(&reference.rows) {
        assert_eq!(obs.seq.to_string(), row[0]);
        let ours = [
            obs.star_ra,
            obs.star_dec,
            obs.tel_ra,
            obs.tel_dec,
            obs.sidereal_time,
        ];
        for (k, (_, diff)) in diffs.iter_mut().enumerate() {
            diff.add(&row[0], ours[k], number(&row[reference.column(names[k])]));
        }
    }
    let mut latitude = MaxDiff::exact();
    latitude.add("run", data.latitude, run_latitude(&reference));
    diffs.push(("latitude", latitude));
    assert_all_within(&format!("{dataset} indat"), &diffs);
}

fn run_latitude(reference: &Reference) -> f64 {
    let line = reference
        .header
        .iter()
        .find(|l| l.starts_with("run "))
        .expect("run header");
    let start = line.find("latitude=").expect("latitude field") + "latitude=".len();
    let end = start + line[start..].find(',').expect("comma after latitude");
    number(&line[start..end])
}

#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_indat_matches_reference() {
    check_dataset("cgxl", "cgx-l-data.dat");
}

#[test]
#[ignore = "reads local data under tests/data"]
fn paramount_indat_matches_reference() {
    check_dataset("paramount", "paramount.dat");
}
