use celestial_core::constants::TWOPI;
use celestial_pointing::astrometry::{RefractionModelKind, RunRefraction};
use celestial_pointing::fit::{fit, FitOptions};
use celestial_pointing::model::{model_from_names, Model};
use celestial_pointing::observation::{Observation, ObservationSet};

use crate::listing::observation_set;

const BASIC_TERMS: [&str; 6] = ["IH", "ID", "NP", "CH", "ME", "MA"];

fn cgxl_written_and_read() -> (ObservationSet, ObservationSet) {
    let ciddor = RunRefraction::FromWeather(RefractionModelKind::Ciddor);
    let original = observation_set("cgx-l-data.dat", ciddor);
    let text = original.to_indat().expect("writes");
    let read = ObservationSet::from_indat(&text, ciddor).expect("reads back");
    (original, read)
}

fn all(set: &ObservationSet) -> Vec<&Observation> {
    let mut all: Vec<&Observation> = set.observations.iter().chain(&set.rejected).collect();
    all.sort_by_key(|obs| obs.id);
    all
}

fn six_term_fit(set: &ObservationSet) -> Model {
    let reduced = set.reduce().expect("reduces");
    let start = Model::new(model_from_names(&BASIC_TERMS)).expect("valid model");
    fit(&reduced, &start, &FitOptions::default())
        .expect("fit converges")
        .model
}

// cgx-l was printed with the writer's precision, so reading back what the
// writer prints gives the same values and the same 6-term fit.
#[test]
#[ignore = "reads local data under tests/data"]
fn cgxl_written_and_read_back_fits_the_same() {
    let (original, read) = cgxl_written_and_read();
    assert_eq!(read.run, original.run);
    assert_eq!(read.rejected.len(), original.rejected.len());
    let wrapped = |a: f64| libm::fabs(libm::remainder(a, TWOPI));
    let mut largest = [0.0_f64; 5];
    for (a, b) in all(&original).into_iter().zip(all(&read)) {
        let differences = [
            wrapped(a.star.h() - b.star.h()),
            libm::fabs(a.star.d() - b.star.d()),
            wrapped(a.reading.h() - b.reading.h()),
            libm::fabs(a.reading.d() - b.reading.d()),
            wrapped(a.local_angle - b.local_angle),
        ];
        for (l, d) in largest.iter_mut().zip(differences) {
            *l = l.max(d);
        }
    }
    eprintln!("largest differences (rad): star h, star d, mount h, mount d, angle: {largest:?}");
    let before = six_term_fit(&original);
    let after = six_term_fit(&read);
    for (a, b) in before.terms().iter().zip(after.terms()) {
        eprintln!(
            "{} {} {} diff {:e}",
            a.name,
            a.value,
            b.value,
            b.value - a.value
        );
    }
    assert_eq!(after, before);
    assert_eq!(read, original);
}
