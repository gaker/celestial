use celestial_core::constants::ARCSEC_TO_RAD;
use celestial_core::location::Location;
use celestial_pointing::astrometry::{Refraction, RunRefraction};
use celestial_pointing::fit::{fit, FitOptions};
use celestial_pointing::model::{model_from_names, Model};
use celestial_pointing::observation::{Observation, ObservationSet};
use celestial_pointing::pointing_run::PointingRun;

use crate::common::{assert_all_within, data_path, MaxDiff, FIT_COEFFICIENT_TOLERANCE};

fn median(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    let n = values.len();
    if n % 2 == 1 {
        values[n / 2]
    } else {
        0.5 * (values[n / 2 - 1] + values[n / 2])
    }
}

// Replays a run in file order through a live run, with the refraction
// constants of the reference automodel files, and compares the final model
// with a batch fit of the same terms, started from zero. The predicted misses are printed by thirds of the run;
// they are not checked.
fn replay(label: &str, file: &str, a_arcsec: f64, b_arcsec: f64) {
    let refraction = Refraction::new(a_arcsec * ARCSEC_TO_RAD, b_arcsec * ARCSEC_TO_RAD)
        .expect("constants are finite");
    let set = ObservationSet::read_indat(&data_path(file), RunRefraction::Constants(refraction))
        .unwrap_or_else(|e| panic!("{file} reads: {e:?}"));
    let mut file_order: Vec<&Observation> = set.observations.iter().chain(&set.rejected).collect();
    file_order.sort_by_key(|obs| obs.id);

    // The file gives only the latitude; the observations are already
    // reduced to hour angles, so the longitude does not enter.
    let site = Location::new(set.run.latitude, 0.0, 0.0).expect("valid latitude");
    let mut run = PointingRun::new(
        site,
        set.run.date,
        set.run.weather.clone(),
        RunRefraction::Constants(refraction),
    )
    .expect("run starts");
    assert_eq!(run.observations().run, set.run);
    let mut misses = Vec::new();
    for obs in file_order {
        let step = run
            .add(obs.clone())
            .unwrap_or_else(|e| panic!("step {}: {e:?}; model {:?}", obs.id, run.model().terms()));
        if let (Some(miss), false) = (step.predicted_miss, step.rejected) {
            misses.push(miss);
        }
    }
    let third = misses.len() / 3;
    for (name, part) in [
        ("first", &misses[..third]),
        ("middle", &misses[third..misses.len() - third]),
        ("last", &misses[misses.len() - third..]),
    ] {
        let mut part = part.to_vec();
        println!(
            "{label} replay: median predicted miss, {name} third ({} stars): {:.3} arcsec",
            part.len(),
            median(&mut part)
        );
    }

    let ramp = run.last_fit().expect("the run has a fit");
    let names: Vec<&str> = ramp.model.terms().iter().map(|t| t.name.as_str()).collect();
    let mut start_terms = model_from_names(&names);
    for (term, like) in start_terms.iter_mut().zip(ramp.model.terms()) {
        term.fixed = like.fixed;
    }
    let start = Model::new(start_terms).expect("batch model is valid");
    let reduced = set.reduce().expect("the run reduces");
    let batch = fit(&reduced, &start, &FitOptions::default()).expect("batch fit converges");
    assert_eq!(ramp.residual_x.len(), reduced.len());
    let mut value = MaxDiff::within(FIT_COEFFICIENT_TOLERANCE);
    for (ours, batch) in ramp.model.terms().iter().zip(batch.model.terms()) {
        assert_eq!(ours.name, batch.name);
        assert_eq!(ours.fixed, batch.fixed, "{}", ours.name);
        println!(
            "{label} replay: {}{} ramp {:.6} batch {:.6} diff {:e}",
            if ours.fixed { "=" } else { "" },
            ours.name,
            ours.value,
            batch.value,
            ours.value - batch.value
        );
        value.add(&ours.name, ours.value, batch.value);
    }
    let mut psd = MaxDiff::within(FIT_COEFFICIENT_TOLERANCE);
    psd.add("psd", ramp.psd, batch.psd);
    assert_all_within(
        &format!("{label} replay vs batch fit"),
        &[("value", value), ("psd", psd)],
    );
}

#[test]
#[ignore]
fn cgxl_replay_ends_at_the_batch_fit() {
    replay(
        "cgx-l",
        "cgx-l-data.dat",
        52.838287207863694,
        -0.06347113852067496,
    );
}

#[test]
#[ignore]
fn paramount_replay_ends_at_the_batch_fit() {
    replay(
        "paramount",
        "paramount.dat",
        42.09996084436035,
        -0.0498533692056003,
    );
}

#[test]
#[ignore]
fn warp_replay_ends_at_the_batch_fit() {
    replay(
        "warp",
        "warp-astron.dat",
        52.82068691795071,
        -0.06431196965178418,
    );
}
