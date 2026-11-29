// A live pointing run: observations arrive one at a time, and the model is
// refitted after each with the basic-term schedule in `ramp`.

use std::collections::BTreeSet;
use std::sync::Arc;

use celestial_core::constants::ARCSEC_TO_RAD;
use celestial_core::math::angular_separation;

use celestial_coords::eop::record::EopParameters;
use celestial_coords::eop::EopProvider;
use celestial_coords::frames::icrs::ICRSPosition;
use celestial_core::location::Location;
use celestial_time::scales::utc::UTC;

use crate::astrometry::RunRefraction;
use crate::automodel::{automodel, AutomodelOptions, AutomodelResult};
use crate::error::{Error, Result};
use crate::fit::FitOutcome;
use crate::frames::{MountReading, PierSide, VerticalAnchor};
use crate::model::Model;
use crate::observation::{split_on_reading, ObsId, Observation, ObservationSet};
use crate::pointer::Pointer;
use crate::progress::NoProgress;
use crate::run_params::{RunParams, RunWeather};

mod ramp;

use ramp::{ramp, reduced};

const CAPTION: &str = "pointing run";

// The model after a refit: `fit` is None when no observation is kept, and
// `model` is then empty. `log` holds one line per vetting decision, then
// "float ID" when vetting removed ID.
#[derive(Debug, Clone, PartialEq)]
pub struct RampFit {
    pub model: Model,
    pub fit: Option<FitOutcome>,
    pub log: Vec<String>,
}

// The result of adding an observation. `model_before` is the run's model
// as it stood before the star was added. `predicted_miss` is the angular
// distance in arcseconds between the star's observed place and where
// `model_before` says the mount reading points, or None when that model has
// no terms. A star rejected on reading is kept in the run's
// rejected observations and the model is not refitted. `both_pier_sides`
// tells whether the observations kept and not masked include readings on
// both sides of the pier.
#[derive(Debug, Clone, PartialEq)]
pub struct RampStep {
    pub id: ObsId,
    pub model_before: Model,
    pub predicted_miss: Option<f64>,
    pub rejected: bool,
    pub refit: RampFit,
    pub both_pier_sides: bool,
}

// The run's site, observations, its mask and the model fitted to the
// observations kept and not masked. `last_fit` is None while no observation
// is kept.
#[derive(Debug, Clone, PartialEq)]
pub struct PointingRun {
    site: Location,
    set: ObservationSet,
    mask: BTreeSet<ObsId>,
    model: Model,
    last_fit: Option<FitOutcome>,
}

impl PointingRun {
    // An empty run at `site` on `date` in `weather`. The run keeps this site
    // for its whole length. Its run record takes the latitude from `site`,
    // and the height too when `weather` has none. Fails with
    // Error::MissingWeather when `refraction` asks for the weather and the
    // run lacks the temperature or both pressure and height.
    pub fn new(
        site: Location,
        date: Option<(i32, u32, u32)>,
        weather: RunWeather,
        refraction: RunRefraction,
    ) -> Result<Self> {
        let run = RunParams::at_site(&site, date, weather);
        let refraction = refraction.constants(&run)?;
        Ok(Self {
            site,
            set: ObservationSet {
                caption: CAPTION.to_string(),
                options: Vec::new(),
                run,
                refraction,
                observations: Vec::new(),
                rejected: Vec::new(),
            },
            mask: BTreeSet::new(),
            model: Model::default(),
            last_fit: None,
        })
    }

    pub fn site(&self) -> &Location {
        &self.site
    }

    // An observation of the ICRS direction `star` at `utc` from the run's
    // site, made as `Observation::from_icrs` makes it. It is not added to the
    // run. `encoder_reading` must be the mount's raw reading, without any
    // pointing model's corrections.
    pub fn observation(
        &self,
        id: ObsId,
        star: &ICRSPosition,
        utc: &UTC,
        eop: Option<&EopParameters>,
        encoder_reading: MountReading,
    ) -> Result<Observation> {
        Observation::from_icrs(id, star, utc, &self.site, eop, encoder_reading)
    }

    pub fn observations(&self) -> &ObservationSet {
        &self.set
    }

    pub fn masked(&self) -> &BTreeSet<ObsId> {
        &self.mask
    }

    pub fn model(&self) -> &Model {
        &self.model
    }

    // A pointer that applies the run's current model at its site with its
    // refraction.
    pub fn pointer(&self, eop: Option<Arc<EopProvider>>) -> Pointer {
        Pointer {
            model: self.model.clone(),
            site: self.site,
            refraction: self.set.refraction,
            eop,
        }
    }

    pub fn last_fit(&self) -> Option<&FitOutcome> {
        self.last_fit.as_ref()
    }

    pub fn to_indat(&self) -> Result<String> {
        self.set.to_indat()
    }

    // Adds an observation and refits. Fails with
    // Error::DuplicateObservation when the run already has its id, or with
    // the error of a fit that fails; the run is then unchanged.
    pub fn add(&mut self, observation: Observation) -> Result<RampStep> {
        let id = observation.id;
        if self.has(id) {
            return Err(Error::DuplicateObservation(id));
        }
        let predicted_miss = self.predicted_miss(&observation)?;
        let latitude = self.set.run.latitude;
        let (kept, rejected) = split_on_reading(vec![observation], latitude, false)?;
        let mut set = self.set.clone();
        let is_rejected = kept.is_empty();
        set.observations.extend(kept);
        set.rejected.extend(rejected);
        let refit = if is_rejected {
            self.current_fit()
        } else {
            ramp(&set, &self.mask, &self.model)?
        };
        self.set = set;
        let model_before = std::mem::replace(&mut self.model, refit.model.clone());
        self.last_fit = refit.fit.clone();
        Ok(RampStep {
            id,
            model_before,
            predicted_miss,
            rejected: is_rejected,
            refit,
            both_pier_sides: self.both_pier_sides(),
        })
    }

    // Masks a kept observation and refits. Fails with
    // Error::ObservationsNotInSet when no kept observation has the id.
    pub fn mask(&mut self, id: ObsId) -> Result<RampFit> {
        let mut mask = self.mask.clone();
        mask.insert(id);
        self.refit_with_mask(id, mask)
    }

    // Unmasks a kept observation and refits.
    pub fn unmask(&mut self, id: ObsId) -> Result<RampFit> {
        let mut mask = self.mask.clone();
        mask.remove(&id);
        self.refit_with_mask(id, mask)
    }

    // Runs automodel on the observations kept and not masked, and makes its
    // model the run's. The observations it masks join the run's mask.
    pub fn automodel(&mut self, options: &AutomodelOptions) -> Result<AutomodelResult> {
        let result = automodel(&reduced(&self.set, &self.mask)?, options, &mut NoProgress)?;
        self.mask.extend(result.masked.iter().copied());
        self.model = result.fit.model.clone();
        self.last_fit = Some(result.fit.clone());
        Ok(result)
    }

    fn has(&self, id: ObsId) -> bool {
        self.set
            .observations
            .iter()
            .chain(&self.set.rejected)
            .any(|obs| obs.id == id)
    }

    fn refit_with_mask(&mut self, id: ObsId, mask: BTreeSet<ObsId>) -> Result<RampFit> {
        if !self.set.observations.iter().any(|obs| obs.id == id) {
            return Err(Error::ObservationsNotInSet { ids: vec![id] });
        }
        let refit = ramp(&self.set, &mask, &self.model)?;
        self.mask = mask;
        self.accept(&refit);
        Ok(refit)
    }

    fn accept(&mut self, refit: &RampFit) {
        self.model = refit.model.clone();
        self.last_fit = refit.fit.clone();
    }

    fn current_fit(&self) -> RampFit {
        RampFit {
            model: self.model.clone(),
            fit: self.last_fit.clone(),
            log: Vec::new(),
        }
    }

    // The miss the current model predicts for `observation`. The model is
    // evaluated at the fixed point, as `Pointer` does when it sends the mount
    // to a star, so the miss is the one pointing with this model would show.
    fn predicted_miss(&self, observation: &Observation) -> Result<Option<f64>> {
        if self.model.terms().is_empty() {
            return Ok(None);
        }
        let latitude = self.set.run.latitude;
        let star = observation.star.observed(latitude, &self.set.refraction)?;
        let sky =
            self.model
                .mount_to_sky(observation.reading, VerticalAnchor::FixedPoint, latitude)?;
        let miss = angular_separation(sky.h(), sky.d(), star.h(), star.d());
        Ok(Some(miss / ARCSEC_TO_RAD))
    }

    fn both_pier_sides(&self) -> bool {
        let sides: Vec<PierSide> = self
            .set
            .observations
            .iter()
            .filter(|obs| !self.mask.contains(&obs.id))
            .map(|obs| obs.reading.pier_side())
            .collect();
        sides.contains(&PierSide::Normal) && sides.contains(&PierSide::BeyondPole)
    }
}

#[cfg(test)]
mod tests {
    use super::ramp::{ramp_terms, starting_terms};
    use super::*;
    use crate::astrometry::{Refraction, RefractionModelKind};
    use crate::fit::CONVERGED;
    use crate::frames::ApparentPlace;
    use crate::polar_alignment::{Adjustment, PolarAlignment};
    use celestial_core::constants::{DEG_TO_RAD, TWOPI};

    const LATITUDE_DEG: f64 = 39.0;

    fn site() -> Location {
        Location::new(LATITUDE_DEG * DEG_TO_RAD, -105.0 * DEG_TO_RAD, 1000.0).unwrap()
    }

    const DATE: Option<(i32, u32, u32)> = Some((2026, 11, 25));

    fn weather() -> RunWeather {
        RunWeather {
            temperature_c: Some(10.0),
            pressure_hpa: Some(900.0),
            ..RunWeather::default()
        }
    }

    fn run_params() -> RunParams {
        RunParams::at_site(&site(), DATE, weather())
    }

    fn new_run() -> PointingRun {
        PointingRun::new(
            site(),
            DATE,
            weather(),
            RunRefraction::FromWeather(RefractionModelKind::Ciddor),
        )
        .unwrap()
    }

    // IH 300", ID -200", NP 50", CH 100", ME -80", MA 120", in the
    // schedule's chain order.
    fn injected() -> Model {
        let mut terms = crate::model::model_from_names(&["IH", "ID", "NP", "CH", "ME", "MA"]);
        for (term, value) in terms
            .iter_mut()
            .zip([300.0, -200.0, 50.0, 100.0, -80.0, 120.0])
        {
            term.value = value;
        }
        Model::new(terms).unwrap()
    }

    // Twelve stars as (hour angle h, declination deg, pier side), all above
    // 25 deg elevation at latitude 39 deg, alternating sides of the meridian.
    const STARS: [(f64, f64, PierSide); 12] = [
        (-2.0, 20.0, PierSide::BeyondPole),
        (1.5, 45.0, PierSide::Normal),
        (-0.5, -10.0, PierSide::BeyondPole),
        (3.0, 60.0, PierSide::Normal),
        (-4.0, 75.0, PierSide::BeyondPole),
        (0.7, 5.0, PierSide::Normal),
        (-1.2, 50.0, PierSide::BeyondPole),
        (2.5, 30.0, PierSide::Normal),
        (-3.0, 40.0, PierSide::BeyondPole),
        (4.5, 80.0, PierSide::Normal),
        (-0.2, 70.0, PierSide::BeyondPole),
        (1.0, -20.0, PierSide::Normal),
    ];

    // Observation `index` of STARS, read by a mount whose errors are `model`.
    fn synthetic(index: usize, model: &Model) -> Observation {
        let (hours, dec, side) = STARS[index];
        let run = run_params();
        let refraction = Refraction::from_run(&run, RefractionModelKind::Ciddor)
            .unwrap()
            .unwrap();
        let star = ApparentPlace::new(hours * 15.0 * DEG_TO_RAD, dec * DEG_TO_RAD).unwrap();
        let observed = star.observed(run.latitude, &refraction).unwrap();
        let reading = model.sky_to_mount(observed, side, run.latitude).unwrap();
        Observation {
            id: ObsId(index + 1),
            star,
            reading,
            local_angle: 0.0,
            aux: Vec::new(),
        }
    }

    fn names(model: &Model) -> Vec<&str> {
        model.terms().iter().map(|t| t.name.as_str()).collect()
    }

    #[test]
    fn schedule_grows_with_the_stars_kept() {
        assert_eq!(ramp_terms(0), [""; 0]);
        assert_eq!(ramp_terms(1), ["IH", "ID"]);
        assert_eq!(ramp_terms(2), ["IH", "ID"]);
        assert_eq!(ramp_terms(3), ["IH", "ID", "CH"]);
        assert_eq!(ramp_terms(4), ["IH", "ID", "CH", "ME", "MA"]);
        assert_eq!(ramp_terms(5), ["IH", "ID", "CH", "ME", "MA"]);
        assert_eq!(ramp_terms(6), ["IH", "ID", "NP", "CH", "ME", "MA"]);
        assert_eq!(ramp_terms(10), ["IH", "ID", "NP", "CH", "ME", "MA"]);
    }

    #[test]
    // Each step's model holds the scheduled terms, less those its log
    // says vetting removed.
    fn each_step_tries_the_scheduled_terms() {
        let model = injected();
        let mut run = new_run();
        for index in 0..10 {
            let step = run.add(synthetic(index, &model)).unwrap();
            let removed = |name: &&str| {
                let prefix = format!("remove {name} ");
                step.refit.log.iter().any(|line| line.starts_with(&prefix))
            };
            let expected: Vec<&str> = ramp_terms(index + 1)
                .iter()
                .filter(|name| !removed(name))
                .copied()
                .collect();
            assert_eq!(names(run.model()), expected, "star {}", index + 1);
        }
    }

    #[test]
    fn first_step_has_no_predicted_miss_and_later_steps_do() {
        let model = injected();
        let mut run = new_run();
        let first = run.add(synthetic(0, &model)).unwrap();
        assert_eq!(first.predicted_miss, None);
        assert!(!first.rejected);
        assert!(!first.both_pier_sides);
        let fit = first.refit.fit.as_ref().unwrap();
        assert_eq!(fit.psd, f64::INFINITY);
        assert_eq!(&first.refit.model, run.model());
        let second = run.add(synthetic(1, &model)).unwrap();
        assert!(second.predicted_miss.unwrap() > 0.0);
        assert!(second.both_pier_sides);
    }

    // Each step reports the model it predicted with: the one the step
    // before left.
    #[test]
    fn each_step_reports_the_model_before_it() {
        let model = injected();
        let mut run = new_run();
        let first = run.add(synthetic(0, &model)).unwrap();
        assert_eq!(first.model_before, Model::default());
        let mut previous = run.model().clone();
        for index in 1..8 {
            let step = run.add(synthetic(index, &model)).unwrap();
            assert_eq!(step.model_before, previous, "star {}", index + 1);
            assert_eq!(&step.refit.model, run.model());
            previous = run.model().clone();
        }
    }

    #[test]
    fn pointer_applies_the_current_model_at_the_site() {
        let model = injected();
        let mut run = new_run();
        for index in 0..8 {
            run.add(synthetic(index, &model)).unwrap();
        }
        let pointer = run.pointer(None);
        assert_eq!(&pointer.model, run.model());
        assert_eq!(pointer.site, site());
        assert_eq!(pointer.refraction, run.observations().refraction);
        assert!(pointer.eop.is_none());
    }

    // With no noise the run recovers the injected model once the six-term
    // schedule has enough stars.
    #[test]
    fn noiseless_run_recovers_the_injected_model() {
        let model = injected();
        let mut run = new_run();
        for index in 0..STARS.len() {
            run.add(synthetic(index, &model)).unwrap();
        }
        let mut largest = 0.0_f64;
        for (fitted, truth) in run.model().terms().iter().zip(model.terms()) {
            assert_eq!(fitted.name, truth.name);
            assert!(!fitted.fixed, "{}", fitted.name);
            largest = largest.max(libm::fabs(fitted.value - truth.value));
        }
        eprintln!("largest coefficient error {largest:e} arcsec");
        assert!(largest * ARCSEC_TO_RAD <= CONVERGED, "{largest} arcsec");

        let fit = run.last_fit().unwrap();
        let alignment =
            PolarAlignment::from_fit(fit, &run_params(), RefractionModelKind::Ciddor).unwrap();
        let term =
            |name: &str| fit.model.terms()[fit.model.position(name).unwrap().unwrap()].clone();
        let (me, ma) = (term("ME"), term("MA"));
        let cos = libm::cos(LATITUDE_DEG * DEG_TO_RAD);
        assert_eq!(
            alignment.raise_polar_axis,
            Some(Adjustment {
                arcsec: me.value - alignment.me_target,
                sigma: me.sigma.unwrap()
            })
        );
        assert_eq!(
            alignment.rotate_anticlockwise,
            Some(Adjustment {
                arcsec: ma.value / cos,
                sigma: ma.sigma.unwrap() / cos
            })
        );
        eprintln!(
            "raise {:?} (injected {}), rotate {:?} (injected {})",
            alignment.raise_polar_axis,
            -80.0 - alignment.me_target,
            alignment.rotate_anticlockwise,
            120.0 / cos
        );
    }

    // Gaussian reading errors with a 5" standard deviation, from a fixed-seed
    // xorshift generator and the Box-Muller transform, so the noisy run is
    // deterministic and its errors are not tied to the stars' pier sides.
    fn gaussian_noise_arcsec(count: usize) -> Vec<f64> {
        let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut uniform = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            ((state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        };
        (0..count)
            .map(|_| {
                let (u1, u2) = (uniform(), uniform());
                5.0 * libm::sqrt(-2.0 * libm::log(u1)) * libm::cos(TWOPI * u2)
            })
            .collect()
    }

    // A fit to noisy readings recovers each injected coefficient, and the
    // polar alignment, within three of its own sigmas.
    #[test]
    fn noisy_run_recovers_the_injected_model_within_its_sigmas() {
        let model = injected();
        let mut run = new_run();
        let noise = gaussian_noise_arcsec(2 * STARS.len());
        for index in 0..STARS.len() {
            run.add(noisy(index, &model, &noise)).unwrap();
        }
        let fit = run.last_fit().unwrap();
        for (fitted, truth) in fit.model.terms().iter().zip(model.terms()) {
            assert_eq!(fitted.name, truth.name);
            let sigma = fitted
                .sigma
                .unwrap_or_else(|| panic!("{} is fitted", fitted.name));
            let error = fitted.value - truth.value;
            eprintln!("{} error {error:+.3} sigma {sigma:.3}", fitted.name);
            assert!(libm::fabs(error) <= 3.0 * sigma, "{}", fitted.name);
        }

        let alignment =
            PolarAlignment::from_fit(fit, &run_params(), RefractionModelKind::Ciddor).unwrap();
        let cos = libm::cos(LATITUDE_DEG * DEG_TO_RAD);
        for (adjustment, injected) in [
            (alignment.raise_polar_axis, -80.0 - alignment.me_target),
            (alignment.rotate_anticlockwise, 120.0 / cos),
        ] {
            let adjustment = adjustment.unwrap();
            eprintln!("adjustment {adjustment:?}, injected {injected}");
            assert!(libm::fabs(adjustment.arcsec - injected) <= 3.0 * adjustment.sigma);
        }
    }

    // Observation `index` of STARS for `model`, with the reading moved by
    // the noise pair `index` of gaussian_noise_arcsec.
    fn noisy(index: usize, model: &Model, noise: &[f64]) -> Observation {
        let (dh, dd) = (noise[2 * index], noise[2 * index + 1]);
        let mut obs = synthetic(index, model);
        obs.reading = MountReading::new(
            obs.reading.h() + dh * ARCSEC_TO_RAD,
            obs.reading.d() + dd * ARCSEC_TO_RAD,
        )
        .unwrap();
        obs
    }

    // The injected model with the terms not in `names` set to zero.
    fn injected_only(names: &[&str]) -> Model {
        let mut terms = injected().into_terms();
        for term in terms
            .iter_mut()
            .filter(|t| !names.contains(&t.name.as_str()))
        {
            term.value = 0.0;
        }
        Model::new(terms).unwrap()
    }

    // At 3 to 5 stars there are no more stars than terms, so the PSD is
    // undefined and vetting keeps every term above 2 sigma. Each step's
    // stars come from a model made of the schedule's terms only.
    #[test]
    fn undefined_psd_keeps_strong_terms() {
        let noise = gaussian_noise_arcsec(2 * STARS.len());
        for kept in 3..=5 {
            let model = injected_only(ramp_terms(kept));
            let mut run = new_run();
            let mut step = None;
            for index in 0..kept {
                step = Some(run.add(noisy(index, &model, &noise)).unwrap());
            }
            let log = step.unwrap().refit.log;
            assert!(log.is_empty(), "{kept} stars: {log:?}");
            assert_eq!(names(run.model()), ramp_terms(kept), "{kept} stars");
            let fit = run.last_fit().unwrap();
            assert_eq!(fit.psd, f64::INFINITY, "{kept} stars");
            for term in fit.model.terms() {
                let strength = libm::fabs(term.value) / term.sigma.unwrap();
                assert!(strength > 2.0, "{kept} stars: {} {strength}", term.name);
            }
        }
    }

    // With NP injected as zero and a defined PSD, vetting removes NP from
    // the model; it is not left fixed at zero.
    #[test]
    fn defined_psd_removes_a_weak_term() {
        let mut terms = injected().into_terms();
        terms[2].value = 0.0;
        let model = Model::new(terms).unwrap();
        let noise = gaussian_noise_arcsec(2 * STARS.len());
        let mut run = new_run();
        let mut step = None;
        for index in 0..8 {
            step = Some(run.add(noisy(index, &model, &noise)).unwrap());
        }
        let step = step.unwrap();
        assert_eq!(names(run.model()), ["IH", "ID", "CH", "ME", "MA"]);
        assert!(run.model().terms().iter().all(|t| !t.fixed));
        assert!(run.last_fit().unwrap().psd.is_finite());
        assert_eq!(step.refit.log, ["remove NP (0.1 sigma); psd 9.859"]);
    }

    // With ID injected as zero, vetting removes it and it is fitted again,
    // from zero and in its place, for the last fit.
    #[test]
    fn vetting_may_drop_id_and_id_floats_again() {
        let mut terms = injected().into_terms();
        terms[1].value = 0.0;
        let model = Model::new(terms).unwrap();
        let mut run = new_run();
        for index in 0..3 {
            let step = run.add(synthetic(index, &model)).unwrap();
            if index < 2 {
                assert!(step.refit.log.is_empty());
            }
        }
        let step = run.add(synthetic(3, &model)).unwrap();
        let log = &step.refit.log;
        assert_eq!(
            log.first().map(String::as_str),
            Some("remove ID (1.1 sigma); psd inf")
        );
        assert_eq!(log.last().map(String::as_str), Some("float ID"));
        assert_eq!(names(run.model()), ramp_terms(4));
        let id = &run.model().terms()[1];
        assert_eq!(id.name, "ID");
        assert!(!id.fixed);
        assert!(id.sigma.is_some());
    }

    // The terms of the previous step start from their fitted values: a
    // second refit of the same stars starts at the optimum and returns it.
    #[test]
    fn starting_values_carry_over() {
        let model = injected();
        let mut run = new_run();
        for index in 0..8 {
            run.add(synthetic(index, &model)).unwrap();
        }
        let previous = run.model().clone();
        let start = starting_terms(&previous, ramp_terms(8)).unwrap();
        for (started, fitted) in start.iter().zip(previous.terms()) {
            assert_eq!(started.value, fitted.value);
            assert!(!started.fixed);
        }
        let mut terms = previous.into_terms();
        terms[2].fixed = true;
        terms[2].value = 0.0;
        let with_fixed = Model::new(terms).unwrap();
        let start = starting_terms(&with_fixed, ramp_terms(8)).unwrap();
        assert_eq!((start[2].value, start[2].fixed), (0.0, false));
        let start = starting_terms(&Model::default(), ramp_terms(3)).unwrap();
        assert!(start.iter().all(|t| t.value == 0.0 && !t.fixed));
    }

    #[test]
    fn masking_and_unmasking_refit() {
        let model = injected();
        let mut run = new_run();
        for index in 0..8 {
            run.add(synthetic(index, &model)).unwrap();
        }
        let masked = run.mask(ObsId(8)).unwrap();
        assert_eq!(run.masked().iter().copied().collect::<Vec<_>>(), [ObsId(8)]);
        let fit = masked.fit.as_ref().unwrap();
        assert_eq!(fit.residual_x.len(), 7);
        assert_eq!(run.last_fit(), Some(fit));
        let unmasked = run.unmask(ObsId(8)).unwrap();
        assert!(run.masked().is_empty());
        assert_eq!(unmasked.fit.unwrap().residual_x.len(), 8);
        assert!(matches!(
            run.mask(ObsId(99)),
            Err(Error::ObservationsNotInSet { ids }) if ids == [ObsId(99)]
        ));
    }

    // Masking down to three stars tries IH ID CH again.
    #[test]
    fn masking_follows_the_schedule() {
        let model = injected_only(ramp_terms(3));
        let mut run = new_run();
        for index in 0..6 {
            run.add(synthetic(index, &model)).unwrap();
        }
        for id in 4..=6 {
            run.mask(ObsId(id)).unwrap();
        }
        assert_eq!(names(run.model()), ["IH", "ID", "CH"]);
        for id in 1..=3 {
            run.mask(ObsId(id)).unwrap();
        }
        assert!(run.model().terms().is_empty());
        assert_eq!(run.last_fit(), None);
    }

    #[test]
    fn rejects_a_duplicate_id_and_leaves_the_run_unchanged() {
        let model = injected();
        let mut run = new_run();
        run.add(synthetic(0, &model)).unwrap();
        let before = run.clone();
        let mut again = synthetic(1, &model);
        again.id = ObsId(1);
        assert!(matches!(
            run.add(again),
            Err(Error::DuplicateObservation(ObsId(1)))
        ));
        assert_eq!(run, before);
    }

    // A star 6 deg above the horizon is rejected on reading: it is kept with
    // the rejected observations and the model is not refitted.
    #[test]
    fn a_star_rejected_on_reading_is_kept_but_not_fitted() {
        let model = injected();
        let mut run = new_run();
        for index in 0..3 {
            run.add(synthetic(index, &model)).unwrap();
        }
        let before = run.model().clone();
        let star = ApparentPlace::new(0.0, -45.0 * DEG_TO_RAD).unwrap();
        let low = Observation {
            id: ObsId(40),
            star,
            reading: MountReading::new(0.0, -45.0 * DEG_TO_RAD).unwrap(),
            local_angle: 0.0,
            aux: Vec::new(),
        };
        let step = run.add(low).unwrap();
        assert!(step.rejected);
        assert!(step.predicted_miss.is_some());
        assert!(step.refit.log.is_empty());
        assert_eq!(step.refit.model, before);
        assert_eq!(run.model(), &before);
        assert_eq!(run.observations().observations.len(), 3);
        assert_eq!(run.observations().rejected[0].id, ObsId(40));
        assert!(run.to_indat().unwrap().lines().count() > 4);
    }

    #[test]
    fn new_needs_weather_for_weather_refraction() {
        let no_temperature = RunWeather {
            temperature_c: None,
            ..weather()
        };
        let kind = RunRefraction::FromWeather(RefractionModelKind::HohenkerkSinclair);
        assert!(matches!(
            PointingRun::new(site(), DATE, no_temperature.clone(), kind),
            Err(Error::MissingWeather { missing }) if missing == "a temperature"
        ));
        let constants = RunRefraction::Constants(Refraction::new(0.0, 0.0).unwrap());
        assert!(PointingRun::new(site(), DATE, no_temperature, constants).is_ok());
    }

    // The run record takes the latitude and the height from the site, but
    // keeps a height the weather gives, and takes no height without a
    // temperature.
    #[test]
    fn the_run_record_comes_from_the_site() {
        let run = new_run();
        let record = &run.observations().run;
        assert_eq!(record.latitude, site().latitude());
        assert_eq!(record.weather.height_m, Some(1000.0));
        assert_eq!(record.weather.pressure_hpa, Some(900.0));
        assert_eq!(record.date, DATE);
        assert_eq!(run.site(), &site());
        let given = RunWeather {
            height_m: Some(1234.5),
            ..weather()
        };
        let kind = RunRefraction::FromWeather(RefractionModelKind::Ciddor);
        let run = PointingRun::new(site(), DATE, given, kind).unwrap();
        assert_eq!(run.observations().run.weather.height_m, Some(1234.5));
        let none = RunRefraction::Constants(Refraction::new(0.0, 0.0).unwrap());
        let run = PointingRun::new(site(), DATE, RunWeather::default(), none).unwrap();
        assert_eq!(run.observations().run.weather.height_m, None);
        assert!(run.to_indat().is_ok());
    }

    #[test]
    fn observation_is_made_at_the_run_site() {
        use celestial_core::angle::Angle;
        use celestial_time::scales::utc::utc_from_calendar;
        let run = new_run();
        let utc = utc_from_calendar(2026, 11, 25, 4, 17, 31.25).unwrap();
        let star = ICRSPosition::new(Angle::from_hours(3.0), Angle::from_degrees(50.0)).unwrap();
        let reading = MountReading::new(0.5, 0.8).unwrap();
        let obs = run
            .observation(ObsId(3), &star, &utc, None, reading)
            .unwrap();
        let expected = Observation::from_icrs(ObsId(3), &star, &utc, &site(), None, reading);
        assert_eq!(obs, expected.unwrap());
        assert!(run.observations().observations.is_empty());
    }

    #[test]
    fn automodel_after_a_run_replaces_the_model() {
        let model = injected();
        let mut run = new_run();
        for index in 0..STARS.len() {
            run.add(synthetic(index, &model)).unwrap();
        }
        let ramp_model = run.model().clone();
        let result = run.automodel(&AutomodelOptions::default()).unwrap();
        assert_eq!(run.model(), &result.fit.model);
        assert_eq!(run.last_fit(), Some(&result.fit));
        assert_ne!(run.model(), &ramp_model);
        assert_eq!(names(run.model())[..2], ["IH", "ID"]);
    }
}
