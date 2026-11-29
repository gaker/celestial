use std::collections::BTreeSet;

use crate::astrometry::{Refraction, RefractionModelKind};
use crate::automodel::AutomodelResult;
use crate::error::{Error, Result};
use crate::fit::FitOutcome;
use crate::indat::IndatData;
use crate::model::{Model, ModelTerm};
use crate::observation::{ObsId, Observation, ObservationSet, ReducedSet};
use crate::run_params::RunParams;

// The observations INDAT read. `observations` holds those kept on reading,
// in file order, and `rejected` the others.
#[derive(Debug, Clone)]
pub(crate) struct Run {
    pub(crate) caption: String,
    pub(crate) options: Vec<String>,
    pub(crate) weather: RunParams,
    pub(crate) observations: Vec<Observation>,
    pub(crate) rejected: Vec<Observation>,
}

impl Run {
    pub(crate) fn from_indat(data: IndatData) -> Result<Self> {
        let (observations, rejected) = data.split_on_reading()?;
        Ok(Self {
            caption: data.caption,
            options: data.options,
            weather: data.run,
            observations,
            rejected,
        })
    }

    // The highest observation id, kept or rejected, or 0 without any.
    fn last_id(&self) -> usize {
        self.observations
            .iter()
            .chain(&self.rejected)
            .map(|obs| obs.id.0)
            .max()
            .unwrap_or(0)
    }

    // The run with every observation id raised by `offset`.
    fn renumbered(mut self, offset: usize) -> Self {
        for obs in self.observations.iter_mut().chain(&mut self.rejected) {
            obs.id = ObsId(obs.id.0 + offset);
        }
        self
    }
}

// The state the commands read and change. `mask` holds the ids of the masked
// observations. `last_fit` is cleared whenever the observations, mask,
// refraction or terms change, so it always belongs to the current state.
// `explicit_refraction` holds the constants REFRACT set; without them, A and
// B are computed from the INDAT weather with `refraction_model` each time
// they are needed, so they always belong to the current observations and
// model. With `append` armed, the next INDAT appends to the observations
// instead of replacing them.
#[derive(Debug, Clone, Default)]
pub struct Session {
    pub(crate) run: Option<Run>,
    pub(crate) append: bool,
    pub(crate) model: Model,
    pub(crate) mask: BTreeSet<ObsId>,
    pub(crate) explicit_refraction: Option<Refraction>,
    pub(crate) refraction_model: RefractionModelKind,
    pub(crate) last_fit: Option<FitOutcome>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RefractionSource {
    Refract,
    Weather(RefractionModelKind),
}

impl std::fmt::Display for RefractionSource {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Refract => write!(f, "REFRACT"),
            Self::Weather(model) => write!(f, "INDAT weather, {} model", model.keyword()),
        }
    }
}

// The refraction constants in use and where they came from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SessionRefraction {
    pub constants: Refraction,
    pub source: RefractionSource,
}

impl Session {
    // The INDAT caption, when observations are loaded.
    pub fn caption(&self) -> Option<&str> {
        self.run.as_ref().map(|run| run.caption.as_str())
    }

    // The observations kept on reading, in file order.
    pub fn observations(&self) -> Option<&[Observation]> {
        self.run.as_ref().map(|run| run.observations.as_slice())
    }

    pub(crate) fn model(&self) -> &Model {
        &self.model
    }

    pub fn terms(&self) -> &[ModelTerm] {
        self.model.terms()
    }

    pub fn mask(&self) -> &BTreeSet<ObsId> {
        &self.mask
    }

    // REFRACT's constants if set, otherwise those of the INDAT weather. None
    // when neither exists; an error when the weather cannot be used.
    pub fn refraction(&self) -> Result<Option<SessionRefraction>> {
        if let Some(constants) = self.explicit_refraction {
            return Ok(Some(SessionRefraction {
                constants,
                source: RefractionSource::Refract,
            }));
        }
        let Some(run) = &self.run else {
            return Ok(None);
        };
        let model = self.refraction_model;
        Ok(
            Refraction::from_run(&run.weather, model)?.map(|constants| SessionRefraction {
                constants,
                source: RefractionSource::Weather(model),
            }),
        )
    }

    pub(crate) fn refraction_model(&self) -> RefractionModelKind {
        self.refraction_model
    }

    pub fn last_fit(&self) -> Option<&FitOutcome> {
        self.last_fit.as_ref()
    }

    // Whether the next INDAT appends to the observations.
    pub(crate) fn append_armed(&self) -> bool {
        self.append
    }

    pub(crate) fn require_run(&self) -> Result<&Run> {
        self.run.as_ref().ok_or(Error::NoObservations)
    }

    pub(crate) fn require_fit(&self) -> Result<&FitOutcome> {
        self.last_fit.as_ref().ok_or(Error::NoFit)
    }

    pub(crate) fn require_refraction(&self) -> Result<Refraction> {
        match self.refraction()? {
            Some(refraction) => Ok(refraction.constants),
            None => Err(Error::NoRefraction),
        }
    }

    // The observations with the refraction in use.
    pub(crate) fn observation_set(&self) -> Result<ObservationSet> {
        let run = self.require_run()?;
        Ok(ObservationSet {
            caption: run.caption.clone(),
            options: run.options.clone(),
            run: run.weather.clone(),
            refraction: self.require_refraction()?,
            observations: run.observations.clone(),
            rejected: run.rejected.clone(),
        })
    }

    // Commands change the session through the methods below, and call one
    // only after computing the new value succeeds, so a failed command
    // leaves the session as it was.

    // Replaces the observations and clears the mask, the last fit and the
    // append request.
    pub(crate) fn load_run(&mut self, run: Run) {
        self.run = Some(run);
        self.mask.clear();
        self.last_fit = None;
        self.append = false;
    }

    // Arms or cancels the append request. Arming needs observations.
    pub(crate) fn set_append(&mut self, append: bool) -> Result<()> {
        if append {
            self.require_run()?;
        }
        self.append = append;
        Ok(())
    }

    // `run` renumbered to follow the loaded observations' ids, as
    // `append_run` stores it.
    pub(crate) fn appendable(&self, run: Run) -> Result<Run> {
        Ok(run.renumbered(self.require_run()?.last_id()))
    }

    // Appends the observations of `run`, which `appendable` renumbered, and
    // clears the last fit and the append request. The caption and mount
    // options stay; the run record of `run` replaces the loaded one, so its
    // latitude and weather apply to every observation. The mask is kept.
    pub(crate) fn append_run(&mut self, run: Run) -> Result<()> {
        let Some(loaded) = self.run.as_mut() else {
            return Err(Error::NoObservations);
        };
        loaded.weather = run.weather;
        loaded.observations.extend(run.observations);
        loaded.rejected.extend(run.rejected);
        self.last_fit = None;
        self.append = false;
        Ok(())
    }

    // Replaces the model, clearing the last fit when the model changes.
    pub(crate) fn replace_model(&mut self, model: Model) {
        if model != self.model {
            self.model = model;
            self.last_fit = None;
        }
    }

    // Replaces the mask, clearing the last fit when the mask changes.
    pub(crate) fn replace_mask(&mut self, mask: BTreeSet<ObsId>) {
        if mask != self.mask {
            self.mask = mask;
            self.last_fit = None;
        }
    }

    // Sets the REFRACT constants, clearing the last fit when they change.
    pub(crate) fn set_refraction(&mut self, refraction: Refraction) {
        if self.explicit_refraction != Some(refraction) {
            self.explicit_refraction = Some(refraction);
            self.last_fit = None;
        }
    }

    // Sets the model that computes refraction from the INDAT weather. The
    // last fit is cleared when the model changes and REFRACT has not set the
    // constants, since only then does the refraction in use change.
    pub(crate) fn set_refraction_model(&mut self, kind: RefractionModelKind) {
        if self.refraction_model != kind {
            self.refraction_model = kind;
            if self.explicit_refraction.is_none() {
                self.last_fit = None;
            }
        }
    }

    // Keeps a fit of the current observations: its model replaces the
    // session's.
    pub(crate) fn record_fit(&mut self, fit: FitOutcome) {
        self.model = fit.model.clone();
        self.last_fit = Some(fit);
    }

    // Keeps an automodel result: its fit as with `record_fit`, and its masked
    // observations added to the mask.
    pub(crate) fn record_automodel(&mut self, result: &AutomodelResult) {
        self.mask.extend(result.masked.iter().copied());
        self.record_fit(result.fit.clone());
    }

    // The reduced observations without the masked ones.
    pub(crate) fn reduced(&self) -> Result<ReducedSet> {
        let mask: Vec<ObsId> = self.mask.iter().copied().collect();
        self.observation_set()?.reduce()?.masked(&mask)
    }
}
