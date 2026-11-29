#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use celestial_core::constants::ARCSEC_TO_RAD;
use celestial_core::math::angular_separation;

use crate::astrometry::finite;
use crate::error::{Error, Result};
use crate::evaluate::ParsedTerm;
use crate::geometry::Place;
use crate::jacobian::{chains_at, evaluate, jacobian, Chains, Evaluation};
use crate::model::{Model, ModelTerm};
use crate::observation::ReducedSet;
use crate::svd::{dot, svd, Svd};

// The default ill-conditioning criterion: singular values below this
// fraction of the largest are dropped from each step.
pub(crate) const FITTOL: f64 = 1e-3;

const MAX_ITERATIONS: usize = 30;
pub(crate) const CONVERGED: f64 = 1e-7 * ARCSEC_TO_RAD;
// A step counts as noise when it is not below NOISE_SHRINK times the step
// before. Gauss-Newton steps shrink by a factor of 200 or more per iteration
// on these fits, so only steps set by numerical-Jacobian noise fail that test.
// Judging by step size keeps a real 1e-5 arcsec step, which changes the sum
// of squares by only about 1e-16 relative. The fit stops after NOISE_STEPS
// noise steps in a row.
const NOISE_STEPS: usize = 2;
const NOISE_SHRINK: f64 = 0.5;
// A relative rise in the sum of squares above this is a real divergence:
// rounding moves the sum by about 1e-15 relative.
const DIVERGENCE: f64 = 1e-10;
pub(crate) const JACOBIAN_STEP: f64 = ARCSEC_TO_RAD;

// What a fit reads besides the observations and the model. `fittol` is the
// ill-conditioning criterion: singular values below this fraction of the
// largest are dropped from each step and from the sigmas.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct FitOptions {
    pub fittol: f64,
}

impl Default for FitOptions {
    fn default() -> Self {
        Self { fittol: FITTOL }
    }
}

// Angles are in arcseconds. The fitted coefficients and their sigmas are in
// `model`; fixed terms have `sigma: None`. `residual_x` and `residual_d`
// follow the order of the reduced set's observations. `singular_values` are
// those of the final Jacobian, in radians per radian, before truncation.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct FitOutcome {
    pub model: Model,
    pub residual_x: Vec<f64>,
    pub residual_d: Vec<f64>,
    pub rms: f64,
    pub psd: f64,
    pub iterations: usize,
    pub singular_values: Vec<f64>,
}

// Fits the floating coefficients by Gauss-Newton with truncated-SVD steps,
// starting from the values in `model`. The fit stops after a step below
// 1e-7 arcsec, or after NOISE_STEPS steps in a row that do not shrink, and
// returns the coefficients after that step. If the sum of squared residuals
// rises by more than DIVERGENCE, it returns the coefficients with the lowest
// sum so far. `iterations` counts the steps taken. The inputs are not
// changed.
pub fn fit(reduced: &ReducedSet, model: &Model, options: &FitOptions) -> Result<FitOutcome> {
    fit_with(reduced, model, options, ObservationsNeeded::MoreThanTerms)
}

// How many observations a fit needs. With MoreThanTerms there must be more
// observations than floating terms, so the PSD is defined. With
// TwoResidualsPerTerm there must be at least one observation and at least as
// many residuals, two per observation, as floating terms. The PSD is then
// infinite when there are no more observations than floating terms. A live
// run uses TwoResidualsPerTerm to fit its first few stars.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ObservationsNeeded {
    MoreThanTerms,
    TwoResidualsPerTerm,
}

// `fit` with the observation count checked by `needed`.
pub(crate) fn fit_with(
    reduced: &ReducedSet,
    model: &Model,
    options: &FitOptions,
    needed: ObservationsNeeded,
) -> Result<FitOutcome> {
    let fittol = options.fittol;
    check_fittol(fittol)?;
    let fitter = Fitter::checked(reduced, model, needed)?;
    let mut values = model.values().to_vec();
    let mut best = (values.clone(), f64::INFINITY);
    let mut step_size = f64::INFINITY;
    let mut noise_steps = 0;
    let mut iterations = 0;
    // The evaluation at the returned coefficients, when it is the last one.
    let last = loop {
        let evaluation = fitter.evaluate(&values)?;
        let r = &evaluation.r;
        let total = finite("sum of squared residuals", dot(r, r))?;
        if total > best.1 * (1.0 + DIVERGENCE) {
            values = best.0;
            break None;
        }
        if total < best.1 {
            best = (values.clone(), total);
        }
        if step_size < CONVERGED || noise_steps == NOISE_STEPS {
            break Some(evaluation);
        }
        if iterations == MAX_ITERATIONS {
            return Err(Error::NoConvergence {
                iterations: MAX_ITERATIONS,
            });
        }
        iterations += 1;
        let decomposition = svd(&fitter.jacobian_at(&values, &evaluation)?)?;
        let step = decomposition.solve(r, &decomposition.truncated_inverse(fittol));
        for (&k, delta) in fitter.floating.iter().zip(&step) {
            values[k] += delta;
        }
        let new_size = step.iter().fold(0.0, |m: f64, x| m.max(libm::fabs(*x)));
        noise_steps = if new_size >= NOISE_SHRINK * step_size {
            noise_steps + 1
        } else {
            0
        };
        step_size = new_size;
    };
    fitter.result(model.terms(), &values, iterations, fittol, last)
}

// Fits `terms` with the default options, for tests.
#[cfg(test)]
pub(crate) fn fit_default(reduced: &ReducedSet, terms: &[ModelTerm]) -> Result<FitOutcome> {
    fit(
        reduced,
        &Model::new(terms.to_vec())?,
        &FitOptions::default(),
    )
}

pub(crate) fn check_fittol(fittol: f64) -> Result<()> {
    if fittol.is_finite() && fittol >= 0.0 {
        Ok(())
    } else {
        Err(Error::NotFinite {
            quantity: format!("FITTOL {fittol}"),
        })
    }
}

pub(crate) struct Fitter<'a> {
    reduced: &'a ReducedSet,
    terms: &'a [ParsedTerm],
    floating: Vec<usize>,
}

impl<'a> Fitter<'a> {
    pub(crate) fn new(reduced: &'a ReducedSet, model: &'a Model) -> Result<Self> {
        Self::checked(reduced, model, ObservationsNeeded::MoreThanTerms)
    }

    pub(crate) fn checked(
        reduced: &'a ReducedSet,
        model: &'a Model,
        needed: ObservationsNeeded,
    ) -> Result<Self> {
        let terms = model.terms();
        let floating: Vec<usize> = (0..terms.len()).filter(|&k| !terms[k].fixed).collect();
        let count = reduced.observations.len();
        let too_few = match needed {
            ObservationsNeeded::MoreThanTerms => count <= floating.len(),
            ObservationsNeeded::TwoResidualsPerTerm => count == 0 || 2 * count < floating.len(),
        };
        if too_few {
            return Err(Error::TooFewObservations {
                count,
                floating: floating.len(),
            });
        }
        Ok(Self {
            reduced,
            terms: model.parsed(),
            floating,
        })
    }

    // The residuals and model places at `values`. Each residual is model
    // minus star; see `ReducedObservation::residual`.
    fn evaluate(&self, values: &[f64]) -> Result<Evaluation> {
        evaluate(self.reduced, self.terms, values)
    }

    // East-west residuals for every observation, then north-south ones, in
    // radians, model minus star.
    pub(crate) fn residuals(&self, values: &[f64]) -> Result<Vec<f64>> {
        Ok(self.evaluate(values)?.r)
    }

    // Central differences of minus the residuals, one column per floating term.
    pub(crate) fn jacobian(&self, values: &[f64]) -> Result<Vec<Vec<f64>>> {
        let chains = Chains::Computed(chains_at(self.reduced, self.terms, values));
        self.jacobian_from(values, chains)
    }

    // The Jacobian at `values`, which `evaluation` was computed at.
    fn jacobian_at(&self, values: &[f64], evaluation: &Evaluation) -> Result<Vec<Vec<f64>>> {
        self.jacobian_from(values, Chains::Of(evaluation))
    }

    fn jacobian_from(&self, values: &[f64], chains: Chains) -> Result<Vec<Vec<f64>>> {
        let (floating, step) = (&self.floating, JACOBIAN_STEP);
        jacobian(self.reduced, self.terms, floating, values, step, chains)
    }

    // The outcome at `values`. `last` is the evaluation at `values` when the
    // fit has one; otherwise it is computed again.
    fn result(
        &self,
        terms: &[ModelTerm],
        values: &[f64],
        iterations: usize,
        fittol: f64,
        last: Option<Evaluation>,
    ) -> Result<FitOutcome> {
        let count = self.reduced.observations.len();
        let evaluation = match last {
            Some(evaluation) => evaluation,
            None => self.evaluate(values)?,
        };
        let r = &evaluation.r;
        let rms = self.sky_rms(&evaluation.places);
        let psd = if count > self.floating.len() {
            rms * libm::sqrt(count as f64 / (count - self.floating.len()) as f64)
        } else {
            f64::INFINITY
        };
        let decomposition = svd(&self.jacobian_at(values, &evaluation)?)?;
        let sigmas = self.sigmas(&decomposition, fittol, rms);
        Ok(FitOutcome {
            model: Model::new(fitted_terms(terms, values, &sigmas))?,
            residual_x: r[..count].iter().map(|x| x / ARCSEC_TO_RAD).collect(),
            residual_d: r[count..].iter().map(|x| x / ARCSEC_TO_RAD).collect(),
            rms: rms / ARCSEC_TO_RAD,
            psd: psd / ARCSEC_TO_RAD,
            iterations,
            singular_values: decomposition.s,
        })
    }

    // The sky RMS: the RMS of tan(dR), where dR is the great-circle distance
    // from the model place to the star. tan(dR) is the length of the star's
    // gnomonic (tangent-plane) coordinates about the model place. Only the
    // reported RMS, PSD and sigmas use it; the fit minimizes `residuals`.
    fn sky_rms(&self, places: &[Place]) -> f64 {
        let squares: Vec<f64> = self
            .reduced
            .observations
            .iter()
            .zip(places)
            .map(|(obs, &(h, d))| {
                let tan = libm::tan(angular_separation(h, d, obs.h_star, obs.d_star));
                tan * tan
            })
            .collect();
        libm::sqrt(squares.iter().sum::<f64>() / squares.len() as f64)
    }

    // Each coefficient's sigma in radians: the square root of its covariance
    // diagonal scaled by the RMS, which is the variance per coordinate.
    fn sigmas(&self, decomposition: &Svd, fittol: f64, rms: f64) -> Vec<f64> {
        let inverse = decomposition.truncated_inverse(fittol);
        decomposition
            .covariance_diagonal(&inverse)
            .iter()
            .map(|c| libm::sqrt(*c) * rms)
            .collect()
    }
}

fn fitted_terms(terms: &[ModelTerm], values: &[f64], sigmas: &[f64]) -> Vec<ModelTerm> {
    let mut sigmas = sigmas.iter();
    terms
        .iter()
        .zip(values)
        .map(|(t, v)| ModelTerm {
            value: v / ARCSEC_TO_RAD,
            sigma: if t.fixed {
                None
            } else {
                sigmas.next().map(|s| s / ARCSEC_TO_RAD)
            },
            ..t.clone()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astrometry::Refraction;
    use crate::observation::{reduced_from_indat, ObsId};

    // Observations 37, 97 and 125 of cgx-l-data.dat.
    const CGXL_EXCERPT: &str = "ASCOM Mount
+39 00 26 2024 7 14 29.20 987.00 231.65  0.94 0.5500 0.0065
08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 49 12.784  16 42.409
20 14 04.6282 +48 48 10.880 07 58 37.0641 +132 51 01.789  17 10.190
20 24 16.0419 -04 48 45.457 08 04 16.5024 -173 33 50.216  17 25.865
";

    fn cgxl_reduced() -> ReducedSet {
        let refraction = Refraction::new(52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD).unwrap();
        reduced_from_indat(CGXL_EXCERPT, refraction)
    }

    // A reduced set whose star places are the model's own positions for `terms`.
    fn exact_reduced(terms: &[ModelTerm]) -> ReducedSet {
        let mut reduced = cgxl_reduced();
        let models = reduced
            .model_positions(&Model::new(terms.to_vec()).unwrap())
            .unwrap();
        for (obs, (h, d)) in reduced.observations.iter_mut().zip(models) {
            obs.h_star = h;
            obs.d_star = d;
        }
        reduced
    }

    #[test]
    fn fit_at_the_optimum_takes_one_zero_step() {
        let mut terms = crate::model::model_from_names(&["IH", "ID"]);
        terms[0].value = 30.0;
        terms[0].fixed = true;
        let reduced = exact_reduced(&terms);
        let result = fit_default(&reduced, &terms).unwrap();
        assert_eq!(result.iterations, 1);
        assert_eq!([result.rms, result.psd], [0.0, 0.0]);
        assert_eq!(result.residual_x, [0.0; 3]);
        assert_eq!(result.residual_d, [0.0; 3]);
        assert_eq!(result.model.terms()[0].value, 30.0);
        assert_eq!(result.model.terms()[0].sigma, None);
        assert_eq!(result.model.terms()[1].value, 0.0);
        assert_eq!(result.model.terms()[1].sigma, Some(0.0));
        assert_eq!(result.singular_values.len(), 1);
    }

    #[test]
    fn fit_rejects_too_few_observations_and_bad_fittol() {
        let terms = crate::model::model_from_names(&["IH", "ID", "CH"]);
        let reduced = cgxl_reduced();
        assert!(matches!(
            fit_default(&reduced, &terms),
            Err(Error::TooFewObservations {
                count: 3,
                floating: 3
            })
        ));
        assert!(matches!(
            fit(
                &reduced,
                &Model::new(terms[..1].to_vec()).unwrap(),
                &FitOptions { fittol: f64::NAN }
            ),
            Err(Error::NotFinite { .. })
        ));
    }

    // A live run fits its first stars with as many residuals as floating
    // terms; the PSD is then infinite.
    #[test]
    fn two_residuals_per_term_fits_with_no_degrees_of_freedom() {
        let reduced = cgxl_reduced();
        let needed = ObservationsNeeded::TwoResidualsPerTerm;
        let one = reduced.masked(&[ObsId(2), ObsId(3)]).unwrap();
        let model = Model::new(crate::model::model_from_names(&["IH", "ID"])).unwrap();
        let result = fit_with(&one, &model, &FitOptions::default(), needed).unwrap();
        assert_eq!(result.psd, f64::INFINITY);
        assert_eq!(result.residual_x.len(), 1);
        let six = Model::new(crate::model::model_from_names(&[
            "IH", "ID", "NP", "CH", "ME", "MA", "TF",
        ]))
        .unwrap();
        assert!(matches!(
            fit_with(&reduced, &six, &FitOptions::default(), needed),
            Err(Error::TooFewObservations {
                count: 3,
                floating: 7
            })
        ));
        let none = reduced.masked(&reduced.ids()).unwrap();
        let empty = Model::default();
        assert!(matches!(
            fit_with(&none, &empty, &FitOptions::default(), needed),
            Err(Error::TooFewObservations {
                count: 0,
                floating: 0
            })
        ));
    }
}
