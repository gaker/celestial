#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use celestial_core::constants::ARCSEC_TO_RAD;

use crate::error::{Error, Result};
use crate::fit::{check_fittol, FitOptions, FitOutcome, Fitter, ObservationsNeeded};
use crate::observation::ReducedSet;
use crate::svd::{cramer_2x2, svd};

// An observation's residual, in arcseconds, predicted by a fit that excludes
// it: `x` east-west and `d` north-south, model minus star, weighted as the
// fit's residuals.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct LeaveOneOut {
    pub number: usize,
    pub x: f64,
    pub d: f64,
}

// Uses the least-squares identity instead of refitting once per observation:
// the residual of observation i in a fit without it is (I - H_ii)^-1 r_i,
// where H is the hat matrix and H_ii the 2x2 block of observation i's two
// residuals. The model is linearized at the coefficients in `result`, which
// is accurate when removing one observation barely moves them. Singular
// values below the fittol of `options` times the largest are dropped, as in
// the fit.
pub fn leave_one_out_residuals(
    reduced: &ReducedSet,
    result: &FitOutcome,
    options: &FitOptions,
) -> Result<Vec<LeaveOneOut>> {
    let fitter = Fitter::new(reduced, &result.model)?;
    let pairs = leave_one_out_pairs(&fitter, result, options)?;
    reduced
        .observations
        .iter()
        .zip(pairs)
        .map(|(obs, pair)| {
            let (x, d) = pair
                .left_out
                .ok_or(Error::SingularLeverage { number: obs.number })?;
            Ok(LeaveOneOut {
                number: obs.number,
                x: x / ARCSEC_TO_RAD,
                d: d / ARCSEC_TO_RAD,
            })
        })
        .collect()
}

// An observation's two residuals in radians, east-west then north-south,
// and the same residuals in a fit without it. `left_out` is None when the
// observation alone determines the fit.
struct LeaveOneOutPair {
    residual: (f64, f64),
    left_out: Option<(f64, f64)>,
}

// The leave-one-out residuals of every observation by the hat-matrix
// identity of `leave_one_out_residuals`, in radians.
fn leave_one_out_pairs(
    fitter: &Fitter,
    result: &FitOutcome,
    options: &FitOptions,
) -> Result<Vec<LeaveOneOutPair>> {
    let fittol = options.fittol;
    check_fittol(fittol)?;
    let values = result.model.values();
    let r = fitter.residuals(values)?;
    let decomposition = svd(&fitter.jacobian(values)?)?;
    let inverse = decomposition.truncated_inverse(fittol);
    let kept: Vec<&Vec<f64>> = decomposition
        .u
        .iter()
        .zip(&inverse)
        .filter(|(_, inv)| **inv != 0.0)
        .map(|(u, _)| u)
        .collect();
    let count = r.len() / 2;
    let hat = |a: usize, b: usize| kept.iter().map(|u| u[a] * u[b]).sum::<f64>();
    Ok((0..count)
        .map(|i| {
            let (east, north) = (i, i + count);
            let block = [
                [1.0 - hat(east, east), -hat(east, north)],
                [-hat(north, east), 1.0 - hat(north, north)],
            ];
            LeaveOneOutPair {
                residual: (r[east], r[north]),
                left_out: solve_2x2(block, (r[east], r[north])),
            }
        })
        .collect())
}

// The observation least typical of a fit, by its externally studentized
// residual. `statistic` is the F statistic nu q / (S - q), where S is the
// sum of squared residuals, q is S minus that sum in a fit without the
// observation, and nu = stars - floating terms - 1. Under the fit's own
// noise it follows F(2, 2 nu), and `probability` is the chance of a value
// at least as large.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct OutlierCandidate {
    pub number: usize,
    pub statistic: f64,
    pub probability: f64,
}

// How strongly an outlier candidate stands out, from its probability: very
// weak at 0.05 or above, weak from 0.01, possible from 0.001, strong below.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub enum OutlierGrade {
    VeryWeak,
    Weak,
    Possible,
    Strong,
}

impl OutlierCandidate {
    pub fn grade(&self) -> OutlierGrade {
        match self.probability {
            p if p >= 0.05 => OutlierGrade::VeryWeak,
            p if p >= 0.01 => OutlierGrade::Weak,
            p if p >= 0.001 => OutlierGrade::Possible,
            _ => OutlierGrade::Strong,
        }
    }
}

// The observation with the largest statistic, the first one on ties, or
// None without observations. An observation that alone determines the fit
// has statistic zero. With nu below one the statistic is undefined, so every
// observation has statistic zero and the first is returned. The fit may
// have as few as two residuals per floating term, as FIT allows.
pub(crate) fn least_typical(
    reduced: &ReducedSet,
    result: &FitOutcome,
    options: &FitOptions,
) -> Result<Option<OutlierCandidate>> {
    let Some(first) = reduced.observations.first() else {
        return Ok(None);
    };
    let floating = result.model.terms().iter().filter(|t| !t.fixed).count();
    let nu = reduced.observations.len() as f64 - floating as f64 - 1.0;
    let mut best = OutlierCandidate {
        number: first.number,
        statistic: 0.0,
        probability: 1.0,
    };
    if nu < 1.0 {
        return Ok(Some(best));
    }
    let fitter = Fitter::checked(
        reduced,
        &result.model,
        ObservationsNeeded::TwoResidualsPerTerm,
    )?;
    let pairs = leave_one_out_pairs(&fitter, result, options)?;
    let total: f64 = pairs
        .iter()
        .map(|p| p.residual.0 * p.residual.0 + p.residual.1 * p.residual.1)
        .sum();
    for (obs, pair) in reduced.observations.iter().zip(&pairs) {
        let Some((x, d)) = pair.left_out else {
            continue;
        };
        let q = pair.residual.0 * x + pair.residual.1 * d;
        let rest = total - q;
        let statistic = if rest > 0.0 {
            nu * q / rest
        } else {
            f64::INFINITY
        };
        if statistic > best.statistic {
            best = OutlierCandidate {
                number: obs.number,
                statistic,
                probability: libm::pow(1.0 + statistic / nu, -nu),
            };
        }
    }
    Ok(Some(best))
}

// The RMS, in arcseconds, of the leave-one-out residual lengths: the sampled
// PSD of the OUTMOD statistics record.
pub fn jackknife_psd(residuals: &[LeaveOneOut]) -> Result<f64> {
    if residuals.is_empty() {
        return Err(Error::NotFinite {
            quantity: "jackknife PSD of no observations".into(),
        });
    }
    let sum: f64 = residuals.iter().map(|r| r.x * r.x + r.d * r.d).sum();
    Ok(libm::sqrt(sum / residuals.len() as f64))
}

// Solves the 2x2 system. None when the block is singular or the solution is
// not finite.
fn solve_2x2(m: [[f64; 2]; 2], rhs: (f64, f64)) -> Option<(f64, f64)> {
    cramer_2x2(m, rhs).filter(|(x, y)| x.is_finite() && y.is_finite())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astrometry::Refraction;
    use crate::fit::fit_default;
    use crate::model::{model_from_names, Model, ModelTerm};
    use crate::observation::reduced_from_indat;

    // Observations 37, 97, 125 and 1-5 of cgx-l-data.dat.
    const CGXL_EXCERPT: &str = "ASCOM Mount
+39 00 26 2024 7 14 29.20 987.00 231.65  0.94 0.5500 0.0065
21 43 18.4460 +72 29 08.368 09 28 59.9527 +109 20 06.469  16 23.130
23 46 02.2988 +77 38 38.725 11 26 17.6308 +104 03 28.734  16 24.711
23 10 44.0556 +75 30 19.237 10 52 51.6674 +106 15 10.121  16 26.000
09 58 30.6194 +81 07 54.001 09 23 55.5985 +82 59 13.276  16 27.253
11 34 22.1631 +80 08 32.927 11 09 23.9204 +81 53 51.875  16 28.403
08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 49 12.784  16 42.409
20 14 04.6282 +48 48 10.880 07 58 37.0641 +132 51 01.789  17 10.190
20 24 16.0419 -04 48 45.457 08 04 16.5024 -173 33 50.216  17 25.865
";

    fn cgxl_reduced() -> ReducedSet {
        let refraction = Refraction::new(52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD).unwrap();
        reduced_from_indat(CGXL_EXCERPT, refraction)
    }

    fn fixed(names: &[&str], values: &[f64]) -> Vec<ModelTerm> {
        let mut terms = model_from_names(names);
        for (t, v) in terms.iter_mut().zip(values) {
            t.value = *v;
            t.fixed = true;
        }
        terms
    }

    // With no floating terms the hat matrix is zero, so each leave-one-out
    // residual is the observation's own residual.
    #[test]
    fn fixed_model_leaves_residuals_unchanged() {
        let reduced = cgxl_reduced();
        let result = fit_default(&reduced, &fixed(&["IH", "ID"], &[-18808.9, -3443.5])).unwrap();
        let loo = leave_one_out_residuals(&reduced, &result, &FitOptions::default()).unwrap();
        let numbers: Vec<usize> = loo.iter().map(|r| r.number).collect();
        assert_eq!(numbers, [1, 2, 3, 4, 5, 6, 7, 8]);
        let x: Vec<f64> = loo.iter().map(|r| r.x).collect();
        let d: Vec<f64> = loo.iter().map(|r| r.d).collect();
        assert_eq!(x, result.residual_x);
        assert_eq!(d, result.residual_d);
    }

    // A fit with zero residuals predicts every excluded observation exactly.
    #[test]
    fn exact_fit_has_zero_leave_one_out_residuals() {
        let truth = fixed(&["IH", "ID"], &[30.0, -12.0]);
        let mut reduced = cgxl_reduced();
        let models = reduced
            .model_positions(&Model::new(truth.clone()).unwrap())
            .unwrap();
        for (obs, (h, d)) in reduced.observations.iter_mut().zip(models) {
            obs.h_star = h;
            obs.d_star = d;
        }
        let mut start = truth.clone();
        start[1].fixed = false;
        let result = fit_default(&reduced, &start).unwrap();
        let loo = leave_one_out_residuals(&reduced, &result, &FitOptions::default()).unwrap();
        for r in &loo {
            assert_eq!([r.x, r.d], [0.0, 0.0]);
        }
        assert_eq!(jackknife_psd(&loo).unwrap(), 0.0);
    }

    #[test]
    fn rejects_bad_fittol_and_too_few_observations() {
        let reduced = cgxl_reduced();
        let result = fit_default(&reduced, &fixed(&["IH"], &[1.0])).unwrap();
        assert!(matches!(
            leave_one_out_residuals(&reduced, &result, &FitOptions { fittol: f64::NAN }),
            Err(Error::NotFinite { .. })
        ));
        let mut floating = result.clone();
        floating.model = Model::new(model_from_names(&[
            "IH", "ID", "CH", "NP", "ME", "MA", "TX", "FO",
        ]))
        .unwrap();
        assert!(matches!(
            leave_one_out_residuals(&reduced, &floating, &FitOptions::default()),
            Err(Error::TooFewObservations {
                count: 8,
                floating: 8
            })
        ));
    }

    #[test]
    fn jackknife_psd_is_the_rms_length() {
        let residual = |x, d| LeaveOneOut { number: 1, x, d };
        assert_eq!(jackknife_psd(&[residual(3.0, 4.0)]).unwrap(), 5.0);
        assert_eq!(
            jackknife_psd(&[residual(3.0, 4.0), residual(-5.0, 12.0)]).unwrap(),
            libm::sqrt(97.0)
        );
        assert!(matches!(jackknife_psd(&[]), Err(Error::NotFinite { .. })));
    }

    #[test]
    fn solve_2x2_rejects_singular_blocks() {
        assert_eq!(
            solve_2x2([[2.0, 0.0], [0.0, 4.0]], (2.0, 4.0)),
            Some((1.0, 1.0))
        );
        assert_eq!(
            solve_2x2([[1.0, 1.0], [0.0, 1.0]], (3.0, 1.0)),
            Some((2.0, 1.0))
        );
        assert_eq!(solve_2x2([[1.0, 2.0], [2.0, 4.0]], (1.0, 1.0)), None);
        assert_eq!(solve_2x2([[f64::NAN, 0.0], [0.0, 1.0]], (1.0, 1.0)), None);
        assert_eq!(solve_2x2([[1e-300, 0.0], [0.0, 1e-300]], (1.0, 1.0)), None);
    }

    // The ID-only fit of `linear_fit_matches_refits_and_the_hand_formula`.
    // ID moves dD of stars beyond the pole the other way, so the residuals
    // are the offsets plus or minus 0.8125; observation 6 has the largest,
    // 1.6875. Each leverage is 1/8, so by hand q = 1.6875^2 * 8/7 and S =
    // 10.094 in arcsec^2, F = 6 q / (S - q) = 2.86 and the probability
    // (1 + F/6)^-6 = 0.097.
    #[test]
    fn least_typical_is_the_largest_studentized_residual() {
        let reduced = offset_reduced(&[1.5, -0.5, 2.0, -1.0, 0.25, -2.5, 1.0, -0.75]);
        let mut start = fixed(&["IH", "ID"], &[30.0, -12.0]);
        start[1].fixed = false;
        let result = fit_default(&reduced, &start).unwrap();
        let options = FitOptions::default();
        let candidate = least_typical(&reduced, &result, &options).unwrap().unwrap();
        assert_eq!(candidate.number, 6);
        assert_eq!(candidate.grade(), OutlierGrade::VeryWeak);
        assert_eq!(
            candidate.probability,
            libm::pow(1.0 + candidate.statistic / 6.0, -6.0)
        );
        assert_eq!(format!("{:.2}", candidate.statistic), "2.86");
        assert_eq!(format!("{:.3}", candidate.probability), "0.097");
    }

    // With no more stars than floating terms plus one, the statistic is
    // undefined and the first observation is reported with statistic zero.
    #[test]
    fn least_typical_without_spare_stars_is_the_first() {
        let reduced = offset_reduced(&[1.5, -0.5, 2.0, -1.0, 0.25, -2.5, 1.0, -0.75]);
        let reduced = reduced.masked(&reduced.ids()[2..]).unwrap();
        let mut start = fixed(&["IH", "ID"], &[30.0, -12.0]);
        start[1].fixed = false;
        let result = fit_default(&reduced, &start).unwrap();
        let candidate = least_typical(&reduced, &result, &FitOptions::default())
            .unwrap()
            .unwrap();
        assert_eq!(
            (candidate.number, candidate.statistic, candidate.probability),
            (1, 0.0, 1.0)
        );
        assert_eq!(candidate.grade(), OutlierGrade::VeryWeak);
        let none = reduced.masked(&reduced.ids()).unwrap();
        assert_eq!(
            least_typical(&none, &result, &FitOptions::default()).unwrap(),
            None
        );
    }

    #[test]
    fn grades_follow_the_probability() {
        let grade = |probability| {
            OutlierCandidate {
                number: 1,
                statistic: 1.0,
                probability,
            }
            .grade()
        };
        assert_eq!(grade(1.0), OutlierGrade::VeryWeak);
        assert_eq!(grade(0.05), OutlierGrade::VeryWeak);
        assert_eq!(grade(0.049), OutlierGrade::Weak);
        assert_eq!(grade(0.01), OutlierGrade::Weak);
        assert_eq!(grade(0.0099), OutlierGrade::Possible);
        assert_eq!(grade(0.001), OutlierGrade::Possible);
        assert_eq!(grade(0.0), OutlierGrade::Strong);
    }

    // The excerpt with star places at the model's own positions for IH 30
    // and ID -12, then moved south by `offsets` arcseconds.
    fn offset_reduced(offsets: &[f64]) -> ReducedSet {
        let truth = fixed(&["IH", "ID"], &[30.0, -12.0]);
        let mut reduced = cgxl_reduced();
        let models = reduced
            .model_positions(&Model::new(truth).unwrap())
            .unwrap();
        for ((obs, (h, d)), offset) in reduced.observations.iter_mut().zip(models).zip(offsets) {
            obs.h_star = h;
            obs.d_star = d - offset * ARCSEC_TO_RAD;
        }
        reduced
    }

    // Refits without each observation and returns its residual at the
    // refitted coefficients, weighted as the fit weights it.
    fn refit_residuals(reduced: &ReducedSet, result: &FitOutcome) -> Vec<(f64, f64)> {
        (1..=reduced.observations.len())
            .map(|n| {
                let obs = reduced.observations[n - 1];
                let refit = fit_default(&reduced.masked(&[obs.id]).unwrap(), result.model.terms());
                let refit = refit.unwrap();
                let (h, d) = reduced.model_positions(&refit.model).unwrap()[n - 1];
                let dh = libm::atan2(libm::sin(h - obs.h_star), libm::cos(h - obs.h_star));
                (
                    dh * libm::cos(0.5 * (obs.d_star + d)) / ARCSEC_TO_RAD,
                    (d - obs.d_star) / ARCSEC_TO_RAD,
                )
            })
            .collect()
    }

    // The arcsecond rounding limit of the reference e2e tests,
    // ARCSEC_TOLERANCE in tests/reference_e2e/common.rs.
    const ROUNDING: f64 = 1e-9;

    // Star places offset from the model in declination only, so a fit of ID
    // alone is linear: each dD changes by plus or minus the ID change, and
    // dX stays zero. The identity is then exact. Every observation's
    // leverage is 1/n, so each leave-one-out dD is its residual times
    // n/(n-1), and refits without each observation give the same values.
    #[test]
    fn linear_fit_matches_refits_and_the_hand_formula() {
        let truth = fixed(&["IH", "ID"], &[30.0, -12.0]);
        let mut reduced = cgxl_reduced();
        let models = reduced
            .model_positions(&Model::new(truth.clone()).unwrap())
            .unwrap();
        let offsets = [1.5, -0.5, 2.0, -1.0, 0.25, -2.5, 1.0, -0.75];
        for ((obs, (h, d)), offset) in reduced.observations.iter_mut().zip(models).zip(offsets) {
            obs.h_star = h;
            obs.d_star = d - offset * ARCSEC_TO_RAD;
        }
        let mut start = truth.clone();
        start[1].fixed = false;
        let result = fit_default(&reduced, &start).unwrap();
        let loo = leave_one_out_residuals(&reduced, &result, &FitOptions::default()).unwrap();
        let refits = refit_residuals(&reduced, &result);
        let scale = 8.0 / 7.0;
        for ((ours, refit), residual_d) in loo.iter().zip(&refits).zip(&result.residual_d) {
            let differences = [
                ours.x,
                ours.x - refit.0,
                ours.d - refit.1,
                ours.d - residual_d * scale,
            ];
            for difference in differences {
                assert!(libm::fabs(difference) <= ROUNDING, "{ours:?} {refit:?}");
            }
        }
    }
}
