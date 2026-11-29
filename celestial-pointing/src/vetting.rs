// Vetting: removing, one at a time, model terms that do not earn their place.
// Automodel, the live run's ramp and MVET use it.

use crate::error::{Error, Result};
use crate::fit::{fit_with, FitOptions, FitOutcome, ObservationsNeeded};
use crate::model::{Model, ModelTerm};
use crate::observation::ReducedSet;
use crate::parallel::map_in_order;
use crate::progress::LogLines;

// Vetting with the live run's settings drops terms below this many sigma.
const LIVE_RUN_SIGNIFICANCE: f64 = 2.0;

// What vetting may drop and how it fits. Terms in `protected` are never
// dropped. A dropped term in `fix_at_zero` is fixed at zero in its place; any
// other dropped term is removed. `needed` is the observation count each fit
// needs. With `keep_unconverged`, a term whose removal leaves a fit that does
// not converge is kept; without it, that fit's error is returned.
pub(crate) struct Vetting<'a> {
    pub(crate) significance: f64,
    pub(crate) protected: &'a [&'a str],
    pub(crate) fix_at_zero: &'a [&'a str],
    pub(crate) needed: ObservationsNeeded,
    pub(crate) keep_unconverged: bool,
}

impl Vetting<'static> {
    // The live run's ramp and MVET: any term may be removed, none is fixed,
    // and fits need two residuals per floating term, so the first stars can
    // be vetted.
    pub(crate) fn live_run() -> Self {
        Self {
            significance: LIVE_RUN_SIGNIFICANCE,
            protected: &[],
            fix_at_zero: &[],
            needed: ObservationsNeeded::TwoResidualsPerTerm,
            keep_unconverged: true,
        }
    }
}

// A vetted term: `strength` is |value| / sigma, zero without a sigma. A weak
// term is one vetting would drop.
#[derive(Debug, Clone, PartialEq)]
pub struct TermStrength {
    pub name: String,
    pub strength: f64,
    pub weak: bool,
}

// What MVET did. `rankings[0]` ranks the terms of the first fit, and
// `rankings[k]` those left after `removed[k - 1]` was removed. Each ranking
// lists the terms that are neither fixed nor protected, the terms kept
// strongest first, then the weak ones strongest first. `fit` is the fit of
// the terms left.
#[derive(Debug, Clone, PartialEq)]
pub struct MvetReport {
    pub rankings: Vec<Vec<TermStrength>>,
    pub removed: Vec<String>,
    pub fit: FitOutcome,
}

// A term's place in the model with its strength and whether it is weak.
struct Assessment {
    index: usize,
    strength: f64,
    weak: bool,
}

// Removes, one at a time, the weakest term that is below `significance`
// sigma or whose removal does not raise the PSD. While the PSD is undefined
// (no more observations than floating terms), only terms below
// `significance` sigma are dropped. A term in `fix_at_zero` is fixed at zero
// in its place instead of removed, to show it was considered but not used. A
// zero term does not move the working place, so the fit is the same as with
// the term removed. One log line is pushed per term dropped; fails when
// `log` fails.
pub(crate) fn vet(
    reduced: &ReducedSet,
    mut result: FitOutcome,
    vetting: &Vetting,
    log: &mut impl LogLines,
) -> Result<FitOutcome> {
    loop {
        let assessments = assess(reduced, &result, vetting)?;
        let Some(weakest) = weakest(&assessments) else {
            return Ok(result);
        };
        let removed = result.model.terms()[weakest.index].name.clone();
        let fix = vetting.fix_at_zero.contains(&removed.as_str());
        result = drop_term(reduced, &result, weakest.index, vetting)?;
        let action = if fix { "fix at zero" } else { "remove" };
        log.push_line(format!(
            "{action} {removed} ({:.1} sigma); psd {:.3}",
            weakest.strength, result.psd
        ))?;
    }
}

// Ranks the terms of `result` and drops the weakest weak term, at most
// `max_removals` times, ranking again after each drop.
pub(crate) fn rank_and_vet(
    reduced: &ReducedSet,
    mut result: FitOutcome,
    vetting: &Vetting,
    max_removals: usize,
) -> Result<MvetReport> {
    let mut rankings = Vec::new();
    let mut removed = Vec::new();
    loop {
        let assessments = assess(reduced, &result, vetting)?;
        rankings.push(ranking(&result, &assessments));
        let weakest = match weakest(&assessments) {
            Some(weakest) if removed.len() < max_removals => weakest,
            _ => {
                return Ok(MvetReport {
                    rankings,
                    removed,
                    fit: result,
                })
            }
        };
        removed.push(result.model.terms()[weakest.index].name.clone());
        result = drop_term(reduced, &result, weakest.index, vetting)?;
    }
}

// The terms of `result` that are neither protected nor fixed, in model
// order, with their strengths and whether vetting would drop them. A term
// below `significance` is weak without a refit; the refits of the others
// run on threads and are read in model order, so the first error in model
// order is returned.
fn assess(reduced: &ReducedSet, result: &FitOutcome, vetting: &Vetting) -> Result<Vec<Assessment>> {
    let strengths: Vec<(usize, f64)> = result
        .model
        .terms()
        .iter()
        .enumerate()
        .filter(|(_, term)| !vetting.protected.contains(&term.name.as_str()) && !term.fixed)
        .map(|(index, term)| (index, term.strength().unwrap_or(0.0)))
        .collect();
    let removals = map_in_order(&strengths, |&(index, strength)| {
        if strength < vetting.significance {
            None
        } else {
            Some(removal_keeps_psd(reduced, result, index, vetting))
        }
    });
    strengths
        .into_iter()
        .zip(removals)
        .map(|((index, strength), removal)| {
            Ok(Assessment {
                index,
                strength,
                weak: removal.transpose()?.unwrap_or(true),
            })
        })
        .collect()
}

// Whether the fit without the term at `index` has a PSD no higher than
// `result`'s.
fn removal_keeps_psd(
    reduced: &ReducedSet,
    result: &FitOutcome,
    index: usize,
    vetting: &Vetting,
) -> Result<bool> {
    // An infinite PSD cannot be raised, so the PSD test would drop every
    // term.
    if result.psd == f64::INFINITY {
        return Ok(false);
    }
    let mut without = restart(result.model.terms());
    without.remove(index);
    match fit_terms(reduced, without, vetting.needed) {
        Ok(fit) => Ok(fit.psd <= result.psd),
        Err(Error::NoConvergence { .. }) if vetting.keep_unconverged => Ok(false),
        Err(error) => Err(error),
    }
}

// The weak term of lowest strength, the first one on ties.
fn weakest(assessments: &[Assessment]) -> Option<&Assessment> {
    let mut weakest: Option<&Assessment> = None;
    for assessment in assessments.iter().filter(|a| a.weak) {
        if weakest.is_none_or(|w| assessment.strength < w.strength) {
            weakest = Some(assessment);
        }
    }
    weakest
}

// The kept terms strongest first, then the weak ones strongest first.
fn ranking(result: &FitOutcome, assessments: &[Assessment]) -> Vec<TermStrength> {
    let mut ranked: Vec<TermStrength> = assessments
        .iter()
        .map(|a| TermStrength {
            name: result.model.terms()[a.index].name.clone(),
            strength: a.strength,
            weak: a.weak,
        })
        .collect();
    ranked.sort_by(|a, b| {
        a.weak
            .cmp(&b.weak)
            .then_with(|| b.strength.total_cmp(&a.strength))
    });
    ranked
}

// Refits without the term at `index`, or with it fixed at zero when it is in
// `fix_at_zero`.
fn drop_term(
    reduced: &ReducedSet,
    result: &FitOutcome,
    index: usize,
    vetting: &Vetting,
) -> Result<FitOutcome> {
    let mut terms = restart(result.model.terms());
    if vetting.fix_at_zero.contains(&terms[index].name.as_str()) {
        terms[index].value = 0.0;
        terms[index].fixed = true;
    } else {
        terms.remove(index);
    }
    fit_terms(reduced, terms, vetting.needed)
}

// The terms with fitted values kept as starting values and sigmas cleared.
pub(crate) fn restart(terms: &[ModelTerm]) -> Vec<ModelTerm> {
    terms
        .iter()
        .map(|t| ModelTerm {
            sigma: None,
            ..t.clone()
        })
        .collect()
}

// Fits `terms` with the default options.
pub(crate) fn fit_terms(
    reduced: &ReducedSet,
    terms: Vec<ModelTerm>,
    needed: ObservationsNeeded,
) -> Result<FitOutcome> {
    fit_with(reduced, &Model::new(terms)?, &FitOptions::default(), needed)
}
