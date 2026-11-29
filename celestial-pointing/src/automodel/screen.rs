// Automodel's screen: the linearized significance of each candidate group
// at the current fit, which orders the groups for the trial fits.

use std::collections::HashSet;

use super::{floating_count, max_terms};
use crate::error::{Error, Result};
use crate::evaluate::ChainState;
use crate::fit::{FitOutcome, Fitter, JACOBIAN_STEP};
use crate::jacobian::{appended_column, appended_starts};
use crate::model::{model_from_names, Model, ModelTerm};
use crate::observation::ReducedSet;
use crate::parallel::map_in_order;
use crate::svd::{dot, svd, Svd};
use crate::vetting::restart;

// Singular values at or below this fraction of the largest are dropped when
// inverting the normal matrix and the covariance block in the screen.
const PSEUDO_INVERSE_CUTOFF: f64 = 1e-15;

// Each group that fits in the model, as (screen significance, new names,
// index in `groups`), best first. Ties go to the greater new names, then the
// greater group, then the earlier group. The candidate columns, one per
// name, and then the groups' significances are computed on threads, and
// the significances are read in group order, so the first error in group
// order is returned.
pub(super) fn screened_groups(
    reduced: &ReducedSet,
    result: &FitOutcome,
    groups: &[Vec<String>],
) -> Result<Vec<(f64, Vec<String>, usize)>> {
    let screen = Screen::new(reduced, result)?;
    let (eligible, names) = eligible_groups(reduced, result, groups);
    let columns = map_in_order(&names, |name| screen.column(name));
    let scores = map_in_order(&eligible, |(_, columns_of, _)| {
        let mut extra = Vec::with_capacity(columns_of.len());
        for &k in columns_of {
            extra.push(match &columns[k] {
                Ok(column) => column.clone(),
                // Recomputed to return the error in this group's place.
                Err(_) => screen.column(names[k])?,
            });
        }
        screen.significance(extra)
    });
    let mut screened = Vec::with_capacity(eligible.len());
    for ((new, _, index), score) in eligible.into_iter().zip(scores) {
        let score = score?;
        if !score.is_finite() {
            return Err(Error::NotFinite {
                quantity: format!("screen significance of {}", new.join(" ")),
            });
        }
        screened.push((score, new, index));
    }
    screened.sort_by(|a, b| {
        b.0.partial_cmp(&a.0)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| b.1.cmp(&a.1))
            .then_with(|| groups[b.2].cmp(&groups[a.2]))
    });
    Ok(screened)
}

// A group the screen scores: its names not in the model, the index in
// `names` of each, and its index in `groups`.
type Eligible = (Vec<String>, Vec<usize>, usize);

// The groups with new names that fit in the model, in group order, and
// every new name once, in order of first use.
fn eligible_groups<'g>(
    reduced: &ReducedSet,
    result: &FitOutcome,
    groups: &'g [Vec<String>],
) -> (Vec<Eligible>, Vec<&'g str>) {
    let present: HashSet<&str> = result
        .model
        .terms()
        .iter()
        .map(|t| t.name.as_str())
        .collect();
    let count = reduced.observations.len();
    let room = max_terms(count).saturating_sub(floating_count(result));
    let mut names: Vec<&str> = Vec::new();
    let mut eligible = Vec::new();
    for (index, group) in groups.iter().enumerate() {
        let new: Vec<&str> = group
            .iter()
            .map(String::as_str)
            .filter(|name| !present.contains(name))
            .collect();
        if new.is_empty() || new.len() > room {
            continue;
        }
        let columns_of = new
            .iter()
            .map(|name| match names.iter().position(|n| n == name) {
                Some(k) => k,
                None => {
                    names.push(name);
                    names.len() - 1
                }
            })
            .collect();
        let new = new.into_iter().map(String::from).collect();
        eligible.push((new, columns_of, index));
    }
    (eligible, names)
}

// Linearized significance of candidate terms at the current solution. The
// model's Jacobian and residuals are computed once; each candidate adds one
// numerical derivative column. Each observation's chain state after the
// model's terms is kept, so a candidate column steps only the candidate.
struct Screen<'a> {
    reduced: &'a ReducedSet,
    terms: Vec<ModelTerm>,
    starts: Vec<(usize, ChainState)>,
    base: Vec<Vec<f64>>,
    r: Vec<f64>,
}

impl<'a> Screen<'a> {
    fn new(reduced: &'a ReducedSet, result: &FitOutcome) -> Result<Self> {
        let terms = restart(result.model.terms());
        let model = Model::new(terms.clone())?;
        let values = model.values().to_vec();
        let fitter = Fitter::new(reduced, &model)?;
        Ok(Self {
            reduced,
            base: fitter.jacobian(&values)?,
            r: fitter.residuals(&values)?,
            starts: appended_starts(reduced, model.parsed(), &values),
            terms,
        })
    }

    // The derivative column of `name` appended to the model at zero.
    fn column(&self, name: &str) -> Result<Vec<f64>> {
        let mut terms = self.terms.clone();
        terms.extend(model_from_names(&[name]));
        let model = Model::new(terms)?;
        Fitter::new(self.reduced, &model)?;
        appended_column(
            self.reduced,
            &self.starts,
            model.parsed(),
            model.values(),
            JACOBIAN_STEP,
        )
    }

    // The group's joint significance sqrt(b' C^-1 b), where b holds its
    // least-squares coefficients next to the current model and C their
    // covariance. For one term it is |b| / sigma. `extra` holds the group's
    // columns.
    fn significance(&self, extra: Vec<Vec<f64>>) -> Result<f64> {
        let k = extra.len();
        let mut jac = self.base.clone();
        jac.extend(extra);
        let rows = self.r.len();
        let n = jac.len();
        let decomposition = svd(&jac)?;
        let lstsq_cutoff = f64::EPSILON * rows.max(n) as f64;
        let coeffs = decomposition.solve(&self.r, &decomposition.truncated_inverse(lstsq_cutoff));
        let variance =
            residual_square_sum(&jac, &coeffs, &self.r) / self.reduced.observations.len() as f64;
        let gram: Vec<Vec<f64>> = jac
            .iter()
            .map(|cj| jac.iter().map(|ci| dot(ci, cj)).collect())
            .collect();
        let gram_inverse = PseudoInverse::of(&gram)?;
        let covariance: Vec<Vec<f64>> = (n - k..n)
            .map(|j| {
                (n - k..n)
                    .map(|i| gram_inverse.at(i, j) * variance)
                    .collect()
            })
            .collect();
        let b = &coeffs[n - k..];
        let quadratic = PseudoInverse::of(&covariance)?.quadratic_form(b);
        Ok(libm::sqrt(quadratic.max(0.0)))
    }
}

// The sum of squares of r - J x, with J stored by columns.
fn residual_square_sum(jac: &[Vec<f64>], x: &[f64], r: &[f64]) -> f64 {
    r.iter()
        .enumerate()
        .map(|(i, ri)| {
            let fitted: f64 = jac.iter().zip(x).map(|(c, xj)| c[i] * xj).sum();
            let d = ri - fitted;
            d * d
        })
        .sum()
}

// The pseudo-inverse V diag(1/s) U^T of a square matrix, dropping singular
// values at or below PSEUDO_INVERSE_CUTOFF times the largest.
struct PseudoInverse {
    decomposition: Svd,
    inverse: Vec<f64>,
}

impl PseudoInverse {
    fn of(columns: &[Vec<f64>]) -> Result<Self> {
        let decomposition = svd(columns)?;
        let inverse = decomposition.truncated_inverse(PSEUDO_INVERSE_CUTOFF);
        Ok(Self {
            decomposition,
            inverse,
        })
    }

    fn at(&self, i: usize, j: usize) -> f64 {
        let d = &self.decomposition;
        d.v.iter()
            .zip(&d.u)
            .zip(&self.inverse)
            .map(|((v, u), inv)| v[i] * inv * u[j])
            .sum()
    }

    fn quadratic_form(&self, b: &[f64]) -> f64 {
        let d = &self.decomposition;
        d.v.iter()
            .zip(&d.u)
            .zip(&self.inverse)
            .map(|((v, u), inv)| dot(b, v) * inv * dot(u, b))
            .sum()
    }
}
