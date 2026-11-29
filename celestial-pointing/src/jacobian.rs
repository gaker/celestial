// The numerical Jacobian of the fit residuals: central differences of minus
// the residuals, one column per floating term. Each observation's chain is
// stepped once at the unshifted coefficients, and each column's evaluation
// resumes from the chain state before its term. The terms before it read the
// same coefficients, so that state is the one a full evaluation reaches.

use crate::error::{Error, Result};
use crate::evaluate::{chain_states, params_from, ChainState, ParsedTerm};
use crate::geometry::Place;
use crate::observation::{ReducedObservation, ReducedSet};

// Where a column evaluation failed: the column, 0 for the plus shift or 1
// for the minus shift, and the observation. Columns are evaluated in this
// order, so the least failure is the error to return.
type FailureAt = (usize, usize, usize);

// The residuals at some coefficients, east-west for every observation then
// north-south, in radians; each observation's model place; and its chain
// states from `chain_states`, which the Jacobian at the same coefficients
// resumes from.
pub(crate) struct Evaluation {
    pub(crate) r: Vec<f64>,
    pub(crate) places: Vec<Place>,
    chains: Vec<Vec<ChainState>>,
}

// The residuals and model places at `values`. Fails with the first
// observation's error, in the order a model place is computed: the star
// place, the chain, then the mount-to-sky geometry.
pub(crate) fn evaluate(
    reduced: &ReducedSet,
    terms: &[ParsedTerm],
    values: &[f64],
) -> Result<Evaluation> {
    let latitude = reduced.latitude;
    let count = reduced.observations.len();
    let mut r = vec![0.0; 2 * count];
    let mut places = Vec::with_capacity(count);
    let mut chains = Vec::with_capacity(count);
    for (row, obs) in reduced.observations.iter().enumerate() {
        let anchor = obs.anchor()?;
        let mut states = Vec::with_capacity(terms.len() + 1);
        chain_states(&obs.position, latitude, terms, values, &mut states);
        // After the last term, or before the step that fails, which
        // params_from repeats.
        let last = states.len() - 1;
        let params = params_from(states[last], last, latitude, terms, values)?;
        let place = obs.sky_from(latitude, &params, anchor)?;
        (r[row], r[count + row]) = obs.residual(place);
        places.push(place);
        chains.push(states);
    }
    Ok(Evaluation { r, places, chains })
}

// Each observation's chain states at `values`, for `jacobian`.
pub(crate) fn chains_at(
    reduced: &ReducedSet,
    terms: &[ParsedTerm],
    values: &[f64],
) -> Vec<Vec<ChainState>> {
    reduced
        .observations
        .iter()
        .map(|obs| {
            let mut states = Vec::with_capacity(terms.len() + 1);
            chain_states(&obs.position, reduced.latitude, terms, values, &mut states);
            states
        })
        .collect()
}

// The Jacobian at `values`, resuming from `chains`, which must be the chain
// states at `values`: those of `chains_at`, or of an `Evaluation` at
// `values`.
pub(crate) fn jacobian(
    reduced: &ReducedSet,
    terms: &[ParsedTerm],
    floating: &[usize],
    values: &[f64],
    step: f64,
    chains: Chains,
) -> Result<Vec<Vec<f64>>> {
    let count = reduced.observations.len();
    let mut columns = vec![vec![0.0; 2 * count]; floating.len()];
    if floating.is_empty() {
        return Ok(columns);
    }
    let mut first_failure: Option<(FailureAt, Error)> = None;
    let mut rows = Rows {
        latitude: reduced.latitude,
        terms,
        floating,
        values,
        step,
        shifted: values.to_vec(),
    };
    let states = chains.per_observation();
    for (row, (obs, states)) in reduced.observations.iter().zip(states).enumerate() {
        let Err((column, sign, error)) = rows.fill(obs, states, row, count, &mut columns) else {
            continue;
        };
        let at = (column, sign, row);
        if first_failure.as_ref().is_none_or(|(first, _)| at < *first) {
            first_failure = Some((at, error));
        }
    }
    match first_failure {
        Some((_, error)) => Err(error),
        None => Ok(columns),
    }
}

// The chain states a Jacobian resumes from.
pub(crate) enum Chains<'a> {
    Computed(Vec<Vec<ChainState>>),
    Of(&'a Evaluation),
}

impl Chains<'_> {
    fn per_observation(&self) -> &[Vec<ChainState>] {
        match self {
            Chains::Computed(chains) => chains,
            Chains::Of(evaluation) => &evaluation.chains,
        }
    }
}

// The inputs of one Jacobian and the coefficients shifted for a column.
struct Rows<'a> {
    latitude: f64,
    terms: &'a [ParsedTerm],
    floating: &'a [usize],
    values: &'a [f64],
    step: f64,
    shifted: Vec<f64>,
}

impl Rows<'_> {
    // Fills row `row` (east-west) and `count + row` (north-south) of every
    // column from the observation's chain `states`. Fails with the first
    // column and shift that fail.
    fn fill(
        &mut self,
        obs: &ReducedObservation,
        states: &[ChainState],
        row: usize,
        count: usize,
        columns: &mut [Vec<f64>],
    ) -> std::result::Result<(), (usize, usize, Error)> {
        let anchor = obs.anchor().map_err(|error| (0, 0, error))?;
        let (latitude, terms) = (self.latitude, self.terms);
        for (column, &k) in self.floating.iter().enumerate() {
            let start = k.min(states.len() - 1);
            let state = states[start];
            let residual = |value: f64, shifted: &mut [f64]| {
                shifted[k] = value;
                let params = params_from(state, start, latitude, terms, shifted)?;
                Ok::<_, Error>(obs.residual(obs.sky_from(latitude, &params, anchor)?))
            };
            let plus = residual(self.values[k] + self.step, &mut self.shifted);
            let minus = residual(self.values[k] - self.step, &mut self.shifted);
            self.shifted[k] = self.values[k];
            let plus = plus.map_err(|error| (column, 0, error))?;
            let minus = minus.map_err(|error| (column, 1, error))?;
            columns[column][row] = (minus.0 - plus.0) / (2.0 * self.step);
            columns[column][count + row] = (minus.1 - plus.1) / (2.0 * self.step);
        }
        Ok(())
    }
}

// Where each observation's chain resumes for a term appended to a model: the
// index of the term the state is before and the state. It is the state after
// the model's last term, or the state before the step that fails.
pub(crate) fn appended_starts(
    reduced: &ReducedSet,
    terms: &[ParsedTerm],
    values: &[f64],
) -> Vec<(usize, ChainState)> {
    let mut states = Vec::with_capacity(terms.len() + 1);
    reduced
        .observations
        .iter()
        .map(|obs| {
            chain_states(&obs.position, reduced.latitude, terms, values, &mut states);
            let start = states.len() - 1;
            (start, states[start])
        })
        .collect()
}

// The Jacobian column of the last of `terms`, a floating term at zero
// appended to the model `starts` was computed for. `values` holds the
// model's coefficients and a zero for the appended term. The plus shift is
// evaluated for every observation before the minus shift, and the first
// failure is returned.
pub(crate) fn appended_column(
    reduced: &ReducedSet,
    starts: &[(usize, ChainState)],
    terms: &[ParsedTerm],
    values: &[f64],
    step: f64,
) -> Result<Vec<f64>> {
    let k = values.len() - 1;
    let mut shifted = values.to_vec();
    shifted[k] = values[k] + step;
    let plus = appended_residuals(reduced, starts, terms, &shifted)?;
    shifted[k] = values[k] - step;
    let minus = appended_residuals(reduced, starts, terms, &shifted)?;
    Ok(minus
        .iter()
        .zip(&plus)
        .map(|(m, p)| (m - p) / (2.0 * step))
        .collect())
}

// The residuals, east-west then north-south, with each chain resumed from
// `starts`.
fn appended_residuals(
    reduced: &ReducedSet,
    starts: &[(usize, ChainState)],
    terms: &[ParsedTerm],
    values: &[f64],
) -> Result<Vec<f64>> {
    let latitude = reduced.latitude;
    let count = reduced.observations.len();
    let mut residuals = vec![0.0; 2 * count];
    for (row, (obs, &(start, state))) in reduced.observations.iter().zip(starts).enumerate() {
        let anchor = obs.anchor()?;
        let params = params_from(state, start, latitude, terms, values)?;
        let (x, d) = obs.residual(obs.sky_from(latitude, &params, anchor)?);
        residuals[row] = x;
        residuals[count + row] = d;
    }
    Ok(residuals)
}
