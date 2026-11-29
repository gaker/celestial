// The basic-term schedule a live pointing run refits with after each star,
// for German equatorial mounts. The schedule grows the model with the number
// of stars kept:
//
// | Stars kept | Terms tried       | Steps                       |
// |------------|-------------------|-----------------------------|
// | 1, 2       | IH ID             | fit                         |
// | 3          | IH ID CH          | fit, vet, float ID, fit     |
// | 4, 5       | IH ID CH ME MA    | fit, vet, float ID, fit     |
// | 6 or more  | IH ID NP CH ME MA | fit, vet, float ID, fit     |
//
// Vetting may drop any term, ID included; a dropped term leaves the model.
// If ID was dropped it is added back, starting from zero, for the last fit.
// While there are no more stars than floating terms the PSD is undefined, and
// vetting drops only terms below 2 sigma. With few stars, the fit
// without a large term may not converge; vetting then keeps that term. Each
// step starts the terms already in the model from their fitted values and
// the others, including terms dropped earlier, from zero.

use std::collections::BTreeSet;

use crate::error::Result;
use crate::fit::ObservationsNeeded;
use crate::model::{Model, ModelTerm};
use crate::observation::{ObsId, ObservationSet, ReducedSet};
use crate::vetting::{fit_terms, restart, vet, Vetting};

use super::RampFit;

// The index error that is fitted again after vetting.
const ALWAYS_FITTED: &str = "ID";

pub(super) fn reduced(set: &ObservationSet, mask: &BTreeSet<ObsId>) -> Result<ReducedSet> {
    let mask: Vec<ObsId> = mask.iter().copied().collect();
    set.reduce()?.masked(&mask)
}

// The terms the schedule tries for `kept` observations, in chain order.
pub(super) fn ramp_terms(kept: usize) -> &'static [&'static str] {
    match kept {
        0 => &[],
        1 | 2 => &["IH", "ID"],
        3 => &["IH", "ID", "CH"],
        4 | 5 => &["IH", "ID", "CH", "ME", "MA"],
        _ => &["IH", "ID", "NP", "CH", "ME", "MA"],
    }
}

// Refits `set` without the masked observations by the schedule, starting
// from `previous`.
pub(super) fn ramp(
    set: &ObservationSet,
    mask: &BTreeSet<ObsId>,
    previous: &Model,
) -> Result<RampFit> {
    let reduced = reduced(set, mask)?;
    let names = ramp_terms(reduced.len());
    if names.is_empty() {
        return Ok(RampFit {
            model: Model::default(),
            fit: None,
            log: Vec::new(),
        });
    }
    let needed = ObservationsNeeded::TwoResidualsPerTerm;
    let mut result = fit_terms(&reduced, starting_terms(previous, names)?, needed)?;
    let mut log = Vec::new();
    if reduced.len() >= 3 {
        result = vet(&reduced, result, &Vetting::live_run(), &mut log)?;
        let terms = with_always_fitted(restart(result.model.terms()), names, &mut log);
        result = fit_terms(&reduced, terms, needed)?;
    }
    Ok(RampFit {
        model: result.model.clone(),
        fit: Some(result),
        log,
    })
}

// `terms` with ALWAYS_FITTED added back, floating from zero, when vetting
// removed it. It goes where `names` puts it; `terms` keep the order of
// `names`.
fn with_always_fitted(
    mut terms: Vec<ModelTerm>,
    names: &[&str],
    log: &mut Vec<String>,
) -> Vec<ModelTerm> {
    if terms.iter().any(|t| t.name == ALWAYS_FITTED) {
        return terms;
    }
    let place = names.iter().position(|name| *name == ALWAYS_FITTED);
    let before = &names[..place.unwrap_or(names.len())];
    let index = terms
        .iter()
        .take_while(|t| before.contains(&t.name.as_str()))
        .count();
    terms.insert(index, floating(ALWAYS_FITTED, 0.0));
    log.push(format!("float {ALWAYS_FITTED}"));
    terms
}

// The schedule's terms, floating: each starts from its value in `previous`
// when it is there, otherwise from zero.
pub(super) fn starting_terms(previous: &Model, names: &[&str]) -> Result<Vec<ModelTerm>> {
    names
        .iter()
        .map(|name| {
            let value = match previous.position(name)? {
                Some(index) => previous.terms()[index].value,
                None => 0.0,
            };
            Ok(floating(name, value))
        })
        .collect()
}

fn floating(name: &str, value: f64) -> ModelTerm {
    ModelTerm {
        name: name.to_string(),
        value,
        fixed: false,
        parallel: false,
        sigma: None,
    }
}
