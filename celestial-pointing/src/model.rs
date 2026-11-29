#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};
use crate::evaluate::{coefficients, invert, parse_terms, sky_at, ParsedTerm};
use crate::frames::{MountReading, ObservedPlace, PierSide, VerticalAnchor};
use crate::terms::Term;

// `value` and `sigma` are in arcseconds. A parallel term is evaluated at the
// same position as the term before it; otherwise it is chained. A fixed term
// keeps its value during fitting.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct ModelTerm {
    pub name: String,
    pub value: f64,
    pub fixed: bool,
    pub parallel: bool,
    pub sigma: Option<f64>,
}

impl ModelTerm {
    // |value| / sigma. None without a sigma or with a zero sigma.
    pub fn strength(&self) -> Option<f64> {
        match self.sigma {
            Some(sigma) if sigma != 0.0 => Some(libm::fabs(self.value) / sigma),
            _ => None,
        }
    }
}

// Chained, floating, zero-valued terms.
pub fn model_from_names<S: AsRef<str>>(names: &[S]) -> Vec<ModelTerm> {
    names
        .iter()
        .map(|name| ModelTerm {
            name: name.as_ref().to_uppercase(),
            value: 0.0,
            fixed: false,
            parallel: false,
            sigma: None,
        })
        .collect()
}

// A pointing model: ordered terms whose names all parse and whose
// coefficients are finite. The parsed terms and the coefficients in radians
// are kept for evaluation.
#[derive(Debug, Clone, PartialEq, Default)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(try_from = "Vec<ModelTerm>", into = "Vec<ModelTerm>")
)]
pub struct Model {
    terms: Vec<ModelTerm>,
    parsed: Vec<ParsedTerm>,
    values: Vec<f64>,
}

impl Model {
    // Fails with Error::UnsupportedTerm for a name that does not parse, and
    // Error::NotFinite for a coefficient that is not finite.
    pub fn new(terms: Vec<ModelTerm>) -> Result<Self> {
        let parsed = parse_terms(&terms)?;
        let values = coefficients(&terms)?;
        Ok(Self {
            terms,
            parsed,
            values,
        })
    }

    pub fn terms(&self) -> &[ModelTerm] {
        &self.terms
    }

    pub(crate) fn into_terms(self) -> Vec<ModelTerm> {
        self.terms
    }

    // The index of the term that parses to the same term as `name`, so HDSH1
    // finds HDSH. Fails when `name` does not parse.
    pub(crate) fn position(&self, name: &str) -> Result<Option<usize>> {
        let term: Term = name.parse()?;
        Ok(self.parsed.iter().position(|parsed| parsed.term == term))
    }

    // The model with chained, floating, zero-valued terms appended for the
    // names it does not already have, and the named terms it has set
    // floating. Every name must parse.
    pub(crate) fn with_added<S: AsRef<str>>(&self, names: &[S]) -> Result<Self> {
        let mut model = self.clone();
        for name in names {
            match model.position(name.as_ref())? {
                Some(index) => model.terms[index].fixed = false,
                None => {
                    let mut terms = model.into_terms();
                    terms.extend(model_from_names(&[name]));
                    model = Self::new(terms)?;
                }
            }
        }
        Ok(model)
    }

    // The model without the named terms. Every name must parse and be in the
    // model.
    pub(crate) fn without<S: AsRef<str>>(&self, names: &[S]) -> Result<Self> {
        let indices = self.present_indices(names)?;
        let terms = self
            .terms
            .iter()
            .enumerate()
            .filter(|(index, _)| !indices.contains(index))
            .map(|(_, term)| term.clone())
            .collect();
        Self::new(terms)
    }

    // The model with the named terms' fixed flags set to `fixed`. Every name
    // must parse and be in the model.
    pub(crate) fn with_fixed<S: AsRef<str>>(&self, names: &[S], fixed: bool) -> Result<Self> {
        let mut model = self.clone();
        for index in self.present_indices(names)? {
            model.terms[index].fixed = fixed;
        }
        Ok(model)
    }

    // The positions of the named terms. Every name must parse, and then every
    // name must be in the model.
    fn present_indices<S: AsRef<str>>(&self, names: &[S]) -> Result<Vec<usize>> {
        let positions = names
            .iter()
            .map(|name| self.position(name.as_ref()))
            .collect::<Result<Vec<_>>>()?;
        names
            .iter()
            .zip(positions)
            .map(|(name, position)| {
                position.ok_or_else(|| Error::TermNotInModel(name.as_ref().to_uppercase()))
            })
            .collect()
    }

    pub(crate) fn parsed(&self) -> &[ParsedTerm] {
        &self.parsed
    }

    // The coefficients in radians, in model order.
    pub(crate) fn values(&self) -> &[f64] {
        &self.values
    }

    // The observed place the mount points at, from a mount reading at a site
    // at `latitude` radians: the model as fitted, telescope to star. `anchor`
    // is where the vertical shift is computed: the observed star when known.
    // At the fixed point it is computed at the result, which `sky_to_mount`
    // inverts. Error::GeometryInverseNoConvergence reports a vertical shift
    // that cannot be mapped to the mount reading.
    pub fn mount_to_sky(
        &self,
        reading: MountReading,
        anchor: VerticalAnchor,
        latitude: f64,
    ) -> Result<ObservedPlace> {
        sky_at(reading, latitude, self.parsed(), self.values(), anchor)
    }

    // The mount reading on pier side `side` that points the model at an
    // observed place, by Newton iteration. The hour angle and declination are
    // wrapped to [-pi, pi].
    pub fn sky_to_mount(
        &self,
        target: ObservedPlace,
        side: PierSide,
        latitude: f64,
    ) -> Result<MountReading> {
        Ok(invert(target, side, latitude, self.parsed(), self.values())?.reading)
    }
}

impl TryFrom<Vec<ModelTerm>> for Model {
    type Error = crate::error::Error;

    fn try_from(terms: Vec<ModelTerm>) -> Result<Self> {
        Self::new(terms)
    }
}

impl From<Model> for Vec<ModelTerm> {
    fn from(model: Model) -> Self {
        model.terms
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn term(name: &str, value: f64) -> ModelTerm {
        ModelTerm {
            name: name.into(),
            value,
            fixed: false,
            parallel: false,
            sigma: None,
        }
    }

    #[test]
    fn model_from_names_builds_floating_chained_terms() {
        let terms = model_from_names(&["ih", "ID"]);
        assert_eq!(terms, [term("IH", 0.0), term("ID", 0.0)]);
    }

    #[test]
    fn new_rejects_unsupported_terms_and_non_finite_coefficients() {
        let error = Model::new(vec![term("IH", 1.0), term("TX20", 1.0)]).unwrap_err();
        assert!(matches!(error, Error::UnsupportedTerm(ref name) if name == "TX20"));
        let error = Model::new(vec![term("IH", f64::NAN)]).unwrap_err();
        assert!(matches!(error, Error::NotFinite { .. }), "{error:?}");
        assert_eq!(Model::new(Vec::new()).unwrap(), Model::default());
    }

    #[test]
    fn position_matches_parsed_terms() {
        let model = Model::new(vec![term("IH", 1.0), term("HDSH", 2.0)]).unwrap();
        assert_eq!(model.position("hdsh1").unwrap(), Some(1));
        assert_eq!(model.position("ID").unwrap(), None);
        assert!(model.position("XYZZY").is_err());
        assert_eq!(
            model.values()[1],
            2.0 * celestial_core::constants::ARCSEC_TO_RAD
        );
    }
}
