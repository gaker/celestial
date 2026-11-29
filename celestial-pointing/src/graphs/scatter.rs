// GSCAT's data: the residuals as a scatter diagram.

use crate::error::{Error, Result};
use crate::model::Model;
use crate::observation::ReducedSet;

use super::{listing_rows, round_up_125, Component, GraphPoint};

// The radius limits of a scatter graph, in arcseconds.
const MIN_RADIUS: f64 = 0.1;
const MAX_RADIUS: f64 = 9999.9;

// GSCAT's two field orientations. `Equatorial` plots the east-west against
// the north-south component; `Horizontal` the left-right against the
// up-down component, which is the elevation residual.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScatterKind {
    Equatorial,
    Horizontal,
}

impl ScatterKind {
    pub(crate) fn from_code(code: &str) -> Option<Self> {
        match code.to_ascii_uppercase().as_str() {
            "E" => Some(Self::Equatorial),
            "A" => Some(Self::Horizontal),
            _ => None,
        }
    }

    // The components on the horizontal and the vertical axis.
    pub(crate) fn components(self) -> (Component, Component) {
        match self {
            Self::Equatorial => (Component::EastWest, Component::Declination),
            Self::Horizontal => (Component::LeftRight, Component::Elevation),
        }
    }
}

// GSCAT's data: points in arcseconds. `radial_rms` is the RMS distance of
// the points from the origin.
#[derive(Debug, Clone, PartialEq)]
pub struct ScatterGraph {
    pub kind: ScatterKind,
    pub radius: f64,
    pub radial_rms: f64,
    pub points: Vec<GraphPoint>,
}

pub(crate) fn scatter_graph(
    reduced: &ReducedSet,
    model: &Model,
    kind: ScatterKind,
    radius: Option<f64>,
) -> Result<ScatterGraph> {
    let (horizontal, vertical) = kind.components();
    let points: Vec<GraphPoint> = listing_rows(reduced, model)?
        .iter()
        .map(|row| GraphPoint {
            number: row.number,
            x: horizontal.of(row),
            y: vertical.of(row),
            beyond_pole: row.beyond_pole,
        })
        .collect();
    let squares: Vec<f64> = points.iter().map(|p| p.x * p.x + p.y * p.y).collect();
    let largest = squares.iter().copied().fold(0.0, libm::fmax);
    let radius = match radius {
        None => default_radius(libm::sqrt(largest)),
        Some(value) => checked_radius(value)?,
    };
    Ok(ScatterGraph {
        kind,
        radius,
        radial_rms: libm::sqrt(squares.iter().sum::<f64>() / squares.len() as f64),
        points,
    })
}

fn checked_radius(radius: f64) -> Result<f64> {
    if (MIN_RADIUS..=MAX_RADIUS).contains(&radius) {
        return Ok(radius);
    }
    Err(Error::Arguments {
        command: "GSCAT".to_string(),
        reason: format!("radius {radius} is not from {MIN_RADIUS} to {MAX_RADIUS}"),
    })
}

// The 1-2-5 rounding of the largest distance, within the radius limits.
fn default_radius(largest: f64) -> f64 {
    round_up_125(largest).clamp(MIN_RADIUS, MAX_RADIUS)
}

#[cfg(test)]
mod tests {
    use super::super::tests::reduced_and_model;
    use super::*;
    use crate::listing::residual_listing;

    #[test]
    fn scatter_points_pair_listing_components() {
        let (reduced, model) = reduced_and_model();
        let rows = residual_listing(&reduced, &model).unwrap();
        let equatorial = scatter_graph(&reduced, &model, ScatterKind::Equatorial, None).unwrap();
        let horizontal =
            scatter_graph(&reduced, &model, ScatterKind::Horizontal, Some(20.0)).unwrap();
        for ((e, a), row) in equatorial.points.iter().zip(&horizontal.points).zip(&rows) {
            assert_eq!([e.x, e.y, a.x, a.y], [row.dx, row.dd, row.ds, -row.dz]);
            assert_eq!([e.number, a.number], [row.number, row.number]);
        }
        let squares: Vec<f64> = rows.iter().map(|r| r.dx * r.dx + r.dd * r.dd).collect();
        let largest = squares.iter().copied().fold(0.0, libm::fmax);
        assert_eq!(equatorial.radius, default_radius(libm::sqrt(largest)));
        assert_eq!(
            equatorial.radial_rms,
            libm::sqrt(squares.iter().sum::<f64>() / 5.0)
        );
        assert_eq!(horizontal.radius, 20.0);
    }

    #[test]
    fn graphs_need_observations() {
        let (reduced, model) = reduced_and_model();
        let ids = reduced.ids();
        let empty = reduced.masked(&ids).unwrap();
        let error = scatter_graph(&empty, &model, ScatterKind::Equatorial, None).unwrap_err();
        assert!(matches!(error, Error::NoObservations), "{error:?}");
    }

    #[test]
    fn radius_outside_the_limits_is_an_error() {
        let (reduced, model) = reduced_and_model();
        for radius in [0.09, 10000.0, f64::NAN, f64::INFINITY] {
            let result = scatter_graph(&reduced, &model, ScatterKind::Horizontal, Some(radius));
            assert!(result.unwrap_err().is_arguments(), "{radius}");
        }
    }

    #[test]
    fn default_radius_rounds_up_within_the_limits() {
        assert_eq!(default_radius(0.0), 1.0);
        assert_eq!(default_radius(0.01), MIN_RADIUS);
        assert_eq!(default_radius(37.3), 50.0);
        assert_eq!(default_radius(6000.0), MAX_RADIUS);
    }
}
