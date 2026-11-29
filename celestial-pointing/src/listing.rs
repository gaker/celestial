use std::collections::BTreeSet;

use celestial_core::angle::wrap_pm_pi;
use celestial_core::constants::{ARCSEC_TO_RAD, HALF_PI, RAD_TO_DEG};
use celestial_core::math::angular_separation;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::astrometry::hadec_to_azel;
use crate::error::Result;
use crate::model::Model;
use crate::observation::{ObsId, ReducedObservation, ReducedSet};

pub const DEGREES_PER_HOUR: f64 = 15.0;

// `h_star`, `d_star`, `azimuth` and `zd` are the star's observed place in
// radians, azimuth north through east. The residuals are model minus star,
// in arcseconds: `dh` is the hour-angle difference and `dx` that times
// cos(star declination); `da` is the azimuth difference with azimuth
// increasing from south through east, so that `ds`, the left-right
// component, is `da` times cos(star elevation); `dz` is the zenith-distance
// component, and `dr` the chord 2 sin(arc / 2) of the great-circle distance.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct ListingRow {
    pub number: usize,
    pub h_star: f64,
    pub d_star: f64,
    pub azimuth: f64,
    pub zd: f64,
    pub beyond_pole: bool,
    pub dh: f64,
    pub dx: f64,
    pub dd: f64,
    pub da: f64,
    pub ds: f64,
    pub dz: f64,
    pub dr: f64,
}

impl ListingRow {
    // The star's hour angle `h_star` in hours.
    pub fn hour_angle_hours(&self) -> f64 {
        self.h_star * RAD_TO_DEG / DEGREES_PER_HOUR
    }
}

// Evaluates the model and lists each observation's residuals.
pub fn residual_listing(reduced: &ReducedSet, model: &Model) -> Result<Vec<ListingRow>> {
    let models = reduced.model_positions(model)?;
    reduced
        .observations
        .iter()
        .zip(models)
        .map(|(obs, model)| listing_row(obs, model, reduced.latitude))
        .collect()
}

// An SLIST row: an observation's residuals and whether it is masked.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct SlistRow {
    pub residuals: ListingRow,
    pub masked: bool,
}

// The root mean square of dX, dD and dR over `count` observations, in
// arcseconds.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct ResidualRms {
    pub count: usize,
    pub dx: f64,
    pub dd: f64,
    pub dr: f64,
}

// The observations SLIST lists at report threshold `threshold` arcsec, and
// the RMS over every unmasked observation, listed or not. None when every
// observation is masked.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct Slist {
    pub threshold: f64,
    pub rows: Vec<SlistRow>,
    pub rms: Option<ResidualRms>,
}

// Lists the observations of `reduced` whose radial error dR is at least
// `threshold` arcsec. Those in `mask` count as having zero radial error, so
// they are listed only at a zero threshold.
pub(crate) fn slist(
    reduced: &ReducedSet,
    model: &Model,
    mask: &BTreeSet<ObsId>,
    threshold: f64,
) -> Result<Slist> {
    let rows: Vec<SlistRow> = residual_listing(reduced, model)?
        .into_iter()
        .zip(&reduced.observations)
        .map(|(residuals, obs)| SlistRow {
            residuals,
            masked: mask.contains(&obs.id),
        })
        .collect();
    let rms = residual_rms(
        rows.iter()
            .filter(|row| !row.masked)
            .map(|row| &row.residuals),
    );
    let rows = rows
        .into_iter()
        .filter(|row| {
            let radial = if row.masked { 0.0 } else { row.residuals.dr };
            radial >= threshold
        })
        .collect();
    Ok(Slist {
        threshold,
        rows,
        rms,
    })
}

fn residual_rms<'a>(rows: impl Iterator<Item = &'a ListingRow>) -> Option<ResidualRms> {
    let (mut count, mut x, mut d, mut r) = (0_usize, 0.0, 0.0, 0.0);
    for row in rows {
        count += 1;
        x += row.dx * row.dx;
        d += row.dd * row.dd;
        r += row.dr * row.dr;
    }
    let n = count as f64;
    (count > 0).then(|| ResidualRms {
        count,
        dx: libm::sqrt(x / n),
        dd: libm::sqrt(d / n),
        dr: libm::sqrt(r / n),
    })
}

fn listing_row(
    obs: &ReducedObservation,
    (h_model, d_model): (f64, f64),
    latitude: f64,
) -> Result<ListingRow> {
    let (az_star, el_star) = hadec_to_azel(obs.h_star, obs.d_star, latitude)?;
    let (az_model, el_model) = hadec_to_azel(h_model, d_model, latitude)?;
    let dh = wrap_pm_pi(h_model - obs.h_star)?;
    let daz = wrap_pm_pi(az_model - az_star)?;
    Ok(ListingRow {
        number: obs.number,
        h_star: obs.h_star,
        d_star: obs.d_star,
        azimuth: az_star,
        zd: HALF_PI - el_star,
        beyond_pole: obs.position.beyond_pole(),
        dh: dh / ARCSEC_TO_RAD,
        dx: dh * libm::cos(obs.d_star) / ARCSEC_TO_RAD,
        dd: (d_model - obs.d_star) / ARCSEC_TO_RAD,
        da: -daz / ARCSEC_TO_RAD,
        ds: -daz * libm::cos(el_star) / ARCSEC_TO_RAD,
        dz: -(el_model - el_star) / ARCSEC_TO_RAD,
        dr: chord(angular_separation(h_model, d_model, obs.h_star, obs.d_star)) / ARCSEC_TO_RAD,
    })
}

// The straight-line distance between two unit vectors `arc` radians apart.
fn chord(arc: f64) -> f64 {
    2.0 * libm::sin(arc / 2.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::ModelTerm;
    use crate::observation::ObsId;
    use crate::terms::Position;

    const LATITUDE: f64 = 0.680804459834877;

    // The cgx-l 6-term fit.
    fn six_term() -> Vec<ModelTerm> {
        [
            ("IH", -18808.906104025515),
            ("ID", -3443.4890028310992),
            ("NP", -608.863754671785),
            ("CH", -1385.126604857467),
            ("ME", 471.3863831871174),
            ("MA", -3063.291816215766),
        ]
        .iter()
        .map(|&(name, value)| ModelTerm {
            name: name.into(),
            value,
            fixed: false,
            parallel: false,
            sigma: None,
        })
        .collect()
    }

    // cgx-l observation 5: its observed star place and mechanical reading.
    fn observation_5() -> ReducedSet {
        ReducedSet {
            latitude: LATITUDE,
            observations: vec![ReducedObservation {
                id: ObsId(5),
                number: 5,
                h_star: 1.2812730989427001,
                d_star: 1.3987073264231003,
                position: Position::from_mechanical(
                    1.3919189571102208,
                    1.4293852662717659,
                    LATITUDE,
                )
                .unwrap(),
            }],
            rejected: Vec::new(),
        }
    }

    #[test]
    fn listing_matches_cgxl_observation_5() {
        let rows = residual_listing(&observation_5(), &Model::new(six_term()).unwrap()).unwrap();
        let row = rows[0];
        assert_eq!(row.number, 5);
        assert!(!row.beyond_pole);
        assert_eq!(
            [row.dx, row.dd, row.ds, row.dz, row.dr],
            [
                -46.50840261966552,
                50.90252809070536,
                -57.221396314789416,
                -38.43530277845246,
                68.9276961569233
            ]
        );
        // dx is dh times cos(dec) and ds is da times cos(el): the hour-angle
        // and azimuth differences before the cosines are applied.
        assert_eq!([row.dh, row.da], [-271.59640031354206, -75.99920515955407]);
        let (az, el) = hadec_to_azel(row.h_star, row.d_star, LATITUDE).unwrap();
        assert_eq!([row.azimuth, row.zd], [az, HALF_PI - el]);
    }

    #[test]
    fn empty_set_lists_nothing() {
        let reduced = ReducedSet {
            latitude: LATITUDE,
            observations: Vec::new(),
            rejected: Vec::new(),
        };
        assert!(residual_listing(&reduced, &Model::new(six_term()).unwrap())
            .unwrap()
            .is_empty());
    }
}
