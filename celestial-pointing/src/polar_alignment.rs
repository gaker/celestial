// How to move a mount's polar axis, from the ME and MA terms of a fit.
//
// Refraction lifts the celestial pole, and the polar axis is best aligned
// with the refracted pole. A mount aligned that way has ME equal to
// `me_target`: minus the lift in the northern hemisphere and plus the lift
// in the southern. The ideal MA is zero in both hemispheres.

use celestial_coords::frames::topocentric::refraction::weather::Weather;
use celestial_core::constants::{ARCSEC_TO_RAD, DEG_TO_RAD, HALF_PI};

use crate::astrometry::{finite, RefractionModelKind};
use crate::error::{Error, Result};
use crate::fit::FitOutcome;
use crate::observation::HORIZON;
use crate::run_params::RunParams;

// An adjustment and its sigma, in arcseconds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Adjustment {
    pub arcsec: f64,
    pub sigma: f64,
}

// `me_target` is in arcseconds. `raise_polar_axis` raises the polar axis
// above the horizon by its amount; a negative amount lowers it. In the
// northern hemisphere it is ME - me_target, and in the southern
// me_target - ME. `rotate_anticlockwise` turns the mount in azimuth,
// anticlockwise as seen from above; a negative amount turns it clockwise.
// It is MA / cos(latitude) in both hemispheres. Each sigma is that of the
// fitted term, scaled the same way; `me_target` has none. An adjustment is
// None when its term is not in the model or is fixed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolarAlignment {
    pub me_target: f64,
    pub raise_polar_axis: Option<Adjustment>,
    pub rotate_anticlockwise: Option<Adjustment>,
}

impl PolarAlignment {
    // The adjustments for the fitted model in `fit`, at the latitude of
    // `run`, with the pole's lift computed from the weather of `run` by
    // `refraction_model`. Fails with Error::MissingWeather when `run` lacks
    // the weather, and with Error::PolarAlignmentLatitude when the pole is
    // less than 10 degrees above the horizon, where the refraction formula
    // is unreliable, or the latitude is beyond +-90 degrees.
    pub fn from_fit(
        fit: &FitOutcome,
        run: &RunParams,
        refraction_model: RefractionModelKind,
    ) -> Result<Self> {
        let latitude = run.latitude;
        check_latitude(latitude)?;
        let weather = run.require_weather()?;
        let lift = refracted_pole_lift(latitude, &weather, refraction_model)?;
        let north = latitude > 0.0;
        let me_target = if north { -lift } else { lift };
        let raise_polar_axis = fitted(fit, "ME")?.map(|(me, sigma)| Adjustment {
            arcsec: if north {
                me - me_target
            } else {
                me_target - me
            },
            sigma,
        });
        let cos_latitude = libm::cos(latitude);
        let rotate_anticlockwise = fitted(fit, "MA")?.map(|(ma, sigma)| Adjustment {
            arcsec: ma / cos_latitude,
            sigma: sigma / cos_latitude,
        });
        Ok(Self {
            me_target,
            raise_polar_axis,
            rotate_anticlockwise,
        })
    }
}

// How far refraction lifts the celestial pole at `latitude` radians, in
// arcseconds: the true pole's zenith distance minus the zenith distance at
// which `model` sees it in `weather`.
fn refracted_pole_lift(
    latitude: f64,
    weather: &Weather,
    model: RefractionModelKind,
) -> Result<f64> {
    let vacuum = HALF_PI - libm::fabs(latitude);
    let observed = model.observed_zd(weather, vacuum)?;
    finite("refracted pole lift", (vacuum - observed) / ARCSEC_TO_RAD)
}

// The pole's elevation is |latitude|.
fn check_latitude(latitude: f64) -> Result<()> {
    finite("latitude", latitude)?;
    let elevation = libm::fabs(latitude);
    if (HORIZON..=HALF_PI).contains(&elevation) {
        Ok(())
    } else {
        Err(Error::PolarAlignmentLatitude {
            latitude_deg: latitude / DEG_TO_RAD,
            limit_deg: HORIZON / DEG_TO_RAD,
        })
    }
}

// The value and sigma of the named term, or None when the model lacks it or
// it is fixed.
fn fitted(fit: &FitOutcome, name: &str) -> Result<Option<(f64, f64)>> {
    let Some(index) = fit.model.position(name)? else {
        return Ok(None);
    };
    let term = &fit.model.terms()[index];
    if term.fixed {
        return Ok(None);
    }
    Ok(term.sigma.map(|sigma| (term.value, sigma)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{model_from_names, Model};
    use crate::run_params::RunWeather;

    // Standard conditions: 10 C, humidity 0.5, 0.55 um, pressure estimated
    // from the height.
    fn standard(latitude_deg: f64, height_m: f64) -> RunParams {
        RunParams {
            latitude: latitude_deg * DEG_TO_RAD,
            date: None,
            weather: RunWeather {
                temperature_c: Some(10.0),
                pressure_hpa: None,
                height_m: Some(height_m),
                humidity: 0.5,
                wavelength_um: 0.55,
                lapse_rate: 0.0065,
            },
        }
    }

    // A fit whose model has the given (name, value, sigma) terms; a term
    // with no sigma is fixed.
    fn fit_of(terms: &[(&str, f64, Option<f64>)]) -> FitOutcome {
        let names: Vec<&str> = terms.iter().map(|t| t.0).collect();
        let mut model = model_from_names(&names);
        for (term, (_, value, sigma)) in model.iter_mut().zip(terms) {
            term.value = *value;
            term.sigma = *sigma;
            term.fixed = sigma.is_none();
        }
        FitOutcome {
            model: Model::new(model).unwrap(),
            residual_x: Vec::new(),
            residual_d: Vec::new(),
            rms: 0.0,
            psd: 0.0,
            iterations: 0,
            singular_values: Vec::new(),
        }
    }

    fn me_target(latitude_deg: f64, height_m: f64, kind: RefractionModelKind) -> f64 {
        PolarAlignment::from_fit(&fit_of(&[]), &standard(latitude_deg, height_m), kind)
            .unwrap()
            .me_target
    }

    // Cells of the manual's table of the pole's lift, with the computed
    // lift beside each. The table rounds to 1"; its atmosphere is not stated,
    // and these differ from it by up to 10.6" at 10 deg latitude.
    #[test]
    fn me_target_at_table_cells() {
        use RefractionModelKind::{Ciddor, ClosedForm, HohenkerkSinclair};
        // (latitude deg, height m, table arcsec, model, computed target)
        let cells = [
            (40.0, 500.0, 63.0, Ciddor, -65.19303155250017),
            (40.0, 500.0, 63.0, HohenkerkSinclair, -65.19914561011798),
            (40.0, 500.0, 63.0, ClosedForm, -65.20543273187343),
            (-35.0, 250.0, 78.0, Ciddor, 80.40454827246825),
            (60.0, 0.0, 32.0, Ciddor, -33.576270319717),
            (20.0, 2000.0, 125.0, HohenkerkSinclair, -125.61677308890303),
            (85.0, 4000.0, 3.0, Ciddor, -3.2713841214116592),
            (10.0, 0.0, 305.0, ClosedForm, -315.605650017437),
        ];
        for (latitude, height, _table, kind, expected) in cells {
            assert_eq!(
                me_target(latitude, height, kind),
                expected,
                "{latitude} {height} {kind:?}"
            );
        }
    }

    // The manual's examples: ME +150" at 40 deg north, 500 m, raises the
    // axis by 150 - (-63) = 213"; ME +181" at 35 deg south, 250 m, lowers it
    // by 181 - 78 = 103". The computed targets are -65.2" and +80.4".
    #[test]
    fn raise_follows_the_hemisphere() {
        let fit = fit_of(&[("IH", 10.0, Some(1.0)), ("ME", 150.0, Some(4.0))]);
        let north =
            PolarAlignment::from_fit(&fit, &standard(40.0, 500.0), RefractionModelKind::Ciddor)
                .unwrap();
        let raise = north.raise_polar_axis.unwrap();
        assert_eq!(raise.arcsec, 150.0 - north.me_target);
        assert_eq!(raise.sigma, 4.0);
        assert!(north.me_target < 0.0 && raise.arcsec > 0.0);

        let fit = fit_of(&[("ME", 181.0, Some(4.0))]);
        let south =
            PolarAlignment::from_fit(&fit, &standard(-35.0, 250.0), RefractionModelKind::Ciddor)
                .unwrap();
        let raise = south.raise_polar_axis.unwrap();
        assert_eq!(raise.arcsec, south.me_target - 181.0);
        assert!(south.me_target > 0.0 && raise.arcsec < 0.0);
    }

    // MA +93" at 40 deg turns the mount 93 / cos 40 deg anticlockwise in
    // either hemisphere, and the sigma scales the same way.
    #[test]
    fn rotation_is_ma_over_cos_latitude() {
        let fit = fit_of(&[("MA", 93.0, Some(3.0))]);
        for latitude in [40.0, -40.0] {
            let alignment = PolarAlignment::from_fit(
                &fit,
                &standard(latitude, 0.0),
                RefractionModelKind::Ciddor,
            )
            .unwrap();
            let cos = libm::cos(latitude * DEG_TO_RAD);
            assert_eq!(
                alignment.rotate_anticlockwise,
                Some(Adjustment {
                    arcsec: 93.0 / cos,
                    sigma: 3.0 / cos
                })
            );
            assert_eq!(alignment.raise_polar_axis, None);
        }
        let fit = fit_of(&[("MA", -93.0, Some(3.0))]);
        let alignment =
            PolarAlignment::from_fit(&fit, &standard(40.0, 0.0), RefractionModelKind::Ciddor)
                .unwrap();
        assert!(alignment.rotate_anticlockwise.unwrap().arcsec < 0.0);
    }

    #[test]
    fn missing_or_fixed_terms_give_none() {
        let fit = fit_of(&[
            ("IH", 10.0, Some(1.0)),
            ("ME", 40.0, None),
            ("MA", 20.0, None),
        ]);
        let alignment =
            PolarAlignment::from_fit(&fit, &standard(40.0, 0.0), RefractionModelKind::Ciddor)
                .unwrap();
        assert_eq!(alignment.raise_polar_axis, None);
        assert_eq!(alignment.rotate_anticlockwise, None);
        assert!(alignment.me_target < 0.0);
        let empty = PolarAlignment::from_fit(
            &fit_of(&[]),
            &standard(40.0, 0.0),
            RefractionModelKind::Ciddor,
        )
        .unwrap();
        assert_eq!(
            (empty.raise_polar_axis, empty.rotate_anticlockwise),
            (None, None)
        );
    }

    #[test]
    fn rejects_bad_latitudes_and_missing_weather() {
        let fit = fit_of(&[]);
        let kind = RefractionModelKind::Ciddor;
        for latitude in [0.0, 9.9, -9.9, 90.1, -91.0] {
            assert!(
                matches!(
                    PolarAlignment::from_fit(&fit, &standard(latitude, 0.0), kind),
                    Err(Error::PolarAlignmentLatitude { .. })
                ),
                "{latitude}"
            );
        }
        assert!(PolarAlignment::from_fit(&fit, &standard(10.0, 0.0), kind).is_ok());
        assert!(PolarAlignment::from_fit(&fit, &standard(-90.0, 0.0), kind).is_ok());
        assert!(matches!(
            PolarAlignment::from_fit(&fit, &standard(f64::NAN, 0.0), kind),
            Err(Error::NotFinite { .. })
        ));
        let mut no_weather = standard(40.0, 0.0);
        no_weather.weather.temperature_c = None;
        assert!(matches!(
            PolarAlignment::from_fit(&fit, &no_weather, kind),
            Err(Error::MissingWeather { missing }) if missing == "a temperature"
        ));
    }
}
