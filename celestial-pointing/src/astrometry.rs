use celestial_coords::errors::CoordResult;
use celestial_coords::frames::topocentric::refraction::closed_form::ClosedForm;
use celestial_coords::frames::topocentric::refraction::ray_trace::{RayTrace, Refractivity};
use celestial_coords::frames::topocentric::refraction::weather::Weather;
use celestial_coords::frames::topocentric::refraction::RefractionModel;
use celestial_coords::frames::topocentric::{HourAnglePosition, TopocentricPosition};
use celestial_core::angle::Angle;
use celestial_core::constants::HALF_PI;
use celestial_core::location::Location;
use celestial_time::scales::tt::TT;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};
use crate::run_params::RunParams;

// Three steps already reach 1e-12 rad; six leave margin for large zenith distances.
const NEWTON_ITERATIONS: usize = 6;

// Refraction constants A and B in radians, for z_vacuum = z_obs + A tan z_obs
// + B tan^3 z_obs. Zero constants disable refraction.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct Refraction {
    pub a: f64,
    pub b: f64,
}

impl Refraction {
    pub fn new(a: f64, b: f64) -> Result<Self> {
        finite("refraction constant A", a)?;
        finite("refraction constant B", b)?;
        Ok(Self { a, b })
    }

    // A and B in radians from the run record's weather through `model`. Where the
    // record gives only pressure or only height, the other is estimated. None when
    // the record has no temperature, or neither pressure nor height.
    pub(crate) fn from_run(run: &RunParams, model: RefractionModelKind) -> Result<Option<Self>> {
        let Some(weather) = run.weather()? else {
            return Ok(None);
        };
        let (a, b) = model.constants(&weather)?;
        Self::new(a, b).map(Some)
    }

    // Inverts the refraction formula by Newton iteration.
    pub(crate) fn observed_zd(&self, zd_vacuum: f64) -> f64 {
        let mut z = zd_vacuum;
        for _ in 0..NEWTON_ITERATIONS {
            let t = libm::tan(z);
            let sec2 = 1.0 + t * t;
            let f = z + self.a * t + self.b * libm::pow(t, 3.0) - zd_vacuum;
            let df = 1.0 + self.a * sec2 + 3.0 * self.b * t * t * sec2;
            z -= f / df;
        }
        z
    }

    // The refraction formula: the vacuum zenith distance of a star seen at
    // `zd_observed`.
    pub(crate) fn vacuum_zd(&self, zd_observed: f64) -> f64 {
        let t = libm::tan(zd_observed);
        zd_observed + self.a * t + self.b * libm::pow(t, 3.0)
    }
}

// Where a run's refraction constants come from: given directly, or computed
// from the run's weather with a refraction model.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub enum RunRefraction {
    Constants(Refraction),
    FromWeather(RefractionModelKind),
}

impl RunRefraction {
    // The constants for `run`. Fails with Error::MissingWeather when they
    // come from the weather and `run` lacks the temperature, or both the
    // pressure and the height.
    pub(crate) fn constants(&self, run: &RunParams) -> Result<Refraction> {
        match self {
            Self::Constants(constants) => Ok(*constants),
            Self::FromWeather(kind) => {
                let (a, b) = kind.constants(&run.require_weather()?)?;
                Refraction::new(a, b)
            }
        }
    }
}

// The model that computes A and B from weather. Ciddor is the ray trace with
// the Ciddor optical and Rueger radio refractivities, HohenkerkSinclair the
// ray trace with the Hohenkerk & Sinclair optical refractivity, and ClosedForm
// the closed-form approximation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub enum RefractionModelKind {
    #[default]
    Ciddor,
    HohenkerkSinclair,
    ClosedForm,
}

impl RefractionModelKind {
    const ALL: [Self; 3] = [Self::Ciddor, Self::HohenkerkSinclair, Self::ClosedForm];

    pub fn keyword(&self) -> &'static str {
        match self {
            Self::Ciddor => "CIDDOR",
            Self::HohenkerkSinclair => "HS",
            Self::ClosedForm => "CLOSED",
        }
    }

    // Matches a keyword without regard to case.
    pub(crate) fn from_keyword(text: &str) -> Option<Self> {
        Self::ALL
            .into_iter()
            .find(|kind| kind.keyword().eq_ignore_ascii_case(text))
    }

    fn constants(&self, weather: &Weather) -> Result<(f64, f64)> {
        self.with_model(|model| model.constants(weather))
    }

    // The observed zenith distance of a source at vacuum zenith distance
    // `zd_vacuum`, both in radians, from this model's refraction integral or
    // formula at `weather`.
    pub(crate) fn observed_zd(&self, weather: &Weather, zd_vacuum: f64) -> Result<f64> {
        self.with_model(|model| model.observed_zenith_distance(weather, zd_vacuum))
    }

    fn with_model<T>(
        &self,
        evaluate: impl FnOnce(&dyn RefractionModel) -> CoordResult<T>,
    ) -> Result<T> {
        let result = match self {
            Self::Ciddor => evaluate(&RayTrace::new(Refractivity::Ciddor)),
            Self::HohenkerkSinclair => evaluate(&RayTrace::new(Refractivity::HohenkerkSinclair)),
            Self::ClosedForm => evaluate(&ClosedForm),
        };
        Ok(result?)
    }
}

// Azimuth runs north through east.
pub(crate) fn hadec_to_azel(ha: f64, dec: f64, latitude: f64) -> Result<(f64, f64)> {
    let position = HourAnglePosition::new(
        Angle::from_radians(ha),
        Angle::from_radians(dec),
        observer(latitude)?,
        TT::j2000(),
    )?;
    let topocentric = position.to_topocentric()?;
    Ok((
        topocentric.azimuth().radians(),
        topocentric.elevation().radians(),
    ))
}

pub(crate) fn azel_to_hadec(az: f64, el: f64, latitude: f64) -> Result<(f64, f64)> {
    let position = TopocentricPosition::new(
        Angle::from_radians(az),
        Angle::from_radians(el),
        observer(latitude)?,
        TT::j2000(),
    )?;
    let hour_angle = position.to_hour_angle()?;
    Ok((
        hour_angle.hour_angle().radians(),
        hour_angle.declination().radians(),
    ))
}

// The parallactic angle in radians, in [-pi, pi], positive west of the
// meridian; 0 at the zenith.
pub(crate) fn parallactic_angle(ha: f64, dec: f64, latitude: f64) -> Result<f64> {
    let position = HourAnglePosition::new(
        Angle::from_radians(ha),
        Angle::from_radians(dec),
        observer(latitude)?,
        TT::j2000(),
    )?;
    Ok(position.parallactic_angle().radians())
}

// Only the latitude enters the HA/Dec to Az/El rotation; the epoch is unused.
fn observer(latitude: f64) -> Result<Location> {
    Ok(Location::new(latitude, 0.0, 0.0)?)
}

// The observed hour angle and declination of a star from its unrefracted
// hour angle and declination. Diurnal aberration is not applied, as with the
// INDAT NODA option.
pub(crate) fn observed_hadec(
    ha: f64,
    dec: f64,
    latitude: f64,
    refraction: &Refraction,
) -> Result<(f64, f64)> {
    let (az, el) = hadec_to_azel(ha, dec, latitude)?;
    let zd = refraction.observed_zd(HALF_PI - el);
    azel_to_hadec(az, HALF_PI - zd, latitude)
}

// The unrefracted hour angle and declination of a star from its observed
// hour angle and declination: the inverse of `observed_hadec`.
pub(crate) fn apparent_hadec(
    ha: f64,
    dec: f64,
    latitude: f64,
    refraction: &Refraction,
) -> Result<(f64, f64)> {
    let (az, el) = hadec_to_azel(ha, dec, latitude)?;
    let zd = refraction.vacuum_zd(HALF_PI - el);
    azel_to_hadec(az, HALF_PI - zd, latitude)
}

pub(crate) fn finite(quantity: &str, value: f64) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(Error::NotFinite {
            quantity: quantity.to_string(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run_params::RunWeather;
    use celestial_core::constants::ARCSEC_TO_RAD;

    const CGXL_LATITUDE: f64 = 0.680804459834877;

    // Observations 9, 37 and 72 of the cgx-l star reduction: ha, dec, az,
    // zd_vacuum, zd_observed, h_observed, d_observed in radians.
    const CGXL_ROWS: [[f64; 7]; 3] = [
        [
            1.129088668771764,
            1.1341757241889792,
            5.708546884017404,
            0.7800994248034051,
            0.779846385397839,
            1.128491047606222,
            1.134163117358041,
        ],
        [
            2.072074777448936,
            1.2568780041391552,
            5.968694645826649,
            1.0663159599038197,
            1.0658543329864336,
            2.0709100032933936,
            1.2571675791320553,
        ],
        [
            0.24253174552750068,
            0.3603478526092297,
            3.7881283475248133,
            0.38229757090547833,
            0.3821946225525366,
            0.24247670874899016,
            0.3604369929288443,
        ],
    ];

    fn cgxl_refraction() -> Refraction {
        Refraction::new(52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD).unwrap()
    }

    #[test]
    fn hadec_to_azel_matches_cgxl_rows() {
        for row in CGXL_ROWS {
            let (az, el) = hadec_to_azel(row[0], row[1], CGXL_LATITUDE).unwrap();
            assert_eq!([az, HALF_PI - el], [row[2], row[3]]);
        }
    }

    #[test]
    fn observed_zd_matches_cgxl_rows() {
        let refraction = cgxl_refraction();
        for row in CGXL_ROWS {
            assert_eq!(refraction.observed_zd(row[3]), row[4]);
        }
    }

    #[test]
    fn observed_hadec_matches_cgxl_rows() {
        let refraction = cgxl_refraction();
        for row in CGXL_ROWS {
            let observed = observed_hadec(row[0], row[1], CGXL_LATITUDE, &refraction).unwrap();
            assert_eq!(observed, (row[5], row[6]));
        }
    }

    #[test]
    fn vacuum_zd_matches_cgxl_rows() {
        let refraction = cgxl_refraction();
        for row in CGXL_ROWS {
            assert_eq!(refraction.vacuum_zd(row[4]), row[3]);
        }
    }

    #[test]
    fn refraction_formula_and_its_inverse_round_trip_exactly() {
        let refraction = cgxl_refraction();
        for row in CGXL_ROWS {
            assert_eq!(refraction.observed_zd(refraction.vacuum_zd(row[4])), row[4]);
            assert_eq!(refraction.vacuum_zd(refraction.observed_zd(row[3])), row[3]);
        }
    }

    // The unrefracted place of each row's observed place. The az/el
    // conversions leave it up to 2 ulp from the row's unrefracted place.
    #[test]
    fn apparent_hadec_of_cgxl_observed_places() {
        let refraction = cgxl_refraction();
        let expected = [
            (1.1290886687717643, 1.134175724188979),
            (2.072074777448935, 1.2568780041391547),
            (0.24253174552750045, 0.3603478526092296),
        ];
        for (row, expected) in CGXL_ROWS.iter().zip(expected) {
            let apparent = apparent_hadec(row[5], row[6], CGXL_LATITUDE, &refraction).unwrap();
            assert_eq!(apparent, expected);
        }
    }

    #[test]
    fn zero_constants_leave_zenith_distance_unchanged() {
        let none = Refraction::new(0.0, 0.0).unwrap();
        assert_eq!(none.observed_zd(0.7800994248034051), 0.7800994248034051);
    }

    #[test]
    fn rejects_non_finite_input() {
        assert!(matches!(
            Refraction::new(f64::NAN, 0.0),
            Err(Error::NotFinite { .. })
        ));
        assert!(Refraction::new(0.0, f64::INFINITY).is_err());
        let refraction = cgxl_refraction();
        assert!(observed_hadec(f64::NAN, 0.3, CGXL_LATITUDE, &refraction).is_err());
        assert!(observed_hadec(1.0, f64::NAN, CGXL_LATITUDE, &refraction).is_err());
        assert!(observed_hadec(1.0, 0.3, f64::NAN, &refraction).is_err());
    }

    #[test]
    fn rejects_latitude_beyond_the_pole() {
        assert!(hadec_to_azel(0.0, 0.3, 2.0).is_err());
        assert!(azel_to_hadec(0.0, 0.3, -2.0).is_err());
    }

    // The run record of cgx-l-data.dat: 29.2 C, 987 hPa, 231.65 m, RH 0.94,
    // 0.55 um, 0.0065 K/m.
    fn cgxl_run() -> RunParams {
        RunParams {
            latitude: CGXL_LATITUDE,
            date: Some((2024, 7, 14)),
            weather: RunWeather {
                temperature_c: Some(29.2),
                pressure_hpa: Some(987.0),
                height_m: Some(231.65),
                humidity: 0.94,
                wavelength_um: 0.55,
                lapse_rate: 0.0065,
            },
        }
    }

    fn edited(mut run: RunParams, edit: impl FnOnce(&mut RunWeather)) -> RunParams {
        edit(&mut run.weather);
        run
    }

    fn constants(run: &RunParams, model: RefractionModelKind) -> (f64, f64) {
        let refraction = Refraction::from_run(run, model).unwrap().unwrap();
        (refraction.a, refraction.b)
    }

    #[test]
    fn from_run_uses_the_chosen_model() {
        let run = cgxl_run();
        let cases = [
            (
                RefractionModelKind::Ciddor,
                (0.00025618471985583744, -3.076478984660136e-7),
            ),
            (
                RefractionModelKind::HohenkerkSinclair,
                (0.0002561673095652796, -3.077169645030393e-7),
            ),
            (
                RefractionModelKind::ClosedForm,
                (0.0002562009795484189, -3.1206208646174307e-7),
            ),
        ];
        for (model, expected) in cases {
            assert_eq!(constants(&run, model), expected, "{model:?}");
        }
    }

    // 233.69747656760603 m is the reference height estimate for 987 hPa at 29.2 C.
    #[test]
    fn from_run_estimates_height_from_pressure_alone() {
        let pressure_only = edited(cgxl_run(), |w| {
            w.height_m = None;
        });
        let filled = edited(cgxl_run(), |w| {
            w.height_m = Some(233.69747656760603);
        });
        for model in RefractionModelKind::ALL {
            assert_eq!(constants(&pressure_only, model), constants(&filled, model));
        }
    }

    // 766.6814636132259 hPa is the reference pressure estimate for 2400 m at 5 C.
    #[test]
    fn from_run_estimates_pressure_from_height_alone() {
        let height_only = edited(cgxl_run(), |w| {
            w.temperature_c = Some(5.0);
            w.pressure_hpa = None;
            w.height_m = Some(2400.0);
        });
        let filled = edited(height_only.clone(), |w| {
            w.pressure_hpa = Some(766.6814636132259);
        });
        for model in RefractionModelKind::ALL {
            assert_eq!(constants(&height_only, model), constants(&filled, model));
        }
    }

    #[test]
    fn from_run_without_usable_weather_is_none() {
        let no_temperature = edited(cgxl_run(), |w| {
            w.temperature_c = None;
        });
        let no_pressure_or_height = edited(cgxl_run(), |w| {
            w.pressure_hpa = None;
            w.height_m = None;
        });
        for run in [no_temperature, no_pressure_or_height] {
            let refraction = Refraction::from_run(&run, RefractionModelKind::Ciddor).unwrap();
            assert_eq!(refraction, None, "{run:?}");
        }
    }

    #[test]
    fn run_refraction_names_the_missing_weather() {
        let given = Refraction::new(1e-4, -1e-7).unwrap();
        let bare = edited(cgxl_run(), |w| {
            w.temperature_c = None;
            w.pressure_hpa = None;
            w.height_m = None;
        });
        assert_eq!(
            RunRefraction::Constants(given).constants(&bare).unwrap(),
            given
        );
        let ciddor = RunRefraction::FromWeather(RefractionModelKind::Ciddor);
        let cases = [
            (bare.clone(), "a temperature and a pressure or height"),
            (
                edited(bare.clone(), |w| {
                    w.temperature_c = Some(10.0);
                }),
                "a pressure or height",
            ),
        ];
        for (run, expected) in cases {
            let error = ciddor.constants(&run).unwrap_err();
            assert!(
                matches!(&error, Error::MissingWeather { missing } if missing == expected),
                "{error:?}"
            );
        }
        let refraction = ciddor.constants(&cgxl_run()).unwrap();
        assert_eq!(
            (refraction.a, refraction.b),
            constants(&cgxl_run(), RefractionModelKind::Ciddor)
        );
    }

    #[test]
    fn from_run_rejects_weather_the_model_cannot_use() {
        let no_height_bad_pressure = edited(cgxl_run(), |w| {
            w.pressure_hpa = Some(0.0);
            w.height_m = None;
        });
        assert!(matches!(
            Refraction::from_run(&no_height_bad_pressure, RefractionModelKind::Ciddor),
            Err(Error::Atmosphere { .. })
        ));
        let ultraviolet = edited(cgxl_run(), |w| {
            w.wavelength_um = 0.2;
        });
        assert!(matches!(
            Refraction::from_run(&ultraviolet, RefractionModelKind::Ciddor),
            Err(Error::Coords(_))
        ));
        let humidity = edited(cgxl_run(), |w| {
            w.humidity = f64::NAN;
        });
        for model in RefractionModelKind::ALL {
            assert!(Refraction::from_run(&humidity, model).is_err(), "{model:?}");
        }
    }

    #[test]
    fn model_keywords_match_without_case() {
        assert_eq!(
            RefractionModelKind::from_keyword("hs"),
            Some(RefractionModelKind::HohenkerkSinclair)
        );
        assert_eq!(
            RefractionModelKind::from_keyword("Closed"),
            Some(RefractionModelKind::ClosedForm)
        );
        assert_eq!(
            RefractionModelKind::from_keyword("CIDDOR"),
            Some(RefractionModelKind::Ciddor)
        );
        for text in ["", "H S", "SLALIB", "CIDDOR2"] {
            assert_eq!(RefractionModelKind::from_keyword(text), None, "{text:?}");
        }
        assert_eq!(RefractionModelKind::default(), RefractionModelKind::Ciddor);
    }
}
