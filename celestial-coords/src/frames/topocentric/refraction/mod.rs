mod atmosphere;
mod ciddor;
pub mod closed_form;
mod dual;
mod hohenkerk_sinclair;
pub mod ray_trace;
mod rueger;
pub mod weather;

use super::TopocentricPosition;
use crate::errors::{CoordError, CoordResult};
use celestial_core::angle::Angle;
use celestial_core::constants::HALF_PI;
use closed_form::ClosedForm;
use ray_trace::RayTrace;
use weather::Weather;

// Near the horizon the model is held at its value for these cos/sin of
// elevation (about 2.9 degrees), as ERFA does.
const MIN_COS_ELEVATION: f64 = 1e-6;
const MIN_SIN_ELEVATION: f64 = 0.05;

// The inverse stops once the observed zenith distance it has found refracts to within this many
// radians of the vacuum zenith distance, and fails after MAX_INVERSE_ITERATIONS. Each iteration
// shrinks the error by a factor of about the slope of the refraction in zenith distance. That
// slope is largest near the horizon in cold dense air: for a vacuum zenith distance of 90 degrees
// at sea level, -40 C and 1050 hPa, the ray trace takes 17 iterations.
const INVERSE_TOLERANCE: f64 = 1e-12;
const MAX_INVERSE_ITERATIONS: usize = 50;

pub trait RefractionModel {
    fn constants(&self, weather: &Weather) -> CoordResult<(f64, f64)>;

    // In vacuo minus observed zenith distance (radians) at observed zenith distance
    // `observed_zd` (radians), from A tan z + B tan^3 z. Below an elevation whose sine is
    // MIN_SIN_ELEVATION, tan z is held at sin z / MIN_SIN_ELEVATION, where B tan^3 z would
    // otherwise outgrow A tan z and turn the refraction negative.
    fn refraction_at(&self, weather: &Weather, observed_zd: f64) -> CoordResult<f64> {
        check_zenith_distance(observed_zd)?;
        let (a, b) = self.constants(weather)?;
        let (sin_zd, cos_zd) = libm::sincos(observed_zd);
        finite_refraction(two_term(a, b, sin_zd, cos_zd))
    }

    // The observed zenith distance (radians) of a source at vacuum zenith distance `vacuum_zd`
    // (radians): the z where z + refraction_at(z) equals `vacuum_zd`, by fixed-point iteration
    // from z = `vacuum_zd`.
    fn observed_zenith_distance(&self, weather: &Weather, vacuum_zd: f64) -> CoordResult<f64> {
        check_zenith_distance(vacuum_zd)?;
        let mut z = vacuum_zd;
        for _ in 0..MAX_INVERSE_ITERATIONS {
            let residual = z + self.refraction_at(weather, z)? - vacuum_zd;
            if libm::fabs(residual) <= INVERSE_TOLERANCE {
                return Ok(z);
            }
            z -= residual;
        }
        Err(CoordError::invalid_coordinate(
            "observed zenith distance did not converge",
        ))
    }
}

// Hohenkerk & Sinclair (NAO Technical Note 63) define the ray trace for zenith distances from 0
// to 90 degrees.
fn check_zenith_distance(zenith_distance: f64) -> CoordResult<()> {
    if (0.0..=HALF_PI).contains(&zenith_distance) {
        Ok(())
    } else {
        Err(CoordError::invalid_coordinate(
            "zenith distance must be between 0 and 90 degrees",
        ))
    }
}

// (A + B tan^2 z) tan z from the sine and cosine of the observed zenith distance, with the
// cosine held at MIN_SIN_ELEVATION or above.
fn two_term(a: f64, b: f64, sin_zd: f64, cos_zd: f64) -> f64 {
    let tz = sin_zd
        / if cos_zd > MIN_SIN_ELEVATION {
            cos_zd
        } else {
            MIN_SIN_ELEVATION
        };
    (a + b * tz * tz) * tz
}

fn finite_refraction(refraction: f64) -> CoordResult<f64> {
    if refraction.is_finite() {
        Ok(refraction)
    } else {
        Err(CoordError::invalid_coordinate(
            "refraction is not finite for these conditions",
        ))
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Refraction {
    a: f64,
    b: f64,
}

impl Refraction {
    pub fn new(
        pressure_hpa: f64,
        temperature_c: f64,
        relative_humidity: f64,
        wavelength_um: f64,
    ) -> CoordResult<Self> {
        let weather = Weather::new(
            pressure_hpa,
            temperature_c,
            relative_humidity,
            wavelength_um,
        )?;
        Self::from_model(&ClosedForm, &weather)
    }

    pub fn from_weather(weather: &Weather) -> CoordResult<Self> {
        Self::from_model(&RayTrace::default(), weather)
    }

    pub fn from_model(model: &impl RefractionModel, weather: &Weather) -> CoordResult<Self> {
        let (a, b) = model.constants(weather)?;
        Ok(Self { a, b })
    }

    pub fn a(&self) -> f64 {
        self.a
    }

    pub fn b(&self) -> f64 {
        self.b
    }
}

impl TopocentricPosition {
    // self is the observed place.
    pub fn atmospheric_refraction(&self, refraction: &Refraction) -> Angle {
        let (_, _, dref) = self.observed_refraction(refraction);
        Angle::from_radians(dref)
    }

    // self is the true place; the result is where it is observed.
    pub fn with_refraction(&self, refraction: &Refraction) -> Self {
        let (sa, ca) = self.azimuth.sin_cos();
        let (se, ce) = self.elevation.sin_cos();
        let (x, y, z) = (ca * ce, sa * ce, se);
        let r = libm::fmax(libm::sqrt(x * x + y * y), MIN_COS_ELEVATION);
        let zc = libm::fmax(z, MIN_SIN_ELEVATION);
        let tz = r / zc;
        let w = refraction.b * tz * tz;
        let del = (refraction.a + w) * tz / (1.0 + (refraction.a + 3.0 * w) / (zc * zc));
        let cosdel = 1.0 - del * del / 2.0;
        let f = cosdel - del * zc / r;
        let (xo, yo, zo) = (x * f, y * f, cosdel * z + del * r);
        let zd = libm::atan2(libm::sqrt(xo * xo + yo * yo), zo);
        Self {
            elevation: Angle::from_radians(HALF_PI - zd),
            ..*self
        }
    }

    // self is the observed place; the result is the true place.
    pub fn without_refraction(&self, refraction: &Refraction) -> Self {
        let (az, zdo, dref) = self.observed_refraction(refraction);
        let (st, ct) = libm::sincos(zdo + dref);
        let (sa, ca) = libm::sincos(az);
        let (x, y, z) = (ca * st, sa * st, ct);
        let elevation = if z == 0.0 {
            0.0
        } else {
            libm::atan2(z, libm::sqrt(x * x + y * y))
        };
        Self {
            elevation: Angle::from_radians(elevation),
            ..*self
        }
    }

    // The azimuth (south = 0) and zenith distance of the observed place
    // rebuilt as a vector, and the refraction to add to that distance.
    fn observed_refraction(&self, refraction: &Refraction) -> (f64, f64, f64) {
        let (sa, ca) = self.azimuth.sin_cos();
        let (sz, cz) = libm::sincos(HALF_PI - self.elevation.radians());
        let (x, y, z) = (-ca * sz, sa * sz, cz);
        let az = if x != 0.0 || y != 0.0 {
            libm::atan2(y, x)
        } else {
            0.0
        };
        let s = libm::sqrt(x * x + y * y);
        let zdo = libm::atan2(s, z);
        (az, zdo, two_term(refraction.a, refraction.b, s, z))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frames::topocentric::test_observer;
    use celestial_core::constants::DEG_TO_RAD;
    use celestial_time::scales::tt::TT;
    use ray_trace::Refractivity;

    fn closed_form(p: f64, t: f64, rh: f64, wl: f64) -> CoordResult<Refraction> {
        Refraction::from_model(&ClosedForm, &Weather::new(p, t, rh, wl)?)
    }

    #[test]
    fn test_atmospheric_refraction_standard_conditions() {
        let observer = test_observer();
        let epoch = TT::j2000();

        // Standard conditions: sea level, 15°C, 50% humidity, optical (0.574 μm)
        let standard = closed_form(1013.25, 15.0, 0.5, 0.574).unwrap();

        let zenith = TopocentricPosition::from_degrees(0.0, 90.0, observer, epoch).unwrap();
        assert_eq!(zenith.atmospheric_refraction(&standard).radians(), 0.0);

        let pos_45 = TopocentricPosition::from_degrees(0.0, 45.0, observer, epoch).unwrap();
        let ref_45 = pos_45.atmospheric_refraction(&standard);
        // Typical refraction at 45° elevation ~60 arcsec
        assert!(ref_45.arcseconds() > 50.0 && ref_45.arcseconds() < 70.0);

        let pos_10 = TopocentricPosition::from_degrees(0.0, 10.0, observer, epoch).unwrap();
        let ref_10 = pos_10.atmospheric_refraction(&standard);
        // Refraction increases dramatically near horizon, ~5-6 arcmin
        assert!(ref_10.arcminutes() > 4.0 && ref_10.arcminutes() < 7.0);
    }

    #[test]
    fn test_atmospheric_refraction_with_without() {
        let observer = test_observer();
        let epoch = TT::j2000();

        let standard = closed_form(1013.25, 15.0, 0.5, 0.574).unwrap();

        let true_pos = TopocentricPosition::from_degrees(0.0, 45.0, observer, epoch).unwrap();
        let apparent = true_pos.with_refraction(&standard);
        assert!(apparent.elevation().degrees() > true_pos.elevation().degrees());

        // The forward model takes a single Newton step, so the two directions are not exact
        // inverses; at 45 degrees they disagree by about 8 µas.
        let back_to_true = apparent.without_refraction(&standard);
        let error = back_to_true.elevation().radians() - true_pos.elevation().radians();
        assert!(libm::fabs(error) < 1e-10, "{error:e} rad");
    }

    #[test]
    fn test_atmospheric_refraction_zero_pressure() {
        let observer = test_observer();
        let epoch = TT::j2000();

        // Zero pressure = no atmosphere = no refraction
        let pos = TopocentricPosition::from_degrees(0.0, 30.0, observer, epoch).unwrap();
        let refraction = pos.atmospheric_refraction(&closed_form(0.0, 15.0, 0.5, 0.574).unwrap());

        assert_eq!(refraction.radians(), 0.0);
    }

    #[test]
    fn test_atmospheric_refraction_radio_vs_optical() {
        let observer = test_observer();
        let epoch = TT::j2000();

        let pos = TopocentricPosition::from_degrees(0.0, 30.0, observer, epoch).unwrap();

        // Optical wavelength (0.574 μm)
        let optical = pos.atmospheric_refraction(&closed_form(1013.25, 15.0, 0.5, 0.574).unwrap());

        // Radio wavelength (>100 μm)
        let radio = pos.atmospheric_refraction(&closed_form(1013.25, 15.0, 0.5, 200.0).unwrap());

        assert!(optical.arcseconds() > 0.0);
        // Water vapour refracts radio waves far more strongly than light.
        assert!(radio.arcseconds() > optical.arcseconds());
    }

    #[test]
    fn test_refraction_constants_match_erfa() {
        // eraRefco for the same conditions.
        let optical = closed_form(1013.25, 15.0, 0.5, 0.574).unwrap();
        assert_eq!(
            [optical.a(), optical.b()],
            [0.00027675592203715746, -3.167276123549832e-7]
        );
        let radio = closed_form(1013.25, 15.0, 0.5, 200.0).unwrap();
        assert_eq!(
            [radio.a(), radio.b()],
            [0.00031164709116880424, -3.256447759334908e-7]
        );
    }

    #[test]
    fn test_refraction_new_uses_the_closed_form() {
        assert_eq!(
            Refraction::new(1013.25, 15.0, 0.5, 0.574).unwrap(),
            closed_form(1013.25, 15.0, 0.5, 0.574).unwrap()
        );
    }

    #[test]
    fn test_refraction_from_weather_uses_the_ciddor_ray_trace() {
        let weather = Weather::new(1013.25, 15.0, 0.5, 0.574).unwrap();
        let expected = RayTrace::new(Refractivity::Ciddor)
            .constants(&weather)
            .unwrap();
        let refraction = Refraction::from_weather(&weather).unwrap();
        assert_eq!((refraction.a(), refraction.b()), expected);
    }

    // The closed form near the horizon is held at the value for an elevation
    // whose sine is MIN_SIN_ELEVATION, as eraAtoiq holds it, so it stays
    // positive down to the horizon. atmospheric_refraction is eraAtoiq's
    // refraction step for the same observed place.
    #[test]
    fn test_closed_form_refraction_at_matches_the_observed_place_refraction() {
        let observer = test_observer();
        let conditions = [
            Weather::new(1013.25, 15.0, 0.5, 0.574).unwrap(),
            Weather::new(600.0, -20.0, 1.0, 0.4).unwrap(),
            Weather::new(1013.25, 30.0, 0.5, 1000.0).unwrap(),
        ];
        let elevations = [90.0, 80.0, 45.0, 20.0, 10.0, 5.0, 3.0, 2.0, 1.0, 0.1, 0.0];
        for weather in conditions {
            let refraction = Refraction::from_model(&ClosedForm, &weather).unwrap();
            for elevation in elevations.map(|d| d * DEG_TO_RAD) {
                let place = TopocentricPosition::new(
                    Angle::ZERO,
                    Angle::from_radians(elevation),
                    observer,
                    TT::j2000(),
                )
                .unwrap();
                let at = ClosedForm
                    .refraction_at(&weather, HALF_PI - elevation)
                    .unwrap();
                assert!(at >= 0.0, "{weather:?} {elevation}: {at}");
                assert_eq!(
                    at,
                    place.atmospheric_refraction(&refraction).radians(),
                    "{weather:?} {elevation}"
                );
            }
        }
    }

    // The observed zenith distance refracts back to the vacuum one within INVERSE_TOLERANCE.
    #[test]
    fn test_observed_zenith_distance_round_trip() {
        let weather = Weather::new(800.0, 10.0, 0.5, 0.55)
            .unwrap()
            .with_site(2000.0, Angle::from_degrees(-30.0))
            .unwrap();
        let models: [&dyn RefractionModel; 3] = [
            &RayTrace::new(Refractivity::Ciddor),
            &RayTrace::new(Refractivity::HohenkerkSinclair),
            &ClosedForm,
        ];
        let degrees = [0.0, 1e-6, 10.0, 45.0, 70.0, 80.0, 85.0];
        for model in models {
            for vacuum in degrees.map(|d| d * DEG_TO_RAD) {
                let observed = model.observed_zenith_distance(&weather, vacuum).unwrap();
                let residual = observed + model.refraction_at(&weather, observed).unwrap() - vacuum;
                assert!(
                    libm::fabs(residual) <= INVERSE_TOLERANCE,
                    "{vacuum} {residual:e}"
                );
                assert!(observed <= vacuum);
            }
        }
        // The ray trace holds to the horizon, including in cold dense air where the refraction
        // changes fastest with zenith distance.
        let cold = Weather::new(1050.0, -40.0, 0.5, 0.55).unwrap();
        for model in &models[..2] {
            for weather in [weather, cold] {
                let observed = model.observed_zenith_distance(&weather, HALF_PI).unwrap();
                let residual =
                    observed + model.refraction_at(&weather, observed).unwrap() - HALF_PI;
                assert!(libm::fabs(residual) <= INVERSE_TOLERANCE, "{residual:e}");
            }
        }
    }

    #[test]
    fn test_zenith_distance_must_be_finite_and_in_range() {
        let weather = Weather::new(1013.25, 15.0, 0.5, 0.574).unwrap();
        let models: [&dyn RefractionModel; 2] = [&RayTrace::default(), &ClosedForm];
        for model in models {
            for z in [f64::NAN, f64::NEG_INFINITY, -1e-9, HALF_PI + 1e-9, 4.0] {
                assert!(model.refraction_at(&weather, z).is_err(), "{z}");
                assert!(model.observed_zenith_distance(&weather, z).is_err(), "{z}");
            }
        }
    }

    // z + refraction_at(z) - 1 alternates between +0.2 and -0.2 from z = 1.
    struct Oscillating;

    impl RefractionModel for Oscillating {
        fn constants(&self, _weather: &Weather) -> CoordResult<(f64, f64)> {
            Ok((0.0, 0.0))
        }

        fn refraction_at(&self, _weather: &Weather, observed_zd: f64) -> CoordResult<f64> {
            Ok(observed_zd - 0.8)
        }
    }

    #[test]
    fn test_observed_zenith_distance_without_convergence_is_an_error() {
        let weather = Weather::new(1013.25, 15.0, 0.5, 0.574).unwrap();
        let error = Oscillating
            .observed_zenith_distance(&weather, 1.0)
            .unwrap_err();
        assert!(error.to_string().contains("did not converge"), "{error}");
    }

    #[test]
    fn test_refraction_rejects_non_finite_conditions() {
        let conditions = [
            (f64::NAN, 15.0, 0.5, 0.574),
            (1013.25, f64::NAN, 0.5, 0.574),
            (1013.25, 15.0, f64::INFINITY, 0.574),
            (1013.25, 15.0, 0.5, f64::NEG_INFINITY),
        ];
        for (p, t, rh, wl) in conditions {
            assert!(Refraction::new(p, t, rh, wl).is_err(), "{p} {t} {rh} {wl}");
        }
    }
}
