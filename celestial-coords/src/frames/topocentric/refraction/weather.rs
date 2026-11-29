use crate::errors::{CoordError, CoordResult};
use celestial_core::angle::Angle;
use celestial_core::location::Location;

// Tropospheric lapse rate the refraction literature suggests when no local value is known.
const STANDARD_LAPSE_RATE: f64 = 0.0065;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Weather {
    pressure_hpa: f64,
    temperature_c: f64,
    relative_humidity: f64,
    wavelength_um: f64,
    height_m: f64,
    latitude_rad: f64,
    lapse_rate: f64,
}

impl Weather {
    pub fn new(
        pressure_hpa: f64,
        temperature_c: f64,
        relative_humidity: f64,
        wavelength_um: f64,
    ) -> CoordResult<Self> {
        require_finite(
            &[
                pressure_hpa,
                temperature_c,
                relative_humidity,
                wavelength_um,
            ],
            "weather conditions must be finite",
        )?;
        Ok(Self {
            pressure_hpa,
            temperature_c,
            relative_humidity,
            wavelength_um,
            height_m: 0.0,
            latitude_rad: 0.0,
            lapse_rate: STANDARD_LAPSE_RATE,
        })
    }

    pub fn with_site(self, height_m: f64, latitude: Angle) -> CoordResult<Self> {
        let latitude_rad = latitude.radians();
        require_finite(
            &[height_m, latitude_rad],
            "site height and latitude must be finite",
        )?;
        Ok(Self {
            height_m,
            latitude_rad,
            ..self
        })
    }

    pub fn with_location(self, location: &Location) -> CoordResult<Self> {
        self.with_site(location.height(), location.latitude_angle())
    }

    pub fn with_lapse_rate(self, kelvin_per_metre: f64) -> CoordResult<Self> {
        require_finite(&[kelvin_per_metre], "lapse rate must be finite")?;
        Ok(Self {
            lapse_rate: kelvin_per_metre,
            ..self
        })
    }

    pub fn pressure_hpa(&self) -> f64 {
        self.pressure_hpa
    }

    pub fn temperature_c(&self) -> f64 {
        self.temperature_c
    }

    pub fn relative_humidity(&self) -> f64 {
        self.relative_humidity
    }

    pub fn wavelength_um(&self) -> f64 {
        self.wavelength_um
    }

    pub fn height_m(&self) -> f64 {
        self.height_m
    }

    pub fn latitude(&self) -> Angle {
        Angle::from_radians(self.latitude_rad)
    }

    pub fn lapse_rate(&self) -> f64 {
        self.lapse_rate
    }
}

fn require_finite(values: &[f64], message: &str) -> CoordResult<()> {
    if values.iter().all(|x| x.is_finite()) {
        Ok(())
    } else {
        Err(CoordError::invalid_coordinate(message))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_weather_defaults_to_sea_level_and_standard_lapse_rate() {
        let weather = Weather::new(1013.25, 15.0, 0.5, 0.574).unwrap();
        assert_eq!(weather.height_m(), 0.0);
        assert_eq!(weather.latitude().radians(), 0.0);
        assert_eq!(weather.lapse_rate(), 0.0065);
    }

    #[test]
    fn test_weather_with_location_takes_height_and_latitude() {
        let site = Location::from_degrees(-29.2563, -70.7380, 2400.0).unwrap();
        let weather = Weather::new(750.0, 10.0, 0.2, 0.55)
            .unwrap()
            .with_location(&site)
            .unwrap();
        assert_eq!(weather.height_m(), 2400.0);
        assert_eq!(weather.latitude().radians(), site.latitude());
    }

    #[test]
    fn test_weather_rejects_non_finite_values() {
        let conditions = [
            (f64::NAN, 15.0, 0.5, 0.574),
            (1013.25, f64::NAN, 0.5, 0.574),
            (1013.25, 15.0, f64::INFINITY, 0.574),
            (1013.25, 15.0, 0.5, f64::NEG_INFINITY),
        ];
        for (p, t, rh, wl) in conditions {
            assert!(Weather::new(p, t, rh, wl).is_err(), "{p} {t} {rh} {wl}");
        }
        let weather = Weather::new(1013.25, 15.0, 0.5, 0.574).unwrap();
        assert!(weather
            .with_site(f64::NAN, Angle::from_radians(0.0))
            .is_err());
        assert!(weather
            .with_site(0.0, Angle::from_radians(f64::NAN))
            .is_err());
        assert!(weather.with_lapse_rate(f64::INFINITY).is_err());
    }
}
