use celestial_coords::frames::topocentric::refraction::weather::Weather;
use celestial_core::angle::Angle;
use celestial_core::location::Location;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::atmosphere::{estimated_height, estimated_pressure};
use crate::error::{Error, Result};
use crate::indat::{DEFAULT_HUMIDITY, DEFAULT_LAPSE_RATE, DEFAULT_WAVELENGTH_UM};

// The run parameters record of an INDAT file: the site latitude in radians,
// the UTC date and the weather.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct RunParams {
    pub latitude: f64,
    pub date: Option<(i32, u32, u32)>,
    pub weather: RunWeather,
}

// A run's weather: temperature in C, pressure in hPa, height in metres above
// sea level, relative humidity from 0 to 1, wavelength in micrometres and
// tropospheric lapse rate in K/m. The default has no temperature, pressure
// or height, and the INDAT defaults for the rest.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct RunWeather {
    pub temperature_c: Option<f64>,
    pub pressure_hpa: Option<f64>,
    pub height_m: Option<f64>,
    pub humidity: f64,
    pub wavelength_um: f64,
    pub lapse_rate: f64,
}

impl Default for RunWeather {
    fn default() -> Self {
        Self {
            temperature_c: None,
            pressure_hpa: None,
            height_m: None,
            humidity: DEFAULT_HUMIDITY,
            wavelength_um: DEFAULT_WAVELENGTH_UM,
            lapse_rate: DEFAULT_LAPSE_RATE,
        }
    }
}

impl RunParams {
    // The run record of a run at `site` on `date` in `weather`: the latitude
    // comes from `site`, and so does the height when `weather` has a
    // temperature but no height. Without a temperature the height is not
    // used, and the INDAT writer cannot write a height without the
    // temperature and pressure before it.
    pub fn at_site(site: &Location, date: Option<(i32, u32, u32)>, weather: RunWeather) -> Self {
        let height_m = match weather.temperature_c {
            Some(_) => weather.height_m.or(Some(site.height())),
            None => weather.height_m,
        };
        Self {
            latitude: site.latitude(),
            date,
            weather: RunWeather {
                height_m,
                ..weather
            },
        }
    }

    // A run record may give pressure or height alone; the other is then
    // estimated. Both return None without a temperature, or when neither
    // value is given.
    pub fn site_pressure(&self) -> Result<Option<f64>> {
        let Some(temperature) = self.weather.temperature_c else {
            return Ok(None);
        };
        match (self.weather.pressure_hpa, self.weather.height_m) {
            (Some(pressure), _) => Ok(Some(pressure)),
            (None, Some(height)) => {
                estimated_pressure(height, temperature, self.weather.lapse_rate).map(Some)
            }
            (None, None) => Ok(None),
        }
    }

    // The run's weather as `weather` gives it, or Error::MissingWeather
    // naming what the run record lacks.
    pub(crate) fn require_weather(&self) -> Result<Weather> {
        if let Some(weather) = self.weather()? {
            return Ok(weather);
        }
        let mut missing = Vec::new();
        if self.weather.temperature_c.is_none() {
            missing.push("a temperature");
        }
        if self.weather.pressure_hpa.is_none() && self.weather.height_m.is_none() {
            missing.push("a pressure or height");
        }
        Err(Error::MissingWeather {
            missing: missing.join(" and "),
        })
    }

    // The run's weather at its site, with a missing pressure or height
    // estimated from the other. None when the run has no temperature, or
    // neither pressure nor height.
    pub(crate) fn weather(&self) -> Result<Option<Weather>> {
        let Some(temperature) = self.weather.temperature_c else {
            return Ok(None);
        };
        let (Some(pressure), Some(height)) = (self.site_pressure()?, self.site_height()?) else {
            return Ok(None);
        };
        let weather = Weather::new(
            pressure,
            temperature,
            self.weather.humidity,
            self.weather.wavelength_um,
        )?
        .with_site(height, Angle::from_radians(self.latitude))?
        .with_lapse_rate(self.weather.lapse_rate)?;
        Ok(Some(weather))
    }

    pub fn site_height(&self) -> Result<Option<f64>> {
        if let Some(height) = self.weather.height_m {
            return Ok(Some(height));
        }
        match (self.weather.temperature_c, self.weather.pressure_hpa) {
            (Some(temperature), Some(pressure)) => {
                estimated_height(pressure, temperature, self.weather.lapse_rate).map(Some)
            }
            _ => Ok(None),
        }
    }
}
