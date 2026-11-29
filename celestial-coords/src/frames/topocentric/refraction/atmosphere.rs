// The two-layer model atmosphere of Hohenkerk & Sinclair (NAO Technical Note 63, section 3):
// temperature falls at a constant lapse rate up to the tropopause and is constant above it,
// relative humidity is constant in the troposphere, and the stratosphere is dry.

use super::dual::Dual;
use super::weather::Weather;
use crate::errors::{CoordError, CoordResult};

// Molar gas constant (J/(kmol K)) and molar masses of dry air and water vapour (kg/kmol).
pub(super) const GAS_CONSTANT: f64 = 8314.32;
pub(super) const DRY_AIR_MOLAR_MASS: f64 = 28.9644;
pub(super) const WATER_MOLAR_MASS: f64 = 18.0152;
// Exponent of the temperature dependence of water vapour pressure, Pw = Pw0 (T/T0)^delta.
pub(super) const WATER_VAPOUR_EXPONENT: f64 = 18.36;
// Earth radius used for the model shells, and the heights (m) of the tropopause and of the
// level above which refraction is negligible.
const EARTH_RADIUS_M: f64 = 6_378_120.0;
const TROPOPAUSE_M: f64 = 11_000.0;
const STRATOSPHERE_LIMIT_M: f64 = 80_000.0;
const KELVIN_OFFSET: f64 = 273.15;

// Observer-level quantities shared by every refractivity.
#[derive(Debug, Clone, Copy)]
pub(super) struct Site {
    pub(super) r0: f64,
    pub(super) rt: f64,
    pub(super) rs: f64,
    pub(super) temperature_k: f64,
    pub(super) pressure_hpa: f64,
    pub(super) relative_humidity: f64,
    pub(super) lapse_rate: f64,
    // g Md / R, in K/m.
    pub(super) gravity_term: f64,
    // g Md / (R alpha), the exponent of the dry-air pressure profile.
    pub(super) gamma: f64,
}

impl Site {
    pub(super) fn new(weather: &Weather) -> CoordResult<Self> {
        validate(weather)?;
        let height = weather.height_m();
        let latitude = weather.latitude().radians();
        let gravity = 9.784 * (1.0 - 0.0026 * libm::cos(2.0 * latitude) - 0.00000028 * height);
        let gravity_term = gravity * DRY_AIR_MOLAR_MASS / GAS_CONSTANT;
        let lapse_rate = libm::fabs(weather.lapse_rate());
        Ok(Self {
            r0: EARTH_RADIUS_M + height,
            rt: EARTH_RADIUS_M + TROPOPAUSE_M,
            rs: EARTH_RADIUS_M + STRATOSPHERE_LIMIT_M,
            temperature_k: weather.temperature_c() + KELVIN_OFFSET,
            pressure_hpa: weather.pressure_hpa(),
            relative_humidity: weather.relative_humidity(),
            lapse_rate,
            gravity_term,
            gamma: gravity_term / lapse_rate,
        })
    }

    // The coefficient of Pw in the troposphere pressure profile,
    // P = (P0 + c Pw0) (T/T0)^gamma - c Pw.
    pub(super) fn water_pressure_coefficient(&self) -> f64 {
        (1.0 - WATER_MOLAR_MASS / DRY_AIR_MOLAR_MASS) * self.gamma
            / (WATER_VAPOUR_EXPONENT - self.gamma)
    }
}

// The model needs an observer inside the troposphere and a non-zero lapse rate.
fn validate(weather: &Weather) -> CoordResult<()> {
    let checks = [
        (
            weather.pressure_hpa() >= 0.0,
            "pressure must not be negative",
        ),
        (
            weather.temperature_c() > -KELVIN_OFFSET,
            "temperature must be above absolute zero",
        ),
        (
            (0.0..=1.0).contains(&weather.relative_humidity()),
            "relative humidity must be between 0 and 1",
        ),
        (weather.wavelength_um() > 0.0, "wavelength must be positive"),
        (weather.lapse_rate() != 0.0, "lapse rate must not be zero"),
        (
            weather.height_m() < TROPOPAUSE_M,
            "observer must be below the tropopause",
        ),
        (
            weather.temperature_c() + KELVIN_OFFSET
                - libm::fabs(weather.lapse_rate()) * (TROPOPAUSE_M - weather.height_m())
                > 0.0,
            "temperature at the tropopause must be above absolute zero",
        ),
    ];
    match checks.iter().find(|(ok, _)| !ok) {
        Some((_, message)) => Err(CoordError::invalid_coordinate(*message)),
        None => Ok(()),
    }
}

// Temperature (K), total pressure (hPa) and water vapour pressure (hPa) through the troposphere,
// each with its derivative in r.
pub(super) struct Profile {
    r0: f64,
    temperature_k: f64,
    pressure_hpa: f64,
    lapse_rate: f64,
    gamma: f64,
    water_pressure_hpa: f64,
    water_coefficient: f64,
}

pub(super) struct Conditions {
    pub(super) temperature_k: Dual,
    pub(super) pressure_hpa: Dual,
    pub(super) water_pressure_hpa: Dual,
}

impl Profile {
    pub(super) fn new(site: &Site, water_pressure_hpa: f64) -> Self {
        Self {
            r0: site.r0,
            temperature_k: site.temperature_k,
            pressure_hpa: site.pressure_hpa,
            lapse_rate: site.lapse_rate,
            gamma: site.gamma,
            water_pressure_hpa,
            water_coefficient: site.water_pressure_coefficient(),
        }
    }

    pub(super) fn at(&self, r: f64) -> Conditions {
        let temperature_k = Dual::new(
            self.temperature_k - self.lapse_rate * (r - self.r0),
            -self.lapse_rate,
        );
        let ratio = temperature_k / self.temperature_k;
        let water_pressure_hpa = ratio.powf(WATER_VAPOUR_EXPONENT) * self.water_pressure_hpa;
        let dry_term = self.pressure_hpa + self.water_coefficient * self.water_pressure_hpa;
        Conditions {
            temperature_k,
            pressure_hpa: ratio.powf(self.gamma) * dry_term
                - water_pressure_hpa * self.water_coefficient,
            water_pressure_hpa,
        }
    }
}

pub(super) trait Troposphere {
    // Refractive index n and dn/dr at radius r.
    fn refractive_index(&self, r: f64) -> (f64, f64);
    fn temperature(&self, r: f64) -> f64;
}

// Isothermal and dry above the tropopause: n - 1 decays exponentially from its tropopause value.
pub(super) struct Stratosphere {
    rt: f64,
    refractivity_at_tropopause: f64,
    // g Md / (R Tt), in 1/m.
    decay: f64,
}

impl Stratosphere {
    pub(super) fn new(site: &Site, tropopause_temperature: f64, nt: f64) -> Self {
        Self {
            rt: site.rt,
            refractivity_at_tropopause: nt - 1.0,
            decay: site.gravity_term / tropopause_temperature,
        }
    }

    pub(super) fn refractive_index(&self, r: f64) -> (f64, f64) {
        let excess = self.refractivity_at_tropopause * libm::exp(-self.decay * (r - self.rt));
        (1.0 + excess, -self.decay * excess)
    }
}
