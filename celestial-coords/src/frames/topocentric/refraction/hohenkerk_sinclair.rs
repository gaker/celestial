// The troposphere refractive index of NAO Technical Note 63 (section 3) for optical and infrared
// light, n = 1 + 1e-6 (A P - 11.2684 Pw) / T, with the IAG 1999 dispersion for A and the water
// vapour pressure at the observer from the Gill and Crane formulae.

use super::atmosphere::{Site, Troposphere, WATER_VAPOUR_EXPONENT};
use super::weather::Weather;

// Standard temperature (K) and pressure (hPa) the dispersion formula refers to.
const STANDARD_TEMPERATURE_K: f64 = 273.15;
const STANDARD_PRESSURE_HPA: f64 = 1013.25;
// Water vapour term of the refractivity, per hPa (times 1e-6 K).
const WATER_REFRACTIVITY: f64 = 11.2684e-6;

pub(super) struct OpticalTroposphere {
    r0: f64,
    temperature_k: f64,
    lapse_rate: f64,
    gamma: f64,
    dry: f64,
    wet: f64,
    dry_slope: f64,
    wet_slope: f64,
}

impl OpticalTroposphere {
    // n - 1 = (dry (T/T0)^(gamma-1) - wet (T/T0)^(delta-1)); the slopes are the matching
    // coefficients of dn/dr.
    pub(super) fn new(site: &Site, weather: &Weather, pw0: f64) -> Self {
        let t0 = site.temperature_k;
        let alpha = site.lapse_rate;
        let delta = WATER_VAPOUR_EXPONENT;
        let a = dry_refractivity(weather.wavelength_um());
        let water_offset = pw0 * site.water_pressure_coefficient();
        let dry = a * (site.pressure_hpa + water_offset) / t0;
        let wet = (a * water_offset + WATER_REFRACTIVITY * pw0) / t0;
        Self {
            r0: site.r0,
            temperature_k: t0,
            lapse_rate: alpha,
            gamma: site.gamma,
            dry,
            wet,
            dry_slope: (site.gamma - 1.0) * alpha * dry / t0,
            wet_slope: (delta - 1.0) * alpha * wet / t0,
        }
    }
}

impl Troposphere for OpticalTroposphere {
    fn refractive_index(&self, r: f64) -> (f64, f64) {
        let ratio = self.temperature(r) / self.temperature_k;
        let dry_power = libm::pow(ratio, self.gamma - 2.0);
        let wet_power = libm::pow(ratio, WATER_VAPOUR_EXPONENT - 2.0);
        let n = 1.0 + (self.dry * dry_power - self.wet * wet_power) * ratio;
        let dndr = -self.dry_slope * dry_power + self.wet_slope * wet_power;
        (n, dndr)
    }

    fn temperature(&self, r: f64) -> f64 {
        self.temperature_k - self.lapse_rate * (r - self.r0)
    }
}

// The dry-air refractivity per hPa per K at the observed wavelength (µm).
fn dry_refractivity(wavelength_um: f64) -> f64 {
    let wlsq = wavelength_um * wavelength_um;
    (287.6155 + 1.62887 / wlsq + 0.01360 / (wlsq * wlsq))
        * (STANDARD_TEMPERATURE_K / STANDARD_PRESSURE_HPA)
        * 1e-6
}
