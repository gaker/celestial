use super::weather::Weather;
use super::RefractionModel;
use crate::errors::CoordResult;

// The radio formulae apply above this wavelength (µm).
pub(super) const RADIO_WAVELENGTH_UM: f64 = 100.0;

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ClosedForm;

impl RefractionModel for ClosedForm {
    fn constants(&self, weather: &Weather) -> CoordResult<(f64, f64)> {
        let (gamma, beta) = gamma_beta(weather);
        Ok((gamma * (1.0 - beta), -gamma * (beta - gamma / 2.0)))
    }
}

// The refractivity gamma and the beta term of the model, with each condition clamped to the
// range the formulae hold over.
fn gamma_beta(weather: &Weather) -> (f64, f64) {
    let p = bounded(weather.pressure_hpa(), 0.0, 10000.0);
    let t = bounded(weather.temperature_c(), -150.0, 200.0);
    let pw = water_vapour_pressure(p, t, bounded(weather.relative_humidity(), 0.0, 1.0));
    let tk = t + 273.15;
    let wavelength_um = weather.wavelength_um();
    if wavelength_um <= RADIO_WAVELENGTH_UM {
        let w = bounded(wavelength_um, 0.1, 1e6);
        (optical_gamma(p, pw, tk, w), 4.4474e-6 * tk)
    } else {
        (radio_gamma(p, pw, tk), radio_beta(pw, tk))
    }
}

// Max then min, not f64::clamp: an input equal to a bound takes the bound
// itself, so -0.0 becomes +0.0 as it does in eraRefco.
fn bounded(x: f64, low: f64, high: f64) -> f64 {
    let x = if x > low { x } else { low };
    if x < high {
        x
    } else {
        high
    }
}

// Water vapour partial pressure (hPa) from total pressure p (hPa), temperature t (°C) and
// relative humidity r (0-1).
pub(super) fn water_vapour_pressure(p: f64, t: f64, r: f64) -> f64 {
    if p > 0.0 {
        let ps = libm::pow(10.0, (0.7859 + 0.03477 * t) / (1.0 + 0.00412 * t))
            * (1.0 + p * (4.5e-6 + 6e-10 * t * t));
        r * ps / (1.0 - (1.0 - r) * ps / p)
    } else {
        0.0
    }
}

fn optical_gamma(p: f64, pw: f64, tk: f64, w: f64) -> f64 {
    let wlsq = w * w;
    ((77.53484e-6 + (4.39108e-7 + 3.666e-9 / wlsq) / wlsq) * p - 11.2684e-6 * pw) / tk
}

fn radio_gamma(p: f64, pw: f64, tk: f64) -> f64 {
    (77.6890e-6 * p - (6.3938e-6 - 0.375463 / tk) * pw) / tk
}

fn radio_beta(pw: f64, tk: f64) -> f64 {
    let beta = 4.4474e-6 * tk;
    beta - 0.0074 * pw * beta
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_closed_form_ignores_site_and_lapse_rate() {
        let weather = Weather::new(1013.25, 15.0, 0.5, 0.574).unwrap();
        let moved = weather
            .with_site(2400.0, celestial_core::angle::Angle::from_degrees(45.0))
            .unwrap()
            .with_lapse_rate(0.005)
            .unwrap();
        assert_eq!(
            ClosedForm.constants(&weather).unwrap(),
            ClosedForm.constants(&moved).unwrap()
        );
    }
}
