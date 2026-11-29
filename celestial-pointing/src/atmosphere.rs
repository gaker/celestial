// Site pressure from height, and height from pressure, for an INDAT run
// record that gives only one of them. The formula is the standard-atmosphere
// estimate from the SOFA and SLALIB documentation:
//
//     pressure = 1013.25 * exp(-height / (29.3 * T_sea_level))
//
// T_sea_level (kelvin) is the site temperature extrapolated to sea level with
// the tropospheric lapse rate. Whether the reference software uses exactly
// this form is unverified: its exports always carry both values.

use crate::error::{Error, Result};

const SEA_LEVEL_PRESSURE_HPA: f64 = 1013.25;
// Metres of atmospheric scale height per kelvin of sea-level temperature.
const SCALE_HEIGHT_PER_KELVIN: f64 = 29.3;
const ZERO_CELSIUS_K: f64 = 273.15;

pub(crate) fn estimated_pressure(
    height_m: f64,
    temperature_c: f64,
    lapse_rate: f64,
) -> Result<f64> {
    finite_inputs(&[
        ("height", height_m),
        ("temperature", temperature_c),
        ("lapse rate", lapse_rate),
    ])?;
    let sea_level_k = temperature_c + ZERO_CELSIUS_K + lapse_rate * height_m;
    if sea_level_k <= 0.0 {
        return Err(atmosphere_error(format!(
            "sea-level temperature {sea_level_k} K is not positive"
        )));
    }
    Ok(SEA_LEVEL_PRESSURE_HPA * libm::exp(-height_m / (SCALE_HEIGHT_PER_KELVIN * sea_level_k)))
}

// The exact inverse of estimated_pressure.
pub(crate) fn estimated_height(
    pressure_hpa: f64,
    temperature_c: f64,
    lapse_rate: f64,
) -> Result<f64> {
    finite_inputs(&[
        ("pressure", pressure_hpa),
        ("temperature", temperature_c),
        ("lapse rate", lapse_rate),
    ])?;
    if pressure_hpa <= 0.0 {
        return Err(atmosphere_error(format!(
            "pressure {pressure_hpa} hPa must be positive to estimate height"
        )));
    }
    let site_k = temperature_c + ZERO_CELSIUS_K;
    if site_k <= 0.0 {
        return Err(atmosphere_error(format!(
            "site temperature {site_k} K is not positive"
        )));
    }
    let k = -SCALE_HEIGHT_PER_KELVIN * libm::log(pressure_hpa / SEA_LEVEL_PRESSURE_HPA);
    let denominator = 1.0 - k * lapse_rate;
    if denominator <= 0.0 {
        return Err(atmosphere_error(format!(
            "pressure {pressure_hpa} hPa is too low for lapse rate {lapse_rate} K/m"
        )));
    }
    Ok(k * site_k / denominator)
}

fn finite_inputs(values: &[(&str, f64)]) -> Result<()> {
    match values.iter().find(|(_, v)| !v.is_finite()) {
        Some((name, _)) => Err(Error::NotFinite {
            quantity: format!("site {name}"),
        }),
        None => Ok(()),
    }
}

fn atmosphere_error(reason: String) -> Error {
    Error::Atmosphere { reason }
}

#[cfg(test)]
mod tests {
    use super::*;

    const LAPSE: f64 = 0.0065;

    // Expected values from the proof-of-concept estimate, printed with repr.
    #[test]
    fn pressure_from_height_matches_reference() {
        let cases = [
            (0.0, 10.0, 1013.25),
            (2400.0, 5.0, 766.6814636132259),
            (166.0, 29.2, 994.5064521471757),
            (4200.0, -12.5, 615.9138826228578),
        ];
        for (height, temperature, expected) in cases {
            assert_eq!(
                estimated_pressure(height, temperature, LAPSE).unwrap(),
                expected
            );
        }
    }

    #[test]
    fn height_from_pressure_matches_reference() {
        let cases = [
            (987.0, 29.2, 233.69747656760603),
            (752.3, 5.0, 2572.78066237938),
            (600.0, -12.5, 4445.341349872806),
        ];
        for (pressure, temperature, expected) in cases {
            assert_eq!(
                estimated_height(pressure, temperature, LAPSE).unwrap(),
                expected
            );
        }
    }

    #[test]
    fn sea_level_pressure_gives_zero_height() {
        assert_eq!(estimated_height(1013.25, 10.0, LAPSE).unwrap(), 0.0);
    }

    #[test]
    fn rejects_non_positive_pressure() {
        for pressure in [0.0, -5.0] {
            assert!(matches!(
                estimated_height(pressure, 10.0, LAPSE),
                Err(Error::Atmosphere { .. })
            ));
        }
    }

    #[test]
    fn rejects_temperatures_below_absolute_zero() {
        assert!(matches!(
            estimated_height(900.0, -300.0, LAPSE),
            Err(Error::Atmosphere { .. })
        ));
        assert!(matches!(
            estimated_pressure(100.0, -300.0, LAPSE),
            Err(Error::Atmosphere { .. })
        ));
    }

    #[test]
    fn rejects_pressure_too_low_for_the_lapse_rate() {
        assert!(matches!(
            estimated_height(0.001, 10.0, LAPSE),
            Err(Error::Atmosphere { .. })
        ));
    }

    #[test]
    fn rejects_non_finite_inputs() {
        assert!(matches!(
            estimated_pressure(f64::NAN, 10.0, LAPSE),
            Err(Error::NotFinite { .. })
        ));
        assert!(matches!(
            estimated_height(987.0, f64::INFINITY, LAPSE),
            Err(Error::NotFinite { .. })
        ));
        assert!(matches!(
            estimated_height(987.0, 10.0, f64::NAN),
            Err(Error::NotFinite { .. })
        ));
    }
}
