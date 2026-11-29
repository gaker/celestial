// The refractive index of moist air of Ciddor (1996), as given in the NIST Engineering Metrology
// Toolbox documentation (equations A1-A41), and the IAPWS saturation vapour pressure that page
// uses to turn relative humidity into a water vapour pressure.

use super::atmosphere::{Profile, Site, Troposphere};
use super::dual::Dual;
use super::weather::Weather;

const KELVIN_OFFSET: f64 = 273.15;
// The calculator's default carbon dioxide mole fraction (umol/mol).
const CO2_UMOL_PER_MOL: f64 = 450.0;

// IAPWS saturation vapour pressure over water (A1-A7), K1..K10 of Table A1.
const IAPWS_WATER: [f64; 10] = [
    1.16705214528e3,
    -7.24213167032e5,
    -1.70738469401e1,
    1.20208247025e4,
    -3.23255503223e6,
    1.49151086135e1,
    -4.82326573616e3,
    4.05113405421e5,
    -2.38555575678e-1,
    6.50175348448e2,
];
// Saturation vapour pressure over ice (A8-A13).
const ICE_A1: f64 = -13.928169;
const ICE_A2: f64 = 34.7078238;
const TRIPLE_POINT_K: f64 = 273.16;
const TRIPLE_POINT_PRESSURE_PA: f64 = 611.657;

// Enhancement factor f = alpha + beta p + gamma t^2 (A16).
const ENHANCEMENT: [f64; 3] = [1.00062, 3.14e-8, 5.60e-7];
// Dispersion of standard dry air (A22) and of standard water vapour (A21).
const K: [f64; 4] = [238.0185, 5_792_105.0, 57.362, 167_917.0];
const W: [f64; 4] = [295.235, 2.6422, -0.03238, 0.004028];
// Compressibility coefficients (A23-A26).
const A: [f64; 3] = [1.58123e-6, -2.9331e-8, 1.1043e-10];
const B: [f64; 2] = [5.707e-6, -2.051e-8];
const C: [f64; 2] = [1.9898e-4, -2.376e-6];
const D: f64 = 1.83e-11;
const E: f64 = -0.765e-8;
// Reference conditions and densities (A27-A30).
const REFERENCE_PRESSURE_PA: f64 = 101_325.0;
const REFERENCE_TEMPERATURE_K: f64 = 288.15;
const DRY_AIR_COMPRESSIBILITY: f64 = 0.9995922115;
const WATER_VAPOUR_DENSITY: f64 = 0.00985938;
const GAS_CONSTANT: f64 = 8.314472;
const WATER_MOLAR_MASS: f64 = 0.018015;

// Saturation vapour pressure (Pa) at t deg C: over water at or above 0 C and over ice below,
// as the NIST page does for relative humidity input.
pub(super) fn saturation_vapour_pressure(t: f64) -> f64 {
    let tk = t + KELVIN_OFFSET;
    if t < 0.0 {
        let theta = tk / TRIPLE_POINT_K;
        let y = ICE_A1 * (1.0 - libm::pow(theta, -1.5)) + ICE_A2 * (1.0 - libm::pow(theta, -1.25));
        return TRIPLE_POINT_PRESSURE_PA * libm::exp(y);
    }
    let k = IAPWS_WATER;
    let omega = tk + k[8] / (tk - k[9]);
    let a = omega * omega + k[0] * omega + k[1];
    let b = k[2] * omega * omega + k[3] * omega + k[4];
    let c = k[5] * omega * omega + k[6] * omega + k[7];
    let x = -b + libm::sqrt(b * b - 4.0 * a * c);
    1e6 * libm::pow(2.0 * c / x, 4.0)
}

// The wavelength-dependent terms of A31-A35 and A38.
pub(super) struct Ciddor {
    dry_refractivity: f64,
    water_refractivity: f64,
    dry_molar_mass: f64,
}

impl Ciddor {
    pub(super) fn new(wavelength_um: f64) -> Self {
        let s = 1.0 / (wavelength_um * wavelength_um);
        let r_as = 1e-8 * (K[1] / (K[0] - s) + K[3] / (K[2] - s));
        let r_vs = 1.022e-8 * (W[0] + W[1] * s + W[2] * s * s + W[3] * s * s * s);
        let dry_molar_mass = 0.0289635 + 1.2011e-8 * (CO2_UMOL_PER_MOL - 400.0);
        let r_axs = r_as * (1.0 + 5.34e-7 * (CO2_UMOL_PER_MOL - 450.0));
        let rho_axs = REFERENCE_PRESSURE_PA * dry_molar_mass
            / (DRY_AIR_COMPRESSIBILITY * GAS_CONSTANT * REFERENCE_TEMPERATURE_K);
        Self {
            dry_refractivity: r_axs / rho_axs,
            water_refractivity: r_vs / WATER_VAPOUR_DENSITY,
            dry_molar_mass,
        }
    }

    // n at temperature t (deg C), total pressure p (Pa) and water vapour pressure pv (Pa), by
    // A17, A20 and A36-A41.
    pub(super) fn refractive_index(&self, t: Dual, p: Dual, pv: Dual) -> Dual {
        let enhancement = p * ENHANCEMENT[1] + t * t * ENHANCEMENT[2] + ENHANCEMENT[0];
        let xv = enhancement * pv / p;
        let tk = t + KELVIN_OFFSET;
        let p_over_t = p / tk;
        let dry = t * A[1] + t * t * A[2] + A[0];
        let linear = (t * B[1] + B[0]) * xv;
        let quadratic = (t * C[1] + C[0]) * xv * xv;
        let compressibility =
            1.0 - p_over_t * (dry + linear + quadratic) + p_over_t * p_over_t * (xv * xv * E + D);
        let molar_density = p / (compressibility * tk * GAS_CONSTANT);
        let rho_v = xv * molar_density * WATER_MOLAR_MASS;
        let rho_a = (1.0 - xv) * molar_density * self.dry_molar_mass;
        rho_a * self.dry_refractivity + rho_v * self.water_refractivity + 1.0
    }
}

pub(super) struct CiddorTroposphere {
    profile: Profile,
    ciddor: Ciddor,
}

impl CiddorTroposphere {
    pub(super) fn new(site: &Site, weather: &Weather, water_pressure_hpa: f64) -> Self {
        Self {
            profile: Profile::new(site, water_pressure_hpa),
            ciddor: Ciddor::new(weather.wavelength_um()),
        }
    }
}

impl Troposphere for CiddorTroposphere {
    fn refractive_index(&self, r: f64) -> (f64, f64) {
        let air = self.profile.at(r);
        let n = self.ciddor.refractive_index(
            air.temperature_k - KELVIN_OFFSET,
            air.pressure_hpa * 100.0,
            air.water_pressure_hpa * 100.0,
        );
        (n.value, n.derivative)
    }

    fn temperature(&self, r: f64) -> f64 {
        self.profile.at(r).temperature_k.value
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn index(t: f64, rh_percent: f64, p_kpa: f64, wavelength_nm: f64) -> f64 {
        let p = p_kpa * 1000.0;
        let pv = rh_percent / 100.0 * saturation_vapour_pressure(t);
        Ciddor::new(wavelength_nm / 1000.0)
            .refractive_index(Dual::new(t, 0.0), Dual::new(p, 0.0), Dual::new(pv, 0.0))
            .value
    }

    // NIST's Table 1 and calculator give these to nine decimals: 1.000271800, 1.000160924,
    // 1.000337580, 1.000287924, 1.000270246, 1.000427233 and 1.000298880. Table 1 prints
    // 1.000270247 for the fifth case, and the live calculator returns 1.000270246. The last
    // case is below 0 C, so its vapour pressure is over ice.
    #[test]
    fn test_ciddor_refractive_index_matches_nist() {
        let cases = [
            ((20.0, 0.0, 101.325, 633.0), 1.000271799831625),
            ((20.0, 0.0, 60.0, 633.0), 1.0001609240017184),
            ((-40.0, 0.0, 100.0, 633.0), 1.0003375801589645),
            ((50.0, 100.0, 120.0, 633.0), 1.000287924020157),
            ((40.0, 100.0, 110.0, 1700.0), 1.0002702464635007),
            ((-40.0, 0.0, 120.0, 300.0), 1.0004272332858746),
            ((-10.0, 50.0, 100.0, 633.0), 1.0002988803570765),
        ];
        for ((t, rh, p, wl), n) in cases {
            assert_eq!(index(t, rh, p, wl), n, "{t} {rh} {p} {wl}");
        }
    }

    // NIST's Table 2 gives these to the nearest pascal: 101418, 12351, 2339 and 260 Pa.
    #[test]
    fn test_saturation_vapour_pressure_matches_nist() {
        assert_eq!(saturation_vapour_pressure(100.0), 101417.97792346643);
        assert_eq!(saturation_vapour_pressure(50.0), 12351.27043415919);
        assert_eq!(saturation_vapour_pressure(20.0), 2339.2147667816666);
        assert_eq!(saturation_vapour_pressure(-10.0), 259.90391523121383);
    }
}
