// The non-dispersive radio refractivity of Rueger (2002), the "best average" formula for 375 ppm
// carbon dioxide (eq. 10): N = K1 pd/T + K2 pw/T + K3 pw/T^2 in ppm, with pd = p - pw and
// pw in hPa and T in K.

use super::atmosphere::{Profile, Site, Troposphere};
use super::dual::Dual;

const K1_375_PPM: f64 = 77.6890;
const K2: f64 = 71.2952;
const K3: f64 = 375_463.0;

fn refractivity(k1: f64, temperature_k: Dual, pressure_hpa: Dual, water_hpa: Dual) -> Dual {
    let dry = pressure_hpa - water_hpa;
    dry * k1 / temperature_k
        + water_hpa * K2 / temperature_k
        + water_hpa * K3 / (temperature_k * temperature_k)
}

pub(super) struct RadioTroposphere {
    profile: Profile,
}

impl RadioTroposphere {
    pub(super) fn new(site: &Site, water_pressure_hpa: f64) -> Self {
        Self {
            profile: Profile::new(site, water_pressure_hpa),
        }
    }
}

impl Troposphere for RadioTroposphere {
    fn refractive_index(&self, r: f64) -> (f64, f64) {
        let air = self.profile.at(r);
        let n = refractivity(
            K1_375_PPM,
            air.temperature_k,
            air.pressure_hpa,
            air.water_pressure_hpa,
        ) * 1e-6
            + 1.0;
        (n.value, n.derivative)
    }

    fn temperature(&self, r: f64) -> f64 {
        self.profile.at(r).temperature_k.value
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Eq. (9) is eq. (10) with K1 for 300 ppm carbon dioxide.
    const K1_300_PPM: f64 = 77.6848;

    // Rueger's Table 1, column 8, at 1000 hPa total pressure: 903.4, 597.8, 428.7, 346.3, 315.0,
    // 300.9 and 319.5 ppm, rounded there to 0.1 ppm.
    #[test]
    fn test_best_average_refractivity_matches_rueger_table_1() {
        let cases = [
            ((60.0, 199.26), 903.4350674634003),
            ((45.0, 95.85), 597.7973138371344),
            ((30.0, 42.43), 428.71477930579107),
            ((15.0, 17.04), 346.27538139277084),
            ((0.0, 6.10), 314.9576521136835),
            ((-15.0, 0.0), 300.92891729614564),
            ((-30.0, 0.0), 319.49331688258275),
        ];
        for ((t, pw), n) in cases {
            let value = refractivity(
                K1_300_PPM,
                Dual::new(t + 273.15, 0.0),
                Dual::new(1000.0, 0.0),
                Dual::new(pw, 0.0),
            )
            .value;
            assert_eq!(value, n, "{t} {pw}");
        }
    }
}
