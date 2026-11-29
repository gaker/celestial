use super::atmosphere::{Site, Stratosphere, Troposphere};
use super::ciddor::{saturation_vapour_pressure, CiddorTroposphere};
use super::closed_form::{water_vapour_pressure, RADIO_WAVELENGTH_UM};
use super::hohenkerk_sinclair::OpticalTroposphere;
use super::rueger::RadioTroposphere;
use super::weather::Weather;
use super::{check_zenith_distance, finite_refraction, RefractionModel};
use crate::errors::{CoordError, CoordResult};
use celestial_core::constants::QUARTER_PI;

// The quadrature stops once two successive estimates agree to this many radians, or once it
// reaches the interval cap.
const TOLERANCE: f64 = 1e-8;
const MAX_INTERVALS: usize = 16384;
const INITIAL_INTERVALS: usize = 16;
const NEWTON_STEPS: usize = 4;

// Each refractivity names the optical formula; above RADIO_WAVELENGTH_UM both use Rueger's.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Refractivity {
    #[default]
    Ciddor,
    HohenkerkSinclair,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct RayTrace {
    refractivity: Refractivity,
}

impl RayTrace {
    pub fn new(refractivity: Refractivity) -> Self {
        Self { refractivity }
    }

    pub fn refractivity(&self) -> Refractivity {
        self.refractivity
    }
}

impl RefractionModel for RayTrace {
    // A and B make the model exact at tan z = 1 and tan z = 4.
    fn constants(&self, weather: &Weather) -> CoordResult<(f64, f64)> {
        let [at_1, at_4] = self.trace(weather, [QUARTER_PI, libm::atan(4.0)])?;
        let b = (at_4 - 4.0 * at_1) / 60.0;
        let a = at_1 - b;
        if a.is_finite() && b.is_finite() {
            Ok((a, b))
        } else {
            Err(CoordError::invalid_coordinate(
                "refraction is not finite for these conditions",
            ))
        }
    }

    fn refraction_at(&self, weather: &Weather, observed_zd: f64) -> CoordResult<f64> {
        check_zenith_distance(observed_zd)?;
        let [refraction] = self.trace(weather, [observed_zd])?;
        finite_refraction(refraction)
    }
}

impl RayTrace {
    // The refraction at each observed zenith distance, all zero when there is no atmosphere.
    fn trace<const N: usize>(
        &self,
        weather: &Weather,
        zenith_distances: [f64; N],
    ) -> CoordResult<[f64; N]> {
        let site = Site::new(weather)?;
        if site.pressure_hpa == 0.0 {
            return Ok([0.0; N]);
        }
        let water_pressure = self.observer_water_pressure_hpa(&site, weather)?;
        if weather.wavelength_um() > RADIO_WAVELENGTH_UM {
            let troposphere = RadioTroposphere::new(&site, water_pressure);
            return Ok(trace_all(&site, &troposphere, zenith_distances));
        }
        match self.refractivity {
            Refractivity::Ciddor => {
                check_ciddor_wavelength(weather)?;
                let troposphere = CiddorTroposphere::new(&site, weather, water_pressure);
                Ok(trace_all(&site, &troposphere, zenith_distances))
            }
            Refractivity::HohenkerkSinclair => {
                let troposphere = OpticalTroposphere::new(&site, weather, water_pressure);
                Ok(trace_all(&site, &troposphere, zenith_distances))
            }
        }
    }

    // The water vapour pressure at the observer (hPa). The Ciddor refractivity takes relative
    // humidity against the IAPWS saturation pressure, as NIST does; the Hohenkerk & Sinclair
    // refractivity uses the Gill and Crane conversion SLALIB documents.
    fn observer_water_pressure_hpa(&self, site: &Site, weather: &Weather) -> CoordResult<f64> {
        let water_pressure = match self.refractivity {
            Refractivity::Ciddor => {
                site.relative_humidity * saturation_vapour_pressure(weather.temperature_c()) / 100.0
            }
            Refractivity::HohenkerkSinclair => water_vapour_pressure(
                site.pressure_hpa,
                weather.temperature_c(),
                site.relative_humidity,
            ),
        };
        if water_pressure < site.pressure_hpa {
            Ok(water_pressure)
        } else {
            Err(CoordError::invalid_coordinate(
                "water vapour pressure must be below the total pressure",
            ))
        }
    }
}

// The Ciddor dispersion has poles near 0.13 um and 0.065 um; NIST states it for 0.3 um and up.
const CIDDOR_MIN_WAVELENGTH_UM: f64 = 0.3;

fn check_ciddor_wavelength(weather: &Weather) -> CoordResult<()> {
    if weather.wavelength_um() < CIDDOR_MIN_WAVELENGTH_UM {
        return Err(CoordError::invalid_coordinate(
            "wavelength is below the range of the Ciddor refractivity",
        ));
    }
    Ok(())
}

fn trace_all<const N: usize>(
    site: &Site,
    troposphere: &impl Troposphere,
    zenith_distances: [f64; N],
) -> [f64; N] {
    zenith_distances.map(|z0| refraction(site, troposphere, z0))
}

// In vacuo minus observed zenith distance (radians) for observed zenith distance z0, by
// quadrature of -r n' / (n + r n') over z through the troposphere and then the stratosphere.
fn refraction(site: &Site, troposphere: &impl Troposphere, z0: f64) -> f64 {
    // A ray at the zenith is radial and is not bent. The Snell invariant is then 0, and the
    // Newton target invariant / sin z would be 0 / 0.
    if z0 == 0.0 {
        return 0.0;
    }
    let (n0, dndr0) = troposphere.refractive_index(site.r0);
    let invariant = n0 * site.r0 * libm::sin(z0);
    let (nt, dndrt) = troposphere.refractive_index(site.rt);
    let tropo = Layer {
        invariant,
        profile: |r| troposphere.refractive_index(r),
    };
    let lower = Point::new(site.r0, z0, n0, dndr0);
    let upper = Point::at_radius(site.rt, nt, dndrt, invariant);
    let tropo_part = tropo.integrate(lower, upper);

    let stratosphere = Stratosphere::new(site, troposphere.temperature(site.rt), nt);
    let strato = Layer {
        invariant,
        profile: |r| stratosphere.refractive_index(r),
    };
    let (nts, dndrts) = stratosphere.refractive_index(site.rt);
    let (ns, dndrs) = stratosphere.refractive_index(site.rs);
    let lower = Point::at_radius(site.rt, nts, dndrts, invariant);
    let upper = Point::at_radius(site.rs, ns, dndrs, invariant);
    tropo_part + strato.integrate(lower, upper)
}

#[derive(Debug, Clone, Copy)]
struct Point {
    r: f64,
    z: f64,
    integrand: f64,
}

impl Point {
    fn new(r: f64, z: f64, n: f64, dndr: f64) -> Self {
        Self {
            r,
            z,
            integrand: integrand(r, n, dndr),
        }
    }

    // The point where the ray crosses radius r.
    fn at_radius(r: f64, n: f64, dndr: f64, invariant: f64) -> Self {
        Self::new(r, libm::asin(invariant / (r * n)), n, dndr)
    }
}

fn integrand(r: f64, n: f64, dndr: f64) -> f64 {
    r * dndr / (n + r * dndr)
}

struct Layer<F> {
    invariant: f64,
    profile: F,
}

impl<F: Fn(f64) -> (f64, f64)> Layer<F> {
    // Simpson's rule in equal steps of z from lower.z to upper.z, halving the step until two
    // successive estimates agree.
    fn integrate(&self, lower: Point, upper: Point) -> f64 {
        let mut intervals = INITIAL_INTERVALS;
        let mut step = (upper.z - lower.z) / intervals as f64;
        let ends = lower.integrand + upper.integrand;
        let (mut odd, mut even) = self.sum_new_points(lower, step, intervals, true);
        let mut estimate = step * (ends + 4.0 * odd + 2.0 * even) / 3.0;
        loop {
            intervals *= 2;
            step /= 2.0;
            even += odd;
            odd = self.sum_new_points(lower, step, intervals, false).0;
            let refined = step * (ends + 4.0 * odd + 2.0 * even) / 3.0;
            if libm::fabs(refined - estimate) <= TOLERANCE || intervals >= MAX_INTERVALS {
                return refined;
            }
            estimate = refined;
        }
    }

    // Sums the integrand at the interior points of an `intervals`-step grid. On the first pass
    // every interior point is new and the sums split into odd and even indices; on later passes
    // only the odd indices are new.
    fn sum_new_points(&self, lower: Point, step: f64, intervals: usize, first: bool) -> (f64, f64) {
        let stride = if first { 1 } else { 2 };
        let (mut odd, mut even) = (0.0, 0.0);
        let mut r = lower.r;
        for i in (1..intervals).step_by(stride) {
            let z = lower.z + i as f64 * step;
            r = self.radius_at(z, r);
            let (n, dndr) = (self.profile)(r);
            if i % 2 == 1 {
                odd += integrand(r, n, dndr);
            } else {
                even += integrand(r, n, dndr);
            }
        }
        (odd, even)
    }

    // Newton-Raphson on n r - invariant / sin z = 0, starting from the radius of the previous
    // point on the ray.
    fn radius_at(&self, z: f64, start: f64) -> f64 {
        let target = self.invariant / libm::sin(z);
        let mut r = start;
        for _ in 0..NEWTON_STEPS {
            let (n, dndr) = (self.profile)(r);
            r -= (r * n - target) / (n + r * dndr);
        }
        r
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use celestial_core::angle::Angle;
    use celestial_core::constants::{DEG_TO_RAD, HALF_PI};

    fn weather(h: f64, t_c: f64, p: f64, rh: f64, wl: f64, lat_deg: f64) -> Weather {
        Weather::new(p, t_c, rh, wl)
            .unwrap()
            .with_site(h, Angle::from_degrees(lat_deg))
            .unwrap()
    }

    fn hohenkerk_sinclair(w: &Weather) -> (f64, f64) {
        RayTrace::new(Refractivity::HohenkerkSinclair)
            .constants(w)
            .unwrap()
    }

    // Limits on the difference from the black-box reference below. Both quadratures stop their
    // Simpson sequence once successive estimates of the integral agree to 1e-8 rad, but at
    // different step counts, so the two agree to that order, not bit for bit. The largest
    // differences measured on the grid (768 optical and 192 radio cases) are 6.9e-10 rad in A
    // for optical, 1.24e-9 rad in A for radio, and 4.3e-11 and 7.8e-11 rad in B.
    const REFERENCE_LIMIT_A: f64 = 2e-9;
    const REFERENCE_LIMIT_B: f64 = 1e-10;

    // (height m, temperature C, pressure hPa, relative humidity, wavelength um, latitude deg).
    type Conditions = (f64, f64, f64, f64, f64, f64);
    // A Hohenkerk & Sinclair case: the conditions, our exact (A, B), and the reference (A, B).
    type Case = (Conditions, (f64, f64), (f64, f64));

    fn check_hohenkerk_sinclair(cases: &[Case]) {
        for &((h, t_c, p, rh, wl, lat), ours, reference) in cases {
            let constants = hohenkerk_sinclair(&weather(h, t_c, p, rh, wl, lat));
            assert_eq!(constants, ours);
            let (da, db) = (constants.0 - reference.0, constants.1 - reference.1);
            assert!(
                libm::fabs(da) <= REFERENCE_LIMIT_A && libm::fabs(db) <= REFERENCE_LIMIT_B,
                "{:?}: dA {da:e} dB {db:e}",
                (h, t_c, p, rh, wl, lat)
            );
        }
    }

    // Each reference is the (A, B) of a black-box run of a SLALIB-compatible sla_REFCO port.
    // All but the first case are on the validation grid; the third is the largest difference
    // on the optical grid, 6.9e-10 rad in A.
    #[test]
    fn test_hohenkerk_sinclair_constants() {
        check_hohenkerk_sinclair(&[
            (
                (0.0, 7.0, 1005.0, 0.8, 0.574, 50.0),
                (0.00028234396943382424, -3.0732881578977106e-7),
                (2.8234397756783566e-4, -3.0732895009977486e-7),
            ),
            (
                (2400.0, -20.0, 800.0, 1.0, 0.4, 0.0),
                (0.0002537857386958842, -2.5143419608401524e-7),
                (2.537857605382162e-4, -2.514399255015018e-7),
            ),
            (
                (2400.0, 0.0, 600.0, 1.0, 0.4, 45.0),
                (0.00017617113809229222, -1.953524698644012e-7),
                (1.7617044739057895e-4, -1.9530952891390961e-7),
            ),
            (
                (0.0, 30.0, 1013.25, 0.0, 2.0, 45.0),
                (0.00025914004866275676, -3.0889592933121166e-7),
                (2.591400684170972e-4, -3.0889607106225047e-7),
            ),
            (
                (0.0, 10.0, 1013.25, 0.5, 0.55, 0.0),
                (0.0002821639776600923, -3.115307395869469e-7),
                (2.821639915512863e-4, -3.115308893672544e-7),
            ),
            (
                (2400.0, 30.0, 1013.25, 0.0, 1.0, 45.0),
                (0.0002602454709815121, -3.098214219204503e-7),
                (2.6024547744228166e-4, -3.098214649473496e-7),
            ),
            (
                (0.0, -20.0, 600.0, 0.5, 2.0, 45.0),
                (0.0001837785853562351, -1.8758418827430938e-7),
                (1.837786048504049e-4, -1.8758433906624981e-7),
            ),
            (
                (2400.0, 10.0, 800.0, 0.0, 0.55, 0.0),
                (0.00022297163545357624, -2.517062474726242e-7),
                (2.2297164164596212e-4, -2.5170628956499004e-7),
            ),
        ]);
    }

    // The refraction at zenith distances 45 deg, atan 4, 70, 80 and 85 deg for the optical
    // cases above: our exact values, and a black-box run of the same SLALIB-compatible port.
    // None of the 40 matches bit for bit. The largest difference at each zenith distance, in
    // that order, is 6.5e-10, 2.8e-10, 5.1e-11, 2.9e-10 and 7.5e-11 rad. The integral stops at
    // the same 1e-8 rad as for A, so the difference is held to REFERENCE_LIMIT_A.
    #[test]
    fn test_hohenkerk_sinclair_refraction_at_zenith_distances() {
        let zenith_distances = [
            45.0 * DEG_TO_RAD,
            libm::atan(4.0),
            70.0 * DEG_TO_RAD,
            80.0 * DEG_TO_RAD,
            85.0 * DEG_TO_RAD,
        ];
        let cases: [(Conditions, [f64; 5]); 8] = [
            (
                (0.0, 7.0, 1005.0, 0.8, 0.574, 50.0),
                [
                    0.00028203664061803447,
                    0.0011097068335247516,
                    0.0007692245091755176,
                    0.0015474908823265583,
                    0.0028696718709971163,
                ],
            ),
            (
                (2400.0, -20.0, 800.0, 1.0, 0.4, 0.0),
                [
                    0.0002535343044998002,
                    0.0009990511662341598,
                    0.0006919540525693006,
                    0.0013951680978016542,
                    0.0026033482064639012,
                ],
            ),
            (
                (2400.0, 0.0, 600.0, 1.0, 0.4, 45.0),
                [
                    0.00017597578562242783,
                    0.0006921819942978472,
                    0.0004798862434702081,
                    0.0009649680836451729,
                    0.001787068058208258,
                ],
            ),
            (
                (0.0, 30.0, 1013.25, 0.0, 2.0, 45.0),
                [
                    0.0002588311527334255,
                    0.0010167908551738294,
                    0.0007054263729988767,
                    0.001415814599774234,
                    0.0026090440137142277,
                ],
            ),
            (
                (0.0, 10.0, 1013.25, 0.5, 0.55, 0.0),
                [
                    0.00028185244692050535,
                    0.0011087179433068046,
                    0.0007686390422746991,
                    0.0015457649591863229,
                    0.0028637290748400133,
                ],
            ),
            (
                (2400.0, 30.0, 1013.25, 0.0, 1.0, 45.0),
                [
                    0.00025993564955959165,
                    0.0010211533129231396,
                    0.0007084416407514331,
                    0.0014219514217767336,
                    0.0026212335033733037,
                ],
            ),
            (
                (0.0, -20.0, 600.0, 0.5, 2.0, 45.0),
                [
                    0.0001835910011679608,
                    0.0007231089533753847,
                    0.0005009608005296737,
                    0.0010093497989523662,
                    0.0018792000976789783,
                ],
            ),
            (
                (2400.0, 10.0, 800.0, 0.0, 0.55, 0.0),
                [
                    0.0002227199292061036,
                    0.000875777341976057,
                    0.0006072734275142887,
                    0.001220578047755023,
                    0.002258049669632081,
                ],
            ),
        ];
        let references: [[f64; 5]; 8] = [
            [
                0.0002820366486177359,
                0.0011097068574649571,
                0.0007692245286729855,
                0.0015474909051035675,
                0.002869671817728001,
            ],
            [
                0.0002535343206127147,
                0.0009990508869207686,
                0.0006919540951198169,
                0.001395167805756783,
                0.0026033482817013976,
            ],
            [
                0.00017597513786166504,
                0.0006921819797118256,
                0.00047988623354410436,
                0.0009649680626477547,
                0.0017870680140221582,
            ],
            [
                0.00025883117234603496,
                0.0010167909251204048,
                0.0007054264242679023,
                0.0014158146871208503,
                0.0026090440832813853,
            ],
            [
                0.00028185246066191906,
                0.001108717989285641,
                0.0007686390772628842,
                0.001545765011895342,
                0.0028637290693279828,
            ],
            [
                0.0002599356559773343,
                0.0010211533360124962,
                0.000708441657593471,
                0.0014219514508629232,
                0.0026212335274531807,
            ],
            [
                0.00018359102051133865,
                0.0007231090217013796,
                0.0005009608508898277,
                0.001009349883274086,
                0.0018792001553241454,
            ],
            [
                0.00022271993535639712,
                0.0008757773640516891,
                0.0006072734436384266,
                0.0012205780754863278,
                0.002258049691889844,
            ],
        ];
        let model = RayTrace::new(Refractivity::HohenkerkSinclair);
        for (((h, t_c, p, rh, wl, lat), expected), reference) in cases.into_iter().zip(references) {
            let w = weather(h, t_c, p, rh, wl, lat);
            let refraction = zenith_distances.map(|z| model.refraction_at(&w, z).unwrap());
            assert_eq!(refraction, expected, "{:?}", (h, t_c, p, rh, wl, lat));
            for (ours, reference) in refraction.iter().zip(reference) {
                assert!(
                    libm::fabs(ours - reference) <= REFERENCE_LIMIT_A,
                    "{ours} vs {reference}"
                );
            }
        }
    }

    #[test]
    fn test_refraction_at_the_fit_points_gives_the_constants() {
        let w = weather(0.0, 7.0, 1005.0, 0.8, 0.574, 50.0);
        for model in [
            RayTrace::new(Refractivity::HohenkerkSinclair),
            RayTrace::new(Refractivity::Ciddor),
        ] {
            let (a, b) = model.constants(&w).unwrap();
            let at_1 = model.refraction_at(&w, QUARTER_PI).unwrap();
            let at_4 = model.refraction_at(&w, libm::atan(4.0)).unwrap();
            assert_eq!(b, (at_4 - 4.0 * at_1) / 60.0);
            assert_eq!(a, at_1 - b);
        }
    }

    #[test]
    fn test_ray_trace_refraction_rejects_bad_zenith_distances() {
        let w = weather(0.0, 10.0, 1000.0, 0.5, 0.55, 0.0);
        let model = RayTrace::new(Refractivity::Ciddor);
        for z in [f64::NAN, f64::INFINITY, -1e-9, HALF_PI + 1e-9] {
            assert!(model.refraction_at(&w, z).is_err(), "{z}");
        }
        assert_eq!(model.refraction_at(&w, 0.0).unwrap(), 0.0);
        assert!(model.refraction_at(&w, 1e-300).unwrap() > 0.0);
        assert!(model.refraction_at(&w, HALF_PI).unwrap() > 0.0);
        let vacuum = weather(0.0, 10.0, 0.0, 0.5, 0.55, 0.0);
        assert_eq!(model.refraction_at(&vacuum, HALF_PI).unwrap(), 0.0);
    }

    fn ciddor(w: &Weather) -> (f64, f64) {
        RayTrace::new(Refractivity::Ciddor).constants(w).unwrap()
    }

    // The same conditions as the first, second and fourth cases above. The Ciddor
    // refractivity moves A by 6.8e-9, 5.6e-8 and 6.2e-8 rad.
    #[test]
    fn test_ciddor_constants() {
        assert_eq!(
            ciddor(&weather(0.0, 7.0, 1005.0, 0.8, 0.574, 50.0)),
            (0.0002823371948547611, -3.072979132009679e-7)
        );
        assert_eq!(
            ciddor(&weather(2400.0, -20.0, 800.0, 1.0, 0.4, 0.0)),
            (0.0002538413966514282, -2.514347604944405e-7)
        );
        assert_eq!(
            ciddor(&weather(0.0, 30.0, 1013.25, 0.0, 2.0, 45.0)),
            (0.0002590784041316423, -3.0884844558176694e-7)
        );
    }

    // Radio wavelengths use the Rueger refractivity with each model's humidity conversion.
    // The Hohenkerk & Sinclair references come from the same black-box port as above, whose
    // radio refractivity is undocumented. The fourth case is the largest difference on the
    // radio grid: 1.2e-9 rad in A and 7.8e-11 rad in B.
    #[test]
    fn test_radio_constants() {
        check_hohenkerk_sinclair(&[
            (
                (0.0, 10.0, 600.0, 1.0, 1000.0, 45.0),
                (0.0002217059329733068, -2.0208988185735174e-7),
                (2.217048607960054e-4, -2.0202287176814789e-7),
            ),
            (
                (2400.0, -20.0, 800.0, 0.5, 1000.0, 0.0),
                (0.00024888983222048574, -2.442962018471898e-7),
                (2.488899529884305e-4, -2.443037504684809e-7),
            ),
            (
                (0.0, 30.0, 1013.25, 0.5, 1000.0, 45.0),
                (0.00034780754580077003, -3.2175669108560973e-7),
                (3.478075541616058e-4, -3.217650865125307e-7),
            ),
            (
                (2400.0, 30.0, 800.0, 0.5, 1000.0, 45.0),
                (0.00029364436904384265, -2.6773566999710754e-7),
                (2.936431266004626e-4, -2.6765801918671287e-7),
            ),
            (
                (0.0, -20.0, 1013.25, 0.0, 1000.0, 0.0),
                (0.00031058032189048304, -2.995751012149165e-7),
                (3.105804545315593e-4, -2.995892843822018e-7),
            ),
            (
                (2400.0, 0.0, 600.0, 1.0, 1000.0, 45.0),
                (0.00020109202709979313, -1.9572195983382698e-7),
                (2.0109136874853567e-4, -1.9568081296271697e-7),
            ),
        ]);
        assert_eq!(
            ciddor(&weather(0.0, 10.0, 600.0, 1.0, 1000.0, 45.0)),
            (0.0002216179912683596, -2.0207314099279775e-7)
        );
        assert_eq!(
            ciddor(&weather(0.0, 30.0, 1013.25, 0.5, 1000.0, 45.0)),
            (0.0003455528546273207, -3.215285518921212e-7)
        );
    }

    #[test]
    fn test_ciddor_rejects_conditions_outside_the_formula() {
        let model = RayTrace::new(Refractivity::Ciddor);
        let cases = [
            weather(0.0, 10.0, 1000.0, 0.5, 0.2, 0.0),
            weather(0.0, 30.0, 40.0, 1.0, 0.55, 0.0),
        ];
        for w in cases {
            assert!(model.constants(&w).is_err(), "{w:?}");
        }
    }

    #[test]
    fn test_ray_trace_zero_pressure_has_no_refraction() {
        let w = weather(0.0, 10.0, 0.0, 0.5, 0.55, 0.0);
        assert_eq!(hohenkerk_sinclair(&w), (0.0, 0.0));
        assert_eq!(ciddor(&w), (0.0, 0.0));
    }

    #[test]
    fn test_ray_trace_rejects_conditions_outside_the_model() {
        let model = RayTrace::new(Refractivity::HohenkerkSinclair);
        let cases = [
            weather(0.0, 10.0, -1.0, 0.5, 0.55, 0.0),
            weather(0.0, -274.0, 1000.0, 0.5, 0.55, 0.0),
            weather(0.0, 10.0, 1000.0, 1.5, 0.55, 0.0),
            weather(0.0, 10.0, 1000.0, -0.1, 0.55, 0.0),
            weather(0.0, 10.0, 1000.0, 0.5, 0.0, 0.0),
            weather(11_000.0, 10.0, 1000.0, 0.5, 0.55, 0.0),
            weather(0.0, -210.0, 1000.0, 0.0, 0.55, 0.0),
            weather(0.0, 10.0, 1000.0, 0.5, 0.55, 0.0)
                .with_lapse_rate(0.0)
                .unwrap(),
        ];
        for w in cases {
            assert!(model.constants(&w).is_err(), "{w:?}");
        }
    }

    #[test]
    fn test_lapse_rate_sign_is_ignored() {
        let w = weather(0.0, 10.0, 1000.0, 0.5, 0.55, 30.0);
        let negative = w.with_lapse_rate(-0.0065).unwrap();
        assert_eq!(hohenkerk_sinclair(&w), hohenkerk_sinclair(&negative));
    }
}
