#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use celestial_core::constants::{HALF_PI, PI};

use crate::astrometry::{azel_to_hadec, finite, hadec_to_azel};
use crate::error::{Error, Result};
use crate::frames::VerticalAnchor;

// The basic equatorial parameters, in telescope-to-star order. For small
// values they reproduce these corrections:
//   IH    dh = +IH                 ID  dd = +ID
//   FLOP  dZ = +FLOP (zenith distance)
//   CH    dh = +CH sec d           NP  dh = +NP tan d
//   MA    dh = -MA cos h tan d,    dd = +MA sin h
//   ME    dh = +ME sin h tan d,    dd = +ME cos h
// FLOP is applied as increments to CH and ID that lower the pointing,
// computed at a given sky place (see `with_vertical_shift`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) enum BasicParam {
    Ih,
    Id,
    Flop,
    Ch,
    Np,
    Ma,
    Me,
}

// `invert_chain` and the vertical shift increments stop when their Newton
// step is below CHAIN_TOLERANCE radians, about 2e-8 arcsec. Both take
// numerical derivatives with CHAIN_JACOBIAN_STEP radians.
const CHAIN_MAX_ITERATIONS: usize = 20;
const CHAIN_TOLERANCE: f64 = 1e-13;
const CHAIN_JACOBIAN_STEP: f64 = 1e-7;

// An hour angle and declination in radians.
pub(crate) type Place = (f64, f64);

// Per-observation values in radians.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) struct BasicParams {
    pub(crate) ih: f64,
    pub(crate) id: f64,
    pub(crate) flop: f64,
    pub(crate) ch: f64,
    pub(crate) np: f64,
    pub(crate) ma: f64,
    pub(crate) me: f64,
}

impl BasicParams {
    pub(crate) fn add(&mut self, param: BasicParam, increment: f64) {
        let slot = match param {
            BasicParam::Ih => &mut self.ih,
            BasicParam::Id => &mut self.id,
            BasicParam::Flop => &mut self.flop,
            BasicParam::Ch => &mut self.ch,
            BasicParam::Np => &mut self.np,
            BasicParam::Ma => &mut self.ma,
            BasicParam::Me => &mut self.me,
        };
        *slot += increment;
    }

    fn check_finite(&self) -> Result<()> {
        for (name, value) in [
            ("IH", self.ih),
            ("ID", self.id),
            ("FLOP", self.flop),
            ("CH", self.ch),
            ("NP", self.np),
            ("MA", self.ma),
            ("ME", self.me),
        ] {
            finite(name, value)?;
        }
        Ok(())
    }
}

// The sky hour angle and declination a mount points at, from its raw
// mechanical readings in radians. A mechanical declination beyond +-90
// degrees means the telescope is beyond the pole. `anchor` selects where the
// FLOP shift is computed (see `with_vertical_shift`). At the fixed point the
// shift is computed at the result: that is the place without FLOP lowered by
// FLOP in elevation, where the raised place maps back to the reading itself,
// so the CH and ID increments reproduce that lowering exactly. The hour angle
// is in [-pi, pi].
//
// Vectors use x toward (h=0, d=0), y toward h=+90 degrees (west) and z toward
// the pole.
pub(crate) fn mount_to_sky(
    h_mech: f64,
    d_mech: f64,
    params: &BasicParams,
    latitude: f64,
    anchor: VerticalAnchor,
) -> Result<Place> {
    finite("mechanical hour angle", h_mech)?;
    finite("mechanical declination", d_mech)?;
    params.check_finite()?;
    if params.flop == 0.0 {
        return Ok(chain(h_mech, d_mech, params));
    }
    match anchor {
        VerticalAnchor::ObservedStar(star) => {
            let at = (star.h(), star.d());
            let shifted = with_vertical_shift(h_mech, d_mech, params, latitude, at)?;
            Ok(chain(h_mech, d_mech, &shifted))
        }
        VerticalAnchor::FixedPoint => raise(chain(h_mech, d_mech, params), -params.flop, latitude),
    }
}

// The basic parameters with the FLOP shift applied as increments to CH and
// ID, computed at the sky place `at` (fitting uses the observed star). `at`
// and the place FLOP higher at the same azimuth are mapped to mount readings
// by `invert_chain`. CH and ID then get the increments that take the raised
// reading to `at`, so the sideways part of the shift acts as collimation.
fn with_vertical_shift(
    h_mech: f64,
    d_mech: f64,
    params: &BasicParams,
    latitude: f64,
    at: Place,
) -> Result<BasicParams> {
    let at_mech = invert_chain(at, params, (h_mech, d_mech))?;
    let up_mech = invert_chain(raise(at, params.flop, latitude)?, params, at_mech)?;
    let shifted = |ch_add: f64, id_add: f64| BasicParams {
        ch: params.ch + ch_add,
        id: params.id + id_add,
        ..*params
    };
    let start = (
        -wrap_difference(up_mech.0 - at_mech.0) * libm::cos(at_mech.1 + params.id),
        at_mech.1 - up_mech.1,
    );
    let (ch_add, id_add) = solve_offset(
        |a, b| offset(chain(up_mech.0, up_mech.1, &shifted(a, b)), at),
        start,
        "vertical shift increments",
        Error::VerticalShiftNoConvergence {
            iterations: CHAIN_MAX_ITERATIONS,
        },
    )?;
    Ok(shifted(ch_add, id_add))
}

// The mount reading near `start` that `chain` maps to `sky`. It fails when
// FLOP exceeds the polar distance, where the readings cross the pole.
fn invert_chain(sky: Place, params: &BasicParams, start: Place) -> Result<Place> {
    solve_offset(
        |h, d| offset(chain(h, d, params), sky),
        start,
        "geometry inverse",
        Error::GeometryInverseNoConvergence {
            iterations: CHAIN_MAX_ITERATIONS,
        },
    )
}

// The (a, b) where `offset_at(a, b)`, an east and north offset in radians, is
// zero, by Newton iteration with a numerical Jacobian. It stops when the
// step is below CHAIN_TOLERANCE, and returns `no_convergence` when
// CHAIN_MAX_ITERATIONS steps do not get there.
fn solve_offset(
    offset_at: impl Fn(f64, f64) -> [f64; 2],
    start: Place,
    solver: &'static str,
    no_convergence: Error,
) -> Result<Place> {
    let (mut a, mut b) = start;
    for _ in 0..CHAIN_MAX_ITERATIONS {
        let here = offset_at(a, b);
        let moved_a = offset_at(a + CHAIN_JACOBIAN_STEP, b);
        let moved_b = offset_at(a, b + CHAIN_JACOBIAN_STEP);
        let column = |moved: [f64; 2], k: usize| (moved[k] - here[k]) / CHAIN_JACOBIAN_STEP;
        let jacobian = [
            [column(moved_a, 0), column(moved_b, 0)],
            [column(moved_a, 1), column(moved_b, 1)],
        ];
        let [step_a, step_b] = solve_2x2(jacobian, [-here[0], -here[1]])
            .ok_or(Error::SingularNewtonStep { solver, h: a, d: b })?;
        a += step_a;
        b += step_b;
        if libm::hypot(step_a, step_b) < CHAIN_TOLERANCE {
            return Ok((a, b));
        }
    }
    Err(no_convergence)
}

// The sky place reached when one increment (radians) to a basic parameter
// moves the working place at the mechanical (h_mech, d_mech). A mechanical
// declination beyond +-90 degrees is the place past the pole. Chained terms
// are evaluated at a working place that starts at the mount reading and that
// each earlier increment moves, in model order:
// - IH and ID add to the mechanical hour angle and declination;
// - CH moves the place sideways by `increment` along a great circle, and NP
//   sideways by `increment * sin(d_mech)`;
// - MA and ME rotate the place about the same axes as in `chain`;
// - FLOP lowers the place by `increment` in elevation.
pub(crate) fn step_place(
    param: BasicParam,
    increment: f64,
    h_mech: f64,
    d_mech: f64,
    latitude: f64,
) -> Result<Place> {
    finite("working place hour angle", h_mech)?;
    finite("working place declination", d_mech)?;
    finite("increment", increment)?;
    let place = match param {
        BasicParam::Ih => place_of(mount_vector(h_mech + increment, d_mech)),
        BasicParam::Id => place_of(mount_vector(h_mech, d_mech + increment)),
        BasicParam::Ch => place_of(rotate_z(tube_vector(d_mech, increment), h_mech)),
        BasicParam::Np => {
            let sideways = increment * libm::sin(d_mech);
            place_of(rotate_z(tube_vector(d_mech, sideways), h_mech))
        }
        BasicParam::Ma => place_of(rotate_x(mount_vector(h_mech, d_mech), increment)),
        BasicParam::Me => place_of(rotate_y(mount_vector(h_mech, d_mech), -increment)),
        BasicParam::Flop => {
            return raise(place_of(mount_vector(h_mech, d_mech)), -increment, latitude)
        }
    };
    Ok(place)
}

// Unit vector for hour angle h and declination d; d beyond +-90 degrees gives
// the place past the pole.
fn mount_vector(h: f64, d: f64) -> [f64; 3] {
    let cos_d = libm::cos(d);
    [cos_d * libm::cos(h), cos_d * libm::sin(h), libm::sin(d)]
}

fn place_of([x, y, z]: [f64; 3]) -> Place {
    (libm::atan2(y, x), libm::atan2(z, libm::hypot(x, y)))
}

// `place` minus `origin` as east and north offsets (radians) at `origin`.
fn offset(place: Place, origin: Place) -> [f64; 2] {
    [
        wrap_difference(place.0 - origin.0) * libm::cos(origin.1),
        place.1 - origin.1,
    ]
}

// Solves a x = b by LU decomposition with partial pivoting. None when the
// matrix is singular or the solution is not finite.
fn solve_2x2(a: [[f64; 2]; 2], b: [f64; 2]) -> Option<[f64; 2]> {
    let (top, bottom, b_top, b_bottom) = if libm::fabs(a[1][0]) > libm::fabs(a[0][0]) {
        (a[1], a[0], b[1], b[0])
    } else {
        (a[0], a[1], b[0], b[1])
    };
    if top[0] == 0.0 {
        return None;
    }
    let l = bottom[0] * (1.0 / top[0]);
    let u = bottom[1] - l * top[1];
    let x1 = (b_bottom - l * b_top) / u;
    let x0 = (b_top - x1 * top[1]) / top[0];
    (x0.is_finite() && x1.is_finite()).then_some([x0, x1])
}

// The rigorous rotations IH ID CH NP MA ME; FLOP is not applied.
fn chain(h_mech: f64, d_mech: f64, params: &BasicParams) -> Place {
    let v = tube_vector(d_mech + params.id, params.ch);
    let v = rotate_x(v, -params.np);
    let v = rotate_z(v, h_mech + params.ih);
    let v = rotate_x(v, params.ma);
    place_of(rotate_y(v, -params.me))
}

// The place `angle` radians higher in elevation, at the same azimuth. A place
// raised past the zenith is the same direction at the opposite azimuth.
fn raise((h, d): Place, angle: f64, latitude: f64) -> Result<Place> {
    let (az, el) = hadec_to_azel(h, d, latitude)?;
    let raised = el + angle;
    let (az, el) = if raised > HALF_PI {
        (az + PI, PI - raised)
    } else if raised < -HALF_PI {
        (az + PI, -PI - raised)
    } else {
        (az, raised)
    };
    azel_to_hadec(az, el, latitude)
}

// Angle differences wrap into (-pi, pi]; in-range values keep the rounding of
// atan2(sin, cos).
pub(crate) fn wrap_difference(angle: f64) -> f64 {
    libm::atan2(libm::sin(angle), libm::cos(angle))
}

// Pointing vector after the declination-axis rotation, with collimation error CH.
fn tube_vector(big_d: f64, ch: f64) -> [f64; 3] {
    let cos_ch = libm::cos(ch);
    [
        cos_ch * libm::cos(big_d),
        libm::sin(ch),
        cos_ch * libm::sin(big_d),
    ]
}

// Active rotations of the vector by `angle` about each axis.
fn rotate_x([x, y, z]: [f64; 3], angle: f64) -> [f64; 3] {
    let (c, s) = (libm::cos(angle), libm::sin(angle));
    [x, y * c - z * s, y * s + z * c]
}

fn rotate_y([x, y, z]: [f64; 3], angle: f64) -> [f64; 3] {
    let (c, s) = (libm::cos(angle), libm::sin(angle));
    [x * c + z * s, y, z * c - x * s]
}

fn rotate_z([x, y, z]: [f64; 3], angle: f64) -> [f64; 3] {
    let (c, s) = (libm::cos(angle), libm::sin(angle));
    [x * c - y * s, x * s + y * c, z]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::Error;
    use crate::frames::ObservedPlace;
    use celestial_core::constants::{ARCSEC_TO_RAD, DEG_TO_RAD, PI};

    const LATITUDE: f64 = 0.680804459834877;

    // cgx-l observations 9 and 79 (beyond the pole): h_mech, d_mech, then
    // (h, d) for the cases zero, fitted 6-term, and IH, ID, CH, NP, MA, ME
    // each alone at 1000 arcsec.
    const CGXL_ROWS: [[f64; 18]; 2] = [
        [
            1.2238856453174192,
            1.1637138461345196,
            1.2238856453174192,
            1.1637138461345196,
            1.1284246441683146,
            1.1345464051477658,
            1.2287337821285145,
            1.1637138461345196,
            1.2238856453174192,
            1.1685619829456149,
            1.236130004237661,
            1.1636865902857525,
            1.2351293495701177,
            1.1636865902857525,
            1.2200180141073653,
            1.1682699810099444,
            1.2345039479632829,
            1.1653379807787616,
        ],
        [
            2.4067508681306524,
            1.9600575607439155,
            -0.7348417854591408,
            1.1815350928458779,
            -0.7770084375312434,
            1.210252273974631,
            -0.7299936486480455,
            1.1815350928458779,
            -0.7348417854591408,
            1.1766869560347826,
            -0.747616085729779,
            1.1815064433506306,
            -0.74666038991309,
            1.1815064433506306,
            -0.7435359350489268,
            1.1782689235608224,
            -0.7428420550787478,
            1.1851191047142284,
        ],
    ];

    fn star_at(h: f64, d: f64) -> VerticalAnchor {
        VerticalAnchor::ObservedStar(ObservedPlace::new(h, d).unwrap())
    }

    fn arcsec(value: f64) -> f64 {
        value * ARCSEC_TO_RAD
    }

    fn cases() -> [BasicParams; 8] {
        let one = arcsec(1000.0);
        let zero = BasicParams::default();
        [
            zero,
            BasicParams {
                ih: arcsec(-18808.906104025515),
                id: arcsec(-3443.4890028310992),
                ch: arcsec(-1385.126604857467),
                np: arcsec(-608.863754671785),
                ma: arcsec(-3063.291816215766),
                me: arcsec(471.3863831871174),
                ..zero
            },
            BasicParams { ih: one, ..zero },
            BasicParams { id: one, ..zero },
            BasicParams { ch: one, ..zero },
            BasicParams { np: one, ..zero },
            BasicParams { ma: one, ..zero },
            BasicParams { me: one, ..zero },
        ]
    }

    #[test]
    fn mount_to_sky_matches_cgxl_rows() {
        for row in CGXL_ROWS {
            for (k, params) in cases().iter().enumerate() {
                let sky =
                    mount_to_sky(row[0], row[1], params, LATITUDE, VerticalAnchor::FixedPoint)
                        .unwrap();
                assert_eq!(sky, (row[2 + 2 * k], row[3 + 2 * k]), "case {k}");
            }
        }
    }

    // cgx-l observations 37 and 148 (beyond the pole) with FLOP alone at
    // 1000 arcsec: h_mech, d_mech, the observed star h and d, then (h, d)
    // with the shift computed at the star.
    const CGXL_FLOP_AT_STAR_ROWS: [[f64; 6]; 2] = [
        [
            2.203302186004394,
            1.2884058547614738,
            2.070910003293396,
            1.2571675791320558,
            2.2168447617043148,
            1.285386598090984,
        ],
        [
            1.2064696664824428,
            1.7703301432943335,
            -2.0240444232569157,
            1.4005810666663203,
            -1.9558452835213962,
            1.3687281948533516,
        ],
    ];

    // cgx-l observations 132 (beyond the pole) and 8 with FLOP alone at 1000
    // arcsec: h_mech, d_mech, then (h, d) with the shift computed at the
    // result.
    const CGXL_FLOP_FIXED_POINT_ROWS: [[f64; 4]; 2] = [
        [
            3.103652388149527,
            2.8824003707533574,
            -0.03830000331508124,
            0.2543566478113808,
        ],
        [
            1.0727323362907182,
            1.2304342830834851,
            1.0869981901701955,
            1.2313750692102416,
        ],
    ];

    fn flop_1000() -> BasicParams {
        BasicParams {
            flop: arcsec(1000.0),
            ..BasicParams::default()
        }
    }

    fn separation(a: Place, b: Place) -> f64 {
        let [east, north] = offset(a, b);
        libm::hypot(east, north)
    }

    #[test]
    fn flop_matches_cgxl_rows_at_the_star_and_at_the_fixed_point() {
        for row in CGXL_FLOP_AT_STAR_ROWS {
            let star = star_at(row[2], row[3]);
            let at_star = mount_to_sky(row[0], row[1], &flop_1000(), LATITUDE, star);
            assert_eq!(at_star.unwrap(), (row[4], row[5]));
        }
        for row in CGXL_FLOP_FIXED_POINT_ROWS {
            let fixed_point = mount_to_sky(
                row[0],
                row[1],
                &flop_1000(),
                LATITUDE,
                VerticalAnchor::FixedPoint,
            );
            assert_eq!(fixed_point.unwrap(), (row[2], row[3]));
        }
    }

    #[test]
    fn invert_chain_round_trips_through_the_geometry() {
        let fitted = cases()[1];
        for row in CGXL_ROWS {
            let sky = (row[4], row[5]);
            let mech = invert_chain(sky, &fitted, (row[0] + 0.01, row[1] - 0.01)).unwrap();
            assert!(separation(chain(mech.0, mech.1, &fitted), sky) < CHAIN_TOLERANCE);
        }
    }

    #[test]
    fn vertical_shift_lowers_the_pointing_by_flop() {
        let params = BasicParams {
            flop: arcsec(1000.0),
            ..cases()[1]
        };
        let (h_mech, d_mech) = (0.4, 0.9);
        let star = chain(h_mech, d_mech, &params);
        let lowered =
            mount_to_sky(h_mech, d_mech, &params, LATITUDE, star_at(star.0, star.1)).unwrap();
        let (_, el_before) = hadec_to_azel(star.0, star.1, LATITUDE).unwrap();
        let (_, el_after) = hadec_to_azel(lowered.0, lowered.1, LATITUDE).unwrap();
        assert!(el_after < el_before);
        let fixed = mount_to_sky(
            h_mech,
            d_mech,
            &params,
            LATITUDE,
            VerticalAnchor::FixedPoint,
        )
        .unwrap();
        let again =
            mount_to_sky(h_mech, d_mech, &params, LATITUDE, star_at(fixed.0, fixed.1)).unwrap();
        assert!(separation(again, fixed) < CHAIN_TOLERANCE);
    }

    // Each basic parameter's increment of 1000 arcsec moving the working
    // place: h_mech and d_mech (the second row past the pole), then the sky h
    // and d reached.
    const STEP_ROWS: [(BasicParam, [[f64; 4]; 2]); 7] = [
        (
            BasicParam::Ih,
            [
                [0.7, 0.9, 0.7048481368110953, 0.9000000000000001],
                [2.4, 2.1, -0.736744516778698, 1.041592653589793],
            ],
        ),
        (
            BasicParam::Id,
            [
                [1.3, 1.3, 1.3, 1.3048481368110953],
                [2.4, 2.1, -0.7415926535897933, 1.036744516778698],
            ],
        ),
        (
            BasicParam::Ch,
            [
                [0.7, 0.9, 0.7077992257867187, 0.8999851905165502],
                [2.4, 2.1, -0.7511956310561256, 1.0415725594896956],
            ],
        ),
        (
            BasicParam::Np,
            [
                [0.7, 0.9, 0.7061093728024278, 0.8999909128458037],
                [2.9, 2.5, -0.24521431421634915, 0.6415895091710954],
            ],
        ),
        (
            BasicParam::Ma,
            [
                [0.7, 0.9, 0.6953030111570957, 0.9031145506934254],
                [0.1, -2.2, -3.048225316368825, -0.9420606627964012],
            ],
        ),
        (
            BasicParam::Me,
            [
                [0.7, 0.9, 0.703960082232421, 0.903701878403865],
                [0.1, -2.2, -3.040922098514335, -0.9464164077291014],
            ],
        ),
        (
            BasicParam::Flop,
            [
                [0.3, 0.5, 0.30419061597702035, 0.4968446331933076],
                [2.9, 2.5, -0.24740895039944286, 0.6402621713785386],
            ],
        ),
    ];

    #[test]
    fn step_place_matches_reference_values_for_each_parameter() {
        for (param, rows) in STEP_ROWS {
            for [h_mech, d_mech, h, d] in rows {
                let place = step_place(param, arcsec(1000.0), h_mech, d_mech, LATITUDE);
                assert_eq!(place.unwrap(), (h, d), "{param:?} at {h_mech}");
            }
        }
    }

    #[test]
    fn step_place_rejects_non_finite_input() {
        for param in [BasicParam::Ih, BasicParam::Ch, BasicParam::Flop] {
            for (increment, h_mech, d_mech) in [
                (f64::NAN, 0.7, 0.9),
                (1e-3, f64::INFINITY, 0.9),
                (1e-3, 0.7, f64::NAN),
            ] {
                assert!(matches!(
                    step_place(param, increment, h_mech, d_mech, LATITUDE),
                    Err(Error::NotFinite { .. })
                ));
            }
        }
        assert!(step_place(BasicParam::Flop, 1e-3, 0.7, 0.9, f64::NAN).is_err());
    }

    #[test]
    fn raise_past_the_zenith_folds_over() {
        let (h, d) = (0.0, LATITUDE - arcsec(100.0));
        let raised = raise((h, d), arcsec(300.0), LATITUDE).unwrap();
        assert_eq!(raised.0, 0.0);
        assert!(raised.1 > LATITUDE);
    }

    #[test]
    fn rejects_non_finite_input() {
        let zero = BasicParams::default();
        assert!(matches!(
            mount_to_sky(f64::NAN, 0.2, &zero, LATITUDE, VerticalAnchor::FixedPoint),
            Err(Error::NotFinite { .. })
        ));
        assert!(mount_to_sky(
            0.5,
            f64::INFINITY,
            &zero,
            LATITUDE,
            VerticalAnchor::FixedPoint
        )
        .is_err());
        let bad = BasicParams {
            me: f64::NAN,
            ..zero
        };
        assert!(mount_to_sky(0.5, 0.2, &bad, LATITUDE, VerticalAnchor::FixedPoint).is_err());
        let bad = BasicParams {
            flop: f64::INFINITY,
            ..zero
        };
        assert!(mount_to_sky(0.5, 0.2, &bad, LATITUDE, VerticalAnchor::FixedPoint).is_err());
        let flop = flop_1000();
        assert!(mount_to_sky(0.5, 0.2, &flop, f64::NAN, VerticalAnchor::FixedPoint).is_err());
    }

    #[test]
    fn wrap_difference_wraps_into_half_open_range() {
        assert_eq!(wrap_difference(0.0), 0.0);
        assert_eq!(wrap_difference(-1e-6), -1e-6);
        assert_eq!(wrap_difference(2.0 * PI - 1e-6), -1.0000000003847073e-6);
    }

    // With no place given, the result is the place where computing the shift
    // gives the result again. Here 1000 arcsec at 0.5 degrees from the pole,
    // which the reading checks allow.
    #[test]
    fn result_with_no_place_is_the_fixed_point_near_the_pole() {
        let (h_mech, d_mech) = (0.5, 89.5 * DEG_TO_RAD);
        let fixed = mount_to_sky(
            h_mech,
            d_mech,
            &flop_1000(),
            LATITUDE,
            VerticalAnchor::FixedPoint,
        )
        .unwrap();
        let again = mount_to_sky(
            h_mech,
            d_mech,
            &flop_1000(),
            LATITUDE,
            star_at(fixed.0, fixed.1),
        )
        .unwrap();
        assert!(separation(again, fixed) < CHAIN_TOLERANCE);
    }
}
