use celestial_core::angle::wrap_pm_pi;
use celestial_core::constants::{ARCSEC_TO_RAD, PI};

use crate::astrometry::finite;
use crate::error::{Error, Result};
use crate::frames::{MountReading, ObservedPlace, PierSide, VerticalAnchor};
use crate::geometry::{mount_to_sky, step_place, BasicParams, Place};
use crate::model::ModelTerm;
use crate::svd::cramer_2x2;
use crate::terms::{Factor, Position, Term};

const INVERSE_MAX_ITERATIONS: usize = 20;
// Numerical noise in the inverse is near 1e-8 arcsec.
pub(crate) const INVERSE_TOLERANCE: f64 = 1e-6 * ARCSEC_TO_RAD;
const INVERSE_JACOBIAN_STEP: f64 = ARCSEC_TO_RAD;

// A model term parsed once for repeated evaluation.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ParsedTerm {
    pub(crate) term: Term,
    pub(crate) parallel: bool,
}

pub(crate) fn parse_terms(terms: &[ModelTerm]) -> Result<Vec<ParsedTerm>> {
    terms
        .iter()
        .map(|t| {
            Ok(ParsedTerm {
                term: t.name.parse()?,
                parallel: t.parallel,
            })
        })
        .collect()
}

// Coefficients in radians, in model order.
pub(crate) fn coefficients(terms: &[ModelTerm]) -> Result<Vec<f64>> {
    terms
        .iter()
        .map(|t| Ok(finite(&format!("coefficient of {}", t.name), t.value)? * ARCSEC_TO_RAD))
        .collect()
}

// Each term's increment (radians) to a basic parameter, in model order. A
// chained term is evaluated at a working place that starts at the mount
// reading and that every increment of every earlier term moves, in model
// order (see `step_place`). A parallel term uses the same place as the term
// before it, and its increment still moves the working place.
#[cfg(any(test, feature = "test-support"))]
pub(crate) fn increments(
    p: &Position,
    latitude: f64,
    terms: &[ParsedTerm],
    values: &[f64],
) -> Result<Vec<Factor>> {
    let mut state = ChainState::at(p);
    terms
        .iter()
        .zip(values)
        .enumerate()
        .map(|(index, (term, &value))| state.step(index, term, value, latitude))
        .collect()
}

pub(crate) fn basic_params(
    p: &Position,
    latitude: f64,
    terms: &[ParsedTerm],
    values: &[f64],
) -> Result<BasicParams> {
    params_from(ChainState::at(p), 0, latitude, terms, values)
}

// The chain of `increments` before one term: the working place, the place
// the term is evaluated at, and the basic parameters summed, in model order,
// over the terms before it.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ChainState {
    work: Position,
    here: Position,
    params: BasicParams,
}

impl ChainState {
    fn at(p: &Position) -> Self {
        Self {
            work: *p,
            here: *p,
            params: BasicParams::default(),
        }
    }

    // Moves the chain past the term at `index` with coefficient `value`
    // (radians), and returns the term's increment.
    fn step(
        &mut self,
        index: usize,
        term: &ParsedTerm,
        value: f64,
        latitude: f64,
    ) -> Result<Factor> {
        if index > 0 && !term.parallel {
            self.here = self.work;
        }
        let (param, factor) = term.term.factor(&self.here)?;
        let increment = value * factor;
        let work = &self.work;
        let (h_sky, d_sky) = step_place(param, increment, work.h_mech, work.d_mech, latitude)?;
        self.work = work.moved_to(h_sky, d_sky, latitude)?;
        self.params.add(param, increment);
        Ok((param, increment))
    }
}

// The basic parameters from `state`, the chain before the term at `start`,
// stepping through the terms from `start` on.
pub(crate) fn params_from(
    mut state: ChainState,
    start: usize,
    latitude: f64,
    terms: &[ParsedTerm],
    values: &[f64],
) -> Result<BasicParams> {
    for (index, (term, &value)) in terms.iter().zip(values).enumerate().skip(start) {
        state.step(index, term, value, latitude)?;
    }
    Ok(state.params)
}

// Replaces `states` with the chain state before each term at `p`, then the
// state after the last term. When a term's step fails, its state is the last
// one kept: `params_from` from that state repeats the step and returns its
// error.
pub(crate) fn chain_states(
    p: &Position,
    latitude: f64,
    terms: &[ParsedTerm],
    values: &[f64],
    states: &mut Vec<ChainState>,
) {
    states.clear();
    let mut state = ChainState::at(p);
    for (index, (term, &value)) in terms.iter().zip(values).enumerate() {
        states.push(state);
        if state.step(index, term, value, latitude).is_err() {
            return;
        }
    }
    states.push(state);
}

// The model's sky place, with the vertical shift computed where `anchor`
// says. At the fixed point it is computed at the result, so that
// `sky_to_mount`, which computes it at the target, inverts this.
pub(crate) fn model_sky(
    p: &Position,
    latitude: f64,
    terms: &[ParsedTerm],
    values: &[f64],
    anchor: VerticalAnchor,
) -> Result<Place> {
    let params = basic_params(p, latitude, terms, values)?;
    mount_to_sky(p.h_mech, p.d_mech, &params, latitude, anchor)
}

// The observed place the mount points at, from a mount reading, for parsed
// terms with coefficients `values` in radians.
pub(crate) fn sky_at(
    reading: MountReading,
    latitude: f64,
    terms: &[ParsedTerm],
    values: &[f64],
    anchor: VerticalAnchor,
) -> Result<ObservedPlace> {
    let p = Position::from_mechanical(reading.h(), reading.d(), latitude)?;
    let (h, d) = model_sky(&p, latitude, terms, values, anchor)?;
    ObservedPlace::new(h, d)
}

// The mount reading from `invert`, with both angles wrapped to [-pi, pi].
// `iterations` counts Newton steps.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct MountSolution {
    pub(crate) reading: MountReading,
    pub(crate) iterations: usize,
}

// The mount reading that points parsed terms with coefficients `values`
// (radians) at an observed place, on the pier side `side`. This inverts
// `sky_at` at the fixed point by Newton iteration; the vertical shift is
// computed at the target.
pub(crate) fn invert(
    target: ObservedPlace,
    side: PierSide,
    latitude: f64,
    terms: &[ParsedTerm],
    values: &[f64],
) -> Result<MountSolution> {
    let (h_sky, d_sky) = (target.h(), target.d());
    let anchor = VerticalAnchor::ObservedStar(target);
    let inverse = Inverse {
        latitude,
        terms,
        values,
    };
    let (mut h_mech, mut d_mech) = match side {
        PierSide::BeyondPole => (h_sky - PI, PI - d_sky),
        PierSide::Normal => (h_sky, d_sky),
    };
    for iteration in 1..=INVERSE_MAX_ITERATIONS {
        let (step_h, step_d) = inverse.newton_step(h_mech, d_mech, h_sky, d_sky, anchor)?;
        h_mech -= step_h;
        d_mech -= step_d;
        if libm::hypot(step_h, step_d) < INVERSE_TOLERANCE {
            return Ok(MountSolution {
                reading: MountReading::new(wrap_pm_pi(h_mech)?, wrap_pm_pi(d_mech)?)?,
                iterations: iteration,
            });
        }
    }
    Err(Error::InverseNoConvergence {
        iterations: INVERSE_MAX_ITERATIONS,
    })
}

struct Inverse<'a> {
    latitude: f64,
    terms: &'a [ParsedTerm],
    values: &'a [f64],
}

impl Inverse<'_> {
    // `anchor` holds the target, where the vertical shift is computed.
    fn sky(&self, h_mech: f64, d_mech: f64, anchor: VerticalAnchor) -> Result<Place> {
        let p = Position::from_mechanical(h_mech, d_mech, self.latitude)?;
        model_sky(&p, self.latitude, self.terms, self.values, anchor)
    }

    // Solves the 2x2 linear system for the change in mechanical readings.
    fn newton_step(
        &self,
        h_mech: f64,
        d_mech: f64,
        h_target: f64,
        d_target: f64,
        anchor: VerticalAnchor,
    ) -> Result<(f64, f64)> {
        let step = INVERSE_JACOBIAN_STEP;
        let (h, d) = self.sky(h_mech, d_mech, anchor)?;
        let (h1, d1) = self.sky(h_mech + step, d_mech, anchor)?;
        let (h2, d2) = self.sky(h_mech, d_mech + step, anchor)?;
        let err_h = wrap_pm_pi(h - h_target)?;
        let err_d = d - d_target;
        let a = wrap_pm_pi(h1 - h)? / step;
        let c = (d1 - d) / step;
        let b = wrap_pm_pi(h2 - h)? / step;
        let e = (d2 - d) / step;
        cramer_2x2([[a, b], [c, e]], (err_h, err_d))
            .ok_or(Error::SingularInverse { h_mech, d_mech })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Each term's increment in radians to a basic parameter at the term's
    // chained position, using the coefficients in `terms`.
    fn term_increments(p: &Position, latitude: f64, terms: &[ModelTerm]) -> Result<Vec<Factor>> {
        increments(p, latitude, &parse_terms(terms)?, &coefficients(terms)?)
    }
    use crate::geometry::BasicParam;
    use crate::model::Model;

    const LATITUDE: f64 = 0.680804459834877;

    // The model's sky place for a mount reading, with the vertical shift at
    // `star` when given.
    fn sky_of(
        h_mech: f64,
        d_mech: f64,
        terms: &[ModelTerm],
        star: Option<(f64, f64)>,
    ) -> Result<(f64, f64)> {
        let reading = MountReading::new(h_mech, d_mech)?;
        let anchor = match star {
            Some((h, d)) => VerticalAnchor::ObservedStar(ObservedPlace::new(h, d)?),
            None => VerticalAnchor::FixedPoint,
        };
        let sky = Model::new(terms.to_vec())?.mount_to_sky(reading, anchor, LATITUDE)?;
        Ok((sky.h(), sky.d()))
    }

    // The mount reading and Newton step count that point the model at (h, d),
    // on the pier side of the mechanical declination `d_mech`.
    fn mount_of(h: f64, d: f64, terms: &[ModelTerm], d_mech: f64) -> Result<([f64; 2], usize)> {
        let side = MountReading::new(0.0, d_mech)?.pier_side();
        let model = Model::new(terms.to_vec())?;
        let target = ObservedPlace::new(h, d)?;
        let solution = invert(target, side, LATITUDE, model.parsed(), model.values())?;
        let reading = solution.reading;
        Ok(([reading.h(), reading.d()], solution.iterations))
    }

    fn term(name: &str, value: f64, fixed: bool, parallel: bool) -> ModelTerm {
        ModelTerm {
            name: name.into(),
            value,
            fixed,
            parallel,
            sigma: None,
        }
    }

    // The cgx-l 6-term fit.
    fn six_term() -> Vec<ModelTerm> {
        [
            ("IH", -18808.906104025515),
            ("ID", -3443.4890028310992),
            ("NP", -608.863754671785),
            ("CH", -1385.126604857467),
            ("ME", 471.3863831871174),
            ("MA", -3063.291816215766),
        ]
        .iter()
        .map(|&(name, value)| term(name, value, false, false))
        .collect()
    }

    // outmods/cgxl-automodel.dat.
    fn automodel() -> Vec<ModelTerm> {
        vec![
            term("IH", -18801.2871, false, false),
            term("ID", -3400.97, false, false),
            term("HDCD6", -77.0437, false, false),
            term("HDSH", -3110.7942, false, true),
            term("HDCH", 606.6938, false, true),
            term("HDCH3CD8", 125.9283, false, true),
            term("HDCH7", -40.3376, false, true),
            term("NP", 0.0, true, false),
            term("HPCH", 3043.6211, false, false),
            term("CH", -388.8332, false, false),
            term("DAF", 1486.0239, false, false),
            term("ME", -178.7286, false, false),
            term("MA", 0.0, true, false),
        ]
    }

    // Automodel increments in arcsec at cgx-l observations 120 (beyond the
    // pole) and 8, from their mechanical h and d.
    type Increments = [(BasicParam, f64); 13];

    const INCREMENT_ROWS: [(f64, f64, Increments); 2] = [
        (
            2.738613538963591,
            -2.979079025550682,
            [
                (BasicParam::Ih, -18801.2871),
                (BasicParam::Id, -3400.9700000000003),
                (BasicParam::Id, -49.31664004531492),
                (BasicParam::Id, -1475.344502049851),
                (BasicParam::Id, -534.1219972893056),
                (BasicParam::Id, -4.356198307874363),
                (BasicParam::Id, -38.323751812459115),
                (BasicParam::Np, 0.0),
                (BasicParam::Np, -2679.547707466061),
                (BasicParam::Ch, -388.8332),
                (BasicParam::Ch, -880.6538654506976),
                (BasicParam::Me, -178.7286),
                (BasicParam::Ma, 0.0),
            ],
        ),
        (
            1.0727323362907182,
            1.2304342830834851,
            [
                (BasicParam::Ih, -18801.2871),
                (BasicParam::Id, -3400.9700000000003),
                (BasicParam::Id, -41.59510510123688),
                (BasicParam::Id, -2586.2429171429553),
                (BasicParam::Id, 337.1450420392593),
                (BasicParam::Id, 118.45237268661869),
                (BasicParam::Id, -33.56559766789907),
                (BasicParam::Np, 0.0),
                (BasicParam::Np, 1691.3668208098986),
                (BasicParam::Ch, -388.8332),
                (BasicParam::Ch, -1097.8952398367014),
                (BasicParam::Me, -178.7286),
                (BasicParam::Ma, 0.0),
            ],
        ),
    ];

    #[test]
    fn term_increments_match_cgxl_automodel_rows() {
        for (h_mech, d_mech, expected) in INCREMENT_ROWS {
            let p = Position::from_mechanical(h_mech, d_mech, LATITUDE).unwrap();
            let increments: Vec<(BasicParam, f64)> = term_increments(&p, LATITUDE, &automodel())
                .unwrap()
                .into_iter()
                .map(|(param, value)| (param, value / ARCSEC_TO_RAD))
                .collect();
            assert_eq!(increments, expected);
        }
    }

    // h_mech, d_mech, model sky h and d, sky_to_mount h and d, iterations.
    // cgx-l observations 1 (beyond the pole) and 31, and synthetic reading S6.
    const SIX_TERM_ROWS: [([f64; 6], usize); 3] = [
        (
            [
                1.806986447574097,
                1.9082580114441647,
                -1.3945699400144573,
                1.2649074069928548,
                1.806986447574097,
                1.9082580114441647,
            ],
            4,
        ),
        (
            [
                1.6250612385054835,
                0.8095070072204842,
                1.5242879370408564,
                0.7780324253222277,
                1.6250612385054835,
                0.8095070072204842,
            ],
            4,
        ),
        (
            [
                1.4485333732725627,
                2.0943951023931957,
                -1.7745961398879615,
                1.0779090806083869,
                1.4485333732725625,
                2.0943951023931957,
            ],
            4,
        ),
    ];

    #[test]
    fn six_term_model_matches_cgxl_rows_both_ways() {
        let terms = six_term();
        for (row, iterations) in SIX_TERM_ROWS {
            let sky = sky_of(row[0], row[1], &terms, None).unwrap();
            assert_eq!(sky, (row[2], row[3]));
            let mount = mount_of(row[2], row[3], &terms, row[1]).unwrap();
            assert_eq!(mount, ([row[4], row[5]], iterations));
        }
    }

    #[test]
    fn automodel_matches_cgxl_observation_31() {
        let terms = automodel();
        let sky = sky_of(1.6250612385054835, 0.8095070072204842, &terms, None);
        assert_eq!(sky.unwrap(), (1.526260373771136, 0.7779735742719643));
        let mount = mount_of(1.526260373771136, 0.7779735742719643, &terms, 0.0);
        assert_eq!(
            mount.unwrap(),
            ([1.6250612385054835, 0.8095070072204842], 4)
        );
    }

    // The cgx-l TF fit (cgxl__cgxl-tf).
    fn tf_model() -> Vec<ModelTerm> {
        let mut terms = six_term();
        let values = [
            -18804.828255974706,
            -3439.3954550871013,
            -705.2002516402767,
            -1443.5687473562007,
            527.5565320968094,
            -3073.4519112648104,
        ];
        for (t, value) in terms.iter_mut().zip(values) {
            t.value = value;
        }
        terms.push(term("TF", 164.30944115380072, false, false));
        terms
    }

    // cgx-l observations 13 and 109 (beyond the pole) under the TF model:
    // h_mech, d_mech, model sky h and d with the shift computed at the result,
    // then sky_to_mount h and d of that sky place. Values from the reference
    // implementation, one star at a time.
    const TF_ROWS: [[f64; 6]; 2] = [
        [
            0.3975088673235758,
            1.0627211301253472,
            0.3126621635850415,
            1.0442525817424217,
            0.3975088673235761,
            1.0627211301253472,
        ],
        [
            2.111999562242978,
            2.798523521790213,
            -1.1109535889137903,
            0.3738293749690049,
            2.1119995622429784,
            2.798523521790213,
        ],
    ];

    // cgx-l observations 29 and 101 (beyond the pole) under the TF model:
    // h_mech, d_mech, observed star h and d, model sky h and d with the shift
    // at the star, then TF's FLOP increment in arcsec at the working place.
    const TF_AT_STAR_ROWS: [[f64; 7]; 2] = [
        [
            1.3211337186313434,
            0.861353879183648,
            1.224659061341388,
            0.830630994619067,
            1.2247832350522383,
            0.8313138239354226,
            125.82728577505247,
        ],
        [
            2.1370105813007796,
            2.0865152801900178,
            -1.0661712542998902,
            1.0859200679243306,
            -1.0668840428128403,
            1.0859780445952307,
            111.92167870458371,
        ],
    ];

    #[test]
    fn tf_model_matches_cgxl_rows_at_the_star_and_both_ways() {
        let terms = tf_model();
        for row in TF_ROWS {
            let sky = sky_of(row[0], row[1], &terms, None).unwrap();
            assert_eq!(sky, (row[2], row[3]));
            let mount = mount_of(row[2], row[3], &terms, row[1]).unwrap();
            assert_eq!(mount, ([row[4], row[5]], 4));
        }
        for row in TF_AT_STAR_ROWS {
            let star = Some((row[2], row[3]));
            let at_star = sky_of(row[0], row[1], &terms, star).unwrap();
            assert_eq!(at_star, (row[4], row[5]));
            let p = Position::from_mechanical(row[0], row[1], LATITUDE).unwrap();
            let increments = term_increments(&p, LATITUDE, &terms).unwrap();
            let (param, tf) = increments[6];
            assert_eq!((param, tf / ARCSEC_TO_RAD), (BasicParam::Flop, row[6]));
        }
    }

    // MA = ME = 3600 arcsec and HDSD 5000 arcsec after them, with ME listed
    // first or MA listed first. The working place HDSD is evaluated at takes
    // the MA and ME rotations in the listed order. Rows: cgx-l observations 8
    // and 98 (beyond the pole), mechanical h and d, then the HDSD increment in
    // arcsec with ME first and with MA first.
    const ORDER_ROWS: [[f64; 4]; 2] = [
        [
            1.0727323362907182,
            1.2304342830834851,
            4725.628098486096,
            4725.626994861068,
        ],
        [
            2.241762137773852,
            2.3738455430609497,
            3514.179235574062,
            3514.192290831848,
        ],
    ];

    fn ma_me_hdsd(me_first: bool) -> Vec<ModelTerm> {
        let (fifth, sixth) = if me_first { ("ME", "MA") } else { ("MA", "ME") };
        [
            ("IH", -18866.0),
            ("ID", -3443.0),
            ("NP", -615.0),
            ("CH", -1378.0),
            (fifth, 3600.0),
            (sixth, 3600.0),
            ("HDSD", 5000.0),
        ]
        .iter()
        .map(|&(name, value)| term(name, value, true, false))
        .collect()
    }

    #[test]
    fn chained_place_follows_the_listed_order_of_ma_and_me() {
        for [h_mech, d_mech, me_first, ma_first] in ORDER_ROWS {
            let p = Position::from_mechanical(h_mech, d_mech, LATITUDE).unwrap();
            for (terms, expected) in [(ma_me_hdsd(true), me_first), (ma_me_hdsd(false), ma_first)] {
                let increments = term_increments(&p, LATITUDE, &terms).unwrap();
                let (param, hdsd) = increments[6];
                assert_eq!((param, hdsd / ARCSEC_TO_RAD), (BasicParam::Id, expected));
            }
        }
    }

    // The chain-flop-hdsd model: FLOP before HDSD, so HDSD is evaluated at
    // the working place lowered by FLOP.
    fn chain_flop_hdsd() -> Vec<ModelTerm> {
        let mut terms = ma_me_hdsd(true);
        terms.insert(6, term("FLOP", 1000.0, true, false));
        terms
    }

    // cgx-l observations 8 and 78 (beyond the pole): mechanical h and d, then
    // the HDSD increment in arcsec under chain-flop-hdsd.
    const CHAIN_FLOP_HDSD_ROWS: [[f64; 3]; 2] = [
        [1.0727323362907182, 1.2304342830834851, 4728.065497741276],
        [2.3767107700996917, 1.8377708145998184, 4844.231807433878],
    ];

    #[test]
    fn chained_term_after_flop_matches_cgxl_chain_flop_hdsd_rows() {
        for [h_mech, d_mech, expected] in CHAIN_FLOP_HDSD_ROWS {
            let p = Position::from_mechanical(h_mech, d_mech, LATITUDE).unwrap();
            let increments = term_increments(&p, LATITUDE, &chain_flop_hdsd()).unwrap();
            let (param, hdsd) = increments[7];
            assert_eq!((param, hdsd / ARCSEC_TO_RAD), (BasicParam::Id, expected));
        }
    }

    // HDSH and HDCH form a parallel group after CH: both are evaluated at the
    // working place after CH, and both increments move the working place
    // before NP and HCES. Rows: cgx-l observations 9 and 120 (beyond the
    // pole), mechanical h and d, then the HDSH, HDCH and HCES increments in
    // arcsec.
    const PARALLEL_ROWS: [[f64; 5]; 2] = [
        [
            1.2238856453174192,
            1.1637138461345196,
            -2721.649485863259,
            252.39842123913996,
            1794.8136946497807,
        ],
        [
            2.738613538963591,
            -2.979079025550682,
            -1412.5276645003216,
            -529.3303542031675,
            930.266357942756,
        ],
    ];

    fn parallel_group() -> Vec<ModelTerm> {
        vec![
            term("IH", -18000.0, true, false),
            term("ID", -3400.0, true, false),
            term("CH", -1400.0, true, false),
            term("HDSH", -3000.0, true, true),
            term("HDCH", 600.0, true, true),
            term("NP", -600.0, true, false),
            term("HCES", 2000.0, true, false),
        ]
    }

    #[test]
    fn parallel_group_matches_reference_rows() {
        for [h_mech, d_mech, hdsh, hdch, hces] in PARALLEL_ROWS {
            let p = Position::from_mechanical(h_mech, d_mech, LATITUDE).unwrap();
            let increments: Vec<(BasicParam, f64)> =
                term_increments(&p, LATITUDE, &parallel_group())
                    .unwrap()
                    .into_iter()
                    .map(|(param, value)| (param, value / ARCSEC_TO_RAD))
                    .collect();
            assert_eq!(
                [increments[3], increments[4], increments[6]],
                [
                    (BasicParam::Id, hdsh),
                    (BasicParam::Id, hdch),
                    (BasicParam::Ih, hces)
                ]
            );
        }
    }

    #[test]
    fn rejects_unsupported_terms_and_non_finite_input() {
        let mut terms = six_term();
        terms.push(term("TX20", 1.0, false, false));
        assert!(matches!(
            sky_of(0.5, 0.5, &terms, None),
            Err(Error::UnsupportedTerm(name)) if name == "TX20"
        ));
        let mut terms = six_term();
        terms[2].value = f64::NAN;
        assert!(matches!(
            sky_of(0.5, 0.5, &terms, None),
            Err(Error::NotFinite { .. })
        ));
        let terms = six_term();
        assert!(mount_of(f64::NAN, 0.5, &terms, 0.0).is_err());
        assert!(mount_of(0.5, f64::INFINITY, &terms, 0.0).is_err());
        let reading = MountReading::new(0.5, 0.5).unwrap();
        let fixed_point = VerticalAnchor::FixedPoint;
        let model = Model::new(terms).unwrap();
        assert!(model.mount_to_sky(reading, fixed_point, f64::NAN).is_err());
        let terms = tf_model();
        assert!(matches!(
            sky_of(0.5, 0.5, &terms, Some((f64::NAN, 0.5))),
            Err(Error::NotFinite { .. })
        ));
    }

    #[test]
    fn empty_model_is_the_identity_on_the_sky_frame() {
        let sky = sky_of(0.5, 0.25, &[], None).unwrap();
        let direct = mount_to_sky(
            0.5,
            0.25,
            &BasicParams::default(),
            LATITUDE,
            VerticalAnchor::FixedPoint,
        );
        let direct = direct.unwrap();
        assert_eq!(sky, direct);
    }
}
