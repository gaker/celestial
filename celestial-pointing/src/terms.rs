use std::str::FromStr;

use celestial_core::angle::wrap_pm_pi;
use celestial_core::constants::{HALF_PI, PI};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::astrometry::{finite, hadec_to_azel};
use crate::error::{Error, Result};
use crate::geometry::BasicParam;

// Coordinates in radians at which terms are evaluated. `h_mech` and `d_mech`
// are mechanical: `d_mech` exceeds 90 degrees in magnitude beyond the pole,
// and up to 270 degrees maps back onto a sky declination.
// `h_sky` and `d_sky` are the same pointing in conventional ranges.
// Both hour angles are in [-pi, pi), so half-angle (`%`) harmonics take one
// branch everywhere. `horizon` is the place's azimuth and zenith distance
// when already computed; see `Position::horizon`.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) struct Position {
    pub(crate) h_mech: f64,
    pub(crate) d_mech: f64,
    pub(crate) h_sky: f64,
    pub(crate) d_sky: f64,
    pub(crate) latitude: f64,
    horizon: Option<Horizon>,
}

// `az` is an azimuth north through east, in [0, 2pi), and `zd` a zenith
// distance, both in radians.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) struct Horizon {
    pub(crate) az: f64,
    pub(crate) zd: f64,
}

impl Position {
    // The pier side comes from the mechanical declination, never from the
    // hour angle. The horizon place is computed here, which rejects a
    // latitude outside [-90, +90] degrees.
    pub(crate) fn from_mechanical(h_mech: f64, d_mech: f64, latitude: f64) -> Result<Self> {
        check_mechanical_declination(d_mech)?;
        let h_mech = wrap_hour_angle(h_mech)?;
        let (h_sky, d_sky) = if beyond_pole(d_mech) {
            (
                wrap_hour_angle(h_mech + PI)?,
                libm::copysign(PI, d_mech) - d_mech,
            )
        } else {
            (h_mech, d_mech)
        };
        let horizon = horizon_at(h_sky, d_sky, latitude)?;
        Ok(Self {
            h_mech,
            d_mech,
            h_sky,
            d_sky,
            latitude,
            horizon: Some(horizon),
        })
    }

    // The same observation at a new sky place, keeping its pier side. Chained
    // terms are evaluated here: at the place produced by the terms before
    // them, expressed in the mechanical frame of the original reading. The
    // horizon place is left to `horizon`, since most terms do not read it.
    pub(crate) fn moved_to(&self, h_sky: f64, d_sky: f64, latitude: f64) -> Result<Self> {
        let h_sky = wrap_hour_angle(h_sky)?;
        let (h_mech, d_mech) = if self.beyond_pole() {
            (
                wrap_hour_angle(h_sky + PI)?,
                libm::copysign(PI, self.d_mech) - d_sky,
            )
        } else {
            (h_sky, d_sky)
        };
        Ok(Self {
            h_mech,
            d_mech,
            h_sky,
            d_sky,
            latitude,
            horizon: None,
        })
    }

    pub(crate) fn beyond_pole(&self) -> bool {
        beyond_pole(self.d_mech)
    }

    // The azimuth and zenith distance of the sky place.
    pub(crate) fn horizon(&self) -> Result<Horizon> {
        match self.horizon {
            Some(horizon) => Ok(horizon),
            None => horizon_at(self.h_sky, self.d_sky, self.latitude),
        }
    }
}

fn horizon_at(h_sky: f64, d_sky: f64, latitude: f64) -> Result<Horizon> {
    let (az, el) = hadec_to_azel(h_sky, d_sky, latitude)?;
    Ok(Horizon {
        az,
        zd: HALF_PI - el,
    })
}

fn check_mechanical_declination(d_mech: f64) -> Result<()> {
    finite("mechanical declination", d_mech)?;
    if libm::fabs(d_mech) > PI + HALF_PI {
        return Err(Error::MechanicalDeclination(d_mech));
    }
    Ok(())
}

// Wraps an hour angle into [-pi, pi). `wrap_pm_pi` returns +pi for -pi.
fn wrap_hour_angle(h: f64) -> Result<f64> {
    let wrapped = wrap_pm_pi(h)?;
    Ok(if wrapped == PI { -PI } else { wrapped })
}

fn beyond_pole(d_mech: f64) -> bool {
    libm::fabs(d_mech) > HALF_PI
}

// The basic parameter a term adjusts, and the factor its coefficient is
// multiplied by at a position.
pub(crate) type Factor = (BasicParam, f64);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) enum NamedTerm {
    Ih,
    Id,
    Ch,
    Np,
    Ma,
    Me,
    Flop,
    Tf,
    Tx,
    Tx10,
    Fo,
    Hces,
    Hcec,
    Dces,
    Dcec,
    X2hc,
    Dnp,
    Daf,
}

// TX10 is TX with tan Z capped at tan(80 degrees) to three decimals. The
// zenith distance is the working place's, as for TX.
const TX10_TAN_LIMIT: f64 = 5.671;

pub(crate) const NAMED_TERMS: [(&str, NamedTerm); 18] = [
    ("IH", NamedTerm::Ih),
    ("ID", NamedTerm::Id),
    ("CH", NamedTerm::Ch),
    ("NP", NamedTerm::Np),
    ("MA", NamedTerm::Ma),
    ("ME", NamedTerm::Me),
    ("FLOP", NamedTerm::Flop),
    ("TF", NamedTerm::Tf),
    ("TX", NamedTerm::Tx),
    ("TX10", NamedTerm::Tx10),
    ("FO", NamedTerm::Fo),
    ("HCES", NamedTerm::Hces),
    ("HCEC", NamedTerm::Hcec),
    ("DCES", NamedTerm::Dces),
    ("DCEC", NamedTerm::Dcec),
    ("X2HC", NamedTerm::X2hc),
    ("DNP", NamedTerm::Dnp),
    ("DAF", NamedTerm::Daf),
];

impl NamedTerm {
    fn factor(self, p: &Position) -> Result<Factor> {
        let factor = match self {
            NamedTerm::Ih => (BasicParam::Ih, 1.0),
            NamedTerm::Id => (BasicParam::Id, 1.0),
            NamedTerm::Ch => (BasicParam::Ch, 1.0),
            NamedTerm::Np => (BasicParam::Np, 1.0),
            NamedTerm::Ma => (BasicParam::Ma, 1.0),
            NamedTerm::Me => (BasicParam::Me, 1.0),
            NamedTerm::Flop => (BasicParam::Flop, 1.0),
            NamedTerm::Tf => (BasicParam::Flop, libm::sin(p.horizon()?.zd)),
            NamedTerm::Tx => (BasicParam::Flop, libm::tan(p.horizon()?.zd)),
            NamedTerm::Tx10 => (
                BasicParam::Flop,
                libm::tan(p.horizon()?.zd.min(libm::atan(TX10_TAN_LIMIT))),
            ),
            NamedTerm::Fo => (BasicParam::Id, libm::cos(p.h_mech)),
            NamedTerm::Hces => (BasicParam::Ih, libm::sin(p.h_mech)),
            NamedTerm::Hcec => (BasicParam::Ih, libm::cos(p.h_mech)),
            NamedTerm::Dces => (BasicParam::Id, libm::sin(p.d_mech)),
            NamedTerm::Dcec => (BasicParam::Id, libm::cos(p.d_mech)),
            NamedTerm::X2hc => (BasicParam::Ch, libm::cos(2.0 * p.h_mech)),
            NamedTerm::Dnp => (BasicParam::Np, libm::sin(p.h_mech)),
            // dh = -DAF (sin phi tan d + cos phi cos h) is dX = -DAF cos Z, an
            // east-west shift, so DAF adjusts the collimation.
            NamedTerm::Daf => (BasicParam::Ch, -libm::cos(p.horizon()?.zd)),
        };
        Ok(factor)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) enum HarmonicFunction {
    Sin,
    Cos,
}

// The input angle of a harmonic factor. The hour angle and declination are
// mechanical. The azimuth runs from south (0) through east (90 degrees). The
// parallactic angle takes the mechanical hour angle and declination, so beyond
// the pole it is the sky parallactic angle plus 180 degrees.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) enum HarmonicAngle {
    HourAngle,
    Declination,
    Azimuth,
    ZenithDistance,
    Elevation,
    Parallactic,
}

// The letters of a harmonic factor's function and angle in a term name.
pub(crate) const FUNCTION_CODES: [(char, HarmonicFunction); 2] =
    [('S', HarmonicFunction::Sin), ('C', HarmonicFunction::Cos)];

pub(crate) const ANGLE_CODES: [(char, HarmonicAngle); 6] = [
    ('H', HarmonicAngle::HourAngle),
    ('D', HarmonicAngle::Declination),
    ('A', HarmonicAngle::Azimuth),
    ('Z', HarmonicAngle::ZenithDistance),
    ('E', HarmonicAngle::Elevation),
    ('Q', HarmonicAngle::Parallactic),
];

fn lookup<T: Copy>(codes: &[(char, T)], code: char) -> Option<T> {
    codes
        .iter()
        .find(|(c, _)| *c == code)
        .map(|(_, value)| *value)
}

impl HarmonicAngle {
    fn at(self, p: &Position) -> Result<f64> {
        let angle = match self {
            Self::HourAngle => p.h_mech,
            Self::Declination => p.d_mech,
            Self::Azimuth => PI - p.horizon()?.az,
            Self::ZenithDistance => p.horizon()?.zd,
            Self::Elevation => HALF_PI - p.horizon()?.zd,
            Self::Parallactic => libm::atan2(
                libm::sin(p.h_mech),
                libm::tan(p.latitude) * libm::cos(p.d_mech)
                    - libm::sin(p.d_mech) * libm::cos(p.h_mech),
            ),
        };
        Ok(angle)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) struct HarmonicFactor {
    pub(crate) function: HarmonicFunction,
    pub(crate) angle: HarmonicAngle,
    pub(crate) multiple: HarmonicMultiple,
}

// The multiple of the angle: a whole number, or one half (`%` in the name).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) enum HarmonicMultiple {
    Whole(u32),
    Half,
}

impl HarmonicFactor {
    fn value(&self, p: &Position) -> Result<f64> {
        let angle = self.angle.at(p)?;
        let x = match self.multiple {
            HarmonicMultiple::Whole(n) => f64::from(n) * angle,
            HarmonicMultiple::Half => 0.5 * angle,
        };
        Ok(match self.function {
            HarmonicFunction::Sin => libm::sin(x),
            HarmonicFunction::Cos => libm::cos(x),
        })
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) struct Harmonic {
    pub(crate) result: BasicParam,
    pub(crate) factors: Vec<HarmonicFactor>,
}

// Result codes of equatorial generic terms and the parameter each adjusts.
pub(crate) const RESULT_CODES: [(char, BasicParam); 7] = [
    ('H', BasicParam::Ih),
    ('D', BasicParam::Id),
    ('X', BasicParam::Ch),
    ('P', BasicParam::Np),
    ('L', BasicParam::Ma),
    ('U', BasicParam::Me),
    ('Z', BasicParam::Flop),
];

impl Harmonic {
    // Parses H<result>(<S|C><H|D|A|Z|E|Q>[n|%])+, for example HDSH, HXCH2SD,
    // HDCH3CD8, HHSH% or HDSQ.
    pub(crate) fn parse(name: &str) -> Option<Self> {
        let mut chars = name.strip_prefix('H')?.chars().peekable();
        let result = lookup(&RESULT_CODES, chars.next()?)?;
        let mut factors = Vec::new();
        while let Some(function) = chars.next() {
            let function = lookup(&FUNCTION_CODES, function)?;
            let angle = lookup(&ANGLE_CODES, chars.next()?)?;
            let mut digits = String::new();
            while let Some(digit) = chars.next_if(char::is_ascii_digit) {
                digits.push(digit);
            }
            let multiple = if !digits.is_empty() {
                HarmonicMultiple::Whole(digits.parse().ok()?)
            } else if chars.next_if_eq(&'%').is_some() {
                HarmonicMultiple::Half
            } else {
                HarmonicMultiple::Whole(1)
            };
            factors.push(HarmonicFactor {
                function,
                angle,
                multiple,
            });
        }
        (!factors.is_empty()).then_some(Self { result, factors })
    }

    fn factor(&self, p: &Position) -> Result<Factor> {
        let mut value = 1.0;
        for factor in &self.factors {
            value *= factor.value(p)?;
        }
        Ok((self.result, value))
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) enum Term {
    Named(NamedTerm),
    Harmonic(Harmonic),
}

impl FromStr for Term {
    type Err = Error;

    fn from_str(name: &str) -> Result<Self> {
        let upper = name.to_uppercase();
        if let Some((_, term)) = NAMED_TERMS.iter().find(|(n, _)| *n == upper) {
            return Ok(Term::Named(*term));
        }
        Harmonic::parse(&upper)
            .map(Term::Harmonic)
            .ok_or_else(|| Error::UnsupportedTerm(name.to_string()))
    }
}

impl Term {
    pub(crate) fn factor(&self, p: &Position) -> Result<Factor> {
        match self {
            Term::Named(term) => term.factor(p),
            Term::Harmonic(harmonic) => harmonic.factor(p),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const LATITUDE: f64 = 0.680804459834877;

    fn harmonic(result: BasicParam, factors: &[(HarmonicFunction, HarmonicAngle, u32)]) -> Term {
        Term::Harmonic(Harmonic {
            result,
            factors: factors
                .iter()
                .map(|&(function, angle, multiple)| HarmonicFactor {
                    function,
                    angle,
                    multiple: HarmonicMultiple::Whole(multiple),
                })
                .collect(),
        })
    }

    #[test]
    fn parses_named_terms_in_any_case() {
        assert_eq!("ih".parse::<Term>().unwrap(), Term::Named(NamedTerm::Ih));
        assert_eq!("DAF".parse::<Term>().unwrap(), Term::Named(NamedTerm::Daf));
        assert_eq!(
            "dCeS".parse::<Term>().unwrap(),
            Term::Named(NamedTerm::Dces)
        );
        assert_eq!(
            "flop".parse::<Term>().unwrap(),
            Term::Named(NamedTerm::Flop)
        );
        assert_eq!("TF".parse::<Term>().unwrap(), Term::Named(NamedTerm::Tf));
        assert_eq!("tx".parse::<Term>().unwrap(), Term::Named(NamedTerm::Tx));
        assert_eq!(
            "tx10".parse::<Term>().unwrap(),
            Term::Named(NamedTerm::Tx10)
        );
    }

    #[test]
    fn parses_harmonics() {
        use HarmonicAngle::{Declination, HourAngle};
        use HarmonicFunction::{Cos, Sin};
        assert_eq!(
            "HDSH".parse::<Term>().unwrap(),
            harmonic(BasicParam::Id, &[(Sin, HourAngle, 1)])
        );
        assert_eq!(
            "hxch2sd".parse::<Term>().unwrap(),
            harmonic(
                BasicParam::Ch,
                &[(Cos, HourAngle, 2), (Sin, Declination, 1)]
            )
        );
        assert_eq!(
            "HDCH3CD8".parse::<Term>().unwrap(),
            harmonic(
                BasicParam::Id,
                &[(Cos, HourAngle, 3), (Cos, Declination, 8)]
            )
        );
        assert_eq!(
            "HPCH".parse::<Term>().unwrap(),
            harmonic(BasicParam::Np, &[(Cos, HourAngle, 1)])
        );
        assert_eq!(
            "HLSD".parse::<Term>().unwrap(),
            harmonic(BasicParam::Ma, &[(Sin, Declination, 1)])
        );
        assert_eq!(
            "HUCD12".parse::<Term>().unwrap(),
            harmonic(BasicParam::Me, &[(Cos, Declination, 12)])
        );
        assert_eq!(
            "HZSH".parse::<Term>().unwrap(),
            harmonic(BasicParam::Flop, &[(Sin, HourAngle, 1)])
        );
    }

    #[test]
    fn parses_half_angle_harmonics() {
        let half = |function, angle| HarmonicFactor {
            function,
            angle,
            multiple: HarmonicMultiple::Half,
        };
        assert_eq!(
            "hhsh%".parse::<Term>().unwrap(),
            Term::Harmonic(Harmonic {
                result: BasicParam::Ih,
                factors: vec![half(HarmonicFunction::Sin, HarmonicAngle::HourAngle)],
            })
        );
        assert_eq!(
            "HXSH%CD2".parse::<Term>().unwrap(),
            Term::Harmonic(Harmonic {
                result: BasicParam::Ch,
                factors: vec![
                    half(HarmonicFunction::Sin, HarmonicAngle::HourAngle),
                    HarmonicFactor {
                        function: HarmonicFunction::Cos,
                        angle: HarmonicAngle::Declination,
                        multiple: HarmonicMultiple::Whole(2),
                    },
                ],
            })
        );
    }

    // Mechanical h and d, then the HHSH%, HDCD% and HXSH%CD2 factors from the
    // reference implementation. The second reading is beyond the pole. An
    // hour angle of +pi or -pi is wrapped to -pi, so sin(h / 2) is -1.
    #[test]
    fn half_angle_harmonics_take_one_branch() {
        let rows = [
            (
                0.7,
                1.1,
                [
                    0.34289780745545134,
                    0.8525245220595057,
                    -0.20179574279194157,
                ],
            ),
            (
                2.9,
                2.6,
                [0.9927129910375885, 0.26749882862458735, 0.46510258611757205],
            ),
            (
                -3.0,
                -2.2,
                [-0.9974949866040544, 0.4535961214255773, 0.30656299702210904],
            ),
            (PI, 0.5, [-1.0, 0.9689124217106447, -0.5403023058681398]),
            (-PI, 0.5, [-1.0, 0.9689124217106447, -0.5403023058681398]),
        ];
        for (h_mech, d_mech, expected) in rows {
            let p = Position::from_mechanical(h_mech, d_mech, LATITUDE).unwrap();
            let factors = ["HHSH%", "HDCD%", "HXSH%CD2"]
                .map(|name| name.parse::<Term>().unwrap().factor(&p).unwrap());
            assert_eq!(
                factors,
                [
                    (BasicParam::Ih, expected[0]),
                    (BasicParam::Id, expected[1]),
                    (BasicParam::Ch, expected[2]),
                ]
            );
        }
    }

    // Mechanical h and d, then the FO, HCES, HCEC, DNP and X2HC factors from
    // the reference implementation. The second reading is beyond the pole;
    // these terms take its mechanical hour angle.
    #[test]
    fn hour_angle_terms_match_reference_factors() {
        let rows = [
            (
                0.7,
                1.1,
                [
                    0.7648421872844885,
                    0.644217687237691,
                    0.7648421872844885,
                    0.644217687237691,
                    0.16996714290024104,
                ],
            ),
            (
                2.9,
                2.6,
                [
                    -0.9709581651495905,
                    0.23924932921398243,
                    -0.9709581651495905,
                    0.23924932921398243,
                    0.8855195169413189,
                ],
            ),
        ];
        for (h_mech, d_mech, expected) in rows {
            let p = Position::from_mechanical(h_mech, d_mech, LATITUDE).unwrap();
            let factors = ["fo", "HCES", "hcec", "DNP", "X2HC"]
                .map(|name| name.parse::<Term>().unwrap().factor(&p).unwrap());
            assert_eq!(
                factors,
                [
                    (BasicParam::Id, expected[0]),
                    (BasicParam::Ih, expected[1]),
                    (BasicParam::Ih, expected[2]),
                    (BasicParam::Np, expected[3]),
                    (BasicParam::Ch, expected[4]),
                ]
            );
        }
    }

    #[test]
    fn parses_horizon_and_parallactic_harmonics() {
        use HarmonicAngle::{Azimuth, Elevation, Parallactic, ZenithDistance};
        use HarmonicFunction::{Cos, Sin};
        assert_eq!(
            "HDSA".parse::<Term>().unwrap(),
            harmonic(BasicParam::Id, &[(Sin, Azimuth, 1)])
        );
        assert_eq!(
            "hxcz2".parse::<Term>().unwrap(),
            harmonic(BasicParam::Ch, &[(Cos, ZenithDistance, 2)])
        );
        assert_eq!(
            "HZSE".parse::<Term>().unwrap(),
            harmonic(BasicParam::Flop, &[(Sin, Elevation, 1)])
        );
        assert_eq!(
            "HHCQ3".parse::<Term>().unwrap(),
            harmonic(BasicParam::Ih, &[(Cos, Parallactic, 3)])
        );
    }

    // Mechanical h and d, then the sin and cos factors of HD<S|C><A|Z|E|Q>
    // from the reference implementation. The other readings are beyond the
    // pole: A, Z and E take their sky place, Q their mechanical h and d.
    #[test]
    fn horizon_and_parallactic_harmonics_match_reference_factors() {
        let rows = [
            (
                0.7,
                1.1,
                [
                    [-0.5246463138417014, -0.8513202954072662],
                    [0.5569745494732302, 0.8305295607256206],
                    [0.8305295607256206, 0.5569745494732302],
                    [0.898784453786378, -0.43839081380877754],
                ],
            ),
            (
                0.4,
                1.9,
                [
                    [0.13518068355100393, -0.9908209640468268],
                    [0.9313082602231918, 0.36423196515414685],
                    [0.3642319651541468, 0.9313082602231918],
                    [0.32492356316998616, -0.9457402804665348],
                ],
            ),
            (
                -1.3,
                2.1,
                [
                    [-0.5412263327831028, -0.8408769569337442],
                    [0.8987895950327348, 0.4383802731201446],
                    [0.43838027312014455, 0.8987895950327348],
                    [-0.8330636164602698, -0.5531771966830669],
                ],
            ),
        ];
        for (h_mech, d_mech, expected) in rows {
            let p = Position::from_mechanical(h_mech, d_mech, LATITUDE).unwrap();
            for (code, [sin, cos]) in ['A', 'Z', 'E', 'Q'].into_iter().zip(expected) {
                let factor = |f: char| {
                    format!("HD{f}{code}")
                        .parse::<Term>()
                        .unwrap()
                        .factor(&p)
                        .unwrap()
                };
                assert_eq!(
                    [factor('S'), factor('C')],
                    [(BasicParam::Id, sin), (BasicParam::Id, cos)],
                    "{code} at ({h_mech}, {d_mech})"
                );
            }
        }
    }

    #[test]
    fn rejects_unsupported_and_malformed_names() {
        for name in [
            "",
            "TX20",
            "HDSH2%",
            "HDSH%%",
            "HDSH%2",
            "H",
            "HD",
            "HDS",
            "HDSX",
            "HQSH",
            "HSSH",
            "HACQ",
            "HESA",
            "HDSA%2",
            "HDSB",
            "HDSH2X",
            "HDSH99999999999",
            "PXH0",
        ] {
            assert!(
                matches!(name.parse::<Term>(), Err(Error::UnsupportedTerm(n)) if n == name),
                "{name:?}"
            );
        }
    }

    #[test]
    fn factors_route_to_their_parameter() {
        let p = Position::from_mechanical(0.7, 1.1, LATITUDE).unwrap();
        let factor = |name: &str| name.parse::<Term>().unwrap().factor(&p).unwrap();
        let zd = p.horizon().unwrap().zd;
        assert_eq!(factor("NP"), (BasicParam::Np, 1.0));
        assert_eq!(factor("DCES"), (BasicParam::Id, libm::sin(1.1)));
        assert_eq!(factor("DCEC"), (BasicParam::Id, libm::cos(1.1)));
        assert_eq!(factor("DAF"), (BasicParam::Ch, -libm::cos(zd)));
        assert_eq!(factor("FLOP"), (BasicParam::Flop, 1.0));
        assert_eq!(factor("TF"), (BasicParam::Flop, libm::sin(zd)));
        assert_eq!(factor("TX"), (BasicParam::Flop, libm::tan(zd)));
        assert_eq!(
            factor("HXCH2SD"),
            (BasicParam::Ch, libm::cos(2.0 * 0.7) * libm::sin(1.1))
        );
    }

    // Working places from the tx10 synthetic data: below the cap TX10 is TX,
    // above it tan Z is held at 5.671, whose arctangent is 1.3962549032846188.
    #[test]
    fn tx10_caps_tan_z_at_the_working_place() {
        let at = |zd: f64| {
            let mut p = Position::from_mechanical(0.7, 1.1, LATITUDE).unwrap();
            p.horizon = Some(Horizon {
                zd,
                ..p.horizon().unwrap()
            });
            Term::Named(NamedTerm::Tx10).factor(&p).unwrap()
        };
        assert_eq!(
            at(1.3919802030612232),
            (BasicParam::Flop, 5.532604038100254)
        );
        assert_eq!(at(1.4), (BasicParam::Flop, 5.671000000000001));
        assert_eq!(
            at(1.5092215572282441),
            (BasicParam::Flop, 5.671000000000001)
        );
    }

    #[test]
    fn beyond_pole_readings_flip_to_the_sky_frame() {
        let p = Position::from_mechanical(1.0, 2.0, LATITUDE).unwrap();
        assert!(p.beyond_pole());
        assert_eq!([p.h_mech, p.d_mech], [1.0, 2.0]);
        assert_eq!(p.h_sky, wrap_pm_pi(1.0 + PI).unwrap());
        assert_eq!(p.d_sky, PI - 2.0);
        let south = Position::from_mechanical(1.0, -2.0, LATITUDE).unwrap();
        assert_eq!(south.d_sky, -PI + 2.0);
        let east = Position::from_mechanical(1.0 + 2.0 * PI, 1.0, LATITUDE).unwrap();
        assert!(!east.beyond_pole());
        assert_eq!(east.h_sky, east.h_mech);
        assert_eq!(east.d_sky, 1.0);
    }

    #[test]
    fn moved_to_keeps_the_pier_side() {
        let p = Position::from_mechanical(1.0, 2.0, LATITUDE).unwrap();
        let moved = p.moved_to(-2.0, 1.0, LATITUDE).unwrap();
        assert!(moved.beyond_pole());
        assert_eq!([moved.h_sky, moved.d_sky], [-2.0, 1.0]);
        assert_eq!(moved.h_mech, wrap_pm_pi(-2.0 + PI).unwrap());
        assert_eq!(moved.d_mech, PI - 1.0);
        let (_, el) = hadec_to_azel(-2.0, 1.0, LATITUDE).unwrap();
        assert_eq!(moved.horizon().unwrap().zd, HALF_PI - el);
    }

    #[test]
    fn rejects_bad_readings() {
        assert!(Position::from_mechanical(f64::NAN, 1.0, LATITUDE).is_err());
        assert!(matches!(
            Position::from_mechanical(0.0, f64::INFINITY, LATITUDE),
            Err(Error::NotFinite { .. })
        ));
        assert!(matches!(
            Position::from_mechanical(0.0, 5.0, LATITUDE),
            Err(Error::MechanicalDeclination(_))
        ));
        let p = Position::from_mechanical(0.0, 1.0, LATITUDE).unwrap();
        assert!(p.moved_to(f64::NAN, 1.0, LATITUDE).is_err());
    }
}
