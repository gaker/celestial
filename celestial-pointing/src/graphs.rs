// Plot data for the graph commands G, GSCAT and GDIST. Every residual comes
// from `residual_listing`, in arcseconds, in the sense telescope minus star.
// Drawing the data is left to the caller.

pub mod distribution;
pub mod scatter;

use celestial_core::constants::{HALF_PI, RAD_TO_DEG};

use crate::astrometry::parallactic_angle;
use crate::error::{Error, Result};
use crate::listing::{residual_listing, ListingRow};
use crate::model::Model;
use crate::observation::ReducedSet;

// A residual component, by its letter in G's ydata. The equatorial mounts
// supported have no separate mount elevation, so `Elevation` is the
// elevation residual, which is minus `ZenithDistance`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Component {
    HourAngle,
    EastWest,
    Declination,
    Azimuth,
    LeftRight,
    ZenithDistance,
    Elevation,
    Total,
}

const COMPONENT_CODES: [(char, Component); 8] = [
    ('H', Component::HourAngle),
    ('X', Component::EastWest),
    ('D', Component::Declination),
    ('A', Component::Azimuth),
    ('S', Component::LeftRight),
    ('Z', Component::ZenithDistance),
    ('E', Component::Elevation),
    ('R', Component::Total),
];

impl Component {
    // The component a ydata letter names, in any case.
    pub(crate) fn from_code(code: &str) -> Option<Self> {
        single_code(code, &COMPONENT_CODES)
    }

    pub fn code(self) -> char {
        code_of(self, &COMPONENT_CODES)
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::HourAngle => "hour angle",
            Self::EastWest => "east-west",
            Self::Declination => "declination",
            Self::Azimuth => "azimuth",
            Self::LeftRight => "left-right",
            Self::ZenithDistance => "zenith distance",
            Self::Elevation => "elevation",
            Self::Total => "total",
        }
    }

    // The component of a listing row, in arcseconds.
    pub(crate) fn of(self, row: &ListingRow) -> f64 {
        match self {
            Self::HourAngle => row.dh,
            Self::EastWest => row.dx,
            Self::Declination => row.dd,
            Self::Azimuth => row.da,
            Self::LeftRight => row.ds,
            Self::ZenithDistance => row.dz,
            Self::Elevation => -row.dz,
            Self::Total => row.dr,
        }
    }
}

// A coordinate of the star's observed place, by its letter in G's xdata.
// `Elevation` is 90 degrees minus `ZenithDistance`, as for `Component`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Coordinate {
    HourAngle,
    Declination,
    Azimuth,
    Elevation,
    ZenithDistance,
    Parallactic,
    Number,
}

const COORDINATE_CODES: [(char, Coordinate); 7] = [
    ('H', Coordinate::HourAngle),
    ('D', Coordinate::Declination),
    ('A', Coordinate::Azimuth),
    ('E', Coordinate::Elevation),
    ('Z', Coordinate::ZenithDistance),
    ('Q', Coordinate::Parallactic),
    ('N', Coordinate::Number),
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Unit {
    Hours,
    Degrees,
    Count,
}

impl Coordinate {
    // The coordinate an xdata letter names, in any case.
    pub(crate) fn from_code(code: &str) -> Option<Self> {
        single_code(code, &COORDINATE_CODES)
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::HourAngle => "hour angle",
            Self::Declination => "declination",
            Self::Azimuth => "azimuth",
            Self::Elevation => "elevation",
            Self::ZenithDistance => "zenith distance",
            Self::Parallactic => "parallactic angle",
            Self::Number => "observation number",
        }
    }

    pub fn unit(self) -> Unit {
        match self {
            Self::HourAngle => Unit::Hours,
            Self::Number => Unit::Count,
            _ => Unit::Degrees,
        }
    }

    // The coordinate of a listing row in its unit: the hour angle in [-12, 12]
    // hours, the azimuth in [0, 360) degrees north through east, the
    // parallactic angle in [-180, 180] degrees.
    pub(crate) fn of(self, row: &ListingRow, latitude: f64) -> Result<f64> {
        Ok(match self {
            Self::HourAngle => row.hour_angle_hours(),
            Self::Declination => row.d_star * RAD_TO_DEG,
            Self::Azimuth => row.azimuth * RAD_TO_DEG,
            Self::Elevation => (HALF_PI - row.zd) * RAD_TO_DEG,
            Self::ZenithDistance => row.zd * RAD_TO_DEG,
            Self::Parallactic => parallactic_angle(row.h_star, row.d_star, latitude)? * RAD_TO_DEG,
            Self::Number => row.number as f64,
        })
    }

    // The axis range: the whole range of the coordinate, or for `Number`
    // from 0 to one past the last observation number.
    fn range(self, rows: &[ListingRow]) -> (f64, f64) {
        match self {
            Self::HourAngle => (-12.0, 12.0),
            Self::Declination => (-90.0, 90.0),
            Self::Azimuth => (0.0, 360.0),
            Self::Elevation | Self::ZenithDistance => (0.0, 90.0),
            Self::Parallactic => (-180.0, 180.0),
            Self::Number => {
                let last = rows.iter().map(|row| row.number).max().unwrap_or(0);
                (0.0, (last + 1) as f64)
            }
        }
    }
}

fn single_code<T: Copy>(code: &str, codes: &[(char, T)]) -> Option<T> {
    let mut chars = code.chars();
    let (Some(first), None) = (chars.next(), chars.next()) else {
        return None;
    };
    let upper = first.to_ascii_uppercase();
    codes.iter().find(|(c, _)| *c == upper).map(|(_, v)| *v)
}

fn code_of<T: Copy + PartialEq>(value: T, codes: &[(char, T)]) -> char {
    codes
        .iter()
        .find(|(_, v)| *v == value)
        .map_or('?', |(c, _)| *c)
}

// A plotted observation: its number, its position on the graph and whether
// its mount reading is beyond the pole.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GraphPoint {
    pub number: usize,
    pub x: f64,
    pub y: f64,
    pub beyond_pole: bool,
}

// G's data: one residual component in arcseconds against one coordinate.
// `scale` is the largest |residual| the vertical axis shows.
#[derive(Debug, Clone, PartialEq)]
pub struct ResidualGraph {
    pub component: Component,
    pub coordinate: Coordinate,
    pub scale: f64,
    pub x_range: (f64, f64),
    pub points: Vec<GraphPoint>,
}

pub(crate) fn residual_graph(
    reduced: &ReducedSet,
    model: &Model,
    component: Component,
    coordinate: Coordinate,
    scale: Option<f64>,
) -> Result<ResidualGraph> {
    let rows = listing_rows(reduced, model)?;
    let points = rows
        .iter()
        .map(|row| {
            Ok(GraphPoint {
                number: row.number,
                x: coordinate.of(row, reduced.latitude())?,
                y: component.of(row),
                beyond_pole: row.beyond_pole,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let largest = points.iter().map(|p| libm::fabs(p.y)).fold(0.0, libm::fmax);
    Ok(ResidualGraph {
        component,
        coordinate,
        scale: checked_scale(scale, largest)?,
        x_range: coordinate.range(&rows),
        points,
    })
}

// `scale` when it is finite and above zero, by default the 1-2-5 rounding
// of `largest`.
fn checked_scale(scale: Option<f64>, largest: f64) -> Result<f64> {
    match scale {
        None => Ok(round_up_125(largest)),
        Some(value) if value.is_finite() && value > 0.0 => Ok(value),
        Some(value) => Err(Error::Arguments {
            command: "G".to_string(),
            reason: format!("scale {value} is not above zero"),
        }),
    }
}

// The listing rows of the unmasked observations, which must not be empty.
fn listing_rows(reduced: &ReducedSet, model: &Model) -> Result<Vec<ListingRow>> {
    if reduced.is_empty() {
        return Err(Error::NoObservations);
    }
    residual_listing(reduced, model)
}

// The smallest 1, 2 or 5 times a power of ten that is at least `value`;
// 1 for a `value` of 0 or one that is not finite.
pub fn round_up_125(value: f64) -> f64 {
    if !(value.is_finite() && value > 0.0) {
        return 1.0;
    }
    let power = libm::pow(10.0, libm::floor(libm::log10(value)));
    [1.0, 2.0, 5.0, 10.0]
        .into_iter()
        .map(|step| step * power)
        .find(|&step| step >= value)
        .unwrap_or(10.0 * power)
}

#[cfg(test)]
pub(super) mod tests {
    use celestial_core::constants::{ARCSEC_TO_RAD, PI};

    use super::*;
    use crate::astrometry::Refraction;
    use crate::commands::fixtures::CGXL_EXCERPT;
    use crate::model::model_from_names;
    use crate::observation::reduced_from_indat;

    const LATITUDE: f64 = 0.680804459834877;

    fn row() -> ListingRow {
        ListingRow {
            number: 7,
            h_star: 0.0,
            d_star: 0.5,
            azimuth: PI,
            zd: 0.25,
            beyond_pole: true,
            dh: 1.0,
            dx: 2.0,
            dd: 3.0,
            da: 4.0,
            ds: 5.0,
            dz: 6.0,
            dr: 7.0,
        }
    }

    #[test]
    fn components_read_the_listing_fields() {
        let row = row();
        let codes: String = COMPONENT_CODES.iter().map(|(c, _)| c).collect();
        let values: Vec<f64> = COMPONENT_CODES.iter().map(|(_, c)| c.of(&row)).collect();
        assert_eq!(codes, "HXDASZER");
        assert_eq!(values, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, -6.0, 7.0]);
        assert_eq!(Component::from_code("s"), Some(Component::LeftRight));
        assert_eq!(Component::from_code("P"), None);
        assert_eq!(Component::from_code("DD"), None);
        assert_eq!(Component::from_code(""), None);
        assert_eq!(Component::Total.code(), 'R');
    }

    #[test]
    fn coordinates_in_hours_degrees_and_numbers() {
        let row = row();
        let at = |c: Coordinate| c.of(&row, LATITUDE).unwrap();
        assert_eq!(at(Coordinate::HourAngle), 0.0);
        assert_eq!(at(Coordinate::Declination), 0.5 * RAD_TO_DEG);
        assert_eq!(at(Coordinate::Azimuth), 180.0);
        assert_eq!(at(Coordinate::ZenithDistance), 0.25 * RAD_TO_DEG);
        assert_eq!(at(Coordinate::Elevation), (HALF_PI - 0.25) * RAD_TO_DEG);
        assert_eq!(at(Coordinate::Number), 7.0);
        assert_eq!(Coordinate::from_code("q"), Some(Coordinate::Parallactic));
        assert_eq!(Coordinate::from_code("X"), None);
        let west = ListingRow {
            h_star: -PI / 2.0,
            ..row
        };
        let hours = Coordinate::HourAngle.of(&west, LATITUDE).unwrap();
        assert_eq!(hours, -6.0);
    }

    // On the meridian the parallactic angle is 0 south of the zenith and
    // 180 degrees north of it; six hours west on the equator it is
    // atan2(cos(latitude), sin(latitude)), 90 degrees minus the latitude.
    #[test]
    fn parallactic_angle_hand_worked() {
        let at = |h: f64, d: f64| {
            let row = ListingRow {
                h_star: h,
                d_star: d,
                ..row()
            };
            Coordinate::Parallactic.of(&row, LATITUDE).unwrap()
        };
        assert_eq!(at(0.0, 0.0), 0.0);
        assert_eq!(at(0.0, 1.2), 180.0);
        let west = libm::atan2(libm::cos(LATITUDE), libm::sin(LATITUDE)) * RAD_TO_DEG;
        assert_eq!(at(HALF_PI, 0.0), west);
    }

    #[test]
    fn round_up_125_steps() {
        let cases = [
            (0.0, 1.0),
            (f64::NAN, 1.0),
            (0.003, 0.005),
            (1.0, 1.0),
            (1.5, 2.0),
            (2.0001, 5.0),
            (37.3, 50.0),
            (100.0, 100.0),
            (120.0, 200.0),
            (5001.0, 10000.0),
        ];
        for (value, step) in cases {
            assert_eq!(round_up_125(value), step, "{value}");
        }
    }

    pub(super) fn reduced_and_model() -> (ReducedSet, Model) {
        let refraction = Refraction::new(52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD).unwrap();
        let reduced = reduced_from_indat(CGXL_EXCERPT, refraction);
        let mut terms = model_from_names(&["IH", "ID", "CH"]);
        for (term, value) in terms.iter_mut().zip([-18808.9, -3443.5, -1385.1]) {
            term.value = value;
        }
        (reduced, Model::new(terms).unwrap())
    }

    #[test]
    fn residual_graph_takes_the_star_place() {
        let (reduced, model) = reduced_and_model();
        let rows = residual_listing(&reduced, &model).unwrap();
        let graph = residual_graph(
            &reduced,
            &model,
            Component::HourAngle,
            Coordinate::Azimuth,
            None,
        )
        .unwrap();
        for (point, row) in graph.points.iter().zip(&rows) {
            assert_eq!([point.x, point.y], [row.azimuth * RAD_TO_DEG, row.dh]);
            assert_eq!(point.beyond_pole, row.beyond_pole);
        }
        assert_eq!(graph.x_range, (0.0, 360.0));
        for scale in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let result = residual_graph(
                &reduced,
                &model,
                Component::Total,
                Coordinate::Number,
                Some(scale),
            );
            assert!(result.unwrap_err().is_arguments(), "{scale}");
        }
    }
}
