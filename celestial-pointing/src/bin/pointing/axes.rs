// Axis labels, tick values and numbers shared by the terminal and the SVG
// graphs.

use celestial_pointing::graphs::scatter::ScatterKind;
use celestial_pointing::graphs::{round_up_125, Component, Coordinate, Unit};

pub(crate) fn component_label(component: Component) -> String {
    format!("d{} {} (arcsec)", component.code(), component.name())
}

pub(crate) fn coordinate_label(coordinate: Coordinate) -> String {
    match coordinate.unit() {
        Unit::Hours => format!("{} (h)", coordinate.name()),
        Unit::Degrees => format!("{} (deg)", coordinate.name()),
        Unit::Count => coordinate.name().to_string(),
    }
}

// `text` after enough spaces to center it in `width` columns.
pub(crate) fn centered(text: &str, width: usize) -> String {
    let pad = width.saturating_sub(text.chars().count()) / 2;
    format!("{:pad$}{text}", "")
}

// The horizontal and the vertical axis labels of a scatter diagram.
pub(crate) fn scatter_labels(kind: ScatterKind) -> (&'static str, &'static str) {
    match kind {
        ScatterKind::Equatorial => ("dX east-west (arcsec)", "dD north-south (arcsec)"),
        ScatterKind::Horizontal => ("dS left-right (arcsec)", "dE up-down (arcsec)"),
    }
}

// Ticks every 6 hours, 30 degrees of declination, 45 degrees of azimuth or
// parallactic angle, 15 degrees of elevation or zenith distance; for
// observation numbers, a 1-2-5 step that gives about five intervals.
pub(crate) fn x_ticks(coordinate: Coordinate, (low, high): (f64, f64)) -> Vec<f64> {
    let step = match coordinate {
        Coordinate::HourAngle => 6.0,
        Coordinate::Declination => 30.0,
        Coordinate::Azimuth | Coordinate::Parallactic => 45.0,
        Coordinate::Elevation | Coordinate::ZenithDistance => 15.0,
        Coordinate::Number => round_up_125((high - low) / 5.0),
    };
    let count = libm::floor((high - low) / step + 1e-9) as usize;
    (0..=count).map(|i| low + i as f64 * step).collect()
}

// -scale, -scale/2, 0, +scale/2, +scale.
pub(crate) fn y_ticks(scale: f64) -> [f64; 5] {
    [-scale, -scale / 2.0, 0.0, scale / 2.0, scale]
}

// The radii of a scatter diagram's circles: the 1-2-5 values between a
// tenth of `radius` and `radius`, then `radius` itself.
pub(crate) fn circle_radii(radius: f64) -> Vec<f64> {
    let exponent = libm::floor(libm::log10(radius));
    let mut radii: Vec<f64> = [exponent - 1.0, exponent]
        .iter()
        .flat_map(|&e| [1.0, 2.0, 5.0].map(|m| m * libm::pow(10.0, e)))
        .filter(|&r| r > radius / 10.0 && r < radius * (1.0 - 1e-9))
        .collect();
    radii.push(radius);
    radii
}

// At most six decimals, without trailing zeros.
pub(crate) fn number(value: f64) -> String {
    let text = format!("{value:.6}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    match text {
        "-0" => "0".to_string(),
        _ => text.to_string(),
    }
}

// As `number`, with a + before a positive value.
pub(crate) fn signed(value: f64) -> String {
    let text = number(value);
    if value > 0.0 && text != "0" {
        format!("+{text}")
    } else {
        text
    }
}

// ", <count> <what>" when `count` points were left out of a graph.
pub(crate) fn left_out(count: usize, what: &str) -> String {
    match count {
        0 => String::new(),
        n => format!(", {n} {what}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn labels_name_the_quantity_and_unit() {
        assert_eq!(
            component_label(Component::Declination),
            "dD declination (arcsec)"
        );
        assert_eq!(coordinate_label(Coordinate::HourAngle), "hour angle (h)");
        assert_eq!(
            coordinate_label(Coordinate::Parallactic),
            "parallactic angle (deg)"
        );
        assert_eq!(coordinate_label(Coordinate::Number), "observation number");
    }

    #[test]
    fn ticks_cover_the_axis() {
        assert_eq!(
            x_ticks(Coordinate::HourAngle, (-12.0, 12.0)),
            [-12.0, -6.0, 0.0, 6.0, 12.0]
        );
        assert_eq!(x_ticks(Coordinate::Elevation, (0.0, 90.0)).len(), 7);
        assert_eq!(
            x_ticks(Coordinate::Number, (0.0, 99.0)),
            [0.0, 20.0, 40.0, 60.0, 80.0]
        );
        assert_eq!(
            x_ticks(Coordinate::Number, (0.0, 6.0)),
            [0.0, 2.0, 4.0, 6.0]
        );
        assert_eq!(y_ticks(50.0), [-50.0, -25.0, 0.0, 25.0, 50.0]);
    }

    #[test]
    fn circles_step_1_2_5_up_to_the_radius() {
        assert_eq!(circle_radii(50.0), [10.0, 20.0, 50.0]);
        assert_eq!(circle_radii(10.0), [2.0, 5.0, 10.0]);
        assert_eq!(circle_radii(37.0), [5.0, 10.0, 20.0, 37.0]);
        assert_eq!(circle_radii(0.1), [0.02, 0.05, 0.1]);
    }

    #[test]
    fn numbers_drop_trailing_zeros() {
        assert_eq!(number(25.0), "25");
        assert_eq!(number(0.1 + 0.2), "0.3");
        assert_eq!(number(-0.0), "0");
        assert_eq!(number(-2.5), "-2.5");
        assert_eq!(signed(12.0), "+12");
        assert_eq!(signed(0.0), "0");
        assert_eq!(signed(-0.05), "-0.05");
    }
}
