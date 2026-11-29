// Terminal plots of G and GSCAT, drawn in braille, with the command line as
// the title.

use celestial_core::constants::TWOPI;
use celestial_pointing::graphs::scatter::ScatterGraph;
use celestial_pointing::graphs::ResidualGraph;

use super::braille::{dot_on_axis, Canvas};
use crate::axes::{
    centered, circle_radii, component_label, coordinate_label, left_out, number, scatter_labels,
    signed, x_ticks, y_ticks,
};

// G's plot area: 65 x 21 cells, so dots 0..=128 across and 0..=80 down.
const G_COLUMNS: usize = 65;
const ROWS: usize = 21;
const LAST_X_DOT: usize = 128;
const LAST_Y_DOT: usize = 80;
// GSCAT's plot area: 41 x 21 cells, dots 0..=80 both ways. A cell is about
// twice as tall as it is wide, so 80 dots span the same distance both ways.
const SCATTER_COLUMNS: usize = 41;

pub(super) fn residual_graph(graph: &ResidualGraph, title: &str) -> String {
    let mut canvas = Canvas::new(G_COLUMNS, ROWS);
    for x in (0..=LAST_X_DOT).step_by(4) {
        canvas.dot(x, LAST_Y_DOT / 2);
    }
    let (low, high) = graph.x_range;
    let mut off_scale = 0;
    for point in &graph.points {
        let x = dot_on_axis(point.x, low, high, LAST_X_DOT);
        let y = dot_on_axis(-point.y, -graph.scale, graph.scale, LAST_Y_DOT);
        match (x, y) {
            (Some(x), Some(y)) => canvas.dot(x, y),
            _ => off_scale += 1,
        }
    }
    let y_labels = y_labels(&y_ticks(graph.scale).map(signed));
    let x_ticks = x_ticks(graph.coordinate, graph.x_range);
    let x_cells: Vec<usize> = x_ticks
        .iter()
        .filter_map(|&t| dot_on_axis(t, low, high, LAST_X_DOT).map(|d| d / 2))
        .collect();
    let x_labels: Vec<String> = x_ticks.iter().map(|&t| number(t)).collect();
    let mut text = format!("\n{title}\n{}\n", component_label(graph.component));
    text.push_str(&framed(&canvas, &y_labels, &x_cells, &x_labels));
    text.push_str(&centered(
        &coordinate_label(graph.coordinate),
        gutter(&y_labels) + G_COLUMNS,
    ));
    text.push('\n');
    text.push_str(&format!(
        "{} observations, scale {} arcsec{}\n\n",
        graph.points.len(),
        number(graph.scale),
        left_out(off_scale, "off scale")
    ));
    text
}

pub(super) fn scatter_graph(graph: &ScatterGraph, title: &str) -> String {
    let radius = graph.radius;
    let radii = circle_radii(radius);
    let mut canvas = scatter_canvas(&radii, radius);
    let mut outside_radius = 0;
    for point in &graph.points {
        let inside = point.x * point.x + point.y * point.y <= radius * radius;
        let x = dot_on_axis(point.x, -radius, radius, LAST_Y_DOT);
        let y = dot_on_axis(-point.y, -radius, radius, LAST_Y_DOT);
        match (inside, x, y) {
            (true, Some(x), Some(y)) => canvas.mark(x, y, '•'),
            _ => outside_radius += 1,
        }
    }
    let ticks = [-radius, 0.0, radius];
    let y_labels = y_labels(&[signed(-radius), "0".into(), signed(radius)]);
    let x_cells = [0, SCATTER_COLUMNS / 2, SCATTER_COLUMNS - 1];
    let x_labels: Vec<String> = ticks.iter().map(|&t| signed(t)).collect();
    let (x_name, y_name) = scatter_labels(graph.kind);
    let mut text = format!("\n{title}\n{y_name}\n");
    text.push_str(&framed(&canvas, &y_labels, &x_cells, &x_labels));
    text.push_str(&centered(x_name, gutter(&y_labels) + SCATTER_COLUMNS));
    text.push('\n');
    let circles: Vec<String> = radii.iter().map(|&r| number(r)).collect();
    text.push_str(&format!(
        "circles at {} arcsec\n{} observations, radial RMS {:.2} arcsec{}\n\n",
        circles.join(", "),
        graph.points.len(),
        graph.radial_rms,
        left_out(outside_radius, "outside the radius")
    ));
    text
}

// The crosshair and circles of a scatter diagram, dotted.
fn scatter_canvas(radii: &[f64], radius: f64) -> Canvas {
    let mut canvas = Canvas::new(SCATTER_COLUMNS, ROWS);
    let center = LAST_Y_DOT / 2;
    for d in (0..=LAST_Y_DOT).step_by(2) {
        canvas.dot(d, center);
        canvas.dot(center, d);
    }
    for &r in radii {
        let dots = r / radius * center as f64;
        let steps = libm::fmax(libm::ceil(TWOPI * dots / 2.0), 8.0) as usize;
        for i in 0..steps {
            let angle = TWOPI * i as f64 / steps as f64;
            let x = libm::round(center as f64 + dots * libm::cos(angle));
            let y = libm::round(center as f64 - dots * libm::sin(angle));
            canvas.dot(x as usize, y as usize);
        }
    }
    canvas
}

// `labels` for the rows at the top, the middle quarter points and the
// bottom of the plot area, as many as given, spread evenly.
fn y_labels(labels: &[String]) -> Vec<(usize, String)> {
    let last = labels.len().saturating_sub(1).max(1);
    labels
        .iter()
        .rev()
        .enumerate()
        .map(|(i, label)| (i * (ROWS - 1) / last, label.clone()))
        .collect()
}

fn gutter(y_labels: &[(usize, String)]) -> usize {
    y_labels
        .iter()
        .map(|(_, l)| l.chars().count())
        .max()
        .unwrap_or(0)
        + 2
}

// The canvas with a frame on the left and the bottom, the vertical tick
// labels left of the frame, and the horizontal ticks at `x_cells` with
// their labels below.
fn framed(
    canvas: &Canvas,
    y_labels: &[(usize, String)],
    x_cells: &[usize],
    x_labels: &[String],
) -> String {
    let width = gutter(y_labels);
    let mut text = String::new();
    for (row, line) in canvas.lines().iter().enumerate() {
        let (label, axis) = match y_labels.iter().find(|(r, _)| *r == row) {
            Some((_, label)) => (label.as_str(), '┤'),
            None => ("", '│'),
        };
        let line = format!("{label:>w$} {axis}{line}", w = width - 2);
        text.push_str(line.trim_end());
        text.push('\n');
    }
    let columns = canvas.lines().first().map_or(0, |l| l.chars().count());
    let axis: String = (0..columns)
        .map(|c| if x_cells.contains(&c) { '┬' } else { '─' })
        .collect();
    text.push_str(&format!("{:w$}└{axis}\n", "", w = width - 1));
    text.push_str(&tick_labels(width, x_cells, x_labels));
    text
}

// Each label centered under its tick cell, skipped where it would touch the
// label before it.
pub(crate) fn tick_labels(gutter: usize, cells: &[usize], labels: &[String]) -> String {
    let mut line = String::new();
    for (&cell, label) in cells.iter().zip(labels) {
        let length = label.chars().count();
        let start = (gutter + cell).saturating_sub(length / 2);
        let used = line.chars().count();
        if start > used || (used == 0 && start == 0) {
            line.push_str(&" ".repeat(start - used));
            line.push_str(label);
        }
    }
    format!("{line}\n")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graphics::fixtures;

    // Observation 1 at (-6 h, +5), 2 at (0 h, -10) on the bottom edge, 3
    // off the scale, 4 at (+12 h, 0) on the dotted zero line.
    #[test]
    fn residual_graph_text() {
        let text = residual_graph(&fixtures::residual_graph(), "G D H 10");
        assert_eq!(
            text,
            r##"
G D H 10
dD declination (arcsec)
+10 ┤
    │
    │
    │
    │
 +5 ┤                ⠁
    │
    │
    │
    │
  0 ┤⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁ ⠁
    │
    │
    │
    │
 -5 ┤
    │
    │
    │
    │
-10 ┤                                ⠁
    └┬───────────────┬───────────────┬───────────────┬───────────────┬
    -12             -6               0               6              12
                            hour angle (h)
4 observations, scale 10 arcsec, 1 off scale

"##
        );
    }

    // Observation 1 on the crosshair at (+10, 0), 2 at (-5, +5), 3 outside
    // the radius.
    #[test]
    fn scatter_graph_text() {
        let text = scatter_graph(&fixtures::scatter_graph(), "GSCAT E 20");
        assert_eq!(
            text,
            r##"
GSCAT E 20
dD north-south (arcsec)
+20 ┤            ⢀⠠⠐⠐⠐⠈⠈⠈⠍⠈⠈⠐⠐⠐⠠⢀
    │         ⠄⠂⠁⠁       ⠅       ⠁⠁⠂⠄
    │      ⡀⠔⠈           ⠅          ⠈⠐⠄⡀
    │    ⠠⠐              ⠅             ⠐⠠
    │   ⡐⠁               ⠅               ⠑⡀
    │  ⡐            ⡀⠄⠂⠂⠁⠍⠈⠐⠐⠠⢀           ⠐⡀
    │ ⠌          ⠠⠐⠁     ⠅     ⠁⢄          ⠈⠄
    │⠠⠁         ⡠⠁  •  ⡀⠄⠅⠄⡀     ⠐⠄         ⠡
    │⠌         ⢐     ⠔⠁  ⠅  ⠑⠄    ⠡         ⠈⠄
    │⠅         ⡂    ⠌    ⠅   ⠈⠄    ⠅         ⠅
  0 ┤⠅⠁⠁⠁⠁⠁⠁⠁⠁⠁⡃⠁⠁⠁⠁⠅⠁⠁⠁⠁⠅⠁⠁⠁⠁⠅⠁⠁⠁⠁•⠁⠁⠁⠁⠁⠁⠁⠁⠁⠅
    │⠅         ⢐    ⠈⢄   ⠅  ⢀⠌    ⠠⠁         ⠅
    │⠨          ⠢     ⠁⠂⠄⠅⠄⠂⠁    ⢀⠅         ⠨
    │ ⠅          ⠡⢀      ⠅      ⠔           ⠅
    │ ⠈⢂           ⠁⠂⠄⡀⡀ ⠅ ⢀⢀⠠⠐⠁          ⢀⠊
    │   ⢂               ⠁⠍⠈              ⢀⠂
    │    ⠡⢀              ⠅             ⢀⠠⠁
    │      ⠂⢄            ⠅           ⢀⠄⠂
    │        ⠈⠄⡀         ⠅         ⡀⠌
    │           ⠁⠑⠠⢀⢀⢀   ⠅  ⢀⢀⢀⠠⠐⠁⠁
-20 ┤                 ⠈⠈⠈⠉⠈⠈
    └┬───────────────────┬───────────────────┬
    -20                  0                  +20
            dX east-west (arcsec)
circles at 5, 10, 20 arcsec
3 observations, radial RMS 9.50 arcsec, 1 outside the radius

"##
        );
    }
}
