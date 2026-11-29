// The SVG files of G and GSCAT.

use std::fmt;

use celestial_pointing::graphs::scatter::ScatterGraph;
use celestial_pointing::graphs::{GraphPoint, ResidualGraph};

use super::{scale, Anchor, Svg};
use crate::axes::{
    circle_radii, component_label, coordinate_label, left_out, number, scatter_labels, signed,
    x_ticks, y_ticks,
};
use crate::graphics::Pens;

const OPEN_MARKERS: &str = "open markers: mount readings beyond the pole";

// G: a 720 x 460 page; the plot spans x 80..690 and y 60..380.
const G_X: (f64, f64) = (80.0, 690.0);
const G_Y: (f64, f64) = (380.0, 60.0);

pub(super) fn residual_graph(
    graph: &ResidualGraph,
    title: &str,
    pens: Pens,
) -> Result<String, fmt::Error> {
    let mut svg = Svg::new(720.0, 460.0, pens)?;
    svg.text((360.0, 32.0), Anchor::Middle, 16, title)?;
    svg.frame(G_X.0, G_Y.1, G_X.1 - G_X.0, G_Y.0 - G_Y.1)?;
    let y_range = (-graph.scale, graph.scale);
    let zero = scale(0.0, y_range, G_Y);
    svg.line((G_X.0, zero), (G_X.1, zero), true)?;
    for tick in y_ticks(graph.scale) {
        let y = scale(tick, y_range, G_Y);
        svg.line((G_X.0 - 5.0, y), (G_X.0, y), false)?;
        svg.text((G_X.0 - 8.0, y + 4.0), Anchor::End, 12, &signed(tick))?;
    }
    for tick in x_ticks(graph.coordinate, graph.x_range) {
        let x = scale(tick, graph.x_range, G_X);
        svg.line((x, G_Y.0), (x, G_Y.0 + 5.0), false)?;
        svg.text((x, G_Y.0 + 20.0), Anchor::Middle, 12, &number(tick))?;
    }
    svg.text(
        (385.0, 422.0),
        Anchor::Middle,
        13,
        &coordinate_label(graph.coordinate),
    )?;
    svg.vertical_text((24.0, 220.0), 13, &component_label(graph.component))?;
    let in_range = |p: &GraphPoint| {
        (graph.x_range.0..=graph.x_range.1).contains(&p.x) && libm::fabs(p.y) <= graph.scale
    };
    let mut off_scale = 0;
    for point in &graph.points {
        if !in_range(point) {
            off_scale += 1;
            continue;
        }
        let at = (
            scale(point.x, graph.x_range, G_X),
            scale(point.y, y_range, G_Y),
        );
        svg.marker(at, point.number, point.beyond_pole)?;
    }
    let summary = format!(
        "{} observations, scale {} arcsec{}; {OPEN_MARKERS}",
        graph.points.len(),
        number(graph.scale),
        left_out(off_scale, "off scale")
    );
    svg.text((385.0, 448.0), Anchor::Middle, 12, &summary)?;
    svg.finish()
}

// GSCAT: a 560 x 620 page; the plot is the square x 70..510, y 60..500.
const SCATTER_X: (f64, f64) = (70.0, 510.0);
const SCATTER_Y: (f64, f64) = (500.0, 60.0);

pub(super) fn scatter_graph(
    graph: &ScatterGraph,
    title: &str,
    pens: Pens,
) -> Result<String, fmt::Error> {
    let radius = graph.radius;
    let range = (-radius, radius);
    let mut svg = Svg::new(560.0, 620.0, pens)?;
    svg.text((290.0, 32.0), Anchor::Middle, 16, title)?;
    let side = SCATTER_X.1 - SCATTER_X.0;
    svg.frame(SCATTER_X.0, SCATTER_Y.1, side, side)?;
    let center = (scale(0.0, range, SCATTER_X), scale(0.0, range, SCATTER_Y));
    svg.line((SCATTER_X.0, center.1), (SCATTER_X.1, center.1), true)?;
    svg.line((center.0, SCATTER_Y.1), (center.0, SCATTER_Y.0), true)?;
    let radii = circle_radii(radius);
    for &r in &radii {
        svg.circle(center, r / radius * side / 2.0)?;
    }
    for tick in [-radius, 0.0, radius] {
        let x = scale(tick, range, SCATTER_X);
        let y = scale(tick, range, SCATTER_Y);
        svg.line((x, SCATTER_Y.0), (x, SCATTER_Y.0 + 5.0), false)?;
        svg.text((x, SCATTER_Y.0 + 20.0), Anchor::Middle, 12, &signed(tick))?;
        svg.line((SCATTER_X.0 - 5.0, y), (SCATTER_X.0, y), false)?;
        svg.text((SCATTER_X.0 - 8.0, y + 4.0), Anchor::End, 12, &signed(tick))?;
    }
    let (x_name, y_name) = scatter_labels(graph.kind);
    svg.text((290.0, 542.0), Anchor::Middle, 13, x_name)?;
    svg.vertical_text((22.0, 280.0), 13, y_name)?;
    let mut outside_radius = 0;
    for point in &graph.points {
        if point.x * point.x + point.y * point.y > radius * radius {
            outside_radius += 1;
            continue;
        }
        let at = (
            scale(point.x, range, SCATTER_X),
            scale(point.y, range, SCATTER_Y),
        );
        svg.marker(at, point.number, point.beyond_pole)?;
    }
    let circles: Vec<String> = radii.iter().map(|&r| number(r)).collect();
    let summary = format!(
        "{} observations, radial RMS {:.2} arcsec{}",
        graph.points.len(),
        graph.radial_rms,
        left_out(outside_radius, "outside the radius")
    );
    let circles = format!("circles at {} arcsec; {OPEN_MARKERS}", circles.join(", "));
    svg.text((290.0, 574.0), Anchor::Middle, 12, &circles)?;
    svg.text((290.0, 596.0), Anchor::Middle, 12, &summary)?;
    svg.finish()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graphics::fixtures;

    #[test]
    fn residual_graph_svg() {
        let text = residual_graph(&fixtures::residual_graph(), "G D H 10", Pens::Color).unwrap();
        assert_eq!(
            text,
            r##"<svg xmlns="http://www.w3.org/2000/svg" version="1.1" width="720" height="460" viewBox="0 0 720 460" font-family="sans-serif">
<rect x="0" y="0" width="720" height="460" fill="#ffffff"/>
<text x="360.0" y="32.0" text-anchor="middle" font-size="16" fill="#000000">G D H 10</text>
<rect x="80.0" y="60.0" width="610.0" height="320.0" fill="none" stroke="#000000" stroke-width="1"/>
<line x1="80.0" y1="220.0" x2="690.0" y2="220.0" stroke="#8c8c8c" stroke-width="1"/>
<line x1="75.0" y1="380.0" x2="80.0" y2="380.0" stroke="#000000" stroke-width="1"/>
<text x="72.0" y="384.0" text-anchor="end" font-size="12" fill="#000000">-10</text>
<line x1="75.0" y1="300.0" x2="80.0" y2="300.0" stroke="#000000" stroke-width="1"/>
<text x="72.0" y="304.0" text-anchor="end" font-size="12" fill="#000000">-5</text>
<line x1="75.0" y1="220.0" x2="80.0" y2="220.0" stroke="#000000" stroke-width="1"/>
<text x="72.0" y="224.0" text-anchor="end" font-size="12" fill="#000000">0</text>
<line x1="75.0" y1="140.0" x2="80.0" y2="140.0" stroke="#000000" stroke-width="1"/>
<text x="72.0" y="144.0" text-anchor="end" font-size="12" fill="#000000">+5</text>
<line x1="75.0" y1="60.0" x2="80.0" y2="60.0" stroke="#000000" stroke-width="1"/>
<text x="72.0" y="64.0" text-anchor="end" font-size="12" fill="#000000">+10</text>
<line x1="80.0" y1="380.0" x2="80.0" y2="385.0" stroke="#000000" stroke-width="1"/>
<text x="80.0" y="400.0" text-anchor="middle" font-size="12" fill="#000000">-12</text>
<line x1="232.5" y1="380.0" x2="232.5" y2="385.0" stroke="#000000" stroke-width="1"/>
<text x="232.5" y="400.0" text-anchor="middle" font-size="12" fill="#000000">-6</text>
<line x1="385.0" y1="380.0" x2="385.0" y2="385.0" stroke="#000000" stroke-width="1"/>
<text x="385.0" y="400.0" text-anchor="middle" font-size="12" fill="#000000">0</text>
<line x1="537.5" y1="380.0" x2="537.5" y2="385.0" stroke="#000000" stroke-width="1"/>
<text x="537.5" y="400.0" text-anchor="middle" font-size="12" fill="#000000">6</text>
<line x1="690.0" y1="380.0" x2="690.0" y2="385.0" stroke="#000000" stroke-width="1"/>
<text x="690.0" y="400.0" text-anchor="middle" font-size="12" fill="#000000">12</text>
<text x="385.0" y="422.0" text-anchor="middle" font-size="13" fill="#000000">hour angle (h)</text>
<text x="24.0" y="220.0" text-anchor="middle" font-size="13" fill="#000000" transform="rotate(-90 24.0 220.0)">dD declination (arcsec)</text>
<circle cx="232.5" cy="140.0" r="3" fill="#1f5fbf" stroke="#1f5fbf" stroke-width="1"><title>#1</title></circle>
<circle cx="385.0" cy="380.0" r="3" fill="none" stroke="#1f5fbf" stroke-width="1"><title>#2</title></circle>
<circle cx="690.0" cy="220.0" r="3" fill="#1f5fbf" stroke="#1f5fbf" stroke-width="1"><title>#4</title></circle>
<text x="385.0" y="448.0" text-anchor="middle" font-size="12" fill="#000000">4 observations, scale 10 arcsec, 1 off scale; open markers: mount readings beyond the pole</text>
</svg>
"##
        );
    }

    #[test]
    fn scatter_graph_svg_in_black() {
        let text = scatter_graph(&fixtures::scatter_graph(), "GSCAT E 20", Pens::Black).unwrap();
        assert_eq!(
            text,
            r##"<svg xmlns="http://www.w3.org/2000/svg" version="1.1" width="560" height="620" viewBox="0 0 560 620" font-family="sans-serif">
<rect x="0" y="0" width="560" height="620" fill="#ffffff"/>
<text x="290.0" y="32.0" text-anchor="middle" font-size="16" fill="#000000">GSCAT E 20</text>
<rect x="70.0" y="60.0" width="440.0" height="440.0" fill="none" stroke="#000000" stroke-width="1"/>
<line x1="70.0" y1="280.0" x2="510.0" y2="280.0" stroke="#000000" stroke-width="1" stroke-dasharray="4 3"/>
<line x1="290.0" y1="60.0" x2="290.0" y2="500.0" stroke="#000000" stroke-width="1" stroke-dasharray="4 3"/>
<circle cx="290.0" cy="280.0" r="55.0" fill="none" stroke="#000000" stroke-width="1" stroke-dasharray="4 3"/>
<circle cx="290.0" cy="280.0" r="110.0" fill="none" stroke="#000000" stroke-width="1" stroke-dasharray="4 3"/>
<circle cx="290.0" cy="280.0" r="220.0" fill="none" stroke="#000000" stroke-width="1" stroke-dasharray="4 3"/>
<line x1="70.0" y1="500.0" x2="70.0" y2="505.0" stroke="#000000" stroke-width="1"/>
<text x="70.0" y="520.0" text-anchor="middle" font-size="12" fill="#000000">-20</text>
<line x1="65.0" y1="500.0" x2="70.0" y2="500.0" stroke="#000000" stroke-width="1"/>
<text x="62.0" y="504.0" text-anchor="end" font-size="12" fill="#000000">-20</text>
<line x1="290.0" y1="500.0" x2="290.0" y2="505.0" stroke="#000000" stroke-width="1"/>
<text x="290.0" y="520.0" text-anchor="middle" font-size="12" fill="#000000">0</text>
<line x1="65.0" y1="280.0" x2="70.0" y2="280.0" stroke="#000000" stroke-width="1"/>
<text x="62.0" y="284.0" text-anchor="end" font-size="12" fill="#000000">0</text>
<line x1="510.0" y1="500.0" x2="510.0" y2="505.0" stroke="#000000" stroke-width="1"/>
<text x="510.0" y="520.0" text-anchor="middle" font-size="12" fill="#000000">+20</text>
<line x1="65.0" y1="60.0" x2="70.0" y2="60.0" stroke="#000000" stroke-width="1"/>
<text x="62.0" y="64.0" text-anchor="end" font-size="12" fill="#000000">+20</text>
<text x="290.0" y="542.0" text-anchor="middle" font-size="13" fill="#000000">dX east-west (arcsec)</text>
<text x="22.0" y="280.0" text-anchor="middle" font-size="13" fill="#000000" transform="rotate(-90 22.0 280.0)">dD north-south (arcsec)</text>
<circle cx="400.0" cy="280.0" r="3" fill="#000000" stroke="#000000" stroke-width="1"><title>#1</title></circle>
<circle cx="235.0" cy="225.0" r="3" fill="none" stroke="#000000" stroke-width="1"><title>#2</title></circle>
<text x="290.0" y="574.0" text-anchor="middle" font-size="12" fill="#000000">circles at 5, 10, 20 arcsec; open markers: mount readings beyond the pole</text>
<text x="290.0" y="596.0" text-anchor="middle" font-size="12" fill="#000000">3 observations, radial RMS 9.50 arcsec, 1 outside the radius</text>
</svg>
"##
        );
    }
}
