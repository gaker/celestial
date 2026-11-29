// The SVG file of GDIST: five histograms in a row on one count scale, each
// with a guide line at its mean.

use std::fmt;

use celestial_pointing::graphs::distribution::{Distribution, DistributionGraph};

use super::{scale, Anchor, Svg};
use crate::axes::signed;
use crate::graphics::Pens;

// A 900 x 390 page; panels 150 wide, 25 apart, bars from y 270 up to y 70.
const PANEL_WIDTH: f64 = 150.0;
const PANEL_STEP: f64 = 175.0;
const LEFT: f64 = 25.0;
const BASE: f64 = 270.0;
const TOP: f64 = 70.0;

pub(super) fn distributions(
    graph: &DistributionGraph,
    title: &str,
    pens: Pens,
) -> Result<String, fmt::Error> {
    let mut svg = Svg::new(900.0, 390.0, pens)?;
    svg.text((450.0, 32.0), Anchor::Middle, 16, title)?;
    let peak = graph
        .distributions
        .iter()
        .flat_map(|d| d.counts.iter().copied())
        .max()
        .unwrap_or(0);
    for (i, distribution) in graph.distributions.iter().enumerate() {
        panel(&mut svg, distribution, peak, LEFT + i as f64 * PANEL_STEP)?;
    }
    let observations = graph.distributions.first().map_or(0, |d| d.values.len());
    let bins = graph.distributions.first().map_or(0, |d| d.counts.len());
    svg.text(
        (450.0, 358.0),
        Anchor::Middle,
        12,
        "X east-west, D north-south, S left-right, Z up-down, R total, in arcsec",
    )?;
    let summary = format!("{observations} observations, {bins} bins, tallest bin {peak}");
    svg.text((450.0, 378.0), Anchor::Middle, 12, &summary)?;
    svg.finish()
}

fn panel(svg: &mut Svg, distribution: &Distribution, peak: usize, left: f64) -> fmt::Result {
    let right = left + PANEL_WIDTH;
    let range = (distribution.low, distribution.high);
    let bins = distribution.counts.len().max(1);
    let width = PANEL_WIDTH / bins as f64;
    for (bin, &count) in distribution.counts.iter().enumerate() {
        if count == 0 || peak == 0 {
            continue;
        }
        let height = count as f64 / peak as f64 * (BASE - TOP);
        let x = left + bin as f64 * width;
        svg.bar(x + 1.0, BASE - height, width - 2.0, height)?;
    }
    svg.line((left, BASE), (right, BASE), false)?;
    let mean = scale(distribution.mean, range, (left, right));
    svg.line((mean, TOP), (mean, BASE), true)?;
    let code = distribution.component.code().to_string();
    svg.text(
        (left + PANEL_WIDTH / 2.0, TOP - 12.0),
        Anchor::Middle,
        14,
        &code,
    )?;
    svg.text(
        (left, BASE + 16.0),
        Anchor::Start,
        11,
        &signed(distribution.low),
    )?;
    svg.text(
        (right, BASE + 16.0),
        Anchor::End,
        11,
        &signed(distribution.high),
    )?;
    if distribution.low < 0.0 {
        let zero = scale(0.0, range, (left, right));
        svg.line((zero, BASE), (zero, BASE + 5.0), false)?;
        svg.text((zero, BASE + 16.0), Anchor::Middle, 11, "0")?;
    }
    let mean_text = format!("mean {:+.2}", distribution.mean);
    let sd_text = format!("sd {:.2}", distribution.sd);
    svg.text((left, BASE + 38.0), Anchor::Start, 12, &mean_text)?;
    svg.text((left, BASE + 56.0), Anchor::Start, 12, &sd_text)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graphics::fixtures;

    #[test]
    fn distributions_svg() {
        let text = distributions(&fixtures::distribution_graph(), "GDIST", Pens::Color).unwrap();
        assert_eq!(
            text,
            r##"<svg xmlns="http://www.w3.org/2000/svg" version="1.1" width="900" height="390" viewBox="0 0 900 390" font-family="sans-serif">
<rect x="0" y="0" width="900" height="390" fill="#ffffff"/>
<text x="450.0" y="32.0" text-anchor="middle" font-size="16" fill="#000000">GDIST</text>
<rect x="26.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<rect x="76.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<rect x="126.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<line x1="25.0" y1="270.0" x2="175.0" y2="270.0" stroke="#000000" stroke-width="1"/>
<line x1="115.0" y1="70.0" x2="115.0" y2="270.0" stroke="#8c8c8c" stroke-width="1"/>
<text x="100.0" y="58.0" text-anchor="middle" font-size="14" fill="#000000">X</text>
<text x="25.0" y="286.0" text-anchor="start" font-size="11" fill="#000000">-5</text>
<text x="175.0" y="286.0" text-anchor="end" font-size="11" fill="#000000">+5</text>
<line x1="100.0" y1="270.0" x2="100.0" y2="275.0" stroke="#000000" stroke-width="1"/>
<text x="100.0" y="286.0" text-anchor="middle" font-size="11" fill="#000000">0</text>
<text x="25.0" y="308.0" text-anchor="start" font-size="12" fill="#000000">mean +1.00</text>
<text x="25.0" y="326.0" text-anchor="start" font-size="12" fill="#000000">sd 2.50</text>
<rect x="201.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<rect x="251.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<rect x="301.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<line x1="200.0" y1="270.0" x2="350.0" y2="270.0" stroke="#000000" stroke-width="1"/>
<line x1="290.0" y1="70.0" x2="290.0" y2="270.0" stroke="#8c8c8c" stroke-width="1"/>
<text x="275.0" y="58.0" text-anchor="middle" font-size="14" fill="#000000">D</text>
<text x="200.0" y="286.0" text-anchor="start" font-size="11" fill="#000000">-5</text>
<text x="350.0" y="286.0" text-anchor="end" font-size="11" fill="#000000">+5</text>
<line x1="275.0" y1="270.0" x2="275.0" y2="275.0" stroke="#000000" stroke-width="1"/>
<text x="275.0" y="286.0" text-anchor="middle" font-size="11" fill="#000000">0</text>
<text x="200.0" y="308.0" text-anchor="start" font-size="12" fill="#000000">mean +1.00</text>
<text x="200.0" y="326.0" text-anchor="start" font-size="12" fill="#000000">sd 2.50</text>
<rect x="376.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<rect x="426.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<rect x="476.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<line x1="375.0" y1="270.0" x2="525.0" y2="270.0" stroke="#000000" stroke-width="1"/>
<line x1="465.0" y1="70.0" x2="465.0" y2="270.0" stroke="#8c8c8c" stroke-width="1"/>
<text x="450.0" y="58.0" text-anchor="middle" font-size="14" fill="#000000">S</text>
<text x="375.0" y="286.0" text-anchor="start" font-size="11" fill="#000000">-5</text>
<text x="525.0" y="286.0" text-anchor="end" font-size="11" fill="#000000">+5</text>
<line x1="450.0" y1="270.0" x2="450.0" y2="275.0" stroke="#000000" stroke-width="1"/>
<text x="450.0" y="286.0" text-anchor="middle" font-size="11" fill="#000000">0</text>
<text x="375.0" y="308.0" text-anchor="start" font-size="12" fill="#000000">mean +1.00</text>
<text x="375.0" y="326.0" text-anchor="start" font-size="12" fill="#000000">sd 2.50</text>
<rect x="551.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<rect x="601.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<rect x="651.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<line x1="550.0" y1="270.0" x2="700.0" y2="270.0" stroke="#000000" stroke-width="1"/>
<line x1="640.0" y1="70.0" x2="640.0" y2="270.0" stroke="#8c8c8c" stroke-width="1"/>
<text x="625.0" y="58.0" text-anchor="middle" font-size="14" fill="#000000">Z</text>
<text x="550.0" y="286.0" text-anchor="start" font-size="11" fill="#000000">-5</text>
<text x="700.0" y="286.0" text-anchor="end" font-size="11" fill="#000000">+5</text>
<line x1="625.0" y1="270.0" x2="625.0" y2="275.0" stroke="#000000" stroke-width="1"/>
<text x="625.0" y="286.0" text-anchor="middle" font-size="11" fill="#000000">0</text>
<text x="550.0" y="308.0" text-anchor="start" font-size="12" fill="#000000">mean +1.00</text>
<text x="550.0" y="326.0" text-anchor="start" font-size="12" fill="#000000">sd 2.50</text>
<rect x="726.0" y="170.0" width="48.0" height="100.0" fill="#1f5fbf"/>
<rect x="776.0" y="70.0" width="48.0" height="200.0" fill="#1f5fbf"/>
<line x1="725.0" y1="270.0" x2="875.0" y2="270.0" stroke="#000000" stroke-width="1"/>
<line x1="755.0" y1="70.0" x2="755.0" y2="270.0" stroke="#8c8c8c" stroke-width="1"/>
<text x="800.0" y="58.0" text-anchor="middle" font-size="14" fill="#000000">R</text>
<text x="725.0" y="286.0" text-anchor="start" font-size="11" fill="#000000">0</text>
<text x="875.0" y="286.0" text-anchor="end" font-size="11" fill="#000000">+5</text>
<text x="725.0" y="308.0" text-anchor="start" font-size="12" fill="#000000">mean +1.00</text>
<text x="725.0" y="326.0" text-anchor="start" font-size="12" fill="#000000">sd 2.50</text>
<text x="450.0" y="358.0" text-anchor="middle" font-size="12" fill="#000000">X east-west, D north-south, S left-right, Z up-down, R total, in arcsec</text>
<text x="450.0" y="378.0" text-anchor="middle" font-size="12" fill="#000000">3 observations, 3 bins, tallest bin 2</text>
</svg>
"##
        );
    }
}
