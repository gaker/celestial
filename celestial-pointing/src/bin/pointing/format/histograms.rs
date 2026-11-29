// The terminal plot of GDIST: one braille histogram per component, side by
// side, on one count scale.

use celestial_pointing::graphs::distribution::{Distribution, DistributionGraph};

use super::braille::Canvas;
use crate::axes::signed;

// Each histogram is 13 x 10 cells: 26 dots across and 40 down.
pub(crate) const PANEL_COLUMNS: usize = 13;
const PANEL_ROWS: usize = 10;
const PANEL_DOTS: usize = 2 * PANEL_COLUMNS;
const BAR_DOTS: usize = 4 * PANEL_ROWS;

pub(super) fn distributions(graph: &DistributionGraph, title: &str) -> String {
    let panels = panels(graph);
    let mut text = format!("\n{title}\n");
    let height = panels.first().map_or(0, Vec::len);
    for row in 0..height {
        let cells: Vec<&str> = panels.iter().map(|p| p[row].as_str()).collect();
        text.push_str(cells.join(" ").trim_end());
        text.push('\n');
    }
    for line in summary(graph) {
        text.push_str(&line);
        text.push('\n');
    }
    text.push('\n');
    text
}

// The lines of each component's histogram, on one count scale.
pub(crate) fn panels(graph: &DistributionGraph) -> Vec<Vec<String>> {
    let peak = peak(graph);
    graph.distributions.iter().map(|d| panel(d, peak)).collect()
}

// The legend and the counts under the histograms.
pub(crate) fn summary(graph: &DistributionGraph) -> [String; 2] {
    let observations = graph.distributions.first().map_or(0, |d| d.values.len());
    let bins = graph.distributions.first().map_or(0, |d| d.counts.len());
    [
        "X east-west, D north-south, S left-right, Z up-down, R total, in arcsec".to_string(),
        format!(
            "{observations} observations, {bins} bins, tallest bin {}",
            peak(graph)
        ),
    ]
}

// The tallest bin of any histogram.
fn peak(graph: &DistributionGraph) -> usize {
    graph
        .distributions
        .iter()
        .flat_map(|d| d.counts.iter().copied())
        .max()
        .unwrap_or(0)
}

// The lines of one histogram: its letter, the bars, the axis, the range,
// the mean and the standard deviation, each PANEL_COLUMNS wide. The bars
// are contiguous, each the same whole number of dots wide; the axis and the
// range cover the cells the bars use.
fn panel(distribution: &Distribution, peak: usize) -> Vec<String> {
    let bins = distribution.counts.len().max(1);
    let bin_dots = PANEL_DOTS / bins;
    let mut canvas = Canvas::new(PANEL_COLUMNS, PANEL_ROWS);
    for (bin, &count) in distribution.counts.iter().enumerate() {
        let height = bar_height(count, peak);
        for x in bin * bin_dots..(bin + 1) * bin_dots {
            for y in BAR_DOTS - height..BAR_DOTS {
                canvas.dot(x, y);
            }
        }
    }
    let used = (bins * bin_dots).div_ceil(2);
    let letter = distribution.component.code().to_string();
    let mut lines = vec![format!("{letter:^used$}")];
    lines.extend(canvas.lines());
    lines.push(axis(distribution, used));
    lines.push(range(distribution, used));
    lines.push(format!("m {:+.2}", distribution.mean));
    lines.push(format!("sd {:.2}", distribution.sd));
    lines
        .into_iter()
        .map(|line| format!("{line:<PANEL_COLUMNS$}"))
        .collect()
}

// Dots of bar height, at least one for a bin that is not empty.
fn bar_height(count: usize, peak: usize) -> usize {
    if count == 0 || peak == 0 {
        return 0;
    }
    let height = libm::round(count as f64 / peak as f64 * BAR_DOTS as f64) as usize;
    height.clamp(1, BAR_DOTS)
}

// The baseline under the `used` cells, with a tick at zero.
fn axis(distribution: &Distribution, used: usize) -> String {
    let zero = if distribution.low < 0.0 { used / 2 } else { 0 };
    (0..used)
        .map(|c| if c == zero { '┴' } else { '─' })
        .collect()
}

// The low end of the range at the left and the high end at the right of
// the `used` cells, or of the panel when they do not fit.
fn range(distribution: &Distribution, used: usize) -> String {
    let low = signed(distribution.low);
    let high = signed(distribution.high);
    let width = used.max(low.chars().count() + high.chars().count() + 1);
    let gap = width - low.chars().count();
    format!("{low}{high:>gap$}")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graphics::fixtures;

    // One value in each of three bins, and the total's 1, 2, 0: the bars
    // are half and full height.
    #[test]
    fn distributions_text() {
        let text = distributions(&fixtures::distribution_graph(), "GDIST");
        assert_eq!(
            text,
            r##"
GDIST
     X             D             S             Z             R
                                                            ⣿⣿⣿⣿
                                                            ⣿⣿⣿⣿
                                                            ⣿⣿⣿⣿
                                                            ⣿⣿⣿⣿
                                                            ⣿⣿⣿⣿
⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿
⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿
⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿
⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿
⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿  ⣿⣿⣿⣿⣿⣿⣿⣿
──────┴─────  ──────┴─────  ──────┴─────  ──────┴─────  ┴───────────
-5        +5  -5        +5  -5        +5  -5        +5  0         +5
m +1.00       m +1.00       m +1.00       m +1.00       m +1.00
sd 2.50       sd 2.50       sd 2.50       sd 2.50       sd 2.50
X east-west, D north-south, S left-right, Z up-down, R total, in arcsec
3 observations, 3 bins, tallest bin 2

"##
        );
    }
}
