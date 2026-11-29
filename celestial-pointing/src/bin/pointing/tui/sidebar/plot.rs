// G and GSCAT with the axes, tick labels and captions of the terminal
// plots, around a braille canvas that canvas.rs paints.

use ratatui::layout::Rect;
use ratatui::text::Line;
use ratatui::widgets::Paragraph;
use ratatui::Frame;

use celestial_pointing::graphs::scatter::ScatterGraph;
use celestial_pointing::graphs::{GraphPoint, ResidualGraph};

use super::canvas::draw_canvas;
use super::notice;
use super::select::PlotFrame;
use super::views::Views;
use crate::axes::{
    centered, circle_radii, component_label, coordinate_label, left_out, number, scatter_labels,
    signed, x_ticks, y_ticks,
};
use crate::format::graphs::tick_labels;
use crate::tui::theme::Theme;

// The rows a plot needs besides its canvas: the label above, and the axis,
// the tick labels and the label below.
const FRAME_ROWS: u16 = 4;
const MIN_CANVAS_ROWS: u16 = 3;

pub(super) struct Plot {
    y_label: String,
    x_label: String,
    pub(super) x_bounds: [f64; 2],
    pub(super) y_bounds: [f64; 2],
    x_ticks: Vec<(f64, String)>,
    y_ticks: Vec<(f64, String)>,
    // The observation number and position of each point inside the
    // bounds, shown as dots or, for a scatter diagram, as bullets.
    pub(super) points: Vec<(usize, f64, f64)>,
    pub(super) bullets: bool,
    // A scatter diagram's circles, its crosshair and its square aspect.
    pub(super) circles: Vec<f64>,
    pub(super) scatter: bool,
    footer: Vec<String>,
}

// Draws G, or GSCAT when `scatter`, with observation `selected` marked.
// The frame is where the canvas was drawn, None when nothing was plotted.
pub(super) fn draw(
    frame: &mut Frame<'_>,
    area: Rect,
    views: &Views,
    scatter: bool,
    selected: Option<usize>,
    theme: Theme,
) -> Option<PlotFrame> {
    let plot = match (scatter, &views.scatter, &views.residuals) {
        (true, Ok(graph), _) => scatter_plot(graph),
        (false, _, Ok(graph)) => residual_plot(graph),
        (true, Err(message), _) | (false, _, Err(message)) => {
            notice(frame, area, message, theme);
            return None;
        }
    };
    draw_plot(frame, area, &plot, selected, theme)
}

fn residual_plot(graph: &ResidualGraph) -> Plot {
    let (low, high) = graph.x_range;
    let scale = graph.scale;
    let inside = |p: &&GraphPoint| (low..=high).contains(&p.x) && (-scale..=scale).contains(&p.y);
    let points: Vec<(usize, f64, f64)> = graph
        .points
        .iter()
        .filter(inside)
        .map(|p| (p.number, p.x, p.y))
        .collect();
    let all = graph.points.len();
    let off_scale = all - points.len();
    Plot {
        y_label: component_label(graph.component),
        x_label: coordinate_label(graph.coordinate),
        x_bounds: [low, high],
        y_bounds: [-scale, scale],
        x_ticks: x_ticks(graph.coordinate, graph.x_range)
            .into_iter()
            .map(|t| (t, number(t)))
            .collect(),
        y_ticks: y_ticks(scale).into_iter().map(|t| (t, signed(t))).collect(),
        points,
        bullets: false,
        circles: Vec::new(),
        scatter: false,
        footer: vec![format!(
            "{} observations, scale {} arcsec{}",
            all,
            number(scale),
            left_out(off_scale, "off scale")
        )],
    }
}

fn scatter_plot(graph: &ScatterGraph) -> Plot {
    let radius = graph.radius;
    let all = graph.points.len();
    let points: Vec<(usize, f64, f64)> = graph
        .points
        .iter()
        .filter(|p| p.x * p.x + p.y * p.y <= radius * radius)
        .map(|p| (p.number, p.x, p.y))
        .collect();
    let radii = circle_radii(radius);
    let (x_name, y_name) = scatter_labels(graph.kind);
    let ticks: Vec<(f64, String)> = [-radius, 0.0, radius]
        .into_iter()
        .map(|t| (t, signed(t)))
        .collect();
    let circles: Vec<String> = radii.iter().map(|&r| number(r)).collect();
    Plot {
        y_label: y_name.to_string(),
        x_label: x_name.to_string(),
        x_bounds: [-radius, radius],
        y_bounds: [-radius, radius],
        x_ticks: ticks.clone(),
        y_ticks: ticks,
        footer: vec![
            format!("circles at {} arcsec", circles.join(", ")),
            format!(
                "{all} observations, radial RMS {:.2} arcsec{}",
                graph.radial_rms,
                left_out(all - points.len(), "outside the radius")
            ),
        ],
        points,
        bullets: true,
        circles: radii,
        scatter: true,
    }
}

// Draws `plot` in `area`, or a notice when the area is too small.
fn draw_plot(
    frame: &mut Frame<'_>,
    area: Rect,
    plot: &Plot,
    selected: Option<usize>,
    theme: Theme,
) -> Option<PlotFrame> {
    let gutter = plot
        .y_ticks
        .iter()
        .map(|(_, label)| label.chars().count())
        .max()
        .unwrap_or(0)
        + 2;
    let gutter = u16::try_from(gutter).unwrap_or(area.width);
    let footer = u16::try_from(plot.footer.len()).unwrap_or(0);
    let (mut rows, mut columns) = (
        area.height.saturating_sub(FRAME_ROWS + footer),
        area.width.saturating_sub(gutter),
    );
    if plot.scatter {
        rows = rows.min(columns / 2);
        columns = rows * 2;
    }
    if rows < MIN_CANVAS_ROWS || columns < 2 * MIN_CANVAS_ROWS {
        notice(frame, area, "Too small to plot.", theme);
        return None;
    }
    let canvas = Rect::new(area.x + gutter, area.y + 1, columns, rows);
    let line = |row: u16| Rect::new(area.x, area.y + row, area.width, 1);
    frame.render_widget(Paragraph::new(plot.y_label.clone()), line(0));
    draw_y_axis(frame, plot, canvas, gutter);
    draw_x_axis(frame, plot, canvas, gutter, line(rows + 1), line(rows + 2));
    let x_label = centered(&plot.x_label, usize::from(gutter + columns));
    frame.render_widget(Paragraph::new(x_label), line(rows + 3));
    for (index, text) in plot.footer.iter().enumerate() {
        let row = rows + FRAME_ROWS + u16::try_from(index).unwrap_or(0);
        frame.render_widget(Paragraph::new(text.clone()), line(row));
    }
    draw_canvas(frame, plot, canvas, selected, theme);
    Some(PlotFrame {
        canvas,
        x_bounds: plot.x_bounds,
        y_bounds: plot.y_bounds,
        points: plot.points.clone(),
    })
}

// The tick labels left of the canvas, at the rows of their values.
fn draw_y_axis(frame: &mut Frame<'_>, plot: &Plot, canvas: Rect, gutter: u16) {
    let width = usize::from(gutter.saturating_sub(2));
    let [low, high] = plot.y_bounds;
    let lines: Vec<Line<'_>> = (0..canvas.height)
        .map(|row| {
            let tick = plot
                .y_ticks
                .iter()
                .find(|(value, _)| cell_of(high - value, high - low, canvas.height) == row);
            match tick {
                Some((_, label)) => Line::raw(format!("{label:>width$} ┤")),
                None => Line::raw(format!("{:width$} │", "")),
            }
        })
        .collect();
    let area = Rect::new(canvas.x - gutter, canvas.y, gutter, canvas.height);
    frame.render_widget(Paragraph::new(lines), area);
}

// The axis under the canvas with a tick at each value, and the labels.
fn draw_x_axis(
    frame: &mut Frame<'_>,
    plot: &Plot,
    canvas: Rect,
    gutter: u16,
    axis_row: Rect,
    label_row: Rect,
) {
    let [low, high] = plot.x_bounds;
    let cells: Vec<usize> = plot
        .x_ticks
        .iter()
        .map(|(value, _)| usize::from(cell_of(value - low, high - low, canvas.width)))
        .collect();
    let axis: String = (0..usize::from(canvas.width))
        .map(|c| if cells.contains(&c) { '┬' } else { '─' })
        .collect();
    let pad = usize::from(gutter) - 1;
    frame.render_widget(Paragraph::new(format!("{:pad$}└{axis}", "")), axis_row);
    let labels: Vec<String> = plot.x_ticks.iter().map(|(_, l)| l.clone()).collect();
    let text = tick_labels(usize::from(gutter), &cells, &labels);
    frame.render_widget(Paragraph::new(text.trim_end().to_string()), label_row);
}

// The cell, of `cells`, at `offset` along an axis `span` long.
pub(super) fn cell_of(offset: f64, span: f64, cells: u16) -> u16 {
    if span.is_nan() || span <= 0.0 || cells == 0 {
        return 0;
    }
    let last = f64::from(cells - 1);
    libm::round((offset / span * last).clamp(0.0, last)) as u16
}
