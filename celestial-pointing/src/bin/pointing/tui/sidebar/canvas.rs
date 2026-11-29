// Painting a plot's canvas in braille: the guides (G's zero line, or a
// scatter diagram's crosshair and circles), the points, and the selected
// point.

use ratatui::layout::Rect;
use ratatui::style::{Color, Style};
use ratatui::symbols::Marker;
use ratatui::text::Span;
use ratatui::widgets::canvas::{Canvas, Circle, Context, Points};
use ratatui::Frame;

use super::plot::Plot;
use crate::tui::theme::Theme;

pub(super) fn draw_canvas(
    frame: &mut Frame<'_>,
    plot: &Plot,
    area: Rect,
    selected: Option<usize>,
    theme: Theme,
) {
    let coords: Vec<(f64, f64)> = plot.points.iter().map(|&(_, x, y)| (x, y)).collect();
    let mark = plot.points.iter().find(|p| Some(p.0) == selected);
    let canvas = Canvas::default()
        .marker(Marker::Braille)
        .x_bounds(plot.x_bounds)
        .y_bounds(plot.y_bounds)
        .paint(|ctx| {
            draw_guides(ctx, plot, area, theme.guide_color());
            ctx.layer();
            let color = theme.point_color();
            if plot.bullets {
                for &(x, y) in &coords {
                    ctx.print(x, y, Span::styled("•", Style::new().fg(color)));
                }
            } else {
                ctx.draw(&Points {
                    coords: &coords,
                    color,
                });
            }
            if let Some(&(_, x, y)) = mark {
                ctx.layer();
                ctx.print(x, y, Span::styled("●", theme.highlight()));
            }
        });
    frame.render_widget(canvas, area);
}

// G's dotted zero line, or a scatter diagram's dotted crosshair and its
// circles.
fn draw_guides(ctx: &mut Context<'_>, plot: &Plot, area: Rect, color: Color) {
    let [low, high] = plot.x_bounds;
    let step = (high - low) / f64::from(area.width.max(1));
    let dots: Vec<(f64, f64)> = (0..=area.width)
        .map(|i| (low + f64::from(i) * step, 0.0))
        .collect();
    ctx.draw(&Points {
        coords: &dots,
        color,
    });
    if !plot.scatter {
        return;
    }
    let crossing: Vec<(f64, f64)> = dots.iter().map(|&(x, y)| (y, x)).collect();
    ctx.draw(&Points {
        coords: &crossing,
        color,
    });
    for &radius in &plot.circles {
        ctx.draw(&Circle {
            x: 0.0,
            y: 0.0,
            radius,
            color,
        });
    }
}
