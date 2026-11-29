// GDIST: the terminal plot's histograms, laid out in as many columns as fit.
// When they do not fit in the height, the last row says so.

use ratatui::layout::Rect;
use ratatui::text::Line;
use ratatui::widgets::Paragraph;
use ratatui::Frame;

use super::views::Views;
use crate::format::histograms::{panels, summary, PANEL_COLUMNS};

const CLIPPED: &str = "More below: F7 widens the sidebar.";

pub(super) fn draw(
    frame: &mut Frame<'_>,
    area: Rect,
    views: &Views,
    theme: crate::tui::theme::Theme,
) {
    let graph = match &views.distributions {
        Ok(graph) => graph,
        Err(message) => return super::notice(frame, area, message, theme),
    };
    let panels = panels(graph);
    let per_row = (usize::from(area.width) + 1) / (PANEL_COLUMNS + 1);
    let mut lines: Vec<Line<'_>> = Vec::new();
    for group in panels.chunks(per_row.max(1)) {
        let height = group.first().map_or(0, Vec::len);
        for row in 0..height {
            let cells: Vec<&str> = group.iter().map(|panel| panel[row].as_str()).collect();
            lines.push(Line::raw(cells.join(" ").trim_end().to_string()));
        }
        lines.push(Line::raw(""));
    }
    lines.extend(summary(graph).into_iter().map(Line::raw));
    let height = usize::from(area.height);
    if lines.len() > height && height > 0 {
        lines.truncate(height - 1);
        lines.push(Line::styled(CLIPPED, theme.dim()));
    }
    frame.render_widget(Paragraph::new(lines), area);
}
