// The Model tab: each term's value and sigma, and a bar one cell per sigma
// of strength (|value| / sigma), up to ten. Terms below two sigma are weak
// and dimmed; fixed terms have no sigma.

use ratatui::layout::Rect;
use ratatui::style::Style;
use ratatui::text::Line;
use ratatui::widgets::Paragraph;
use ratatui::Frame;

use celestial_pointing::model::ModelTerm;

use super::views::Views;
use crate::tui::theme::Theme;

const WEAK_BELOW: f64 = 2.0;
const BAR_CELLS: f64 = 10.0;
// Bars of one to seven eighths of a cell.
const EIGHTHS: [char; 7] = ['▏', '▎', '▍', '▌', '▋', '▊', '▉'];

pub(super) fn draw(
    frame: &mut Frame<'_>,
    area: Rect,
    views: &Views,
    selected: usize,
    theme: Theme,
) {
    if views.terms.is_empty() {
        return super::notice(frame, area, "No model terms: run USE.", theme);
    }
    let caption = if views.fitted {
        "   #  term        value    sigma  strength"
    } else {
        "   #  term        value  (no fit: FIT for sigmas)"
    };
    let mut lines = vec![Line::styled(caption, theme.dim())];
    let rows = usize::from(area.height.saturating_sub(1));
    let first = selected.saturating_sub(rows.saturating_sub(1));
    for (index, term) in views.terms.iter().enumerate().skip(first).take(rows) {
        let style = if index == selected {
            theme.selected()
        } else if is_weak(term, views.fitted) {
            theme.dim()
        } else {
            Style::new()
        };
        lines.push(Line::styled(term_row(index, term, views.fitted), style));
    }
    frame.render_widget(Paragraph::new(lines), area);
}

fn term_row(index: usize, term: &ModelTerm, fitted: bool) -> String {
    let head = format!("{:>4}  {:<8}{:>+9.2}", index + 1, term.name, term.value);
    if term.fixed {
        return format!("{head}    fixed");
    }
    match (term.sigma, fitted) {
        (Some(sigma), true) => {
            // A zero sigma draws a full bar.
            let strength = term.strength().unwrap_or(f64::INFINITY);
            let weak = if strength < WEAK_BELOW { " weak" } else { "" };
            format!("{head} {sigma:>8.3}  {}{weak}", bar(strength))
        }
        _ => head,
    }
}

fn is_weak(term: &ModelTerm, fitted: bool) -> bool {
    !term.fixed
        && fitted
        && term
            .strength()
            .is_some_and(|strength| strength < WEAK_BELOW)
}

// Whole cells and an eighth-cell remainder for `strength`, up to ten cells.
fn bar(strength: f64) -> String {
    if !strength.is_finite() {
        return "█".repeat(BAR_CELLS as usize);
    }
    let eighths = libm::round(strength.clamp(0.0, BAR_CELLS) * 8.0) as usize;
    let mut text = "█".repeat(eighths / 8);
    if let Some(&part) = (eighths % 8).checked_sub(1).and_then(|i| EIGHTHS.get(i)) {
        text.push(part);
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    fn term(name: &str, value: f64, sigma: Option<f64>, fixed: bool) -> ModelTerm {
        ModelTerm {
            name: name.into(),
            value,
            fixed,
            parallel: false,
            sigma,
        }
    }

    #[test]
    fn bars_count_sigmas_in_eighths() {
        assert_eq!(bar(2.54), "██▌");
        assert_eq!(bar(328.0), "██████████");
        assert_eq!(bar(0.0), "");
        assert_eq!(bar(0.07), "▏");
        assert_eq!(bar(f64::INFINITY), "██████████");
    }

    #[test]
    fn rows_mark_weak_and_fixed_terms() {
        assert_eq!(
            term_row(0, &term("IH", 849.43, Some(2.59), false), true),
            "   1  IH        +849.43    2.590  ██████████"
        );
        assert_eq!(
            term_row(1, &term("HDCD", -2.0, Some(1.6), false), true),
            "   2  HDCD        -2.00    1.600  █▎ weak"
        );
        assert_eq!(
            term_row(2, &term("TF", 0.0, None, true), true),
            "   3  TF          +0.00    fixed"
        );
        assert_eq!(
            term_row(3, &term("ME", 5.0, Some(1.0), false), false),
            "   4  ME          +5.00"
        );
        assert!(is_weak(&term("A", 1.0, Some(1.0), false), true));
        assert!(!is_weak(&term("A", 1.0, Some(1.0), false), false));
    }
}
