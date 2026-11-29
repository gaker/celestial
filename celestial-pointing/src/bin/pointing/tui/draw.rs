// Drawing the screen from the app's state.

use ratatui::layout::{Position, Rect};
use ratatui::style::Style;
use ratatui::symbols::border;
use ratatui::text::{Line, Span};
use ratatui::widgets::{Block, Borders, Clear, Paragraph, Wrap};
use ratatui::Frame;

use super::app::{App, Focus};
use super::help::help_lines;
use super::layout::areas;
use super::scrollback::LineKind;
use crate::completion::command_description;

// The most candidates the completion popup shows at once.
const POPUP_ROWS: usize = 8;
// The width the popup takes when the input line is narrower.
const POPUP_WIDTH: u16 = 72;

pub(crate) fn draw(frame: &mut Frame<'_>, app: &mut App) {
    let size = frame.area();
    app.areas = areas(size, app.sidebar_size);
    if !app.areas.fits {
        let notice = Paragraph::new("Terminal too small").wrap(Wrap { trim: true });
        frame.render_widget(notice, size);
        return;
    }
    if app.areas.session_block.width > 0 {
        draw_session(frame, app);
        draw_input(frame, app);
    }
    if app.areas.sidebar.width > 0 {
        super::sidebar::draw(frame, app);
    }
    let status_width = usize::from(app.areas.status.width);
    let status = Paragraph::new(app.status.text(status_width)).style(app.theme.status());
    frame.render_widget(status, app.areas.status);
    draw_popup(frame, app);
    draw_help(frame, app);
}

pub(crate) fn border_style(app: &App, focus: Focus) -> Style {
    if app.focus == focus {
        app.theme.accent()
    } else {
        Style::new()
    }
}

fn draw_session(frame: &mut Frame<'_>, app: &App) {
    let area = app.areas.session;
    let title = if app.scrollback.following() {
        " Session ".to_string()
    } else {
        " Session (scrolled up: PgDn) ".to_string()
    };
    let block = Block::new()
        .borders(Borders::TOP | Borders::LEFT | Borders::RIGHT)
        .border_style(border_style(app, Focus::Input))
        .title(title);
    frame.render_widget(block, app.areas.session_block);
    let shown = app.scrollback.shown(usize::from(area.width));
    let height = usize::from(area.height);
    let first = app.scrollback.first_shown(shown.len(), height);
    let lines: Vec<Line<'_>> = shown
        .iter()
        .skip(first)
        .take(height)
        .map(|line| Line::styled(line.text.clone(), line_style(app, line.kind)))
        .collect();
    frame.render_widget(Paragraph::new(lines), area);
}

fn line_style(app: &App, kind: LineKind) -> Style {
    match kind {
        LineKind::Command => app.theme.command(),
        LineKind::Echo => app.theme.dim(),
        LineKind::Output => Style::new(),
        LineKind::Error => app.theme.error(),
        LineKind::Note => app.theme.note(),
    }
}

fn draw_input(frame: &mut Frame<'_>, app: &App) {
    let joined = border::Set {
        top_left: "├",
        top_right: "┤",
        ..border::PLAIN
    };
    let block = Block::bordered()
        .border_set(joined)
        .border_style(border_style(app, Focus::Input));
    frame.render_widget(block, app.areas.input_block);
    let area = app.areas.input;
    let (prefix, text, cursor) = input_text(app);
    let before = prefix.chars().count() + text[..cursor].chars().count();
    let width = usize::from(area.width);
    let skip = (before + 1).saturating_sub(width);
    let shown: String = format!("{prefix}{text}").chars().skip(skip).collect();
    frame.render_widget(Paragraph::new(shown), area);
    let hint = Paragraph::new(hint_text(app)).style(app.theme.dim());
    frame.render_widget(hint, app.areas.hint);
    if app.focus == Focus::Input && app.help.is_none() {
        let column = u16::try_from(before - skip).unwrap_or(area.width);
        frame.set_cursor_position(Position::new(area.x + column.min(area.width), area.y));
    }
}

// The prompt, the text and the cursor's byte offset in the text.
fn input_text(app: &App) -> (String, String, usize) {
    if let Some(search) = app.input.search() {
        let entries = app.history.entries();
        let found = search
            .found
            .and_then(|index| entries.get(index).copied())
            .unwrap_or_default();
        let prefix = format!("(reverse-i-search)`{}': ", search.query);
        return (prefix, found.to_string(), found.len());
    }
    let prompt = if app.pending.is_empty() { "*" } else { " " };
    (
        prompt.to_string(),
        app.input.text().to_string(),
        app.input.cursor(),
    )
}

// The arguments of the command being typed, from its HELP line, or the
// keys to start with.
fn hint_text(app: &App) -> String {
    if app.input.is_empty() {
        return "F1 help · Tab completes · F6 sidebar".to_string();
    }
    let name = app.typed_command();
    let name = name.strip_prefix('.').map_or(name.as_str(), |_| "CALL");
    command_description(name)
        .map(|help| help.split(": ").next().unwrap_or(help).to_string())
        .unwrap_or_default()
}

fn draw_popup(frame: &mut Frame<'_>, app: &App) {
    let Some(popup) = &app.popup else {
        return;
    };
    let input = app.areas.input;
    let rows = popup.candidates.len().min(POPUP_ROWS);
    let first = popup.selected.saturating_sub(rows.saturating_sub(1));
    let lines: Vec<Line<'_>> = popup
        .candidates
        .iter()
        .enumerate()
        .skip(first)
        .take(rows)
        .map(|(index, candidate)| {
            let style = if index == popup.selected {
                app.theme.selected()
            } else {
                Style::new()
            };
            let mut spans = vec![Span::styled(format!("{:<8}", candidate.display), style)];
            if let Some(description) = candidate.description {
                let rest = description.split_once(": ").map_or(description, |(_, r)| r);
                spans.push(Span::styled(format!("  {rest}"), app.theme.dim()));
            }
            Line::from(spans)
        })
        .collect();
    let height = u16::try_from(rows).unwrap_or(0) + 2;
    let top = input.y.saturating_sub(height);
    // As wide as the input line, or wider over the sidebar to show more of
    // the descriptions.
    let x = input.x + 1;
    let room = frame.area().width.saturating_sub(x);
    let width = input.width.saturating_sub(1).max(POPUP_WIDTH.min(room));
    let area = Rect::new(x, top, width, height.min(input.y));
    frame.render_widget(Clear, area);
    let title = format!(" {} of {} ", popup.selected + 1, popup.candidates.len());
    let block = Block::bordered()
        .title(title)
        .border_style(app.theme.accent());
    frame.render_widget(Paragraph::new(lines).block(block), area);
}

fn draw_help(frame: &mut Frame<'_>, app: &App) {
    let Some(scroll) = app.help else {
        return;
    };
    let size = frame.area();
    let area = Rect::new(
        size.x + size.width / 20,
        size.y + size.height / 20,
        size.width - size.width / 10,
        size.height - size.height / 10,
    );
    frame.render_widget(Clear, area);
    let block = Block::bordered()
        .title(" Help: Esc closes, Up and Down scroll ")
        .border_style(app.theme.accent());
    let width = usize::from(area.width.saturating_sub(2));
    let lines: Vec<Line<'_>> = help_lines(width).into_iter().map(Line::from).collect();
    let help = Paragraph::new(lines).block(block).scroll((scroll, 0));
    frame.render_widget(help, area);
}
