// Selecting points and rows, and the command lines that sidebar keys run.

use ratatui::crossterm::event::{KeyCode, MouseButton, MouseEventKind};

use super::{check_screen, click, fitted, press, screen};
use crate::temp_dir::TempDir;
use crate::tui::app::App;
use crate::tui::scrollback::LineKind;
use crate::tui::sidebar::Tab;

// The session's lines of `kind` since line `from`.
fn lines_since(app: &App, from: usize, kind: LineKind) -> Vec<String> {
    app.scrollback.lines()[from..]
        .iter()
        .filter(|line| line.kind == kind)
        .map(|line| line.text.clone())
        .collect()
}

// The probe fit on `tab`, drawn once so that the plot and rows are known,
// with the focus in the sidebar.
fn on_tab(dir: &TempDir, tab: Tab) -> App {
    let mut app = fitted(dir);
    app.sidebar.tab = tab;
    screen(&mut app, 120, 34);
    press(&mut app, KeyCode::F(6));
    app
}

#[test]
fn a_selected_point_is_marked_and_described() {
    let dir = TempDir::new("tui-selected");
    let mut app = on_tab(&dir, Tab::G);
    press(&mut app, KeyCode::Up);
    assert_eq!(app.sidebar.observation, Some(3));
    press(&mut app, KeyCode::Right);
    assert_eq!(app.sidebar.observation, Some(6));
    check_screen(&mut app, "selected-point", 120, 34);
}

#[test]
fn arrows_and_clicks_select_points() {
    let dir = TempDir::new("tui-points");
    let mut app = on_tab(&dir, Tab::Gscat);
    let mut moves = Vec::new();
    for code in [
        KeyCode::Down,
        KeyCode::Left,
        KeyCode::Left,
        KeyCode::Up,
        KeyCode::Right,
    ] {
        press(&mut app, code);
        moves.push(app.sidebar.observation.unwrap_or(0));
    }
    assert_eq!(moves, [6, 4, 4, 1, 5]);
    let Some(plot) = app.sidebar.plot.clone() else {
        panic!("GSCAT drew no plot");
    };
    let canvas = plot.canvas;
    click(
        &mut app,
        MouseEventKind::Down(MouseButton::Left),
        canvas.x,
        canvas.y + canvas.height / 2,
    );
    assert_eq!(app.sidebar.observation, Some(4));
    // The Obs tab selects the same observation.
    press(&mut app, KeyCode::Char('5'));
    let shown = screen(&mut app, 120, 34);
    assert!(shown.contains("#▲"), "{shown}");
    press(&mut app, KeyCode::Down);
    assert_eq!(app.sidebar.observation, Some(5));
}

// `m` masks the selected point and fits again; `u` returns it. Each line
// shows in the session and goes into the history, and the session notes
// the Sky RMS change.
#[test]
fn mask_keys_run_mask_and_fit() {
    let dir = TempDir::new("tui-mask-keys");
    let mut app = on_tab(&dir, Tab::G);
    let from = app.scrollback.lines().len();
    press(&mut app, KeyCode::Char('m'));
    assert_eq!(app.sidebar.observation, None);
    press(&mut app, KeyCode::Up);
    press(&mut app, KeyCode::Char('m'));
    press(&mut app, KeyCode::Char('u'));
    assert_eq!(
        lines_since(&app, from, LineKind::Command),
        ["*MASK 3", "*FIT", "*UNMASK 3", "*FIT"]
    );
    assert_eq!(
        lines_since(&app, from, LineKind::Note),
        ["Sky RMS 1.28 -> 1.37", "Sky RMS 1.37 -> 1.28"]
    );
    let history: Vec<&str> = app.history.entries();
    assert_eq!(
        history[history.len() - 4..],
        ["MASK 3", "FIT", "UNMASK 3", "FIT"]
    );
    assert_eq!(app.status.masked, 0);
}

#[test]
fn enter_on_an_obs_row_toggles_its_mask() {
    let dir = TempDir::new("tui-obs-enter");
    let mut app = on_tab(&dir, Tab::Obs);
    press(&mut app, KeyCode::Down);
    press(&mut app, KeyCode::Down);
    let from = app.scrollback.lines().len();
    press(&mut app, KeyCode::Enter);
    assert_eq!(app.status.masked, 1);
    press(&mut app, KeyCode::Enter);
    assert_eq!(app.status.masked, 0);
    assert_eq!(
        lines_since(&app, from, LineKind::Command),
        ["*MASK 2", "*FIT", "*UNMASK 2", "*FIT"]
    );
}

#[test]
fn model_keys_fix_unfix_and_lose_terms() {
    let dir = TempDir::new("tui-model-keys");
    let mut app = on_tab(&dir, Tab::Model);
    press(&mut app, KeyCode::End);
    let from = app.scrollback.lines().len();
    press(&mut app, KeyCode::Char('f'));
    assert!(app.sidebar.views.terms[4].fixed);
    press(&mut app, KeyCode::Char('u'));
    press(&mut app, KeyCode::Up);
    press(&mut app, KeyCode::Delete);
    assert_eq!(
        lines_since(&app, from, LineKind::Command),
        ["*FIX MA", "*FIT", "*UNFIX MA", "*FIT", "*LOSE ME", "*FIT"]
    );
    let names: Vec<&str> = app
        .sidebar
        .views
        .terms
        .iter()
        .map(|t| t.name.as_str())
        .collect();
    assert_eq!(names, ["IH", "ID", "CH", "MA"]);
    assert_eq!(app.sidebar.term, 3);
    press(&mut app, KeyCode::Char('d'));
    press(&mut app, KeyCode::Char('x'));
    assert_eq!(app.sidebar.views.terms.len(), 3);
}
