// Screens drawn on ratatui's test backend, and the state that keys and the
// mouse change.

use ratatui::backend::TestBackend;
use ratatui::crossterm::event::{
    KeyCode, KeyEvent, KeyModifiers, MouseButton, MouseEvent, MouseEventKind,
};
use ratatui::Terminal;

use super::app::{App, Focus};
use super::draw::draw;
use super::scrollback::Scrollback;
use super::sidebar::obs::Column;
use super::sidebar::{Tab, TABS};
use super::theme::Theme;
use crate::history::SavedHistory;
use crate::shell::fixtures::PROBE;
use crate::temp_dir::TempDir;

mod interaction;
mod worker;

pub(super) fn app() -> App {
    App::new(SavedHistory::read(None).unwrap(), Theme::plain())
}

// The screen's text, each row without trailing blanks.
pub(super) fn screen(app: &mut App, width: u16, height: u16) -> String {
    let mut terminal = Terminal::new(TestBackend::new(width, height)).unwrap();
    terminal.draw(|frame| draw(frame, app)).unwrap();
    let buffer = terminal.backend().buffer();
    let rows: Vec<String> = (0..height)
        .map(|y| {
            let row: String = (0..width).map(|x| buffer[(x, y)].symbol()).collect();
            row.trim_end().to_string()
        })
        .collect();
    rows.join("\n") + "\n"
}

// Presses a key and waits for any lines it runs on the worker.
pub(super) fn press(app: &mut App, code: KeyCode) {
    app.key(KeyEvent::new(code, KeyModifiers::NONE)).unwrap();
    app.wait().unwrap();
}

pub(super) fn ctrl(app: &mut App, c: char) {
    app.key(KeyEvent::new(KeyCode::Char(c), KeyModifiers::CONTROL))
        .unwrap();
    app.wait().unwrap();
}

pub(super) fn type_line(app: &mut App, text: &str) {
    for c in text.chars() {
        press(app, KeyCode::Char(c));
    }
}

pub(super) fn enter_line(app: &mut App, text: &str) {
    type_line(app, text);
    press(app, KeyCode::Enter);
}

pub(super) fn click(app: &mut App, kind: MouseEventKind, column: u16, row: u16) {
    app.mouse(MouseEvent {
        kind,
        column,
        row,
        modifiers: KeyModifiers::NONE,
    });
}

// The probe observations read and fitted with five terms, with the INDAT
// line, whose path differs between runs, left out of the session pane.
pub(super) fn fitted(dir: &TempDir) -> App {
    let mut app = app();
    let data = dir.write("probe.dat", PROBE);
    enter_line(&mut app, &format!("INDAT {data}"));
    app.scrollback = Scrollback::default();
    enter_line(&mut app, "USE IH ID CH ME MA");
    enter_line(&mut app, "FIT");
    app
}

// The screens the tests compare with, in tui/screens.
fn expected(name: &str) -> &'static str {
    match name {
        "frame-80x24" => include_str!("screens/frame-80x24.txt"),
        "frame-120x30" => include_str!("screens/frame-120x30.txt"),
        "help-80x24" => include_str!("screens/help-80x24.txt"),
        "popup-80x24" => include_str!("screens/popup-80x24.txt"),
        "tab-gscat" => include_str!("screens/tab-gscat.txt"),
        "tab-g" => include_str!("screens/tab-g.txt"),
        "tab-gdist" => include_str!("screens/tab-gdist.txt"),
        "tab-model" => include_str!("screens/tab-model.txt"),
        "tab-obs" => include_str!("screens/tab-obs.txt"),
        "tab-no-fit" => include_str!("screens/tab-no-fit.txt"),
        "selected-point" => include_str!("screens/selected-point.txt"),
        "fauto-running" => include_str!("screens/fauto-running.txt"),
        _ => "",
    }
}

pub(super) fn check_screen(app: &mut App, name: &str, width: u16, height: u16) {
    let text = screen(app, width, height);
    if std::env::var_os("POINTING_WRITE_SCREENS").is_some() {
        let path = format!(
            "{}/src/bin/pointing/tui/screens/{name}.txt",
            env!("CARGO_MANIFEST_DIR")
        );
        std::fs::write(path, &text).unwrap();
        return;
    }
    assert_eq!(text, expected(name), "{name}");
}

#[test]
fn frame_screens_narrow_and_wide() {
    let dir = TempDir::new("tui-frame");
    let mut app = fitted(&dir);
    check_screen(&mut app, "frame-80x24", 80, 24);
    check_screen(&mut app, "frame-120x30", 120, 30);
}

#[test]
fn help_overlay_opens_scrolls_and_closes() {
    let dir = TempDir::new("tui-help");
    let mut app = fitted(&dir);
    press(&mut app, KeyCode::F(1));
    check_screen(&mut app, "help-80x24", 80, 24);
    press(&mut app, KeyCode::Down);
    assert_eq!(app.help, Some(1));
    press(&mut app, KeyCode::Esc);
    assert_eq!(app.help, None);
    type_line(&mut app, "?");
    assert_eq!(app.help, Some(0));
    press(&mut app, KeyCode::Char('q'));
    type_line(&mut app, "G?");
    assert_eq!((app.help, app.input.text()), (None, "G?"));
}

#[test]
fn tab_opens_the_completion_popup_with_descriptions() {
    let dir = TempDir::new("tui-popup");
    let mut app = fitted(&dir);
    screen(&mut app, 80, 24);
    type_line(&mut app, "IN");
    press(&mut app, KeyCode::Tab);
    check_screen(&mut app, "popup-80x24", 80, 24);
    press(&mut app, KeyCode::Tab);
    press(&mut app, KeyCode::Enter);
    assert_eq!((app.input.text(), app.popup.is_none()), ("INMOD", true));
    app.input.take();
    type_line(&mut app, "fi");
    press(&mut app, KeyCode::Tab);
    assert_eq!(app.input.text(), "FI");
    type_line(&mut app, "t");
    assert_eq!((app.input.text(), app.popup.is_none()), ("FIt", true));
    app.input.take();
    type_line(&mut app, "use I");
    press(&mut app, KeyCode::Tab);
    press(&mut app, KeyCode::Esc);
    assert_eq!((app.input.text(), app.popup.is_none()), ("use I", true));
    app.input.take();
    type_line(&mut app, "gsc");
    press(&mut app, KeyCode::Tab);
    assert_eq!(app.input.text(), "GSCAT ");
}

#[test]
fn small_terminals_draw_without_panicking() {
    let mut app = app();
    assert_eq!(screen(&mut app, 20, 5), "Terminal too small\n\n\n\n\n");
    for (width, height) in [(1, 1), (30, 8), (43, 8), (44, 9), (200, 8)] {
        screen(&mut app, width, height);
    }
    let mut terminal = Terminal::new(TestBackend::new(0, 0)).unwrap();
    terminal.draw(|frame| draw(frame, &mut app)).unwrap();
}

#[test]
fn the_divider_drags_and_brackets_resize() {
    let mut app = app();
    screen(&mut app, 100, 30);
    assert_eq!(app.areas.sidebar.x, 55);
    click(&mut app, MouseEventKind::Down(MouseButton::Left), 55, 10);
    click(&mut app, MouseEventKind::Drag(MouseButton::Left), 40, 10);
    click(&mut app, MouseEventKind::Up(MouseButton::Left), 40, 10);
    click(&mut app, MouseEventKind::Drag(MouseButton::Left), 70, 10);
    screen(&mut app, 100, 30);
    assert_eq!(app.areas.sidebar.x, 40);
    type_line(&mut app, "[");
    screen(&mut app, 100, 30);
    assert_eq!(app.areas.sidebar.x, 38);
    type_line(&mut app, "]]]");
    screen(&mut app, 100, 30);
    assert_eq!(app.areas.sidebar.x, 44);
    type_line(&mut app, "x[");
    assert_eq!(app.input.text(), "x[");
    press(&mut app, KeyCode::F(7));
    screen(&mut app, 100, 30);
    assert_eq!((app.areas.sidebar.x, app.areas.session.width), (0, 0));
    press(&mut app, KeyCode::F(7));
    screen(&mut app, 100, 30);
    assert_eq!(app.areas.sidebar.x, 44);
}

#[test]
fn focus_mouse_capture_and_clicks() {
    let mut app = app();
    screen(&mut app, 100, 30);
    press(&mut app, KeyCode::F(6));
    assert_eq!(app.focus, Focus::Sidebar);
    press(&mut app, KeyCode::Esc);
    assert_eq!(app.focus, Focus::Input);
    click(&mut app, MouseEventKind::Down(MouseButton::Left), 70, 5);
    assert_eq!(app.focus, Focus::Sidebar);
    click(&mut app, MouseEventKind::Down(MouseButton::Left), 10, 27);
    assert_eq!(app.focus, Focus::Input);
    press(&mut app, KeyCode::F(9));
    assert!(!app.mouse_capture);
    press(&mut app, KeyCode::F(9));
    assert!(app.mouse_capture);
}

#[test]
fn the_session_scrolls_and_follows_new_output() {
    let mut app = app();
    screen(&mut app, 80, 24);
    for _ in 0..3 {
        enter_line(&mut app, "HELP");
    }
    let first = |app: &App| {
        let area = app.areas.session;
        let total = app.scrollback.shown(usize::from(area.width)).len();
        app.scrollback.first_shown(total, usize::from(area.height))
    };
    let bottom = first(&app);
    press(&mut app, KeyCode::PageUp);
    assert_eq!(first(&app), bottom - 17);
    click(&mut app, MouseEventKind::ScrollDown, 5, 5);
    assert_eq!(first(&app), bottom - 14);
    assert!(screen(&mut app, 80, 24).contains("Session (scrolled up: PgDn)"));
    enter_line(&mut app, "ECHO");
    assert!(app.scrollback.following());
    press(&mut app, KeyCode::PageUp);
    press(&mut app, KeyCode::PageDown);
    assert!(app.scrollback.following());
}

#[test]
fn history_ctrl_r_and_continued_lines() {
    let dir = TempDir::new("tui-history");
    let path = std::path::PathBuf::from(format!("{}/history", dir.path()));
    let mut app = App::new(
        SavedHistory::read(Some(path.clone())).unwrap(),
        Theme::plain(),
    );
    for line in ["REFMODEL HS", "ECHO OFF", "  ", "ECHO OFF", "REFMODEL"] {
        enter_line(&mut app, line);
    }
    assert_eq!(
        app.history.entries(),
        ["REFMODEL HS", "ECHO OFF", "REFMODEL"]
    );
    press(&mut app, KeyCode::Up);
    press(&mut app, KeyCode::Up);
    assert_eq!(app.input.text(), "ECHO OFF");
    press(&mut app, KeyCode::Down);
    press(&mut app, KeyCode::Down);
    assert_eq!(app.input.text(), "");
    ctrl(&mut app, 'r');
    type_line(&mut app, "REF");
    assert!(screen(&mut app, 80, 24).contains("│(reverse-i-search)`REF': REFMODEL"));
    ctrl(&mut app, 'r');
    press(&mut app, KeyCode::Right);
    assert_eq!(app.input.text(), "REFMODEL HS");
    ctrl(&mut app, 'c');
    enter_line(&mut app, "REFMODEL \\");
    assert_eq!(app.pending, "REFMODEL \\\n");
    enter_line(&mut app, "CLOSED");
    let shown = screen(&mut app, 80, 24);
    assert!(shown.contains("*REFMODEL CLOSED"), "{shown}");
    app.history.save();
    let saved = SavedHistory::read(Some(path)).unwrap();
    assert_eq!(
        saved.entries(),
        [
            "REFMODEL HS",
            "ECHO OFF",
            "REFMODEL",
            "REFMODEL \\",
            "CLOSED"
        ]
    );
}

#[test]
fn ctrl_c_clears_and_ctrl_d_or_end_leaves() {
    let mut app = app();
    type_line(&mut app, "FIT");
    ctrl(&mut app, 'd');
    assert!(!app.quit);
    ctrl(&mut app, 'c');
    assert!(app.input.is_empty());
    ctrl(&mut app, 'd');
    assert!(app.quit);
    let mut ended = self::app();
    enter_line(&mut ended, "QUIT");
    assert!(ended.quit);
}

#[test]
fn editing_keys_reach_the_input_line() {
    let mut app = app();
    type_line(&mut app, "USE IH ID");
    app.key(KeyEvent::new(KeyCode::Left, KeyModifiers::CONTROL))
        .unwrap();
    ctrl(&mut app, 'w');
    assert_eq!(app.input.text(), "USE ID");
    ctrl(&mut app, 'a');
    press(&mut app, KeyCode::Delete);
    ctrl(&mut app, 'e');
    press(&mut app, KeyCode::Backspace);
    assert_eq!(app.input.text(), "SE I");
    ctrl(&mut app, 'u');
    assert!(app.input.is_empty());
    type_line(&mut app, "G D H");
    let shown = screen(&mut app, 80, 24);
    assert!(shown.contains("│G <ydata> <xdata> [<scale>]"), "{shown}");
}

// Each tab of the probe fit; the Obs tab after masking observation 3 and
// fitting again, so that row 3 is dimmed and marked.
#[test]
fn each_tab_on_the_probe_fit() {
    let dir = TempDir::new("tui-tabs");
    let mut app = fitted(&dir);
    for (tab, name) in TABS.into_iter().zip(["gscat", "g", "gdist", "model"]) {
        app.sidebar.tab = tab;
        check_screen(&mut app, &format!("tab-{name}"), 120, 34);
    }
    enter_line(&mut app, "MASK 3");
    enter_line(&mut app, "FIT");
    app.sidebar.tab = Tab::Obs;
    check_screen(&mut app, "tab-obs", 120, 34);
}

#[test]
fn tabs_say_when_there_is_no_fit() {
    let dir = TempDir::new("tui-no-fit");
    let mut app = fitted(&dir);
    enter_line(&mut app, "USE TF");
    check_screen(&mut app, "tab-no-fit", 80, 24);
    app.sidebar.tab = Tab::Model;
    assert!(screen(&mut app, 120, 34).contains("(no fit: FIT for sigmas)"));
}

#[test]
fn keys_and_clicks_switch_tabs() {
    let mut app = app();
    screen(&mut app, 120, 34);
    press(&mut app, KeyCode::F(6));
    press(&mut app, KeyCode::Tab);
    assert_eq!(app.sidebar.tab, Tab::G);
    press(&mut app, KeyCode::BackTab);
    press(&mut app, KeyCode::BackTab);
    assert_eq!(app.sidebar.tab, Tab::Obs);
    press(&mut app, KeyCode::Char('4'));
    assert_eq!(app.sidebar.tab, Tab::Model);
    screen(&mut app, 120, 34);
    let (area, tab) = app.sidebar.titles[2];
    click(
        &mut app,
        MouseEventKind::Down(MouseButton::Left),
        area.x + 1,
        area.y,
    );
    assert_eq!(tab, Tab::Gdist);
    assert_eq!(app.sidebar.tab, Tab::Gdist);
}

// G, GSCAT and GDIST lines switch the sidebar to their tab with their
// arguments, and still print the terminal plot; GC writes the last graph a
// line drew, not the views.
#[test]
fn graph_lines_switch_tabs_and_print_plots() {
    let dir = TempDir::new("tui-graph-lines");
    let mut app = fitted(&dir);
    enter_line(&mut app, "G X N 5");
    assert_eq!(
        (app.sidebar.tab, app.sidebar.g_args.join(" ")),
        (Tab::G, "X N 5".into())
    );
    assert!(screen(&mut app, 120, 34).contains(" G X N 5 "));
    let lines = app.scrollback.lines();
    assert!(lines.iter().any(|l| l.text == "dX east-west (arcsec)"));
    enter_line(&mut app, "GSCAT 10");
    assert_eq!(
        (app.sidebar.tab, app.sidebar.gscat_args.clone()),
        (Tab::Gscat, vec!["10".to_string()])
    );
    enter_line(&mut app, "GDIST");
    assert_eq!(app.sidebar.tab, Tab::Gdist);
    enter_line(&mut app, "G Q D");
    assert_eq!(app.sidebar.g_args, ["X", "N", "5"]);
    let svg = format!("{}/last.svg", dir.path());
    enter_line(&mut app, &format!("GC P {svg}"));
    let text = std::fs::read_to_string(&svg).unwrap();
    assert!(text.contains(">GDIST</text>"), "{text}");
}

#[test]
fn obs_rows_sort_and_select() {
    let dir = TempDir::new("tui-obs");
    let mut app = fitted(&dir);
    app.sidebar.tab = Tab::Obs;
    screen(&mut app, 120, 34);
    press(&mut app, KeyCode::F(6));
    press(&mut app, KeyCode::Down);
    assert_eq!(app.sidebar.observation, Some(1));
    press(&mut app, KeyCode::End);
    assert_eq!(app.sidebar.observation, Some(7));
    press(&mut app, KeyCode::Char('s'));
    assert_eq!(app.sidebar.obs.sort, Column::Masked);
    let heading = |app: &App, column| {
        app.sidebar
            .obs
            .headings
            .iter()
            .find(|(_, c)| *c == column)
            .map(|(area, _)| *area)
    };
    screen(&mut app, 120, 34);
    let dr = heading(&app, Column::Dr).unwrap();
    click(
        &mut app,
        MouseEventKind::Down(MouseButton::Left),
        dr.x,
        dr.y,
    );
    click(
        &mut app,
        MouseEventKind::Down(MouseButton::Left),
        dr.x,
        dr.y,
    );
    assert_eq!(
        (app.sidebar.obs.sort, app.sidebar.obs.descending),
        (Column::Dr, true)
    );
    let shown = screen(&mut app, 120, 34);
    assert!(shown.contains("dR▼"), "{shown}");
    let order: Vec<usize> = app
        .sidebar
        .obs
        .sorted(&app.sidebar.views)
        .iter()
        .map(|r| r.residuals.number)
        .collect();
    assert_eq!(order, [7, 5, 1, 2, 4, 3, 6]);
    click(
        &mut app,
        MouseEventKind::Down(MouseButton::Left),
        dr.x,
        dr.y + 2,
    );
    assert_eq!(app.sidebar.observation, Some(5));
    press(&mut app, KeyCode::Home);
    assert_eq!(app.sidebar.observation, Some(7));
    press(&mut app, KeyCode::Char('r'));
    assert!(!app.sidebar.obs.descending);
    // The wheel moves the selection three rows.
    click(&mut app, MouseEventKind::ScrollUp, dr.x, dr.y + 2);
    assert_eq!(app.sidebar.observation, Some(2));
}
