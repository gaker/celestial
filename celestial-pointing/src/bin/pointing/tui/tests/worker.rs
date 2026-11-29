// Lines run on the worker thread: FAUTO's log streamed while it runs, the
// spinner, cancelling, and the shell coming back.

use std::io;
use std::sync::atomic::AtomicBool;
use std::sync::mpsc;
use std::sync::Arc;

use celestial_pointing::progress::Progress;
use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyModifiers};

use super::{check_screen, enter_line, fitted, screen};
use crate::shell::{Event, Report};
use crate::temp_dir::TempDir;
use crate::tui::runner::Shown;
use crate::tui::scrollback::LineKind;
use crate::tui::worker::{Busy, Message};

// A batch on a worker the test plays: the lines it sends show while it
// runs, Esc sets the cancel flag, and the last message hands the shell back.
#[test]
fn a_running_search_streams_its_log_and_cancels() {
    let dir = TempDir::new("tui-running");
    let mut app = fitted(&dir);
    let (sender, receiver) = mpsc::channel();
    let cancel = Arc::new(AtomicBool::new(false));
    app.busy = Some(Busy::new(receiver, Arc::clone(&cancel)));
    let shell = std::mem::take(&mut app.shell);
    let messages = [
        Message::Shown(Shown::Line("FAUTO 8".to_string())),
        Message::Progress("start IH ID CH NP ME MA psd 32.931".to_string()),
        Message::Progress("fix at zero NP (0.9 sigma); psd 32.184".to_string()),
    ];
    for message in messages {
        sender.send(message).unwrap();
    }
    app.poll_worker().unwrap();
    check_screen(&mut app, "fauto-running", 80, 24);
    app.input.insert('x');
    app.key(KeyEvent::new(KeyCode::Enter, KeyModifiers::NONE))
        .unwrap();
    assert_eq!(app.input.text(), "x");
    app.key(KeyEvent::new(KeyCode::Esc, KeyModifiers::NONE))
        .unwrap();
    assert!(cancel.load(std::sync::atomic::Ordering::Relaxed));
    app.poll_worker().unwrap();
    assert!(screen(&mut app, 80, 24).contains("FAUTO 8 · 0 s · cancelling"));
    let error = "Error: the search was cancelled".to_string();
    sender
        .send(Message::Shown(Shown::Error(error.clone())))
        .unwrap();
    sender
        .send(Message::Finished {
            shell: Box::new(shell),
            result: Ok(false),
        })
        .unwrap();
    app.poll_worker().unwrap();
    assert!(!app.busy());
    let last = app.scrollback.shown(80).pop().map(|line| line.text);
    assert_eq!(last, Some(error));
    assert_eq!(app.status.floating, 5);
}

// A worker that stops without sending the shell back is an error.
#[test]
fn a_lost_worker_is_an_error() {
    let mut app = super::app();
    let (sender, receiver) = mpsc::channel::<Message>();
    app.busy = Some(Busy::new(receiver, Arc::new(AtomicBool::new(false))));
    drop(sender);
    let error = app.poll_worker().unwrap_err();
    assert!(error.to_string().contains("without returning the session"));
}

// FAUTO on the worker: its output and the Sky RMS change show when it
// ends, and the sidebar and status follow the new model.
#[test]
fn fauto_runs_on_the_worker() {
    let dir = TempDir::new("tui-fauto");
    let mut app = fitted(&dir);
    let from = app.scrollback.lines().len();
    enter_line(&mut app, "FAUTO 1");
    let lines = &app.scrollback.lines()[from..];
    assert_eq!(lines[0].text, "*FAUTO 1");
    assert!(lines.iter().all(|line| line.kind != LineKind::Error));
    let notes: Vec<&str> = lines
        .iter()
        .filter(|line| line.kind == LineKind::Note)
        .map(|line| line.text.as_str())
        .collect();
    assert_eq!(notes.len(), 1);
    assert!(notes[0].starts_with("Sky RMS 1.28 -> "), "{notes:?}");
    assert_eq!(app.sidebar.views.terms, app.shell.session().terms());
}

// Keeps the runner's events and stops a search after its first log line.
#[derive(Default)]
struct StopAfterFirst {
    events: Vec<Shown>,
    lines: Vec<String>,
}

impl Report for StopAfterFirst {
    fn report(&mut self, event: Event<'_>) -> io::Result<()> {
        self.events.push(Shown::from_event(event));
        Ok(())
    }

    fn progress(&mut self) -> Option<&mut dyn Progress> {
        Some(self)
    }
}

impl Progress for StopAfterFirst {
    fn line(&mut self, line: &str) {
        self.lines.push(line.to_string());
    }

    fn cancelled(&mut self) -> bool {
        !self.lines.is_empty()
    }
}

// The runner passes a report's hook to FAUTO; a cancelled FAUTO is an
// error line and the session keeps its model and fit.
#[test]
fn the_runner_passes_the_hook_to_fauto() {
    let dir = TempDir::new("tui-fauto-hook");
    let mut app = fitted(&dir);
    let before = app.shell.session().clone();
    let mut report = StopAfterFirst::default();
    assert!(!app.shell.top_level("FAUTO 1", &mut report).unwrap());
    assert_eq!(report.lines.len(), 1);
    assert!(report.lines[0].starts_with("start "), "{:?}", report.lines);
    let error = report.events.iter().find_map(|shown| match shown {
        Shown::Error(text) => Some(text.as_str()),
        _ => None,
    });
    assert_eq!(error, Some("Error: the search was cancelled"));
    let session = app.shell.session();
    assert_eq!(session.terms(), before.terms());
    assert_eq!(session.mask(), before.mask());
    assert_eq!(session.last_fit(), before.last_fit());
}
