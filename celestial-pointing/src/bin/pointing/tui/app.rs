// The full-screen UI's state, and running command lines through the shell's
// runner.

use std::io;

use celestial_pointing::commands::CommandOutput;

use super::layout::{Areas, SidebarSize};
use super::line_input::LineInput;
use super::popup::Popup;
use super::runner::Shown;
use super::scrollback::{LineKind, Scrollback};
use super::sidebar::{Sidebar, Tab};
use super::status::Status;
use super::theme::Theme;
use super::worker::Busy;
use crate::completion::Completions;
use crate::history::SavedHistory;
use crate::library::{command_lines, first_word, words};
use crate::shell::Shell;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Focus {
    Input,
    Sidebar,
}

pub(crate) struct App {
    pub(crate) shell: Shell,
    pub(crate) scrollback: Scrollback,
    pub(crate) input: LineInput,
    pub(crate) history: SavedHistory,
    pub(crate) popup: Option<Popup>,
    pub(crate) focus: Focus,
    pub(crate) sidebar_size: SidebarSize,
    pub(crate) sidebar: Sidebar,
    // The help overlay's first line shown, None when it is closed.
    pub(crate) help: Option<u16>,
    pub(crate) mouse_capture: bool,
    pub(crate) status: Status,
    // A typed line ending in a backslash, waiting for the rest.
    pub(crate) pending: String,
    // The path of the last INDAT line run, for the status bar.
    indat_file: Option<String>,
    pub(crate) quit: bool,
    // The areas of the last screen drawn, which mouse events refer to.
    pub(crate) areas: Areas,
    // True while the mouse drags the divider.
    pub(crate) dragging: bool,
    pub(crate) theme: Theme,
    // The Sky RMS of the last fit shown, for the change after the next.
    last_sky: Option<f64>,
    // The batch of lines running on the worker, which has the shell.
    pub(crate) busy: Option<Busy>,
    // What completion offers, kept from the shell while it is on the worker.
    pub(crate) completions: Completions,
}

impl App {
    pub(crate) fn new(history: SavedHistory, theme: Theme) -> Self {
        let shell = Shell::default();
        let status = Status::of(shell.session(), None);
        let completions = shell.completions();
        Self {
            shell,
            scrollback: Scrollback::default(),
            input: LineInput::default(),
            history,
            popup: None,
            focus: Focus::Input,
            sidebar_size: SidebarSize::default(),
            sidebar: Sidebar::default(),
            help: None,
            mouse_capture: true,
            status,
            pending: String::new(),
            indat_file: None,
            quit: false,
            areas: Areas::default(),
            dragging: false,
            theme,
            last_sky: None,
            busy: None,
            completions,
        }
    }

    // Runs the typed line, joined to any line it continues. A line ending in
    // a backslash waits for the next. While a batch runs, the line waits.
    pub(crate) fn submit(&mut self) -> io::Result<()> {
        if self.busy() {
            return Ok(());
        }
        let raw = self.input.take();
        self.history.add(&raw)?;
        self.pending.push_str(&raw);
        self.pending.push('\n');
        if self.pending.trim_end().ends_with('\\') {
            return Ok(());
        }
        let text = std::mem::take(&mut self.pending);
        self.run_lines(command_lines(&text))
    }

    // Runs `lines` as if typed one after another: each goes into the
    // history and shows in the session. Nothing runs while a batch runs.
    pub(crate) fn run_action(&mut self, lines: Vec<String>) -> io::Result<()> {
        if self.busy() {
            return Ok(());
        }
        for line in &lines {
            self.history.add(line)?;
        }
        self.run_lines(lines)
    }

    // Runs each line through the shell's runner on the worker, shown after
    // the `*` prompt, until one ends the session.
    fn run_lines(&mut self, lines: Vec<String>) -> io::Result<()> {
        self.scrollback.follow();
        self.start(lines)
    }

    pub(crate) fn show(&mut self, shown: Shown) {
        match shown {
            Shown::Line(line) => self
                .scrollback
                .push_text(&format!("*{line}"), LineKind::Command),
            Shown::Echo(line) => self
                .scrollback
                .push_text(&format!("> {line}"), LineKind::Echo),
            Shown::Output { line, output, text } => self.show_output(&line, &output, &text),
            Shown::Message(text) => self.scrollback.push_text(&text, LineKind::Output),
            Shown::Error(text) => self.scrollback.push_text(&text, LineKind::Error),
        }
    }

    fn show_output(&mut self, line: &str, output: &CommandOutput, text: &str) {
        if !text.is_empty() {
            self.scrollback.push_text(text, LineKind::Output);
        }
        let args: Vec<String> = words(line)
            .map(|words| words.into_iter().skip(1).collect())
            .unwrap_or_default();
        match output {
            CommandOutput::Indat { .. } => self.indat_file = args.first().cloned(),
            CommandOutput::ResidualGraph(_) => {
                self.sidebar.tab = Tab::G;
                self.sidebar.g_args = args;
            }
            CommandOutput::Scatter(_) => {
                self.sidebar.tab = Tab::Gscat;
                self.sidebar.gscat_args = args;
            }
            CommandOutput::Distributions(_) => self.sidebar.tab = Tab::Gdist,
            CommandOutput::Fit(report) => self.note_sky(report.fit.rms),
            CommandOutput::Automodel(result) => self.note_sky(result.fit.rms),
            _ => {}
        }
    }

    // The Sky RMS after a fit, beside the one before.
    fn note_sky(&mut self, rms: f64) {
        let text = match self.last_sky.replace(rms) {
            Some(before) => format!("Sky RMS {before:.2} -> {rms:.2}"),
            None => format!("Sky RMS {rms:.2}"),
        };
        self.scrollback.push_text(&text, LineKind::Note);
    }

    // Recomputes what is drawn from the session.
    pub(crate) fn refresh(&mut self) {
        self.status = Status::of(self.shell.session(), self.indat_file.as_deref());
        self.completions = self.shell.completions();
        self.sidebar.refresh(&mut self.shell);
    }

    // The command name of the line being typed, in upper case.
    pub(crate) fn typed_command(&self) -> String {
        first_word(self.input.text())
    }
}
