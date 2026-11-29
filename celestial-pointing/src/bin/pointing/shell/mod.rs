// The command runner: runs command lines from a script, the keyboard or the
// full-screen UI, handling the shell's own commands (procedures, ECHO, HELP,
// GC, END) and passing the others to the session. The runner reports what
// happened as `Event` values; line mode prints them and the full-screen UI
// shows them.

#[cfg(test)]
pub(crate) mod fixtures;
mod print;
mod run;
#[cfg(test)]
mod tests;

use std::io::{self, Write};

use celestial_pointing::commands::{execute, CommandOutput};
use celestial_pointing::error::Error;
use celestial_pointing::progress::{NoProgress, Progress};
use celestial_pointing::session::Session;
use thiserror::Error;

use crate::completion::Completions;
use crate::graphics::{Drawn, GraphError};
use crate::library::{command_lines, Library, LibraryError};
use print::Printer;

// The commands `Shell::view` runs.
const VIEW_COMMANDS: [&str; 4] = ["G", "GSCAT", "GDIST", "SLIST"];

#[derive(Debug, Error)]
pub(crate) enum ShellError {
    #[error(transparent)]
    Command(#[from] celestial_pointing::error::Error),
    #[error(transparent)]
    Library(#[from] LibraryError),
    #[error("reading procedure library {path}: {source}")]
    LibraryFile { path: String, source: io::Error },
    #[error("{0}")]
    Usage(String),
    #[error(transparent)]
    Graph(#[from] GraphError),
    #[error("in procedure {procedure}, at {line:?}: {source}")]
    InProcedure {
        procedure: String,
        line: String,
        source: Box<ShellError>,
    },
    #[error(transparent)]
    Output(#[from] io::Error),
}

// What the runner did, in order. Line mode prints each event as one or more
// whole lines; the comment on each variant gives that text.
pub(crate) enum Event<'a> {
    // A command line about to run: `*` and the line.
    Line(&'a str),
    // A procedure line shown again with ECHO on: `> ` and the line.
    Echo(&'a str),
    // A session command's result, already rendered as `text`.
    Output {
        line: &'a str,
        output: &'a CommandOutput,
        text: &'a str,
    },
    // A line of the shell's own text, such as INPRO's and HELP's.
    Message(&'a str),
    // A top-level line failed: `Error: ` and the error.
    Error(&'a ShellError),
}

// Receives the runner's events. An error from `report` stops the runner.
pub(crate) trait Report {
    fn report(&mut self, event: Event<'_>) -> io::Result<()>;

    // The hook that a long search, such as FAUTO's, reports its log lines
    // to as they are written and asks whether to stop. None shows them only
    // in the command's output.
    fn progress(&mut self) -> Option<&mut dyn Progress> {
        None
    }
}

// The session and the procedure library, and whether procedure commands are
// echoed. `last_graph` is the last graph drawn, which GC writes. `failures`
// counts the top-level lines that failed.
#[derive(Default)]
pub(crate) struct Shell {
    session: Session,
    library: Library,
    echo: bool,
    last_graph: Option<Drawn>,
    failures: usize,
}

impl Shell {
    pub(crate) fn session(&self) -> &Session {
        &self.session
    }

    pub(crate) fn failures(&self) -> usize {
        self.failures
    }

    // Runs one of the session commands that only read the session (G, GSCAT,
    // GDIST, SLIST) for a view of it. Nothing is reported, and the last
    // graph GC writes is unchanged.
    pub(crate) fn view(&mut self, name: &str, args: &[&str]) -> Result<CommandOutput, Error> {
        if !VIEW_COMMANDS.contains(&name) {
            return Err(Error::UnknownCommand(name.to_string()));
        }
        execute(&mut self.session, name, args, &mut NoProgress)
    }

    // The session state completion reads.
    pub(crate) fn completions(&self) -> Completions {
        Completions {
            procedures: self.library.names(),
            model_terms: self
                .session
                .terms()
                .iter()
                .map(|t| t.name.clone())
                .collect(),
        }
    }

    // Runs a top-level line and reports its error, if any. True when the
    // shell should stop. Fails only when `report` fails.
    pub(crate) fn top_level(&mut self, line: &str, report: &mut dyn Report) -> io::Result<bool> {
        match self.run_line(line, 0, report) {
            Ok(run::Flow::End) => Ok(true),
            Ok(run::Flow::Continue | run::Flow::Return) => Ok(false),
            Err(ShellError::Output(error)) => Err(error),
            Err(error) => {
                self.failures += 1;
                report.report(Event::Error(&error))?;
                Ok(false)
            }
        }
    }
}

// Runs the command lines of `text` as if typed, each shown after the `*`
// prompt. An error is printed and the script goes on with its next line; a
// procedure stops at its first error. Returns the number of lines that
// failed. Fails only when writing to `out` fails.
pub(crate) fn run_script<W: Write>(text: &str, out: &mut W) -> io::Result<usize> {
    let mut shell = Shell::default();
    let mut printer = Printer::new(out);
    for line in command_lines(text) {
        printer.report(Event::Line(&line))?;
        if shell.top_level(&line, &mut printer)? {
            break;
        }
    }
    Ok(shell.failures)
}

// A line read at the prompt, an interrupted line, or the end of input.
pub(crate) enum Input {
    Line(String),
    Interrupted,
    End,
}

// Where typed lines come from. `completions` holds the session state that
// completion reads while the line is typed.
pub(crate) trait LineSource {
    fn read_line(&mut self, prompt: &str, completions: Completions) -> io::Result<Input>;
}

// Reads command lines typed at the `*` prompt until END or the end of
// input, joining a line that ends in a backslash to the next. An
// interrupted line, and any lines it continued, are dropped. Errors are
// handled as in `run_script`.
pub(crate) fn run_interactive<S: LineSource, W: Write>(
    source: &mut S,
    out: &mut W,
) -> io::Result<usize> {
    let mut shell = Shell::default();
    let mut printer = Printer::new(out);
    let mut pending = String::new();
    loop {
        printer.flush()?;
        let prompt = if pending.is_empty() { "*" } else { "" };
        let raw = match source.read_line(prompt, shell.completions())? {
            Input::Line(raw) => raw,
            Input::Interrupted => {
                pending.clear();
                continue;
            }
            Input::End => {
                printer.report(Event::Message(""))?;
                return Ok(shell.failures);
            }
        };
        pending.push_str(&raw);
        pending.push('\n');
        if pending.trim_end().ends_with('\\') {
            continue;
        }
        let text = std::mem::take(&mut pending);
        for line in command_lines(&text) {
            if shell.top_level(&line, &mut printer)? {
                return Ok(shell.failures);
            }
        }
    }
}
