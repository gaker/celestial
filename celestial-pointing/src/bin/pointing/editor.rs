// The terminal line editor of line mode: line editing, history saved
// between sessions, and tab completion.

use std::io::{self, Write};
use std::path::PathBuf;

use rustyline::completion::{Completer, Pair};
use rustyline::error::ReadlineError;
use rustyline::highlight::Highlighter;
use rustyline::hint::Hinter;
use rustyline::history::FileHistory;
use rustyline::validate::Validator;
use rustyline::{Context, Editor};

use crate::completion::Completions;
use crate::history::{config, save_lines, SavedHistory};
use crate::shell::{run_interactive, Input, LineSource};

// Runs the shell at the terminal in line mode, with the history of
// `SavedHistory::open`. Returns the number of lines that failed.
pub(crate) fn run<W: Write>(out: &mut W) -> io::Result<usize> {
    let mut terminal = Terminal::open()?;
    let failures = run_interactive(&mut terminal, out)?;
    if let Some(path) = &terminal.history {
        save_lines(terminal.editor.history_mut(), path);
    }
    Ok(failures)
}

struct Terminal {
    editor: Editor<Helper, FileHistory>,
    // The file history is saved to, None when it is not saved.
    history: Option<PathBuf>,
}

impl Terminal {
    fn open() -> io::Result<Self> {
        let saved = SavedHistory::open()?;
        let mut editor = Editor::with_history(config()?, saved.lines).map_err(io::Error::other)?;
        editor.set_helper(Some(Helper::default()));
        Ok(Self {
            editor,
            history: saved.path,
        })
    }
}

impl LineSource for Terminal {
    fn read_line(&mut self, prompt: &str, completions: Completions) -> io::Result<Input> {
        if let Some(helper) = self.editor.helper_mut() {
            helper.completions = completions;
        }
        match self.editor.readline(prompt) {
            Ok(line) => {
                if !line.trim().is_empty() {
                    self.editor
                        .add_history_entry(line.as_str())
                        .map_err(io::Error::other)?;
                }
                Ok(Input::Line(line))
            }
            Err(ReadlineError::Interrupted) => Ok(Input::Interrupted),
            Err(ReadlineError::Eof) => Ok(Input::End),
            Err(error) => Err(io::Error::other(error)),
        }
    }
}

// Adapts the shell's completions to rustyline.
#[derive(Default)]
struct Helper {
    completions: Completions,
}

impl Completer for Helper {
    type Candidate = Pair;

    fn complete(
        &self,
        line: &str,
        pos: usize,
        _context: &Context<'_>,
    ) -> rustyline::Result<(usize, Vec<Pair>)> {
        let (start, candidates) = self.completions.complete(line, pos);
        let pairs = candidates
            .into_iter()
            .map(|candidate| Pair {
                display: candidate.display,
                replacement: candidate.replacement,
            })
            .collect();
        Ok((start, pairs))
    }
}

impl Hinter for Helper {
    type Hint = String;
}

impl Highlighter for Helper {}

impl Validator for Helper {}

impl rustyline::Helper for Helper {}
