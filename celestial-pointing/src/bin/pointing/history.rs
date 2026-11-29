// Command history saved between sessions in $HOME/.celestial_pointing_history,
// shared by the line editor and the full-screen UI. Both keep the newest
// HISTORY_SIZE lines, skip blank lines and a line equal to the one before.

use std::io;
use std::path::{Path, PathBuf};

use rustyline::error::ReadlineError;
use rustyline::history::{FileHistory, History as _};
use rustyline::Config;

const HISTORY_FILE: &str = ".celestial_pointing_history";
const HISTORY_SIZE: usize = 1000;

// The editor settings both front ends use: list completion, and the history
// size above.
pub(crate) fn config() -> io::Result<Config> {
    Ok(Config::builder()
        .completion_type(rustyline::CompletionType::List)
        .max_history_size(HISTORY_SIZE)
        .map_err(io::Error::other)?
        .build())
}

// The history lines and the file they are saved to, None when they are not
// saved.
pub(crate) struct SavedHistory {
    pub(crate) lines: FileHistory,
    pub(crate) path: Option<PathBuf>,
}

impl SavedHistory {
    // Reads the history file in $HOME. Without HOME, or when the file cannot
    // be read, the session runs without saved history and says so once on
    // stderr. A missing file is a first session.
    pub(crate) fn open() -> io::Result<Self> {
        let Some(home) = std::env::var_os("HOME").filter(|home| !home.is_empty()) else {
            eprintln!("pointing: HOME is not set, so command history is not saved");
            return Self::read(None);
        };
        Self::read(Some(PathBuf::from(home).join(HISTORY_FILE)))
    }

    // Reads `path`, as `open` does; None keeps the history in memory only.
    pub(crate) fn read(path: Option<PathBuf>) -> io::Result<Self> {
        let mut lines = FileHistory::with_config(&config()?);
        let Some(path) = path else {
            return Ok(Self { lines, path: None });
        };
        let path = match lines.load(&path) {
            Ok(()) => Some(path),
            Err(ReadlineError::Io(error)) if error.kind() == io::ErrorKind::NotFound => Some(path),
            Err(error) => {
                eprintln!(
                    "pointing: reading history {}: {error}; this session's history is not saved",
                    path.display()
                );
                None
            }
        };
        Ok(Self { lines, path })
    }

    // Adds a typed line, unless it is blank.
    pub(crate) fn add(&mut self, line: &str) -> io::Result<()> {
        if !line.trim().is_empty() {
            self.lines.add(line).map_err(io::Error::other)?;
        }
        Ok(())
    }

    // The lines, oldest first.
    pub(crate) fn entries(&self) -> Vec<&str> {
        self.lines.iter().map(String::as_str).collect()
    }

    // Writes the history file, saying on stderr when that fails.
    pub(crate) fn save(&mut self) {
        if let Some(path) = &self.path {
            save_lines(&mut self.lines, path);
        }
    }
}

// Writes `lines` to `path`, saying on stderr when that fails.
pub(crate) fn save_lines(lines: &mut FileHistory, path: &Path) {
    if let Err(error) = lines.save(path) {
        eprintln!("pointing: saving history to {}: {error}", path.display());
    }
}
