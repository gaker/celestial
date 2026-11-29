// Progress reports and cancellation for long searches, such as automodel.
// The search calls the hook on its own thread between steps: with each log
// line as it is written, and to ask whether to stop. A stopped search
// returns `Error::Cancelled` and changes nothing.

use crate::error::{Error, Result};

pub trait Progress {
    // Receives each log line as the search writes it.
    fn line(&mut self, line: &str);

    // True when the search should stop. The search asks after each log line
    // and before each round of trial fits.
    fn cancelled(&mut self) -> bool;
}

// The hook for callers that neither watch nor stop a search.
pub struct NoProgress;

impl Progress for NoProgress {
    fn line(&mut self, _line: &str) {}

    fn cancelled(&mut self) -> bool {
        false
    }
}

// Where a search step writes its log lines. A plain vector keeps them; a
// `Log` also reports them and can stop the search.
pub(crate) trait LogLines {
    fn push_line(&mut self, line: String) -> Result<()>;
}

impl LogLines for Vec<String> {
    fn push_line(&mut self, line: String) -> Result<()> {
        self.push(line);
        Ok(())
    }
}

// A search's log lines, each reported to `progress` as it is written.
pub(crate) struct Log<'a> {
    lines: Vec<String>,
    progress: &'a mut dyn Progress,
}

impl<'a> Log<'a> {
    pub(crate) fn new(progress: &'a mut dyn Progress) -> Self {
        Self {
            lines: Vec::new(),
            progress,
        }
    }

    // Fails with `Error::Cancelled` when the hook asks to stop.
    pub(crate) fn check(&mut self) -> Result<()> {
        if self.progress.cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(())
    }

    pub(crate) fn into_lines(self) -> Vec<String> {
        self.lines
    }
}

impl LogLines for Log<'_> {
    fn push_line(&mut self, line: String) -> Result<()> {
        self.progress.line(&line);
        self.lines.push(line);
        self.check()
    }
}

#[cfg(test)]
pub(crate) mod fixtures {
    use super::Progress;

    // Keeps the lines reported, and asks to stop once `stop_after` lines
    // have been reported, if set.
    #[derive(Debug, Default)]
    pub(crate) struct Recorder {
        pub(crate) lines: Vec<String>,
        pub(crate) stop_after: Option<usize>,
        pub(crate) asked: usize,
    }

    impl Progress for Recorder {
        fn line(&mut self, line: &str) {
            self.lines.push(line.to_string());
        }

        fn cancelled(&mut self) -> bool {
            self.asked += 1;
            self.stop_after
                .is_some_and(|count| self.lines.len() >= count)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::fixtures::Recorder;
    use super::*;

    #[test]
    fn a_log_reports_each_line_and_stops_when_asked() {
        let mut recorder = Recorder {
            stop_after: Some(2),
            ..Recorder::default()
        };
        let mut log = Log::new(&mut recorder);
        assert!(log.push_line("a".into()).is_ok());
        assert!(matches!(log.push_line("b".into()), Err(Error::Cancelled)));
        assert!(matches!(log.check(), Err(Error::Cancelled)));
        assert_eq!(log.into_lines(), ["a", "b"]);
        assert_eq!((recorder.lines.len(), recorder.asked), (2, 3));
        let mut lines = Vec::new();
        assert!(lines.push_line("c".into()).is_ok());
        assert!(!NoProgress.cancelled());
    }
}
