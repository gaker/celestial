// The session pane's text: every line the runner printed, as line mode
// would print it, with its kind for styling. Error lines wrap at the pane
// width; other lines, such as tables and plots, are cut at the edge. The
// view follows the newest line unless it was scrolled up. Positions count
// the lines shown at a width.

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum LineKind {
    // A command line, shown after `*`.
    Command,
    // A procedure line shown again with ECHO on.
    Echo,
    // Command output and the shell's own text.
    Output,
    Error,
    // The full-screen UI's own lines, such as the Sky RMS after a fit.
    Note,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SessionLine {
    pub(crate) text: String,
    pub(crate) kind: LineKind,
}

// `top` is the first line shown when the view does not follow the newest
// line. `running` holds the lines of a batch still running, shown after the
// others until the batch ends.
#[derive(Debug, Default)]
pub(crate) struct Scrollback {
    lines: Vec<SessionLine>,
    running: Vec<SessionLine>,
    top: Option<usize>,
}

impl Scrollback {
    #[cfg(test)]
    pub(crate) fn lines(&self) -> &[SessionLine] {
        &self.lines
    }

    // Adds each line of `text`; a final newline does not add an empty line.
    pub(crate) fn push_text(&mut self, text: &str, kind: LineKind) {
        let text = text.strip_suffix('\n').unwrap_or(text);
        for line in text.split('\n') {
            self.lines.push(SessionLine {
                text: line.to_string(),
                kind,
            });
        }
    }

    pub(crate) fn set_running(&mut self, lines: Vec<SessionLine>) {
        self.running = lines;
    }

    pub(crate) fn following(&self) -> bool {
        self.top.is_none()
    }

    // The lines as shown `width` columns wide.
    pub(crate) fn shown(&self, width: usize) -> Vec<SessionLine> {
        let width = width.max(1);
        let mut shown = Vec::with_capacity(self.lines.len() + self.running.len());
        for line in self.lines.iter().chain(&self.running) {
            let chars: Vec<char> = line.text.chars().collect();
            if line.kind != LineKind::Error || chars.len() <= width {
                shown.push(line.clone());
                continue;
            }
            for chunk in chars.chunks(width) {
                shown.push(SessionLine {
                    text: chunk.iter().collect(),
                    kind: line.kind,
                });
            }
        }
        shown
    }

    // The first of `total` shown lines in a view `height` lines tall.
    pub(crate) fn first_shown(&self, total: usize, height: usize) -> usize {
        let bottom = total.saturating_sub(height);
        self.top.map_or(bottom, |top| top.min(bottom))
    }

    // Scrolls up (negative) or down by `lines`. Reaching the bottom follows
    // the newest line again.
    pub(crate) fn scroll(&mut self, lines: isize, total: usize, height: usize) {
        let bottom = total.saturating_sub(height);
        let first = self.first_shown(total, height);
        let moved = first.saturating_add_signed(lines).min(bottom);
        self.top = (moved < bottom).then_some(moved);
    }

    pub(crate) fn follow(&mut self) {
        self.top = None;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn text_splits_into_lines_and_the_view_follows_the_bottom() {
        let mut scrollback = Scrollback::default();
        scrollback.push_text("a\nb\n", LineKind::Output);
        scrollback.push_text("\nc", LineKind::Error);
        let texts: Vec<&str> = scrollback.lines().iter().map(|l| l.text.as_str()).collect();
        assert_eq!(texts, ["a", "b", "", "c"]);
        assert_eq!(scrollback.first_shown(4, 3), 1);
        scrollback.scroll(-1, 4, 3);
        assert_eq!(
            (scrollback.first_shown(4, 3), scrollback.following()),
            (0, false)
        );
        scrollback.push_text("d", LineKind::Output);
        assert_eq!(scrollback.first_shown(5, 3), 0);
        scrollback.scroll(-5, 5, 3);
        assert_eq!(scrollback.first_shown(5, 3), 0);
        scrollback.scroll(10, 5, 3);
        assert!(scrollback.following());
        assert_eq!(scrollback.first_shown(5, 3), 2);
        assert_eq!(scrollback.first_shown(5, 10), 0);
    }

    #[test]
    fn only_errors_wrap() {
        let mut scrollback = Scrollback::default();
        scrollback.push_text("abcdefg", LineKind::Output);
        scrollback.push_text("Error: xyz", LineKind::Error);
        let shown: Vec<String> = scrollback.shown(4).into_iter().map(|l| l.text).collect();
        assert_eq!(shown, ["abcdefg", "Erro", "r: x", "yz"]);
        assert_eq!(scrollback.shown(0).len(), 11);
    }
}
