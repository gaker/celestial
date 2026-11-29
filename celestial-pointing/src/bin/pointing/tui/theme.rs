// The full-screen UI's styles. Colors are the terminal's own ANSI colors, so
// they follow its light or dark palette; with NO_COLOR set, only bold, dim and
// reversed text are used.

use ratatui::style::{Color, Modifier, Style};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Theme {
    color: bool,
}
impl Theme {
    // Colors unless the NO_COLOR environment variable is set and not empty.
    pub(crate) fn from_environment() -> Self {
        let no_color = std::env::var_os("NO_COLOR").is_some_and(|value| !value.is_empty());
        Self { color: !no_color }
    }

    #[cfg(test)]
    pub(crate) fn plain() -> Self {
        Self { color: false }
    }

    fn colored(self, color: Color, fallback: Style) -> Style {
        if self.color {
            Style::new().fg(color)
        } else {
            fallback
        }
    }

    // A command line in the session pane, and the prompt.
    pub(crate) fn command(self) -> Style {
        Style::new().add_modifier(Modifier::BOLD)
    }

    pub(crate) fn error(self) -> Style {
        self.colored(Color::Red, Style::new().add_modifier(Modifier::BOLD))
    }

    // Text that matters less: echoed lines, hints, weak terms, masked rows.
    pub(crate) fn dim(self) -> Style {
        Style::new().add_modifier(Modifier::DIM)
    }

    // Titles, the focused border and the plotted points.
    pub(crate) fn accent(self) -> Style {
        self.colored(Color::Cyan, Style::new().add_modifier(Modifier::BOLD))
    }

    // The selected point or row, and the current tab.
    pub(crate) fn selected(self) -> Style {
        Style::new().add_modifier(Modifier::REVERSED)
    }

    // The Sky RMS line after a fit.
    pub(crate) fn note(self) -> Style {
        self.colored(Color::Yellow, Style::new())
            .add_modifier(Modifier::BOLD)
    }

    // The selected point on a plot.
    pub(crate) fn highlight(self) -> Style {
        self.colored(Color::Yellow, Style::new().add_modifier(Modifier::REVERSED))
            .add_modifier(Modifier::BOLD)
    }

    pub(crate) fn status(self) -> Style {
        Style::new().add_modifier(Modifier::REVERSED)
    }

    // The color of a plot's zero lines and circles.
    pub(crate) fn guide_color(self) -> Color {
        if self.color {
            Color::DarkGray
        } else {
            Color::Reset
        }
    }

    // The color of plotted points: the terminal's default without colors.
    pub(crate) fn point_color(self) -> Color {
        if self.color {
            Color::Cyan
        } else {
            Color::Reset
        }
    }
}
