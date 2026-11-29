// The full-screen terminal UI. It runs every line through the shell's
// runner, as line mode does, and shows the runner's events in the session
// pane.

mod app;
mod draw;
mod help;
mod keys;
mod layout;
mod line_input;
mod mouse;
mod popup;
mod runner;
mod screen;
mod scrollback;
mod sidebar;
mod status;
#[cfg(test)]
mod tests;
mod theme;
mod worker;

use std::io;
use std::time::Duration;

use ratatui::crossterm::event::{self, Event};

use crate::history::SavedHistory;
use app::App;
use screen::Screen;
use theme::Theme;

// How long the loop waits for a key before drawing again, and while a
// batch runs, so that the spinner turns and log lines appear.
const POLL: Duration = Duration::from_millis(250);
const BUSY_POLL: Duration = Duration::from_millis(100);

// Runs the UI until END, QUIT or Ctrl-D, then saves the history. Returns
// the number of lines that failed.
pub(crate) fn run() -> io::Result<usize> {
    let history = SavedHistory::open()?;
    let mut app = App::new(history, Theme::from_environment());
    let result = Screen::enter().and_then(|mut screen| event_loop(&mut screen, &mut app));
    app.history.save();
    result.map(|()| app.shell.failures())
}

fn event_loop(screen: &mut Screen, app: &mut App) -> io::Result<()> {
    loop {
        screen.terminal.draw(|frame| draw::draw(frame, app))?;
        if app.quit {
            return Ok(());
        }
        screen.set_mouse_capture(app.mouse_capture)?;
        let wait = if app.busy() { BUSY_POLL } else { POLL };
        if event::poll(wait)? {
            match event::read()? {
                Event::Key(key) => app.key(key)?,
                Event::Mouse(mouse) => app.mouse(mouse),
                _ => {}
            }
        }
        app.poll_worker()?;
    }
}
