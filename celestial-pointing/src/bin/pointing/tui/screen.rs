// The terminal in full-screen mode: raw mode, the alternate screen and mouse
// capture, undone when the screen is dropped and when the program panics.

use std::io::{self, Stdout};

use ratatui::backend::CrosstermBackend;
use ratatui::crossterm::event::{DisableMouseCapture, EnableMouseCapture};
use ratatui::crossterm::execute;
use ratatui::crossterm::terminal::{
    disable_raw_mode, enable_raw_mode, EnterAlternateScreen, LeaveAlternateScreen,
};
use ratatui::Terminal;

pub(crate) struct Screen {
    pub(crate) terminal: Terminal<CrosstermBackend<Stdout>>,
    mouse_capture: bool,
}

impl Screen {
    // Switches the terminal to full-screen mode with mouse capture. On
    // failure the terminal is restored before the error is returned.
    pub(crate) fn enter() -> io::Result<Self> {
        install_panic_hook();
        let entered = enable_raw_mode()
            .and_then(|()| execute!(io::stdout(), EnterAlternateScreen, EnableMouseCapture))
            .and_then(|()| Terminal::new(CrosstermBackend::new(io::stdout())));
        match entered {
            Ok(terminal) => Ok(Self {
                terminal,
                mouse_capture: true,
            }),
            Err(error) => {
                report_restore_error(restore());
                Err(error)
            }
        }
    }

    pub(crate) fn set_mouse_capture(&mut self, on: bool) -> io::Result<()> {
        if on != self.mouse_capture {
            if on {
                execute!(io::stdout(), EnableMouseCapture)?;
            } else {
                execute!(io::stdout(), DisableMouseCapture)?;
            }
            self.mouse_capture = on;
        }
        Ok(())
    }
}

impl Drop for Screen {
    fn drop(&mut self) {
        report_restore_error(restore());
    }
}

// Leaves full-screen mode. Each step runs even when an earlier one fails;
// the first failure is returned.
fn restore() -> io::Result<()> {
    let raw = disable_raw_mode();
    let screen = execute!(
        io::stdout(),
        DisableMouseCapture,
        LeaveAlternateScreen,
        ratatui::crossterm::cursor::Show
    );
    raw.and(screen)
}

fn report_restore_error(result: io::Result<()>) {
    if let Err(error) = result {
        eprintln!("pointing: restoring the terminal: {error}");
    }
}

// Restores the terminal before the panic message is printed, so that the
// message is readable and the shell is usable afterwards.
fn install_panic_hook() {
    let previous = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        report_restore_error(restore());
        previous(info);
    }));
}
