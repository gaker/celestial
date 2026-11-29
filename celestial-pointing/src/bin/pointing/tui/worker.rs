// Running command lines on a worker thread, so that the screen keeps
// drawing during a long search such as FAUTO's. The shell moves to the
// worker for each batch of lines and comes back in the last message; while
// it is away, the sidebar and the status bar show the session from before
// the batch. The worker sends the runner's events as they happen and the
// search's log lines as they are written. Esc or Ctrl-C sets the cancel
// flag, which the search reads between steps and the worker reads between
// lines.

use std::io;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, Receiver, Sender, TryRecvError};
use std::sync::Arc;
use std::thread::{self, JoinHandle};
use std::time::Instant;

use celestial_pointing::progress::Progress;

use super::app::App;
use super::runner::Shown;
use super::scrollback::{LineKind, SessionLine};
use crate::shell::{Event, Report, Shell};

const SPINNER: [char; 10] = ['⠋', '⠙', '⠹', '⠸', '⠼', '⠴', '⠦', '⠧', '⠇', '⠏'];

pub(crate) enum Message {
    Shown(Shown),
    // A log line of a running search.
    Progress(String),
    // The batch ended: the shell, and whether a line ended the session.
    Finished {
        shell: Box<Shell>,
        result: io::Result<bool>,
    },
}

// A batch running on the worker: the thread, where its messages arrive, the
// cancel flag, when it started, the line running and the search's log so
// far. The thread returns the error from sending its last message.
pub(crate) struct Busy {
    thread: Option<JoinHandle<io::Result<()>>>,
    receiver: Receiver<Message>,
    cancel: Arc<AtomicBool>,
    started: Instant,
    line: String,
    streamed: Vec<String>,
    // Screen updates so far, which turn the spinner.
    ticks: usize,
}

impl Busy {
    pub(crate) fn new(receiver: Receiver<Message>, cancel: Arc<AtomicBool>) -> Self {
        Self {
            thread: None,
            receiver,
            cancel,
            started: Instant::now(),
            line: String::new(),
            streamed: Vec::new(),
            ticks: 0,
        }
    }

    pub(crate) fn cancel(&self) {
        self.cancel.store(true, Ordering::Relaxed);
    }

    // The search's log so far, and a line with the spinner, the line
    // running, the time taken and how to cancel.
    fn running_lines(&self) -> Vec<SessionLine> {
        let mut lines: Vec<SessionLine> = self
            .streamed
            .iter()
            .map(|text| SessionLine {
                text: text.clone(),
                kind: LineKind::Echo,
            })
            .collect();
        let spinner = SPINNER[self.ticks % SPINNER.len()];
        let seconds = self.started.elapsed().as_secs();
        let action = if self.cancel.load(Ordering::Relaxed) {
            "cancelling"
        } else {
            "Esc cancels"
        };
        lines.push(SessionLine {
            text: format!("{spinner} {} · {seconds} s · {action}", self.line),
            kind: LineKind::Note,
        });
        lines
    }
}

// The worker's `Report`: it sends each event and each log line to the
// screen, and reads the cancel flag for the search.
struct Streaming {
    sender: Sender<Message>,
    cancel: Arc<AtomicBool>,
}

impl Streaming {
    fn send(&self, message: Message) -> io::Result<()> {
        self.sender
            .send(message)
            .map_err(|_| io::Error::other("the screen stopped reading the worker's output"))
    }
}

impl Report for Streaming {
    fn report(&mut self, event: Event<'_>) -> io::Result<()> {
        self.send(Message::Shown(Shown::from_event(event)))
    }

    fn progress(&mut self) -> Option<&mut dyn Progress> {
        Some(self)
    }
}

impl Progress for Streaming {
    // When the screen has stopped, the search is stopped too.
    fn line(&mut self, line: &str) {
        if self.send(Message::Progress(line.to_string())).is_err() {
            self.cancel.store(true, Ordering::Relaxed);
        }
    }

    fn cancelled(&mut self) -> bool {
        self.cancel.load(Ordering::Relaxed)
    }
}

// Runs `lines` until one ends the session or the batch is cancelled. True
// when a line ended the session.
fn run_batch(shell: &mut Shell, lines: &[String], streaming: &mut Streaming) -> io::Result<bool> {
    for (index, line) in lines.iter().enumerate() {
        if streaming.cancel.load(Ordering::Relaxed) {
            let left = lines.len() - index;
            let message = format!("Cancelled: {left} more line(s) not run.");
            streaming.report(Event::Message(&message))?;
            return Ok(false);
        }
        streaming.report(Event::Line(line))?;
        if shell.top_level(line, streaming)? {
            return Ok(true);
        }
    }
    Ok(false)
}

impl App {
    pub(crate) fn busy(&self) -> bool {
        self.busy.is_some()
    }

    // Starts `lines` on the worker. Fails when the thread cannot start; the
    // shell is then lost with it, so the UI stops.
    pub(crate) fn start(&mut self, lines: Vec<String>) -> io::Result<()> {
        let mut shell = std::mem::take(&mut self.shell);
        let (sender, receiver) = mpsc::channel();
        let cancel = Arc::new(AtomicBool::new(false));
        let mut streaming = Streaming {
            sender,
            cancel: Arc::clone(&cancel),
        };
        let thread = thread::Builder::new()
            .name("pointing-worker".to_string())
            .spawn(move || {
                let result = run_batch(&mut shell, &lines, &mut streaming);
                streaming.send(Message::Finished {
                    shell: Box::new(shell),
                    result,
                })
            })?;
        let mut busy = Busy::new(receiver, cancel);
        busy.thread = Some(thread);
        self.busy = Some(busy);
        self.show_running();
        Ok(())
    }

    // Shows what the worker has sent since the last call. Fails when the
    // worker stopped without returning the shell.
    pub(crate) fn poll_worker(&mut self) -> io::Result<()> {
        loop {
            let Some(busy) = &mut self.busy else {
                return Ok(());
            };
            match busy.receiver.try_recv() {
                Ok(message) => self.handle(message)?,
                Err(TryRecvError::Empty) => break,
                Err(TryRecvError::Disconnected) => return Err(lost_worker(busy)),
            }
        }
        if let Some(busy) = &mut self.busy {
            busy.ticks = busy.ticks.wrapping_add(1);
        }
        self.show_running();
        Ok(())
    }

    // Waits for the batch running, if any, to end.
    #[cfg(test)]
    pub(crate) fn wait(&mut self) -> io::Result<()> {
        while let Some(busy) = &mut self.busy {
            let message = match busy.receiver.recv() {
                Ok(message) => message,
                Err(_) => return Err(lost_worker(busy)),
            };
            self.handle(message)?;
        }
        Ok(())
    }

    fn handle(&mut self, message: Message) -> io::Result<()> {
        match message {
            Message::Shown(shown) => {
                if let (Shown::Line(line), Some(busy)) = (&shown, &mut self.busy) {
                    busy.line = line.clone();
                }
                self.show(shown);
            }
            Message::Progress(line) => {
                if let Some(busy) = &mut self.busy {
                    busy.streamed.push(line);
                }
            }
            Message::Finished { shell, result } => {
                self.shell = *shell;
                self.busy = None;
                self.scrollback.set_running(Vec::new());
                self.quit = result?;
                self.refresh();
            }
        }
        Ok(())
    }

    fn show_running(&mut self) {
        let lines = self.busy.as_ref().map(Busy::running_lines);
        self.scrollback.set_running(lines.unwrap_or_default());
    }
}

// The error for a worker that stopped without sending the shell back, with
// its panic message when it panicked.
fn lost_worker(busy: &mut Busy) -> io::Error {
    let lost = "the worker thread stopped without returning the session";
    let Some(thread) = busy.thread.take() else {
        return io::Error::other(lost);
    };
    match thread.join() {
        Ok(Ok(())) => io::Error::other(lost),
        Ok(Err(error)) => io::Error::other(format!("{lost}: {error}")),
        Err(panic) => {
            let reason = panic
                .downcast_ref::<&str>()
                .map(|s| s.to_string())
                .or_else(|| panic.downcast_ref::<String>().cloned())
                .unwrap_or_else(|| "unknown panic".to_string());
            io::Error::other(format!("{lost}: it panicked: {reason}"))
        }
    }
}
