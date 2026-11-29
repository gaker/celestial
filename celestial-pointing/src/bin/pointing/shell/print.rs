// Line mode: each runner event printed as text.

use std::io::{self, Write};

use super::{Event, Report};

pub(crate) struct Printer<'a, W: Write> {
    out: &'a mut W,
}

impl<'a, W: Write> Printer<'a, W> {
    pub(crate) fn new(out: &'a mut W) -> Self {
        Self { out }
    }

    pub(crate) fn flush(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

impl<W: Write> Report for Printer<'_, W> {
    fn report(&mut self, event: Event<'_>) -> io::Result<()> {
        match event {
            Event::Line(line) => writeln!(self.out, "*{line}"),
            Event::Echo(line) => writeln!(self.out, "> {line}"),
            Event::Output { text, .. } => write!(self.out, "{text}"),
            Event::Message(text) => writeln!(self.out, "{text}"),
            Event::Error(error) => writeln!(self.out, "Error: {error}"),
        }
    }
}
