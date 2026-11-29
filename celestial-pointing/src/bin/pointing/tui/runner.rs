// The runner's events as owned values, so that they can be passed from the
// worker thread to the screen.

use celestial_pointing::commands::CommandOutput;

use crate::shell::Event;

#[derive(Debug, Clone)]
pub(crate) enum Shown {
    Line(String),
    Echo(String),
    Output {
        line: String,
        output: Box<CommandOutput>,
        text: String,
    },
    Message(String),
    Error(String),
}

impl Shown {
    pub(crate) fn from_event(event: Event<'_>) -> Self {
        match event {
            Event::Line(line) => Self::Line(line.to_string()),
            Event::Echo(line) => Self::Echo(line.to_string()),
            Event::Output { line, output, text } => Self::Output {
                line: line.to_string(),
                output: Box::new(output.clone()),
                text: text.to_string(),
            },
            Event::Message(text) => Self::Message(text.to_string()),
            Event::Error(error) => Self::Error(format!("Error: {error}")),
        }
    }
}
