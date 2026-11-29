// One command line: the shell's own commands, procedure calls, and the
// session's commands.

use celestial_pointing::commands::{commands, execute};
use celestial_pointing::progress::NoProgress;

use super::{Event, Report, Shell, ShellError};
use crate::format::render;
use crate::graphics::{run_gc, Drawn};
use crate::library::{first_word, parse_library, substitute, words};
use crate::shell_commands::SHELL_COMMANDS;

// Procedures may call procedures this deep.
const MAX_CALL_DEPTH: usize = 32;

// What the caller does after a line.
pub(super) enum Flow {
    Continue,
    Return,
    End,
}

impl Shell {
    // Runs one command line at procedure depth `depth`, 0 at the prompt.
    pub(super) fn run_line(
        &mut self,
        line: &str,
        depth: usize,
        report: &mut dyn Report,
    ) -> Result<Flow, ShellError> {
        let words = words(line)?;
        let Some((first, args)) = words.split_first() else {
            return Ok(Flow::Continue);
        };
        let name = first.to_uppercase();
        if let Some(procedure) = name.strip_prefix('.') {
            return self.call_shorthand(procedure, args, depth, report);
        }
        match name.as_str() {
            "END" | "QUIT" | "QU" | "Q" => Ok(Flow::End),
            "ECHO" => {
                self.echo = on_off("ECHO", args)?;
                Ok(Flow::Continue)
            }
            "INPRO" if depth > 0 => usage("INPRO is not allowed in a procedure"),
            "INPRO" => self.inpro(args, report),
            "CALL" => match args.split_first() {
                Some((procedure, args)) => self.call(procedure, args, depth, report),
                None => usage("CALL needs a procedure name"),
            },
            "PROC" => usage("PROC is used only in procedure library files"),
            "RETURN" if depth == 0 => usage("RETURN is used only in procedures"),
            "RETURN" => Ok(Flow::Return),
            "HELP" => {
                help(report)?;
                Ok(Flow::Continue)
            }
            "GC" => {
                if let Some(message) = run_gc(&mut self.last_graph, args)? {
                    report.report(Event::Message(&message))?;
                }
                Ok(Flow::Continue)
            }
            _ => self.session_command(line, first, args, report),
        }
    }

    fn session_command(
        &mut self,
        line: &str,
        name: &str,
        args: &[String],
        report: &mut dyn Report,
    ) -> Result<Flow, ShellError> {
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let output = match report.progress() {
            Some(progress) => execute(&mut self.session, name, &args, progress)?,
            None => execute(&mut self.session, name, &args, &mut NoProgress)?,
        };
        let title = line.trim();
        let text = render(&output, title)?;
        report.report(Event::Output {
            line: title,
            output: &output,
            text: &text,
        })?;
        if let Some(drawn) = Drawn::from_output(&output, title) {
            self.last_graph = Some(drawn);
        }
        Ok(Flow::Continue)
    }

    // `.name` and `. name` both call `name`.
    fn call_shorthand(
        &mut self,
        procedure: &str,
        args: &[String],
        depth: usize,
        report: &mut dyn Report,
    ) -> Result<Flow, ShellError> {
        if !procedure.is_empty() {
            return self.call(procedure, args, depth, report);
        }
        match args.split_first() {
            Some((procedure, args)) => self.call(procedure, args, depth, report),
            None => usage(". needs a procedure name"),
        }
    }

    // Runs a procedure's lines until its RETURN. Each line is shown after
    // the `*` prompt and, with ECHO on, again after `> `; an ECHO line takes
    // effect before that. The first error ends the procedure and the
    // procedures that called it.
    fn call(
        &mut self,
        name: &str,
        args: &[String],
        depth: usize,
        report: &mut dyn Report,
    ) -> Result<Flow, ShellError> {
        if depth >= MAX_CALL_DEPTH {
            return usage(&format!("procedures nested deeper than {MAX_CALL_DEPTH}"));
        }
        let Some(procedure) = self.library.get(name).cloned() else {
            return usage(&format!(
                "no procedure {} in the library",
                name.to_uppercase()
            ));
        };
        for line in &procedure.lines {
            let line = substitute(line, args);
            report.report(Event::Line(&line))?;
            let result = if first_word(&line) == "ECHO" {
                self.run_line(&line, depth + 1, report)
                    .and_then(|flow| self.echo_line(&line, report).map(|()| flow))
            } else {
                self.echo_line(&line, report)
                    .and_then(|()| self.run_line(&line, depth + 1, report))
            };
            match result {
                Ok(Flow::Continue) => {}
                Ok(Flow::Return) => return Ok(Flow::Continue),
                Ok(Flow::End) => return Ok(Flow::End),
                Err(ShellError::Output(error)) => return Err(ShellError::Output(error)),
                Err(error) => {
                    return Err(ShellError::InProcedure {
                        procedure: procedure.name.clone(),
                        line,
                        source: Box::new(error),
                    })
                }
            }
        }
        Ok(Flow::Continue)
    }

    fn echo_line(&self, line: &str, report: &mut dyn Report) -> Result<(), ShellError> {
        if self.echo {
            report.report(Event::Echo(line))?;
        }
        Ok(())
    }

    // Reads a library file, or empties the library without a path. The
    // library is unchanged when the file cannot be read or parsed.
    fn inpro(&mut self, args: &[String], report: &mut dyn Report) -> Result<Flow, ShellError> {
        match args {
            [] => self.library.clear(),
            [path] => {
                let reading = format!("Reading procedures from file {path} ...");
                report.report(Event::Message(&reading))?;
                let text =
                    std::fs::read_to_string(path).map_err(|source| ShellError::LibraryFile {
                        path: path.clone(),
                        source,
                    })?;
                self.library.add(parse_library(&text)?);
            }
            _ => return usage("INPRO takes one path"),
        }
        let count = format!(
            "The library now contains {} lines.",
            self.library.line_count()
        );
        report.report(Event::Message(&count))?;
        Ok(Flow::Continue)
    }
}

fn help(report: &mut dyn Report) -> std::io::Result<()> {
    for command in commands() {
        report.report(Event::Message(command.description()))?;
    }
    for command in SHELL_COMMANDS {
        report.report(Event::Message(command.help))?;
    }
    Ok(())
}

fn usage(message: &str) -> Result<Flow, ShellError> {
    Err(ShellError::Usage(message.to_string()))
}

// ON (the default) or OFF.
fn on_off(command: &str, args: &[String]) -> Result<bool, ShellError> {
    match args {
        [] => Ok(true),
        [flag] if flag.eq_ignore_ascii_case("ON") => Ok(true),
        [flag] if flag.eq_ignore_ascii_case("OFF") => Ok(false),
        _ => Err(ShellError::Usage(format!("{command} takes ON or OFF"))),
    }
}
