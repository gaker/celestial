mod axes;
mod completion;
mod editor;
mod format;
mod graphics;
mod history;
mod library;
mod shell;
mod shell_commands;
mod svg;
#[cfg(test)]
mod temp_dir;
mod tui;

use std::io::{self, IsTerminal, Read};
use std::process::ExitCode;

const USAGE: &str = "usage: pointing [--plain] [<script>]";

fn main() -> ExitCode {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let plain = args.first().is_some_and(|arg| arg == "--plain");
    if plain {
        args.remove(0);
    }
    let stdout = io::stdout();
    let stdin = io::stdin();
    let result = match args.as_slice() {
        [] if stdin.is_terminal() && stdout.is_terminal() && !plain => tui::run(),
        [] if stdin.is_terminal() => editor::run(&mut stdout.lock()),
        [] => read_all(stdin.lock()).and_then(|text| shell::run_script(&text, &mut stdout.lock())),
        [flag] if flag == "-h" || flag == "--help" => {
            println!("{USAGE}");
            return ExitCode::SUCCESS;
        }
        [path] => std::fs::read_to_string(path)
            .and_then(|text| shell::run_script(&text, &mut stdout.lock())),
        _ => {
            eprintln!("{USAGE}");
            return ExitCode::from(2);
        }
    };
    match result {
        Ok(0) => ExitCode::SUCCESS,
        Ok(_) => ExitCode::FAILURE,
        Err(error) => {
            eprintln!("pointing: {error}");
            ExitCode::FAILURE
        }
    }
}

fn read_all(mut input: impl Read) -> io::Result<String> {
    let mut text = String::new();
    input.read_to_string(&mut text)?;
    Ok(text)
}
