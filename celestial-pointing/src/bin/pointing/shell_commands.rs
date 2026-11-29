// The commands the shell runs itself, which HELP lists and completion offers.

// What a shell command's first argument names, for completion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ShellArguments {
    Path,
    Procedure,
    // A path after GC's P or B.
    GraphFile,
    Other,
}

// The commands the shell runs itself, as `run_line` recognizes them, and the
// line HELP prints for each.
pub(crate) struct ShellCommand {
    pub(crate) names: &'static [&'static str],
    pub(crate) arguments: ShellArguments,
    pub(crate) help: &'static str,
}

pub(crate) const SHELL_COMMANDS: &[ShellCommand] = &[
    ShellCommand {
        names: &["INPRO"],
        arguments: ShellArguments::Path,
        help: "INPRO [<path>]: read a procedure library, replacing procedures of the same name; \
               with no path, empty the library",
    },
    ShellCommand {
        names: &["CALL"],
        arguments: ShellArguments::Procedure,
        help: "CALL <name> [<arg>...] or .<name>: run a procedure, replacing $1, $2... by the \
               arguments",
    },
    ShellCommand {
        names: &["PROC", "RETURN"],
        arguments: ShellArguments::Other,
        help: "PROC <name> ... RETURN: a procedure, in a library file only",
    },
    ShellCommand {
        names: &["ECHO"],
        arguments: ShellArguments::Other,
        help: "ECHO [ON | OFF]: show the commands procedures run (default ON)",
    },
    ShellCommand {
        names: &["GC"],
        arguments: ShellArguments::GraphFile,
        help: "GC [C | P [<path>] | B [<path>]]: forget the last graph (C, the default), or \
               write it as an SVG file with colored (P) or black (B) pens; the path defaults to \
               pointing.svg",
    },
    ShellCommand {
        names: &["HELP"],
        arguments: ShellArguments::Other,
        help: "HELP: list the commands",
    },
    ShellCommand {
        names: &["END", "QUIT", "QU", "Q"],
        arguments: ShellArguments::Other,
        help: "END, QUIT, QU or Q: leave",
    },
];
