// Tab completion of a command line: command names, term names, procedure
// names and file paths. Every list comes from the code that runs the
// commands, so completion offers what the shell accepts.

use celestial_pointing::commands::{commands, Arguments};
use celestial_pointing::term_names::{is_term_name, term_completions};

use crate::library::words;
use crate::shell_commands::{ShellArguments, SHELL_COMMANDS};

// A completion: `replacement` replaces the line from the returned start to
// the cursor, and `display` is what a list of candidates shows, with the
// command's `description` beside a command name. A `whole` candidate is a
// complete word, which a space follows when it is the only candidate; a
// directory or a partial harmonic name is not whole.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Candidate {
    pub(crate) display: String,
    pub(crate) replacement: String,
    pub(crate) description: Option<&'static str>,
    whole: bool,
}

// The session state completion reads: the loaded procedures and the terms
// of the current model.
#[derive(Debug, Clone, Default)]
pub(crate) struct Completions {
    pub(crate) procedures: Vec<String>,
    pub(crate) model_terms: Vec<String>,
}

// What the word at the cursor names.
enum WordKind {
    Command,
    Terms,
    Path,
    Procedure,
    Nothing,
}

impl Completions {
    // The byte offset where the word at `cursor` starts in `line`, and the
    // candidates that complete it.
    pub(crate) fn complete(&self, line: &str, cursor: usize) -> (usize, Vec<Candidate>) {
        let Some(before) = line.get(..cursor) else {
            return (cursor, Vec::new());
        };
        let start = word_start(before);
        let partial = &before[start..];
        let mut candidates = match word_kind(&before[..start]) {
            WordKind::Command => self.commands(partial),
            WordKind::Terms => self.terms(partial),
            WordKind::Path => paths(partial),
            WordKind::Procedure => self.procedures(partial, ""),
            WordKind::Nothing => Vec::new(),
        };
        if let [only] = candidates.as_mut_slice() {
            if only.whole {
                only.replacement.push(' ');
            }
        }
        (start, candidates)
    }

    // Library and shell command names, or `.` and a procedure name.
    fn commands(&self, partial: &str) -> Vec<Candidate> {
        if let Some(procedure) = partial.strip_prefix('.') {
            return self.procedures(procedure, ".");
        }
        let library = commands().iter().map(|command| command.name());
        let shell = SHELL_COMMANDS
            .iter()
            .flat_map(|command| command.names.iter().copied());
        let mut candidates = matching(library.chain(shell), partial, "", |_| true);
        for candidate in &mut candidates {
            candidate.description = command_description(&candidate.display);
        }
        candidates
    }

    fn terms(&self, partial: &str) -> Vec<Candidate> {
        let model = self.model_terms.iter().map(String::as_str);
        let table = term_completions(partial);
        let names = model.chain(table.iter().map(String::as_str));
        matching(names, partial, "", is_term_name)
    }

    fn procedures(&self, partial: &str, prefix: &str) -> Vec<Candidate> {
        matching(
            self.procedures.iter().map(String::as_str),
            partial,
            prefix,
            |_| true,
        )
    }
}

// The names that start with `partial` in any case, upper case after
// `prefix`, sorted and without repeats. `whole` says which are complete words.
fn matching<'a>(
    names: impl Iterator<Item = &'a str>,
    partial: &str,
    prefix: &str,
    whole: impl Fn(&str) -> bool,
) -> Vec<Candidate> {
    let partial = partial.to_uppercase();
    let mut names: Vec<String> = names
        .map(str::to_uppercase)
        .filter(|name| name.starts_with(&partial))
        .collect();
    names.sort();
    names.dedup();
    names
        .into_iter()
        .map(|name| Candidate {
            replacement: format!("{prefix}{name}"),
            description: None,
            whole: whole(&name),
            display: name,
        })
        .collect()
}

// The HELP line of the library or shell command `name`, in upper case.
pub(crate) fn command_description(name: &str) -> Option<&'static str> {
    if let Some(command) = commands().iter().find(|command| command.name() == name) {
        return Some(command.description());
    }
    SHELL_COMMANDS
        .iter()
        .find(|command| command.names.contains(&name))
        .map(|command| command.help)
}

// The offset just after the last whitespace outside double quotes.
fn word_start(before: &str) -> usize {
    let mut quoted = false;
    let mut start = 0;
    for (index, c) in before.char_indices() {
        if c == '"' {
            quoted = !quoted;
        } else if c.is_whitespace() && !quoted {
            start = index + c.len_utf8();
        }
    }
    start
}

// What the next word names, from the words before it.
fn word_kind(earlier: &str) -> WordKind {
    let Ok(earlier) = words(earlier) else {
        return WordKind::Nothing;
    };
    let Some((first, args)) = earlier.split_first() else {
        return WordKind::Command;
    };
    let name = first.to_uppercase();
    if let Some(command) = SHELL_COMMANDS
        .iter()
        .find(|c| c.names.contains(&name.as_str()))
    {
        return match (command.arguments, args) {
            (ShellArguments::Path, []) => WordKind::Path,
            (ShellArguments::Procedure, []) => WordKind::Procedure,
            (ShellArguments::GraphFile, [pens]) if is_pens(pens) => WordKind::Path,
            _ => WordKind::Nothing,
        };
    }
    match commands().iter().find(|command| command.name() == name) {
        Some(command) => match (command.arguments(), args.is_empty()) {
            (Arguments::Terms, _) => WordKind::Terms,
            (Arguments::Path, true) => WordKind::Path,
            _ => WordKind::Nothing,
        },
        None => WordKind::Nothing,
    }
}

// GC's P or B, which a path follows.
fn is_pens(word: &str) -> bool {
    word.eq_ignore_ascii_case("P") || word.eq_ignore_ascii_case("B")
}

// The entries of the partial path's directory whose names start with its
// last component. Hidden entries are offered only after a typed `.`. The
// paths are quoted when the partial path starts with a double quote or any
// of them has whitespace, and a completed file name closes the quote.
fn paths(partial: &str) -> Vec<Candidate> {
    let quoted = partial.starts_with('"');
    let text = partial.trim_start_matches('"');
    let (directory, prefix) = match text.rfind('/') {
        Some(index) => text.split_at(index + 1),
        None => ("", text),
    };
    let listing = if directory.is_empty() { "." } else { directory };
    let Ok(entries) = std::fs::read_dir(listing) else {
        return Vec::new();
    };
    let mut found: Vec<(String, bool)> = entries
        .filter_map(|entry| entry.ok())
        .filter_map(|entry| {
            let name = entry.file_name().into_string().ok()?;
            let hidden = name.starts_with('.') && !prefix.starts_with('.');
            (name.starts_with(prefix) && !hidden).then(|| (name, entry.path().is_dir()))
        })
        .collect();
    found.sort();
    let quote = quoted
        || directory.contains(char::is_whitespace)
        || found
            .iter()
            .any(|(name, _)| name.contains(char::is_whitespace));
    found
        .into_iter()
        .map(|(name, is_dir)| path_candidate(directory, &name, is_dir, quote))
        .collect()
}

fn path_candidate(directory: &str, name: &str, is_dir: bool, quote: bool) -> Candidate {
    let path = format!("{directory}{name}");
    let open = if quote { "\"" } else { "" };
    let (slash, close) = match (is_dir, quote) {
        (true, _) => ("/", ""),
        (false, true) => ("", "\""),
        (false, false) => ("", ""),
    };
    Candidate {
        display: format!("{name}{slash}"),
        replacement: format!("{open}{path}{slash}{close}"),
        description: None,
        whole: !is_dir,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::temp_dir::TempDir;

    fn completions() -> Completions {
        Completions {
            procedures: vec!["STEP".into(), "START".into(), "RAMP".into()],
            model_terms: vec!["IH".into(), "HDSH2".into()],
        }
    }

    // The start and the replacements for the whole line.
    fn complete(line: &str) -> (usize, Vec<String>) {
        let (start, candidates) = completions().complete(line, line.len());
        let replacements = candidates.into_iter().map(|c| c.replacement).collect();
        (start, replacements)
    }

    #[test]
    fn first_word_completes_library_and_shell_commands_in_upper_case() {
        assert_eq!(complete("fi"), (0, vec!["FIT".into(), "FIX".into()]));
        assert_eq!(complete("  In").1, ["INDAT", "INMOD", "INPRO"]);
        assert_eq!(complete("  In").0, 2);
        assert_eq!(complete("q").1, ["Q", "QU", "QUIT"]);
        let shell_names: usize = SHELL_COMMANDS.iter().map(|c| c.names.len()).sum();
        assert_eq!(complete("").1.len(), commands().len() + shell_names);
        assert!(complete("frob").1.is_empty());
        assert_eq!(complete("fit").1, ["FIT "]);
    }

    #[test]
    fn command_candidates_carry_their_help_line() {
        let (_, candidates) = completions().complete("GS", 2);
        assert_eq!(
            candidates[0].description.map(|d| d.split(':').next()),
            Some(Some("GSCAT [E|A] [<radius>]"))
        );
        let (_, candidates) = completions().complete("QU", 2);
        assert_eq!(candidates[0].description, Some("END, QUIT, QU or Q: leave"));
        let (_, candidates) = completions().complete("USE I", 5);
        assert!(candidates.iter().all(|c| c.description.is_none()));
    }

    #[test]
    fn a_leading_dot_completes_procedures() {
        assert_eq!(complete(".st").1, [".START", ".STEP"]);
        assert_eq!(complete(".").1, [".RAMP", ".START", ".STEP"]);
        assert_eq!(complete(".r").1, [".RAMP "]);
    }

    #[test]
    fn call_completes_its_first_argument_with_procedures() {
        assert_eq!(complete("call S"), (5, vec!["START".into(), "STEP".into()]));
        assert_eq!(complete("CALL r").1, ["RAMP "]);
        assert!(complete("CALL STEP x").1.is_empty());
    }

    #[test]
    fn term_commands_complete_every_argument_with_terms() {
        assert_eq!(
            complete("USE IH hds"),
            (
                7,
                ["HDSA", "HDSD", "HDSE", "HDSH", "HDSH2", "HDSQ", "HDSZ"]
                    .map(String::from)
                    .to_vec()
            )
        );
        assert_eq!(complete("lose dc").1, ["DCEC", "DCES"]);
        assert_eq!(complete("FIX T").1, ["TF", "TX", "TX10"]);
        assert_eq!(complete("unfix hdsh2").1[..2], ["HDSH2", "HDSH2CA"]);
        assert_eq!(complete("USE ID dn").1, ["DNP "]);
    }

    #[test]
    fn other_arguments_have_no_completions() {
        assert!(complete("MASK 1").1.is_empty());
        assert!(complete("FIT ").1.is_empty());
        assert!(complete("ECHO o").1.is_empty());
        assert!(complete("frob x").1.is_empty());
    }

    fn path_tree(name: &str) -> TempDir {
        let dir = TempDir::new(name);
        dir.write("probe.dat", "");
        dir.write("probe 2.dat", "");
        dir.write(".hidden", "");
        std::fs::create_dir(format!("{}/runs", dir.path())).unwrap();
        dir
    }

    #[test]
    fn path_commands_complete_files_and_directories() {
        let dir = path_tree("completion-paths");
        let root = dir.path();
        assert_eq!(
            complete(&format!("INDAT {root}/pr")),
            (
                6,
                vec![
                    format!("\"{root}/probe 2.dat\""),
                    format!("\"{root}/probe.dat\"")
                ]
            )
        );
        assert_eq!(
            complete(&format!("inpro {root}/r")).1,
            [format!("{root}/runs/")]
        );
        assert_eq!(complete(&format!("OUTMOD {root}/")).1.len(), 3);
        assert_eq!(
            complete(&format!("INMOD {root}/.h")).1,
            [format!("{root}/.hidden ")]
        );
        assert!(complete(&format!("INDAT {root}/probe.dat x")).1.is_empty());
        let (_, candidates) =
            completions().complete(&format!("INDAT {root}/r"), 6 + root.len() + 2);
        assert_eq!(candidates[0].display, "runs/");
    }

    #[test]
    fn gc_completes_a_path_after_p_or_b() {
        let dir = path_tree("completion-gc");
        let root = dir.path();
        assert_eq!(
            complete(&format!("GC p {root}/r")).1,
            [format!("{root}/runs/")]
        );
        assert_eq!(complete(&format!("gc B {root}/")).1.len(), 3);
        assert!(complete(&format!("GC {root}/r")).1.is_empty());
        assert!(complete(&format!("GC C {root}/r")).1.is_empty());
        assert!(complete(&format!("GC P {root}/probe.dat {root}/r"))
            .1
            .is_empty());
    }

    #[test]
    fn a_path_after_a_double_quote_keeps_the_quote() {
        let dir = path_tree("completion-quoted");
        let root = dir.path();
        assert_eq!(
            complete(&format!("INDAT \"{root}/probe 2")),
            (6, vec![format!("\"{root}/probe 2.dat\" ")])
        );
        assert_eq!(
            complete(&format!("INDAT \"{root}/ru")).1,
            [format!("\"{root}/runs/")]
        );
        assert!(complete("INDAT /no/such/directory/x").1.is_empty());
    }

    #[test]
    fn a_cursor_inside_the_line_completes_the_word_before_it() {
        let (start, candidates) = completions().complete("FI IH", 2);
        assert_eq!(start, 0);
        assert_eq!(candidates[0].replacement, "FIT");
        assert!(completions().complete("FIT", 10).1.is_empty());
    }
}
