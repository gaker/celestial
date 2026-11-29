// Text-level handling of command lines and procedure libraries: comments,
// continuation lines, quoted words, PROC ... RETURN blocks and $n macros.

use thiserror::Error;

#[derive(Debug, Error, PartialEq)]
pub(crate) enum LibraryError {
    #[error("unterminated quote in {0:?}")]
    UnterminatedQuote(String),
    #[error("PROC needs a procedure name")]
    MissingName,
    #[error("PROC {name} starts inside procedure {open}")]
    NestedProc { name: String, open: String },
    #[error("procedure {0} has no RETURN")]
    MissingReturn(String),
}

// A procedure: its name in upper case and its command lines, the closing
// RETURN included.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Procedure {
    pub(crate) name: String,
    pub(crate) lines: Vec<String>,
}

impl Procedure {
    // The library lines it takes: PROC, the body and RETURN.
    fn line_count(&self) -> usize {
        self.lines.len() + 1
    }
}

// The procedures INPRO has read. A procedure read later replaces one of the
// same name.
#[derive(Debug, Clone, Default)]
pub(crate) struct Library {
    procedures: Vec<Procedure>,
}

impl Library {
    pub(crate) fn add(&mut self, procedures: Vec<Procedure>) {
        for procedure in procedures {
            match self
                .procedures
                .iter_mut()
                .find(|p| p.name == procedure.name)
            {
                Some(existing) => *existing = procedure,
                None => self.procedures.push(procedure),
            }
        }
    }

    pub(crate) fn clear(&mut self) {
        self.procedures.clear();
    }

    pub(crate) fn get(&self, name: &str) -> Option<&Procedure> {
        let name = name.to_uppercase();
        self.procedures.iter().find(|p| p.name == name)
    }

    pub(crate) fn names(&self) -> Vec<String> {
        self.procedures.iter().map(|p| p.name.clone()).collect()
    }

    pub(crate) fn line_count(&self) -> usize {
        self.procedures.iter().map(Procedure::line_count).sum()
    }
}

// The command lines of `text`: a line ending in a backslash continues on the
// next, tabs become spaces, surrounding blanks are trimmed, and blank lines
// and comments (first non-blank character '!') are dropped.
pub(crate) fn command_lines(text: &str) -> Vec<String> {
    let mut lines = Vec::new();
    let mut pending = String::new();
    for raw in text.lines() {
        let raw = raw.replace('\t', " ");
        match raw.strip_suffix('\\') {
            Some(start) => pending.push_str(start),
            None => {
                pending.push_str(&raw);
                push_command(&mut lines, &pending);
                pending.clear();
            }
        }
    }
    push_command(&mut lines, &pending);
    lines
}

fn push_command(lines: &mut Vec<String>, line: &str) {
    let line = line.trim();
    if !line.is_empty() && !line.starts_with('!') {
        lines.push(line.to_string());
    }
}

// The words of a command line. A word starting with a double or single
// quote runs to the matching quote, which may enclose spaces; the quotes
// are removed.
pub(crate) fn words(line: &str) -> Result<Vec<String>, LibraryError> {
    let mut words = Vec::new();
    let mut rest = line.trim_start();
    while let Some(first) = rest.chars().next() {
        let (word, after) = if first == '"' || first == '\'' {
            let body = &rest[1..];
            let end = body
                .find(first)
                .ok_or_else(|| LibraryError::UnterminatedQuote(line.to_string()))?;
            (&body[..end], &body[end + 1..])
        } else {
            let end = rest.find(char::is_whitespace).unwrap_or(rest.len());
            (&rest[..end], &rest[end..])
        };
        words.push(word.to_string());
        rest = after.trim_start();
    }
    Ok(words)
}

// The procedures in a library file. Lines outside PROC ... RETURN blocks
// are ignored.
pub(crate) fn parse_library(text: &str) -> Result<Vec<Procedure>, LibraryError> {
    let mut procedures = Vec::new();
    let mut open: Option<Procedure> = None;
    for line in command_lines(text) {
        let keyword = first_word(&line);
        if keyword == "PROC" {
            let name = line.split_whitespace().nth(1).map(str::to_uppercase);
            let Some(name) = name else {
                return Err(LibraryError::MissingName);
            };
            if let Some(procedure) = open {
                return Err(LibraryError::NestedProc {
                    name,
                    open: procedure.name,
                });
            }
            open = Some(Procedure {
                name,
                lines: Vec::new(),
            });
        } else if let Some(procedure) = open.as_mut() {
            procedure.lines.push(line);
            if keyword == "RETURN" {
                procedures.extend(open.take());
            }
        }
    }
    match open {
        Some(procedure) => Err(LibraryError::MissingReturn(procedure.name)),
        None => Ok(procedures),
    }
}

// The first word of a command line in upper case.
pub(crate) fn first_word(line: &str) -> String {
    line.split_whitespace()
        .next()
        .unwrap_or_default()
        .to_uppercase()
}

// `line` with each macro $n replaced by the nth argument, or removed when
// there are fewer arguments. A $ not followed by a digit is kept.
pub(crate) fn substitute(line: &str, args: &[String]) -> String {
    let mut result = String::with_capacity(line.len());
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        if c != '$' || !chars.peek().is_some_and(char::is_ascii_digit) {
            result.push(c);
            continue;
        }
        let mut number = 0usize;
        while let Some(digit) = chars.peek().and_then(|d| d.to_digit(10)) {
            number = number.saturating_mul(10).saturating_add(digit as usize);
            chars.next();
        }
        if let Some(arg) = number.checked_sub(1).and_then(|i| args.get(i)) {
            result.push_str(arg);
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn command_lines_drop_comments_and_join_continuations() {
        let text = "! a comment\n\n  USE IH \\\nID\n\tFIT\t\n   ! indented comment\nSLIST \\";
        assert_eq!(command_lines(text), ["USE IH ID", "FIT", "SLIST"]);
    }

    #[test]
    fn words_keep_quoted_spaces_and_drop_quotes() {
        assert_eq!(
            words(r#"INDAT "/a b/c.dat" 'x y'  z"#).unwrap(),
            ["INDAT", "/a b/c.dat", "x y", "z"]
        );
        assert_eq!(words("  ").unwrap(), Vec::<String>::new());
        assert_eq!(
            words(r#"INDAT "/a b"#),
            Err(LibraryError::UnterminatedQuote(r#"INDAT "/a b"#.into()))
        );
    }

    const LIBRARY: &str = "! header comment
STRAY LINE
PROC probe
ECHO ON
! inside
INDAT \"/tmp/x.dat\"
RETURN
PROC TWO
FIT
return
";

    #[test]
    fn parse_library_reads_proc_blocks() {
        let procedures = parse_library(LIBRARY).unwrap();
        assert_eq!(
            procedures,
            [
                Procedure {
                    name: "PROBE".into(),
                    lines: vec![
                        "ECHO ON".into(),
                        "INDAT \"/tmp/x.dat\"".into(),
                        "RETURN".into()
                    ],
                },
                Procedure {
                    name: "TWO".into(),
                    lines: vec!["FIT".into(), "return".into()],
                },
            ]
        );
        let mut library = Library::default();
        library.add(procedures);
        assert_eq!(library.line_count(), 7);
        library.add(parse_library("PROC two\nRETURN\n").unwrap());
        assert_eq!(library.line_count(), 6);
        assert_eq!(library.get("two").unwrap().lines, ["RETURN"]);
        assert!(library.get("THREE").is_none());
    }

    #[test]
    fn parse_library_rejects_bad_blocks() {
        assert_eq!(
            parse_library("PROC A\nFIT\n"),
            Err(LibraryError::MissingReturn("A".into()))
        );
        assert_eq!(
            parse_library("PROC A\nPROC B\nRETURN\n"),
            Err(LibraryError::NestedProc {
                name: "B".into(),
                open: "A".into()
            })
        );
        assert_eq!(parse_library("! c\nPROC\n"), Err(LibraryError::MissingName));
    }

    #[test]
    fn substitute_replaces_numbered_macros() {
        let args = ["IH".to_string(), "ID".to_string()];
        assert_eq!(substitute("USE $1 $2 $3", &args), "USE IH ID ");
        assert_eq!(substitute("cost $x $ $0", &args), "cost $x $ ");
        let many: Vec<String> = (1..=12).map(|n| n.to_string()).collect();
        assert_eq!(substitute("$12$1", &many), "121");
    }
}
