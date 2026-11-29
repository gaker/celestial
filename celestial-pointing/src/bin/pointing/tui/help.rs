// The help overlay's text: the keys, then every command's HELP line.

use celestial_pointing::commands::commands;

use crate::shell_commands::SHELL_COMMANDS;

// Each key, or keys, and what it does.
const KEYS: &[(&str, &str)] = &[
    ("F1, ? on an empty line", "show or hide this help"),
    ("Enter", "run the line"),
    ("Tab", "complete the word before the cursor"),
    ("Up, Down", "previous and next history line"),
    (
        "Ctrl-R",
        "search the history; Ctrl-R again for older matches",
    ),
    (
        "Left, Right, Home, End",
        "move the cursor; also Ctrl-A, Ctrl-E",
    ),
    ("Ctrl-Left, Ctrl-Right", "move by word; also Alt-B, Alt-F"),
    (
        "Ctrl-W, Ctrl-U, Ctrl-K",
        "delete the word before, the line before, the rest",
    ),
    ("PgUp, PgDn, mouse wheel", "scroll the session"),
    ("Ctrl-C", "clear the line"),
    (
        "Esc, Ctrl-C while lines run",
        "cancel: FAUTO stops its search and the lines not yet run are skipped",
    ),
    ("Ctrl-D on an empty line", "leave, as END does"),
    (
        "F6",
        "move the focus between the input line and the sidebar",
    ),
    ("Esc", "back to the input line from the sidebar"),
    (
        "Tab, Shift-Tab, 1 to 5",
        "in the sidebar, switch tabs; a click on a title does the same",
    ),
    (
        "arrows, click",
        "on G and GSCAT, select a point; the line under the plot describes it",
    ),
    (
        "Up, Down, PgUp, PgDn",
        "in Obs and Model, move the selection",
    ),
    (
        "s, r",
        "in Obs, sort by the next column, reverse the order; a click on a heading sorts too",
    ),
    (
        "m, u",
        "on G, GSCAT and Obs, run MASK or UNMASK for the selected observation, then FIT",
    ),
    ("Enter", "in Obs, mask or unmask the selected row, then FIT"),
    (
        "f, u, d or Delete",
        "in Model, run FIX, UNFIX or LOSE for the selected term, then FIT",
    ),
    (
        "[ and ]",
        "narrow or widen the sidebar, on an empty line or in the sidebar",
    ),
    ("drag the divider", "resize the sidebar with the mouse"),
    ("F7", "zoom the sidebar to the full width and back"),
    (
        "F9",
        "turn mouse capture off or on; without it the terminal selects text",
    ),
    (
        "Shift-drag",
        "select text while mouse capture is on, in most terminals",
    ),
];

// The help text for a box `width` columns wide. Long entries wrap with a
// hanging indent under their text.
pub(crate) fn help_lines(width: usize) -> Vec<String> {
    let key_width = KEYS
        .iter()
        .map(|(k, _)| k.chars().count())
        .max()
        .unwrap_or(0);
    let mut lines = vec!["Keys".to_string(), String::new()];
    for (keys, action) in KEYS {
        let prefix = format!("  {keys:<key_width$}  ");
        let indent = prefix.chars().count();
        lines.extend(hanging(&prefix, indent, action, width));
    }
    lines.push(String::new());
    lines.push("Commands".to_string());
    lines.push(String::new());
    let descriptions = commands()
        .iter()
        .map(|command| command.description())
        .chain(SHELL_COMMANDS.iter().map(|command| command.help));
    for description in descriptions {
        lines.extend(hanging("  ", 4, description, width));
    }
    lines
}

// `prefix` and `text` filled to `width` columns, later lines indented by
// `indent` columns. A word longer than the room is left whole.
fn hanging(prefix: &str, indent: usize, text: &str, width: usize) -> Vec<String> {
    let first_room = width.saturating_sub(prefix.chars().count()).max(10);
    let room = width.saturating_sub(indent).max(10);
    let mut lines = Vec::new();
    let mut line = String::new();
    for word in text.split_whitespace() {
        let length = line.chars().count();
        let limit = if lines.is_empty() { first_room } else { room };
        if length > 0 && length + 1 + word.chars().count() > limit {
            lines.push(std::mem::take(&mut line));
        }
        if !line.is_empty() {
            line.push(' ');
        }
        line.push_str(word);
    }
    lines.push(line);
    lines
        .into_iter()
        .enumerate()
        .map(|(index, line)| match index {
            0 => format!("{prefix}{line}"),
            _ => format!("{:indent$}{line}", ""),
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn long_entries_wrap_under_their_text() {
        assert_eq!(
            hanging("  F6  ", 6, "move the focus between panes", 20),
            ["  F6  move the focus", "      between panes"]
        );
        assert_eq!(
            hanging("  ", 4, "CALL <name>: run a procedure", 16),
            ["  CALL <name>:", "    run a", "    procedure"]
        );
        assert_eq!(hanging("", 0, "", 20), [""]);
        let lines = help_lines(60);
        assert!(lines
            .iter()
            .all(|line| line.chars().count() <= 60 || !line.contains(' ')));
        assert!(lines.contains(&"Commands".to_string()));
    }
}
