// The input line: editing, history browsing and reverse history search.
// `cursor` is a byte offset into `text` at a character boundary.

#[derive(Debug, Default)]
pub(crate) struct LineInput {
    text: String,
    cursor: usize,
    browse: Option<Browse>,
    search: Option<Search>,
}

// History browsing: the entry shown, counted from the oldest, and the line
// that was being typed before browsing started.
#[derive(Debug)]
struct Browse {
    index: usize,
    draft: String,
}

// A reverse search: the text typed so far and the newest matching entry at
// or before the entry where the search goes on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Search {
    pub(crate) query: String,
    pub(crate) found: Option<usize>,
}

impl LineInput {
    pub(crate) fn text(&self) -> &str {
        &self.text
    }

    pub(crate) fn cursor(&self) -> usize {
        self.cursor
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.text.is_empty()
    }

    pub(crate) fn search(&self) -> Option<&Search> {
        self.search.as_ref()
    }

    pub(crate) fn set(&mut self, text: &str) {
        self.text = text.to_string();
        self.cursor = self.text.len();
        self.browse = None;
    }

    // The text, leaving the line empty.
    pub(crate) fn take(&mut self) -> String {
        self.cursor = 0;
        self.browse = None;
        std::mem::take(&mut self.text)
    }

    pub(crate) fn insert(&mut self, c: char) {
        self.text.insert(self.cursor, c);
        self.cursor += c.len_utf8();
        self.browse = None;
    }

    // Replaces the text from `start` to the cursor with `replacement`.
    pub(crate) fn replace_before_cursor(&mut self, start: usize, replacement: &str) {
        let start = start.min(self.cursor);
        self.text.replace_range(start..self.cursor, replacement);
        self.cursor = start + replacement.len();
        self.browse = None;
    }

    pub(crate) fn backspace(&mut self) {
        if let Some(previous) = self.previous_boundary() {
            self.text.replace_range(previous..self.cursor, "");
            self.cursor = previous;
        }
    }

    pub(crate) fn delete(&mut self) {
        if let Some(next) = self.next_boundary() {
            self.text.replace_range(self.cursor..next, "");
        }
    }

    pub(crate) fn left(&mut self) {
        self.cursor = self.previous_boundary().unwrap_or(self.cursor);
    }

    pub(crate) fn right(&mut self) {
        self.cursor = self.next_boundary().unwrap_or(self.cursor);
    }

    pub(crate) fn home(&mut self) {
        self.cursor = 0;
    }

    pub(crate) fn end(&mut self) {
        self.cursor = self.text.len();
    }

    // To the start of the word before the cursor.
    pub(crate) fn word_left(&mut self) {
        let before = &self.text[..self.cursor];
        let trimmed = before.trim_end();
        self.cursor = trimmed
            .rfind(char::is_whitespace)
            .map_or(0, |index| index + 1);
    }

    // To the end of the word after the cursor.
    pub(crate) fn word_right(&mut self) {
        let after = &self.text[self.cursor..];
        let skipped = after.len() - after.trim_start().len();
        let rest = &after[skipped..];
        let word = rest.find(char::is_whitespace).unwrap_or(rest.len());
        self.cursor += skipped + word;
    }

    // Deletes the word before the cursor.
    pub(crate) fn delete_word_left(&mut self) {
        let end = self.cursor;
        self.word_left();
        self.text.replace_range(self.cursor..end, "");
    }

    pub(crate) fn delete_to_end(&mut self) {
        self.text.truncate(self.cursor);
    }

    pub(crate) fn delete_to_start(&mut self) {
        self.text.replace_range(..self.cursor, "");
        self.cursor = 0;
    }

    fn previous_boundary(&self) -> Option<usize> {
        self.text[..self.cursor]
            .char_indices()
            .last()
            .map(|(i, _)| i)
    }

    fn next_boundary(&self) -> Option<usize> {
        let c = self.text[self.cursor..].chars().next()?;
        Some(self.cursor + c.len_utf8())
    }

    // Shows the entry before the one shown, `entries` oldest first.
    pub(crate) fn history_up(&mut self, entries: &[&str]) {
        let index = match &self.browse {
            Some(browse) => browse.index.checked_sub(1),
            None => entries.len().checked_sub(1),
        };
        let Some(index) = index else {
            return;
        };
        let draft = match self.browse.take() {
            Some(browse) => browse.draft,
            None => self.text.clone(),
        };
        self.show_entry(entries, index, draft);
    }

    // Shows the entry after the one shown, or the line typed before
    // browsing after the newest.
    pub(crate) fn history_down(&mut self, entries: &[&str]) {
        let Some(browse) = self.browse.take() else {
            return;
        };
        if browse.index + 1 < entries.len() {
            self.show_entry(entries, browse.index + 1, browse.draft);
        } else {
            self.set(&browse.draft);
        }
    }

    fn show_entry(&mut self, entries: &[&str], index: usize, draft: String) {
        self.set(entries.get(index).copied().unwrap_or_default());
        self.browse = Some(Browse { index, draft });
    }

    pub(crate) fn start_search(&mut self) {
        self.search = Some(Search {
            query: String::new(),
            found: None,
        });
    }

    // Adds `c` to the query and finds the newest entry that contains it.
    pub(crate) fn search_type(&mut self, c: char, entries: &[&str]) {
        if let Some(search) = &mut self.search {
            search.query.push(c);
            let from = search.found.unwrap_or(entries.len().saturating_sub(1));
            search.found = find_back(entries, &search.query, from);
        }
    }

    pub(crate) fn search_backspace(&mut self, entries: &[&str]) {
        if let Some(search) = &mut self.search {
            search.query.pop();
            let last = entries.len().checked_sub(1);
            search.found = last.and_then(|last| find_back(entries, &search.query, last));
        }
    }

    // Finds the next older entry that matches.
    pub(crate) fn search_older(&mut self, entries: &[&str]) {
        if let Some(search) = &mut self.search {
            let from = match search.found {
                Some(found) => found.checked_sub(1),
                None => entries.len().checked_sub(1),
            };
            if let Some(older) = from.and_then(|from| find_back(entries, &search.query, from)) {
                search.found = Some(older);
            }
        }
    }

    // Ends the search, putting the match, if any, in the line.
    pub(crate) fn search_accept(&mut self, entries: &[&str]) {
        if let Some(Search {
            found: Some(index), ..
        }) = self.search.take()
        {
            self.set(entries.get(index).copied().unwrap_or_default());
        }
    }

    pub(crate) fn search_cancel(&mut self) {
        self.search = None;
    }
}

// The newest entry at or before `from` that contains `query`.
fn find_back(entries: &[&str], query: &str, from: usize) -> Option<usize> {
    if query.is_empty() {
        return None;
    }
    let end = (from + 1).min(entries.len());
    entries[..end]
        .iter()
        .rposition(|entry| entry.contains(query))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn typed(text: &str) -> LineInput {
        let mut input = LineInput::default();
        text.chars().for_each(|c| input.insert(c));
        input
    }

    #[test]
    fn editing_moves_by_character_and_word() {
        let mut input = typed("USE IH ID");
        input.word_left();
        assert_eq!(input.cursor(), 7);
        input.word_left();
        input.backspace();
        assert_eq!((input.text(), input.cursor()), ("USEIH ID", 3));
        input.word_right();
        assert_eq!(input.cursor(), 5);
        input.delete();
        input.insert('-');
        assert_eq!(input.text(), "USEIH-ID");
        input.home();
        input.delete();
        input.end();
        input.left();
        input.right();
        input.delete_word_left();
        assert_eq!(input.text(), "");
        let mut input = typed("dé x");
        input.left();
        input.left();
        input.backspace();
        assert_eq!(input.text(), "d x");
        input.delete_to_end();
        assert_eq!(input.text(), "d");
        input.delete_to_start();
        assert!(input.is_empty());
    }

    #[test]
    fn history_browses_and_restores_the_draft() {
        let entries = ["FIT", "USE IH", "SLIST"];
        let mut input = typed("GS");
        input.history_up(&entries);
        assert_eq!(input.text(), "SLIST");
        input.history_up(&entries);
        input.history_up(&entries);
        input.history_up(&entries);
        assert_eq!(input.text(), "FIT");
        input.history_down(&entries);
        assert_eq!(input.text(), "USE IH");
        input.history_down(&entries);
        input.history_down(&entries);
        assert_eq!(input.text(), "GS");
        input.history_down(&entries);
        assert_eq!(input.text(), "GS");
        let mut empty = LineInput::default();
        empty.history_up(&[]);
        assert!(empty.is_empty());
    }

    #[test]
    fn reverse_search_finds_older_matches() {
        let entries = ["USE IH", "FIT", "USE CH", "SLIST"];
        let mut input = LineInput::default();
        input.start_search();
        input.search_type('U', &entries);
        assert_eq!(input.search().and_then(|s| s.found), Some(2));
        input.search_older(&entries);
        assert_eq!(input.search().and_then(|s| s.found), Some(0));
        input.search_older(&entries);
        assert_eq!(input.search().and_then(|s| s.found), Some(0));
        input.search_type('X', &entries);
        assert_eq!(input.search().and_then(|s| s.found), None);
        input.search_backspace(&entries);
        assert_eq!(input.search().and_then(|s| s.found), Some(2));
        input.search_accept(&entries);
        assert_eq!((input.text(), input.search()), ("USE CH", None));
        input.start_search();
        input.search_cancel();
        assert_eq!(input.text(), "USE CH");
    }
}
