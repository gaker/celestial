// The completion popup: the candidates for the word before the cursor.

use crate::completion::Candidate;

// `start` is where the completed word starts in the input line.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Popup {
    pub(crate) start: usize,
    pub(crate) candidates: Vec<Candidate>,
    pub(crate) selected: usize,
}

impl Popup {
    pub(crate) fn next(&mut self) {
        self.selected = (self.selected + 1) % self.candidates.len().max(1);
    }

    pub(crate) fn previous(&mut self) {
        let count = self.candidates.len().max(1);
        self.selected = (self.selected + count - 1) % count;
    }

    pub(crate) fn chosen(&self) -> Option<&Candidate> {
        self.candidates.get(self.selected)
    }
}

// The longest prefix every replacement shares.
pub(crate) fn common_prefix(candidates: &[Candidate]) -> String {
    let Some((first, rest)) = candidates.split_first() else {
        return String::new();
    };
    let mut prefix = first.replacement.as_str();
    for candidate in rest {
        let shared = prefix
            .char_indices()
            .zip(candidate.replacement.chars())
            .find(|((_, a), b)| a != b)
            .map_or(
                prefix.len().min(candidate.replacement.len()),
                |((i, _), _)| i,
            );
        prefix = &prefix[..shared];
    }
    prefix.to_string()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::completion::Completions;

    #[test]
    fn prefixes_and_selection_wrap() {
        let (start, candidates) = Completions::default().complete("IN", 2);
        assert_eq!(common_prefix(&candidates), "IN");
        let (_, gs) = Completions::default().complete("GS", 2);
        assert_eq!(common_prefix(&gs), "GSCAT ");
        let (_, fi) = Completions::default().complete("FI", 2);
        assert_eq!(common_prefix(&fi), "FI");
        assert_eq!(common_prefix(&[]), "");
        let mut popup = Popup {
            start,
            candidates,
            selected: 0,
        };
        popup.previous();
        assert_eq!(popup.chosen().map(|c| c.display.as_str()), Some("INPRO"));
        popup.next();
        assert_eq!(popup.chosen().map(|c| c.display.as_str()), Some("INDAT"));
    }
}
