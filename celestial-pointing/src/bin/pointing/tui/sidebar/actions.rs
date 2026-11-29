// The command lines a sidebar key runs. Each action is a line a user could
// type, followed by FIT, so it shows in the session and in the history.

use ratatui::crossterm::event::KeyCode;

use super::{Sidebar, Tab};

impl Sidebar {
    // The lines `code` runs on the shown tab, None when it runs none.
    pub(crate) fn action(&self, code: KeyCode) -> Option<Vec<String>> {
        let line = match self.tab {
            Tab::Model => self.term_action(code)?,
            Tab::Gscat | Tab::G | Tab::Obs => self.mask_action(code)?,
            Tab::Gdist => return None,
        };
        Some(vec![line, "FIT".to_string()])
    }

    // `m` masks the selected observation and `u` returns it to the fit;
    // Enter on the Obs tab does whichever of the two applies.
    fn mask_action(&self, code: KeyCode) -> Option<String> {
        let number = self.observation?;
        let mask = match code {
            KeyCode::Char('m') => true,
            KeyCode::Char('u') => false,
            KeyCode::Enter if self.tab == Tab::Obs => !self.is_masked(number)?,
            _ => return None,
        };
        let command = if mask { "MASK" } else { "UNMASK" };
        Some(format!("{command} {number}"))
    }

    // Whether observation `number` is masked, as SLIST lists it.
    fn is_masked(&self, number: usize) -> Option<bool> {
        let listing = self.views.slist.as_ref().ok()?;
        let row = listing.rows.iter().find(|r| r.residuals.number == number)?;
        Some(row.masked)
    }

    // `f` fixes the selected term, `u` lets it float and `d` or Delete
    // removes it.
    fn term_action(&self, code: KeyCode) -> Option<String> {
        let term = self.views.terms.get(self.term)?;
        let command = match code {
            KeyCode::Char('f') => "FIX",
            KeyCode::Char('u') => "UNFIX",
            KeyCode::Char('d') | KeyCode::Delete => "LOSE",
            _ => return None,
        };
        Some(format!("{command} {}", term.name))
    }
}
