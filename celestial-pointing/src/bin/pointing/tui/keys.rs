// What each key does. The help overlay lists the same keys.

use std::io;

use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyEventKind, KeyModifiers};

use super::app::{App, Focus};
use super::popup::{common_prefix, Popup};
use super::sidebar::select::Direction;
use super::sidebar::{Sidebar, Tab, TABS};

// The columns `[` and `]` move the divider by.
const RESIZE_STEP: i32 = 2;

impl App {
    pub(crate) fn key(&mut self, key: KeyEvent) -> io::Result<()> {
        if key.kind == KeyEventKind::Release {
            return Ok(());
        }
        if self.help.is_some() {
            self.help_key(key);
            return Ok(());
        }
        if self.busy_key(key) || self.global_key(key) {
            return Ok(());
        }
        if self.input.search().is_some() {
            return self.search_key(key);
        }
        if self.popup.is_some() && self.popup_key(key) {
            return Ok(());
        }
        match self.focus {
            Focus::Input => self.input_key(key),
            Focus::Sidebar => self.sidebar_key(key),
        }
    }

    // While a batch runs, Esc, Ctrl-C and Ctrl-D cancel it. True when `key`
    // was one of them.
    fn busy_key(&mut self, key: KeyEvent) -> bool {
        let Some(busy) = &self.busy else {
            return false;
        };
        let ctrl = key.modifiers.contains(KeyModifiers::CONTROL);
        match key.code {
            KeyCode::Esc => busy.cancel(),
            KeyCode::Char('c' | 'd') if ctrl => busy.cancel(),
            _ => return false,
        }
        true
    }

    // Keys that work wherever the focus is. True when `key` was one.
    fn global_key(&mut self, key: KeyEvent) -> bool {
        let ctrl = key.modifiers.contains(KeyModifiers::CONTROL);
        let typing_free = self.focus == Focus::Sidebar || self.input.is_empty();
        let total = self.areas.status.width;
        match key.code {
            KeyCode::F(1) => self.help = Some(0),
            KeyCode::Char('?') if typing_free && self.popup.is_none() => self.help = Some(0),
            KeyCode::F(6) => self.toggle_focus(),
            KeyCode::F(7) => self.sidebar_size.zoomed = !self.sidebar_size.zoomed,
            KeyCode::F(9) => self.mouse_capture = !self.mouse_capture,
            KeyCode::Char('[') if typing_free => self.sidebar_size.resize(RESIZE_STEP, total),
            KeyCode::Char(']') if typing_free => self.sidebar_size.resize(-RESIZE_STEP, total),
            KeyCode::Char('c') if ctrl => self.interrupt(),
            KeyCode::Char('d') if ctrl && self.input.is_empty() => self.quit = true,
            KeyCode::PageUp if self.focus == Focus::Input => self.scroll_session(-self.page()),
            KeyCode::PageDown if self.focus == Focus::Input => self.scroll_session(self.page()),
            _ => return false,
        }
        true
    }

    fn toggle_focus(&mut self) {
        self.popup = None;
        self.focus = match self.focus {
            Focus::Input => Focus::Sidebar,
            Focus::Sidebar => Focus::Input,
        };
    }

    // Ctrl-C: closes the popup or the search, or clears the line and any
    // line it continues.
    fn interrupt(&mut self) {
        if self.popup.take().is_some() {
            return;
        }
        if self.input.search().is_some() {
            self.input.search_cancel();
            return;
        }
        self.input.take();
        self.pending.clear();
    }

    fn page(&self) -> isize {
        isize::from(i16::try_from(self.areas.session.height.max(2) - 1).unwrap_or(i16::MAX))
    }

    pub(crate) fn scroll_session(&mut self, lines: isize) {
        let area = self.areas.session;
        let total = self.scrollback.shown(usize::from(area.width)).len();
        self.scrollback
            .scroll(lines, total, usize::from(area.height));
    }

    fn help_key(&mut self, key: KeyEvent) {
        let scroll = self.help.unwrap_or(0);
        self.help = match key.code {
            KeyCode::Esc | KeyCode::F(1) | KeyCode::Char('q' | '?') => None,
            KeyCode::Up => Some(scroll.saturating_sub(1)),
            KeyCode::Down => Some(scroll.saturating_add(1)),
            KeyCode::PageUp => Some(scroll.saturating_sub(10)),
            KeyCode::PageDown => Some(scroll.saturating_add(10)),
            KeyCode::Char('c') if key.modifiers.contains(KeyModifiers::CONTROL) => None,
            _ => Some(scroll),
        };
    }

    fn input_key(&mut self, key: KeyEvent) -> io::Result<()> {
        let ctrl = key.modifiers.contains(KeyModifiers::CONTROL);
        let alt = key.modifiers.contains(KeyModifiers::ALT);
        let entries: Vec<String> = self
            .history
            .entries()
            .into_iter()
            .map(String::from)
            .collect();
        let entries: Vec<&str> = entries.iter().map(String::as_str).collect();
        let input = &mut self.input;
        match key.code {
            KeyCode::Enter => return self.submit(),
            KeyCode::Tab => self.complete(),
            KeyCode::Char('r') if ctrl => input.start_search(),
            KeyCode::Char('a') if ctrl => input.home(),
            KeyCode::Char('e') if ctrl => input.end(),
            KeyCode::Char('w') if ctrl => input.delete_word_left(),
            KeyCode::Char('u') if ctrl => input.delete_to_start(),
            KeyCode::Char('k') if ctrl => input.delete_to_end(),
            KeyCode::Char('b') if alt => input.word_left(),
            KeyCode::Char('f') if alt => input.word_right(),
            KeyCode::Left if ctrl || alt => input.word_left(),
            KeyCode::Right if ctrl || alt => input.word_right(),
            KeyCode::Char(c) if !ctrl => input.insert(c),
            KeyCode::Backspace => input.backspace(),
            KeyCode::Delete => input.delete(),
            KeyCode::Left => input.left(),
            KeyCode::Right => input.right(),
            KeyCode::Home => input.home(),
            KeyCode::End => input.end(),
            KeyCode::Up => input.history_up(&entries),
            KeyCode::Down => input.history_down(&entries),
            _ => {}
        }
        Ok(())
    }

    fn search_key(&mut self, key: KeyEvent) -> io::Result<()> {
        let ctrl = key.modifiers.contains(KeyModifiers::CONTROL);
        let entries: Vec<String> = self
            .history
            .entries()
            .into_iter()
            .map(String::from)
            .collect();
        let entries: Vec<&str> = entries.iter().map(String::as_str).collect();
        match key.code {
            KeyCode::Char('r') if ctrl => self.input.search_older(&entries),
            KeyCode::Char('g') if ctrl => self.input.search_cancel(),
            KeyCode::Esc => self.input.search_cancel(),
            KeyCode::Char(c) if !ctrl => self.input.search_type(c, &entries),
            KeyCode::Backspace => self.input.search_backspace(&entries),
            KeyCode::Enter => {
                self.input.search_accept(&entries);
                return self.submit();
            }
            _ => self.input.search_accept(&entries),
        }
        Ok(())
    }

    // Tab: one candidate replaces the word; several extend it by their
    // common prefix and open the popup.
    fn complete(&mut self) {
        let text = self.input.text().to_string();
        let cursor = self.input.cursor();
        let (start, candidates) = self.completions.complete(&text, cursor);
        match candidates.as_slice() {
            [] => {}
            [only] => self.input.replace_before_cursor(start, &only.replacement),
            _ => {
                let prefix = common_prefix(&candidates);
                let typed = &text[start..cursor];
                if prefix.len() >= typed.len() && prefix != typed {
                    self.input.replace_before_cursor(start, &prefix);
                }
                self.popup = Some(Popup {
                    start,
                    candidates,
                    selected: 0,
                });
            }
        }
    }

    // Keys while the popup is open. False passes `key` on to the input line,
    // which closes the popup.
    fn popup_key(&mut self, key: KeyEvent) -> bool {
        let Some(popup) = &mut self.popup else {
            return false;
        };
        match key.code {
            KeyCode::Tab | KeyCode::Down => popup.next(),
            KeyCode::BackTab | KeyCode::Up => popup.previous(),
            KeyCode::Esc => self.popup = None,
            KeyCode::Enter => {
                if let Some(candidate) = popup.chosen() {
                    let (start, replacement) = (popup.start, candidate.replacement.clone());
                    self.input.replace_before_cursor(start, &replacement);
                }
                self.popup = None;
            }
            _ => {
                self.popup = None;
                return false;
            }
        }
        true
    }

    fn sidebar_key(&mut self, key: KeyEvent) -> io::Result<()> {
        if let Some(lines) = self.sidebar.action(key.code) {
            return self.run_action(lines);
        }
        let page = self.page();
        let sidebar = &mut self.sidebar;
        match key.code {
            KeyCode::Esc => self.focus = Focus::Input,
            KeyCode::Tab => sidebar.cycle(1),
            KeyCode::BackTab => sidebar.cycle(-1),
            KeyCode::Char(c @ '1'..='5') => {
                let index = usize::from(c as u8 - b'1');
                sidebar.tab = TABS[index];
            }
            _ => match sidebar.tab {
                Tab::Obs => obs_key(sidebar, key, page),
                Tab::Model => model_key(sidebar, key),
                Tab::G | Tab::Gscat => plot_key(sidebar, key),
                Tab::Gdist => {}
            },
        }
        Ok(())
    }
}

fn obs_key(sidebar: &mut Sidebar, key: KeyEvent, page: isize) {
    match key.code {
        KeyCode::Up => sidebar.move_observation(-1),
        KeyCode::Down => sidebar.move_observation(1),
        KeyCode::PageUp => sidebar.move_observation(-page),
        KeyCode::PageDown => sidebar.move_observation(page),
        KeyCode::Home => sidebar.move_observation(isize::MIN),
        KeyCode::End => sidebar.move_observation(isize::MAX),
        KeyCode::Char('s') => sidebar.obs.next_sort(),
        KeyCode::Char('r') => sidebar.obs.descending = !sidebar.obs.descending,
        _ => {}
    }
}

fn plot_key(sidebar: &mut Sidebar, key: KeyEvent) {
    let direction = match key.code {
        KeyCode::Left => Direction::Left,
        KeyCode::Right => Direction::Right,
        KeyCode::Up => Direction::Up,
        KeyCode::Down => Direction::Down,
        _ => return,
    };
    sidebar.move_point(direction);
}

fn model_key(sidebar: &mut Sidebar, key: KeyEvent) {
    match key.code {
        KeyCode::Up => sidebar.move_term(-1),
        KeyCode::Down => sidebar.move_term(1),
        KeyCode::Home => sidebar.move_term(isize::MIN),
        KeyCode::End => sidebar.move_term(isize::MAX),
        _ => {}
    }
}
