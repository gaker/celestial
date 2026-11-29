// What the mouse does: the wheel scrolls, a click focuses a pane, and
// dragging the divider resizes the sidebar.

use ratatui::crossterm::event::{MouseButton, MouseEvent, MouseEventKind};
use ratatui::layout::Position;

use super::app::{App, Focus};
use super::sidebar::Tab;

// The lines one wheel step scrolls.
const WHEEL_LINES: isize = 3;

impl App {
    pub(crate) fn mouse(&mut self, event: MouseEvent) {
        let at = Position::new(event.column, event.row);
        match event.kind {
            MouseEventKind::ScrollUp => self.wheel(at, -WHEEL_LINES),
            MouseEventKind::ScrollDown => self.wheel(at, WHEEL_LINES),
            MouseEventKind::Down(MouseButton::Left) => self.press(at),
            MouseEventKind::Drag(MouseButton::Left) if self.dragging => {
                let total = self.areas.status.width;
                self.sidebar_size
                    .set_from_divider(total, i32::from(event.column));
            }
            MouseEventKind::Up(MouseButton::Left) => self.dragging = false,
            _ => {}
        }
    }

    fn wheel(&mut self, at: Position, lines: isize) {
        if self.areas.session_block.contains(at) {
            self.scroll_session(lines);
        } else if self.areas.sidebar.contains(at) {
            match self.sidebar.tab {
                Tab::Obs => self.sidebar.move_observation(lines),
                Tab::Model => self.sidebar.move_term(lines.signum()),
                _ => {}
            }
        }
    }

    fn press(&mut self, at: Position) {
        let sidebar = self.areas.sidebar;
        if sidebar.width > 0 && !self.sidebar_size.zoomed && at.x == sidebar.x {
            self.dragging = true;
        } else if sidebar.contains(at) {
            self.focus = Focus::Sidebar;
            self.click_sidebar(at);
        } else if self.areas.session_block.contains(at) || self.areas.input_block.contains(at) {
            self.focus = Focus::Input;
        }
    }

    // A click on a tab title shows that tab; on a plot it selects the
    // nearest point; on an Obs heading it sorts by that column; on an Obs
    // row it selects the row.
    fn click_sidebar(&mut self, at: Position) {
        let sidebar = &mut self.sidebar;
        if let Some(&(_, tab)) = sidebar.titles.iter().find(|(area, _)| area.contains(at)) {
            sidebar.tab = tab;
            return;
        }
        if matches!(sidebar.tab, Tab::G | Tab::Gscat) {
            sidebar.select_point_at(at);
            return;
        }
        if sidebar.tab != Tab::Obs {
            return;
        }
        let heading = sidebar
            .obs
            .headings
            .iter()
            .find(|(area, _)| area.contains(at));
        if let Some(&(_, column)) = heading {
            sidebar.obs.sort_by(column);
        } else {
            sidebar.select_row(at.y);
        }
    }
}
