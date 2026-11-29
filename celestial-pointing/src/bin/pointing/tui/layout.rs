// Where each part of the screen goes: the session pane and the input line
// on the left, the sidebar on the right, the status bar at the bottom.

use ratatui::layout::Rect;

// The narrowest the session pane and the sidebar get, borders included.
pub(crate) const MIN_SESSION_WIDTH: u16 = 24;
pub(crate) const MIN_SIDEBAR_WIDTH: u16 = 20;
// The smallest screen that shows the panes; a smaller one shows a notice.
const MIN_WIDTH: u16 = 30;
const MIN_HEIGHT: u16 = 8;
// The input block: its top border, the input line, the hint line and its
// bottom border.
const INPUT_HEIGHT: u16 = 4;

// The sidebar's width when it has not been resized: this percentage of the
// screen.
const DEFAULT_SIDEBAR_PERCENT: u32 = 45;

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct Areas {
    // The session pane's block, and the text inside it.
    pub(crate) session_block: Rect,
    pub(crate) session: Rect,
    pub(crate) input_block: Rect,
    pub(crate) input: Rect,
    pub(crate) hint: Rect,
    // Empty when the sidebar is hidden.
    pub(crate) sidebar: Rect,
    pub(crate) status: Rect,
    // False when the screen is too small for the panes.
    pub(crate) fits: bool,
}

// The sidebar's width, None until it is resized, and whether it is zoomed to
// the full width. The width lasts for the session only.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct SidebarSize {
    pub(crate) width: Option<u16>,
    pub(crate) zoomed: bool,
}

impl SidebarSize {
    // The width on a screen `total` columns wide: 0 when only the session
    // pane fits, `total` when zoomed.
    pub(crate) fn columns(&self, total: u16) -> u16 {
        if self.zoomed {
            return total;
        }
        if total < MIN_SESSION_WIDTH + MIN_SIDEBAR_WIDTH {
            return 0;
        }
        let share = u32::from(total) * DEFAULT_SIDEBAR_PERCENT / 100;
        let wanted = self.width.unwrap_or(u16::try_from(share).unwrap_or(total));
        wanted.clamp(MIN_SIDEBAR_WIDTH, total - MIN_SESSION_WIDTH)
    }

    // Widens (positive) or narrows the sidebar by `columns`.
    pub(crate) fn resize(&mut self, columns: i32, total: u16) {
        let now = i32::from(self.columns(total));
        self.set_from_divider(total, (i32::from(total) - now - columns).max(0));
    }

    // Moves the divider, the sidebar's left edge, to column `x`.
    pub(crate) fn set_from_divider(&mut self, total: u16, x: i32) {
        let width = (i32::from(total) - x).clamp(0, i32::from(u16::MAX));
        self.width = Some(u16::try_from(width).unwrap_or(u16::MAX));
        let clamped = self.columns(total);
        if clamped > 0 {
            self.width = Some(clamped);
        }
    }
}

pub(crate) fn areas(size: Rect, sidebar: SidebarSize) -> Areas {
    if size.width < MIN_WIDTH || size.height < MIN_HEIGHT {
        return Areas::default();
    }
    let main_height = size.height - 1;
    let status = Rect::new(size.x, size.y + main_height, size.width, 1);
    let sidebar_width = sidebar.columns(size.width);
    let left_width = size.width - sidebar_width;
    let sidebar = Rect::new(size.x + left_width, size.y, sidebar_width, main_height);
    // The session block has no bottom border: the input block's top border
    // separates them.
    let session_height = main_height - INPUT_HEIGHT;
    let session_block = Rect::new(size.x, size.y, left_width, session_height);
    let input_block = Rect::new(size.x, size.y + session_height, left_width, INPUT_HEIGHT);
    let inner_width = left_width.saturating_sub(2);
    Areas {
        session_block,
        session: Rect::new(size.x + 1, size.y + 1, inner_width, session_height - 1),
        input_block,
        input: Rect::new(size.x + 1, input_block.y + 1, inner_width, 1),
        hint: Rect::new(size.x + 1, input_block.y + 2, inner_width, 1),
        sidebar,
        status,
        fits: true,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_sidebar_takes_its_share_and_stays_within_limits() {
        let size = SidebarSize::default();
        assert_eq!(size.columns(100), 45);
        assert_eq!(size.columns(43), 0);
        assert_eq!(size.columns(44), 20);
        let mut size = SidebarSize::default();
        size.resize(10, 100);
        assert_eq!(size.columns(100), 55);
        size.set_from_divider(100, 5);
        assert_eq!(size.columns(100), 76);
        size.set_from_divider(100, 200);
        assert_eq!(size.columns(100), 20);
        size.zoomed = true;
        assert_eq!(size.columns(100), 100);
    }

    #[test]
    fn areas_stack_the_session_over_the_input() {
        let areas = areas(Rect::new(0, 0, 100, 30), SidebarSize::default());
        assert_eq!(areas.session_block, Rect::new(0, 0, 55, 25));
        assert_eq!(areas.session, Rect::new(1, 1, 53, 24));
        assert_eq!(areas.input_block, Rect::new(0, 25, 55, 4));
        assert_eq!(areas.input, Rect::new(1, 26, 53, 1));
        assert_eq!(areas.sidebar, Rect::new(55, 0, 45, 29));
        assert_eq!(areas.status, Rect::new(0, 29, 100, 1));
        assert!(!super::areas(Rect::new(0, 0, 29, 30), SidebarSize::default()).fits);
        assert!(!super::areas(Rect::new(0, 0, 80, 7), SidebarSize::default()).fits);
    }
}
