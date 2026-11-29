// The Obs tab: SLIST's rows, sortable by any column, masked rows dimmed.
// The hour angle is in hours and the other angles in degrees, at lower
// resolution than SLIST to fit the sidebar; columns that do not fit are left
// out from the right.

use std::cmp::Ordering;

use celestial_core::constants::RAD_TO_DEG;
use ratatui::layout::Rect;
use ratatui::style::Style;
use ratatui::text::Line;
use ratatui::widgets::Paragraph;
use ratatui::Frame;

use celestial_pointing::listing::SlistRow;

use super::views::Views;
use crate::tui::theme::Theme;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Column {
    Number,
    Masked,
    HourAngle,
    Declination,
    Dx,
    Dd,
    Dr,
    Azimuth,
    ZenithDistance,
    Ds,
    Dz,
}

// The columns in the order shown, with their headings and widths.
const COLUMNS: [(Column, &str, usize); 11] = [
    (Column::Number, "#", 4),
    (Column::Masked, "", 2),
    (Column::HourAngle, "HA", 6),
    (Column::Declination, "Dec", 6),
    (Column::Dx, "dX", 7),
    (Column::Dd, "dD", 7),
    (Column::Dr, "dR", 7),
    (Column::Azimuth, "Az", 6),
    (Column::ZenithDistance, "ZD", 5),
    (Column::Ds, "dS", 7),
    (Column::Dz, "dZ", 7),
];

impl Column {
    fn value(self, row: &SlistRow) -> f64 {
        let r = &row.residuals;
        match self {
            Self::Number => r.number as f64,
            Self::Masked => f64::from(u8::from(row.masked)),
            Self::HourAngle => r.hour_angle_hours(),
            Self::Declination => r.d_star * RAD_TO_DEG,
            Self::Dx => r.dx,
            Self::Dd => r.dd,
            Self::Dr => r.dr,
            Self::Azimuth => r.azimuth * RAD_TO_DEG,
            Self::ZenithDistance => r.zd * RAD_TO_DEG,
            Self::Ds => r.ds,
            Self::Dz => r.dz,
        }
    }

    fn cell(self, row: &SlistRow, width: usize) -> String {
        let value = self.value(row);
        match self {
            Self::Number => format!("{value:>width$}"),
            Self::Masked => {
                let pole = if row.residuals.beyond_pole { 'b' } else { ' ' };
                let masked = if row.masked { 'M' } else { ' ' };
                format!("{pole}{masked}")
            }
            Self::HourAngle | Self::Declination => format!("{value:>+width$.1}"),
            Self::Azimuth | Self::ZenithDistance => format!("{value:>width$.1}"),
            _ => format!("{value:>width$.2}"),
        }
    }
}

// The sort column and order, the first row shown, and where the headings
// and the rows were drawn, for the mouse.
#[derive(Debug, Clone)]
pub(crate) struct ObsTable {
    pub(crate) sort: Column,
    pub(crate) descending: bool,
    pub(crate) offset: usize,
    pub(crate) headings: Vec<(Rect, Column)>,
    pub(crate) rows: Rect,
}

impl Default for ObsTable {
    fn default() -> Self {
        Self {
            sort: Column::Number,
            descending: false,
            offset: 0,
            headings: Vec::new(),
            rows: Rect::default(),
        }
    }
}

impl ObsTable {
    // The rows in the sort order.
    pub(crate) fn sorted<'a>(&self, views: &'a Views) -> Vec<&'a SlistRow> {
        let Ok(listing) = &views.slist else {
            return Vec::new();
        };
        let mut rows: Vec<&SlistRow> = listing.rows.iter().collect();
        let sort = self.sort;
        rows.sort_by(|a, b| {
            let order = sort
                .value(a)
                .partial_cmp(&sort.value(b))
                .unwrap_or(Ordering::Equal);
            if self.descending {
                order.reverse()
            } else {
                order
            }
        });
        rows
    }

    // Sorts by `column`, or reverses the order when it is the sort column.
    pub(crate) fn sort_by(&mut self, column: Column) {
        if self.sort == column {
            self.descending = !self.descending;
        } else {
            self.sort = column;
            self.descending = false;
        }
    }

    // The next column to sort by.
    pub(crate) fn next_sort(&mut self) {
        let index = COLUMNS
            .iter()
            .position(|(c, _, _)| *c == self.sort)
            .unwrap_or(0);
        self.sort = COLUMNS[(index + 1) % COLUMNS.len()].0;
        self.descending = false;
    }

    pub(crate) fn draw(
        &mut self,
        frame: &mut Frame<'_>,
        area: Rect,
        views: &Views,
        selected: Option<usize>,
        theme: Theme,
    ) {
        if let Err(message) = &views.slist {
            return super::notice(frame, area, message, theme);
        }
        let shown = self.shown_columns(area);
        let rows = self.sorted(views);
        let height = usize::from(area.height.saturating_sub(1));
        let position = rows
            .iter()
            .position(|r| Some(r.residuals.number) == selected);
        self.keep_visible(position, height, rows.len());
        let mut lines = vec![Line::styled(self.heading(&shown), theme.dim())];
        for row in rows.iter().skip(self.offset).take(height) {
            let style = if Some(row.residuals.number) == selected {
                theme.selected()
            } else if row.masked {
                theme.dim()
            } else {
                Style::new()
            };
            lines.push(Line::styled(row_text(row, &shown), style));
        }
        self.rows = Rect::new(
            area.x,
            area.y + 1,
            area.width,
            area.height.saturating_sub(1),
        );
        frame.render_widget(Paragraph::new(lines), area);
    }

    // The columns that fit in `area`, and where their headings go.
    fn shown_columns(&mut self, area: Rect) -> Vec<(Column, &'static str, usize)> {
        let mut shown = Vec::new();
        self.headings.clear();
        let mut x = 0;
        for &(column, heading, width) in &COLUMNS {
            if x + width > usize::from(area.width) {
                break;
            }
            let left = area.x + u16::try_from(x).unwrap_or(0);
            let cell = u16::try_from(width).unwrap_or(0);
            self.headings
                .push((Rect::new(left, area.y, cell, 1), column));
            shown.push((column, heading, width));
            x += width + 1;
        }
        shown
    }

    fn heading(&self, shown: &[(Column, &str, usize)]) -> String {
        let cells: Vec<String> = shown
            .iter()
            .map(|&(column, heading, width)| {
                let mark = match (column == self.sort, self.descending) {
                    (false, _) => "",
                    (true, false) => "▲",
                    (true, true) => "▼",
                };
                format!("{:>width$}", format!("{heading}{mark}"))
            })
            .collect();
        cells.join(" ")
    }

    // Moves the first row shown so that the row at `position` is visible.
    fn keep_visible(&mut self, position: Option<usize>, height: usize, count: usize) {
        if let Some(position) = position {
            if position < self.offset {
                self.offset = position;
            } else if height > 0 && position >= self.offset + height {
                self.offset = position + 1 - height;
            }
        }
        self.offset = self.offset.min(count.saturating_sub(height));
    }
}

fn row_text(row: &SlistRow, shown: &[(Column, &str, usize)]) -> String {
    let cells: Vec<String> = shown
        .iter()
        .map(|&(column, _, width)| column.cell(row, width))
        .collect();
    cells.join(" ")
}
