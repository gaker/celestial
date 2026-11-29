// Selecting a point on the G and GSCAT plots. An arrow key moves to the
// nearest point in its direction, a click selects the point nearest to it,
// and the detail line describes the selected observation. Distances are in
// cell widths, a cell being about twice as tall as it is wide.

use celestial_core::constants::RAD_TO_DEG;
use ratatui::layout::{Position, Rect};

use super::Sidebar;

const CELL_ASPECT: f64 = 2.0;
// How much a point off the arrow's line counts against it, per cell, compared
// with a cell along the line.
const OFF_LINE_WEIGHT: f64 = 2.0;

// Where a plot's canvas was drawn, the data bounds it shows, and the
// observation number and position of each point drawn.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct PlotFrame {
    pub(crate) canvas: Rect,
    pub(crate) x_bounds: [f64; 2],
    pub(crate) y_bounds: [f64; 2],
    pub(crate) points: Vec<(usize, f64, f64)>,
}

// The arrow keys' directions on the screen, y growing downwards.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Direction {
    Left,
    Right,
    Up,
    Down,
}

impl Direction {
    fn unit(self) -> (f64, f64) {
        match self {
            Self::Left => (-1.0, 0.0),
            Self::Right => (1.0, 0.0),
            Self::Up => (0.0, -1.0),
            Self::Down => (0.0, 1.0),
        }
    }
}

impl PlotFrame {
    // Each point's number and its place in cell widths from the canvas's
    // top left corner.
    fn cells(&self) -> Vec<(usize, (f64, f64))> {
        let [left, right] = self.x_bounds;
        let [bottom, top] = self.y_bounds;
        let width = f64::from(self.canvas.width);
        let height = f64::from(self.canvas.height) * CELL_ASPECT;
        self.points
            .iter()
            .map(|&(number, x, y)| {
                let column = fraction(x - left, right - left) * width;
                let row = fraction(top - y, top - bottom) * height;
                (number, (column, row))
            })
            .collect()
    }
}

// `offset` as a fraction of `span`, 0 for an empty or invalid span.
fn fraction(offset: f64, span: f64) -> f64 {
    if span.is_finite() && span > 0.0 {
        offset / span
    } else {
        0.0
    }
}

fn distance((x, y): (f64, f64), (u, v): (f64, f64)) -> f64 {
    libm::hypot(x - u, y - v)
}

// The number of the point of `cells` nearest to `at`.
fn nearest(cells: &[(usize, (f64, f64))], at: (f64, f64)) -> Option<usize> {
    cells
        .iter()
        .min_by(|a, b| distance(a.1, at).total_cmp(&distance(b.1, at)))
        .map(|&(number, _)| number)
}

impl Sidebar {
    // Moves the selection to the nearest point in `direction`, or selects
    // the point nearest the middle when none on the plot is selected.
    pub(crate) fn move_point(&mut self, direction: Direction) {
        let Some(plot) = &self.plot else {
            return;
        };
        let cells = plot.cells();
        let from = cells
            .iter()
            .find(|(number, _)| Some(*number) == self.observation)
            .map(|&(_, at)| at);
        let next = match from {
            Some(from) => ahead(&cells, from, direction),
            None => {
                let middle = (
                    f64::from(plot.canvas.width) / 2.0,
                    f64::from(plot.canvas.height) * CELL_ASPECT / 2.0,
                );
                nearest(&cells, middle)
            }
        };
        if let Some(number) = next {
            self.observation = Some(number);
        }
    }

    // Selects the point nearest a click on the canvas.
    pub(crate) fn select_point_at(&mut self, at: Position) {
        let Some(plot) = &self.plot else {
            return;
        };
        if !plot.canvas.contains(at) {
            return;
        }
        let column = f64::from(at.x - plot.canvas.x) + 0.5;
        let row = (f64::from(at.y - plot.canvas.y) + 0.5) * CELL_ASPECT;
        if let Some(number) = nearest(&plot.cells(), (column, row)) {
            self.observation = Some(number);
        }
    }

    // The selected observation's hour angle, declination and residuals,
    // from SLIST. "masked" comes first, so that a narrow sidebar keeps it.
    pub(crate) fn detail(&self) -> Option<String> {
        let number = self.observation?;
        let listing = self.views.slist.as_ref().ok()?;
        let row = listing.rows.iter().find(|r| r.residuals.number == number)?;
        let r = &row.residuals;
        let masked = if row.masked { " masked" } else { "" };
        Some(format!(
            "#{number}{masked} {:+.1}h {:+.1}°  dX {:+.2} dD {:+.2} dR {:.2}",
            r.hour_angle_hours(),
            r.d_star * RAD_TO_DEG,
            r.dx,
            r.dd,
            r.dr,
        ))
    }
}

// The number of the closest point ahead of `from` in `direction`, counting
// distance off the line OFF_LINE_WEIGHT times. Points within 45 degrees of
// the line come first; others ahead are used when there are none.
fn ahead(cells: &[(usize, (f64, f64))], from: (f64, f64), direction: Direction) -> Option<usize> {
    let (dx, dy) = direction.unit();
    let scored: Vec<(usize, f64, bool)> = cells
        .iter()
        .filter_map(|&(number, (x, y))| {
            let (ox, oy) = (x - from.0, y - from.1);
            let along = ox * dx + oy * dy;
            let off = libm::fabs(ox * dy - oy * dx);
            (along > 0.0).then_some((number, along + OFF_LINE_WEIGHT * off, off <= along))
        })
        .collect();
    let within = scored.iter().any(|&(_, _, within)| within);
    scored
        .into_iter()
        .filter(|&(_, _, near_line)| near_line || !within)
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(number, _, _)| number)
}

#[cfg(test)]
mod tests {
    use super::*;

    // Five points on a 20 by 10 cell canvas spanning -1 to 1 both ways.
    fn sidebar() -> Sidebar {
        let points = vec![
            (1, 0.0, 0.0),
            (2, 0.5, 0.1),
            (3, 0.2, 0.9),
            (4, -0.9, -0.2),
            (5, 0.9, -0.9),
        ];
        Sidebar {
            plot: Some(PlotFrame {
                canvas: Rect::new(10, 5, 20, 10),
                x_bounds: [-1.0, 1.0],
                y_bounds: [-1.0, 1.0],
                points,
            }),
            ..Sidebar::default()
        }
    }

    #[test]
    fn arrows_move_to_the_nearest_point_ahead() {
        let mut sidebar = sidebar();
        sidebar.move_point(Direction::Up);
        assert_eq!(sidebar.observation, Some(1));
        let mut moves = Vec::new();
        for direction in [
            Direction::Right,
            Direction::Right,
            Direction::Down,
            Direction::Left,
            Direction::Up,
        ] {
            sidebar.move_point(direction);
            moves.push(sidebar.observation.unwrap_or(0));
        }
        assert_eq!(moves, [2, 5, 5, 1, 3]);
    }

    #[test]
    fn a_click_selects_the_nearest_point_on_the_canvas() {
        let mut sidebar = sidebar();
        sidebar.select_point_at(Position::new(28, 14));
        assert_eq!(sidebar.observation, Some(5));
        sidebar.select_point_at(Position::new(9, 5));
        assert_eq!(sidebar.observation, Some(5));
        sidebar.select_point_at(Position::new(11, 6));
        assert_eq!(sidebar.observation, Some(4));
        sidebar.plot = None;
        sidebar.select_point_at(Position::new(20, 10));
        assert_eq!(sidebar.observation, Some(4));
    }

    #[test]
    fn empty_bounds_put_every_point_at_the_edge() {
        assert_eq!(fraction(1.0, 0.0), 0.0);
        assert_eq!(fraction(1.0, f64::NAN), 0.0);
        assert_eq!(fraction(1.0, 4.0), 0.25);
    }
}
