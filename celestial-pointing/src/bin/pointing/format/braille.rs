// A grid of character cells drawn with Unicode braille: each cell holds
// 2 x 4 dots. Dot (0, 0) is the top left. A cell may instead hold a marker
// character, which replaces its dots.

const BRAILLE_BLANK: u32 = 0x2800;

// The bit of each dot in a braille cell, by row and then column.
const DOT_BITS: [[u8; 2]; 4] = [[0x01, 0x08], [0x02, 0x10], [0x04, 0x20], [0x40, 0x80]];

pub(super) struct Canvas {
    columns: usize,
    rows: usize,
    dots: Vec<u8>,
    markers: Vec<Option<char>>,
}

impl Canvas {
    pub(super) fn new(columns: usize, rows: usize) -> Self {
        Self {
            columns,
            rows,
            dots: vec![0; columns * rows],
            markers: vec![None; columns * rows],
        }
    }

    // Sets the dot at column `x` and row `y`, counted in dots. Dots outside
    // the canvas are ignored.
    pub(super) fn dot(&mut self, x: usize, y: usize) {
        if let Some(cell) = self.cell(x / 2, y / 4) {
            self.dots[cell] |= DOT_BITS[y % 4][x % 2];
        }
    }

    // Shows `marker` in the cell that holds dot (`x`, `y`).
    pub(super) fn mark(&mut self, x: usize, y: usize, marker: char) {
        if let Some(cell) = self.cell(x / 2, y / 4) {
            self.markers[cell] = Some(marker);
        }
    }

    fn cell(&self, column: usize, row: usize) -> Option<usize> {
        (column < self.columns && row < self.rows).then_some(row * self.columns + column)
    }

    // The text of each row of cells. A cell without dots is a space.
    pub(super) fn lines(&self) -> Vec<String> {
        (0..self.rows)
            .map(|row| {
                (0..self.columns)
                    .map(|column| self.character(row * self.columns + column))
                    .collect()
            })
            .collect()
    }

    fn character(&self, cell: usize) -> char {
        if let Some(marker) = self.markers[cell] {
            return marker;
        }
        match self.dots[cell] {
            0 => ' ',
            bits => char::from_u32(BRAILLE_BLANK + u32::from(bits)).unwrap_or(' '),
        }
    }
}

// The dot nearest to `value` on an axis from `low` (dot 0) to `high` (dot
// `last`), or None when `value` is outside the axis.
pub(super) fn dot_on_axis(value: f64, low: f64, high: f64, last: usize) -> Option<usize> {
    if !(low..=high).contains(&value) {
        return None;
    }
    let position = libm::round((value - low) / (high - low) * last as f64);
    Some(position as usize)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dots_fill_braille_cells() {
        let mut canvas = Canvas::new(2, 1);
        canvas.dot(0, 0);
        canvas.dot(1, 3);
        canvas.dot(3, 1);
        canvas.dot(4, 0);
        canvas.dot(0, 4);
        assert_eq!(canvas.lines(), ["\u{2881}\u{2810}"]);
        canvas.mark(2, 2, 'o');
        assert_eq!(canvas.lines(), ["\u{2881}o"]);
        assert_eq!(Canvas::new(3, 2).lines(), ["   ", "   "]);
    }

    #[test]
    fn axis_positions_round_to_the_nearest_dot() {
        assert_eq!(dot_on_axis(-1.0, -1.0, 1.0, 80), Some(0));
        assert_eq!(dot_on_axis(0.0, -1.0, 1.0, 80), Some(40));
        assert_eq!(dot_on_axis(1.0, -1.0, 1.0, 80), Some(80));
        assert_eq!(dot_on_axis(0.51, 0.0, 1.0, 2), Some(1));
        assert_eq!(dot_on_axis(1.01, -1.0, 1.0, 80), None);
        assert_eq!(dot_on_axis(f64::NAN, -1.0, 1.0, 80), None);
    }
}
