// The latest rows of an image that is computed from the top down.

use std::ops::Range;

pub(super) struct Rows<T = f32> {
    values: Vec<T>,
    width: usize,
    // How many rows it holds.
    size: usize,
    // The first row that it has not been asked for.
    next: usize,
}

impl<T: Copy + Default> Rows<T> {
    pub(super) fn new(width: usize, size: usize) -> Self {
        Self {
            values: vec![T::default(); width * size],
            width,
            size,
            next: 0,
        }
    }

    // The rows from `first` to `last` that the caller must write, in order, before it
    // reads them. Each call has a `last` at or after the one before.
    pub(super) fn missing(&mut self, first: usize, last: usize) -> Range<usize> {
        let missing = self.next.max(first)..last + 1;
        self.next = last + 1;
        missing
    }

    pub(super) fn row(&self, y: usize) -> &[T] {
        &self.values[y % self.size * self.width..][..self.width]
    }

    pub(super) fn row_mut(&mut self, y: usize) -> &mut [T] {
        &mut self.values[y % self.size * self.width..][..self.width]
    }
}
