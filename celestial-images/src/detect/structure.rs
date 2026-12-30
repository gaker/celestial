//! Wavelet structure-map construction.

mod gaussian;
mod median;
mod rows;

use super::background::BackgroundMap;
use super::stats::pixel_median;
use super::Pixel;
use gaussian::{blur_row, normalised_kernel, weighted_sum};
use median::median_row;
use rayon::prelude::*;
use rows::Rows;

// How many rows of the image one task filters. The filters of a task run together, a row
// at a time, on rows that stay in the processor's cache. Each task filters a few rows
// again that belong to the tasks next to it.
const TASK_ROWS: usize = 256;

// How many rows, and how many of their columns, the blur along the columns computes
// together. The rows that it reads for them fit in the first level of the cache.
const BLOCK_ROWS: usize = 16;
const BLOCK_COLUMNS: usize = 256;

/// Builds a binary structure map from an image and its background.
///
/// Applies a multi-scale wavelet-style highpass filter, dilates and thresholds the
/// result, then erodes to clean up noise. Output is a row-major `u8` buffer of 0/1
/// values with the same dimensions as `bg`. Input pixels pass through
/// [`Pixel::to_f64`].
///
/// `structure_layers` controls the wavelet depth. Higher values catch larger, more
/// diffuse structures at the cost of runtime and false positives.
pub(super) fn build_structure_map<T: Pixel>(
    image: &[T],
    bg: &BackgroundMap,
    structure_layers: u32,
) -> Vec<u8> {
    let w = bg.width;

    let t = std::time::Instant::now();
    let highpass = highpass_filter(image, bg, structure_layers);
    log::info!("[structure]     highpass: {:?}", t.elapsed());

    let t = std::time::Instant::now();
    let threshold = adaptive_threshold(&highpass, w);
    log::info!("[structure]     threshold: {:?}", t.elapsed());

    let t = std::time::Instant::now();
    let mask = closed_mask(&highpass, w, threshold);
    log::info!("[structure]     mask: {:?}", t.elapsed());
    mask
}

// What stands out from a smoothed copy of the image, and its largest value.
struct Highpass {
    values: Vec<f32>,
    // What to multiply the values by so that the largest one is 1.
    scale: f32,
}

fn highpass_filter<T: Pixel>(image: &[T], bg: &BackgroundMap, structure_layers: u32) -> Highpass {
    let filter_size = 1 + (1_u32 << structure_layers);
    let kernel = normalised_kernel(filter_size as f64 / 6.0);
    let mut values = vec![0.0_f32; image.len()];
    let w = bg.width;
    let largest = values
        .par_chunks_mut(w * TASK_ROWS)
        .enumerate()
        .map(|(task, out)| {
            let mut rows = HighpassRows::new(image, bg, &kernel);
            let mut largest = 0.0_f32;
            for (i, block) in out.chunks_mut(w * BLOCK_ROWS).enumerate() {
                rows.write(task * TASK_ROWS + i * BLOCK_ROWS, block);
                largest = block.iter().copied().fold(largest, f32::max);
            }
            largest
        })
        .reduce(|| 0.0, f32::max);
    let scale = if largest > 0.0 { 1.0 / largest } else { 1.0 };
    Highpass { values, scale }
}

// Computes rows of the highpass, from the top down. Each stage keeps only the rows that
// the next one reads.
struct HighpassRows<'a, T> {
    image: &'a [T],
    bg: &'a BackgroundMap,
    kernel: &'a [f32],
    // The background of a row, and a row with room for half a kernel on each side.
    background: Vec<f64>,
    padded: Vec<f32>,
    // Three rows for the median filter to work in.
    sorted: [Vec<f32>; 3],
    // The image above its background, that after a median filter, and that blurred along
    // each row.
    subtracted: Rows,
    medians: Rows,
    blurred: Rows,
}

impl<'a, T: Pixel> HighpassRows<'a, T> {
    fn new(image: &'a [T], bg: &'a BackgroundMap, kernel: &'a [f32]) -> Self {
        let w = bg.width;
        Self {
            image,
            bg,
            kernel,
            background: vec![0.0; w],
            padded: vec![0.0; w + kernel.len() - 1],
            sorted: std::array::from_fn(|_| vec![0.0; w]),
            subtracted: Rows::new(w, 3),
            medians: Rows::new(w, kernel.len() + BLOCK_ROWS),
            blurred: Rows::new(w, kernel.len() + BLOCK_ROWS),
        }
    }

    // Writes the rows of the highpass from `top` to `out`, at most `BLOCK_ROWS`.
    fn write(&mut self, top: usize, out: &mut [f32]) {
        let w = self.bg.width;
        let last = self.bg.height - 1;
        let half = self.kernel.len() / 2;
        let bottom = top + out.len() / w - 1;
        for r in self
            .blurred
            .missing(top.saturating_sub(half), (bottom + half).min(last))
        {
            self.blur(r);
        }
        for left in (0..w).step_by(BLOCK_COLUMNS) {
            let columns = left..(left + BLOCK_COLUMNS).min(w);
            for (y, row) in (top..).zip(out.chunks_mut(w)) {
                let row = &mut row[columns.clone()];
                let row_at = |tap: usize| {
                    let y = (y + tap).saturating_sub(half).min(last);
                    &self.blurred.row(y)[columns.clone()]
                };
                weighted_sum(row_at, self.kernel, row);
                let medians = &self.medians.row(y)[columns.clone()];
                for (cell, &median) in row.iter_mut().zip(medians) {
                    let v = median - *cell;
                    *cell = if v > 0.0 { v } else { 0.0 };
                }
            }
        }
    }

    fn blur(&mut self, y: usize) {
        let last = self.bg.height - 1;
        for r in self
            .subtracted
            .missing(y.saturating_sub(1), (y + 1).min(last))
        {
            self.subtract(r);
        }
        median_row(
            (y > 0).then(|| self.subtracted.row(y - 1)),
            self.subtracted.row(y),
            (y < last).then(|| self.subtracted.row(y + 1)),
            &mut self.sorted,
            self.medians.row_mut(y),
        );
        blur_row(
            self.medians.row(y),
            self.kernel,
            &mut self.padded,
            self.blurred.row_mut(y),
        );
    }

    // The positive part of each pixel minus its background.
    fn subtract(&mut self, y: usize) {
        let w = self.bg.width;
        self.bg.interpolate_row(y, &mut self.background);
        let pixels = &self.image[y * w..(y + 1) * w];
        let out = self.subtracted.row_mut(y);
        for ((cell, &px), &bg) in out.iter_mut().zip(pixels).zip(&self.background) {
            // Non-finite pixels (blank, or beyond f32 range) carry no structure.
            let v = (px.to_f64() - bg) as f32;
            *cell = if (v > 0.0) & (v < f32::INFINITY) {
                v
            } else {
                0.0
            };
        }
    }
}

// The scaled highpass above which a pixel is structure, once dilated.
fn adaptive_threshold(highpass: &Highpass, w: usize) -> f32 {
    let values = &highpass.values;
    let h = values.len() / w;
    let mut sample: Vec<f32> = (0..h)
        .into_par_iter()
        .flat_map_iter(|y| {
            let near = &values[y.saturating_sub(1) * w..(y + 2).min(h) * w];
            let start = y * w;
            let first = start.next_multiple_of(SUBSAMPLE_STRIDE) - start;
            (first..w)
                .step_by(SUBSAMPLE_STRIDE)
                .map(move |x| largest_around(near, w, x) * highpass.scale)
        })
        .collect();
    let (median, noise) = median_and_noise(&mut sample);
    if median < 1e-10 && noise <= 0.0 {
        median
    } else {
        median + 3.0 * noise
    }
}

// The largest value within a pixel of column `x` in the rows of `near`.
fn largest_around(near: &[f32], w: usize, x: usize) -> f32 {
    let columns = x.saturating_sub(1)..(x + 2).min(w);
    near.chunks_exact(w).fold(0.0, |largest, row| {
        let values = row[columns.clone()].iter().copied();
        values.fold(largest, f32::max)
    })
}

// Which pixels of the dilated highpass are above the threshold, eroded: 1 where the whole
// 3x3 neighbourhood is, clipped to the image, and 0 elsewhere.
fn closed_mask(highpass: &Highpass, w: usize, threshold: f32) -> Vec<u8> {
    let h = highpass.values.len() / w;
    let mut mask = vec![0_u8; w * h];
    mask.par_chunks_mut(w * TASK_ROWS)
        .enumerate()
        .for_each(|(task, out)| {
            let mut above: Rows<u8> = Rows::new(w, 3);
            let mut columns = vec![0.0_f32; w];
            let mut all = vec![0_u8; w];
            for (i, row) in out.chunks_mut(w).enumerate() {
                let y = task * TASK_ROWS + i;
                let (first, last) = (y.saturating_sub(1), (y + 1).min(h - 1));
                for r in above.missing(first, last) {
                    let cells = above.row_mut(r);
                    mark_above(highpass, w, r, threshold, &mut columns, cells);
                }
                all.fill(1);
                for r in first..=last {
                    keep_common(&mut all, above.row(r));
                }
                row.copy_from_slice(&all);
                keep_common(&mut row[1..], &all[..w - 1]);
                keep_common(&mut row[..w - 1], &all[1..]);
            }
        });
    mask
}

fn keep_common(kept: &mut [u8], values: &[u8]) {
    for (k, &v) in kept.iter_mut().zip(values) {
        *k &= v;
    }
}

// Writes 1 to `out` where the largest value in the 3x3 neighbourhood of a pixel of row
// `y`, clipped to the image, is above the threshold, and 0 elsewhere. `columns` is a row
// to work in.
fn mark_above(
    highpass: &Highpass,
    w: usize,
    y: usize,
    threshold: f32,
    columns: &mut [f32],
    out: &mut [u8],
) {
    let rows = highpass.values.chunks(w);
    columns.fill(0.0);
    for row in rows
        .skip(y.saturating_sub(1))
        .take(if y > 0 { 3 } else { 2 })
    {
        for (c, &v) in columns.iter_mut().zip(row) {
            *c = if v > *c { v } else { *c };
        }
    }
    let scale = highpass.scale;
    let mark = |largest: f32| u8::from(largest * scale > threshold);
    let larger = |a: f32, b: f32| if a > b { a } else { b };
    if w < 3 {
        out.fill(mark(columns.iter().copied().fold(0.0, larger)));
        return;
    }
    out[0] = mark(larger(columns[0], columns[1]));
    out[w - 1] = mark(larger(columns[w - 2], columns[w - 1]));
    let n = w - 2;
    let (left, middle, right) = (&columns[..n], &columns[1..][..n], &columns[2..][..n]);
    for (x, cell) in out[1..][..n].iter_mut().enumerate() {
        *cell = mark(larger(larger(left[x], middle[x]), right[x]));
    }
}

const SUBSAMPLE_STRIDE: usize = 21;

// The median and the robust noise (1.4826 x MAD) of the finite values of `sample`.
fn median_and_noise(sample: &mut Vec<f32>) -> (f32, f32) {
    sample.retain(|v| v.is_finite());
    let Some(median) = pixel_median(sample).map(|v| v as f32) else {
        return (0.0, 0.0);
    };
    for v in sample.iter_mut() {
        *v = (*v - median).abs();
    }
    let mad = pixel_median(sample).map_or(0.0, |v| v as f32);
    (median, 1.4826 * mad)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::detect::background::estimate_background;
    use crate::detect::test_images::{add_gaussian, gaussian_image};

    #[test]
    fn structure_map_detects_star() {
        let w = 128;
        let h = 128;
        let image = gaussian_image(w, h, (64.0, 64.0), 5000.0, 2.0, 100.0);
        let bg = estimate_background(&image, w, h, 32).unwrap();
        let mask = build_structure_map(&image, &bg, 5);

        assert_eq!(mask.len(), w * h);
        assert_eq!(mask[64 * w + 64], 1, "star center should be detected");
    }

    #[test]
    fn structure_map_rejects_flat_field() {
        let w = 128;
        let h = 128;
        let image = vec![100.0_f32; w * h];
        let bg = estimate_background(&image, w, h, 32).unwrap();
        let mask = build_structure_map(&image, &bg, 5);

        let count: usize = mask.iter().map(|&v| v as usize).sum();
        assert_eq!(count, 0, "flat field should produce empty mask");
    }

    #[test]
    fn multiple_stars_detected() {
        let w = 256;
        let h = 256;
        let bg_level = 100.0_f32;
        let mut image = vec![bg_level; w * h];
        let sigma = 2.0_f64;

        let positions = [(64.0, 64.0), (192.0, 64.0), (64.0, 192.0), (192.0, 192.0)];
        for &centre in &positions {
            add_gaussian(&mut image, w, h, centre, 5000.0, sigma);
        }

        let bg = estimate_background(&image, w, h, 32).unwrap();
        let mask = build_structure_map(&image, &bg, 5);

        for &(sx, sy) in &positions {
            let ix = sx as usize;
            let iy = sy as usize;
            assert_eq!(
                mask[iy * w + ix],
                1,
                "star at ({sx}, {sy}) should be in structure map"
            );
        }
    }

    // The value at each pixel, from the values of the pixels within `reach` of it.
    fn from_neighbours(
        values: &[f32],
        w: usize,
        reach: usize,
        combine: fn(&mut Vec<f32>) -> f32,
    ) -> Vec<f32> {
        let h = values.len() / w;
        (0..w * h)
            .map(|i| {
                let (x, y) = (i % w, i / w);
                let mut near: Vec<f32> = (y.saturating_sub(reach)..(y + reach + 1).min(h))
                    .flat_map(|r| &values[r * w..][x.saturating_sub(reach)..(x + reach + 1).min(w)])
                    .copied()
                    .collect();
                combine(&mut near)
            })
            .collect()
    }

    // A blur along one axis, where `step` is the distance between its neighbours, `along`
    // the position on the axis, and `length` its length.
    fn blurred(
        values: &[f32],
        kernel: &[f32],
        step: usize,
        length: usize,
        along: impl Fn(usize) -> usize,
    ) -> Vec<f32> {
        let half = kernel.len() / 2;
        (0..values.len())
            .map(|i| {
                let start = i - along(i) * step;
                kernel.iter().enumerate().fold(0.0, |sum, (tap, &weight)| {
                    let at = (along(i) + tap).saturating_sub(half).min(length - 1);
                    sum + values[start + at * step] * weight
                })
            })
            .collect()
    }

    // The same map, one step at a time over the whole image.
    fn plain_structure_map(image: &[f32], bg: &BackgroundMap, layers: u32) -> Vec<u8> {
        let (w, h) = (bg.width, bg.height);
        let mut background = vec![0.0; w];
        let mut subtracted = Vec::new();
        for (y, pixels) in image.chunks(w).enumerate() {
            bg.fill_row(y, &mut background).unwrap();
            let above = pixels.iter().zip(&background);
            subtracted.extend(above.map(|(&v, &b)| ((v as f64 - b) as f32).max(0.0)));
        }
        let medians = from_neighbours(&subtracted, w, 1, |near| {
            near.sort_by(f32::total_cmp);
            near[near.len() / 2]
        });
        let kernel = normalised_kernel((1 + (1 << layers)) as f64 / 6.0);
        let smooth = blurred(&medians, &kernel, 1, w, |i| i % w);
        let smooth = blurred(&smooth, &kernel, w, h, |i| i / w);
        let highpass: Vec<f32> = medians
            .iter()
            .zip(&smooth)
            .map(|(&m, &s)| (m - s).max(0.0))
            .collect();
        let scale = 1.0 / highpass.iter().copied().fold(0.0, f32::max);
        let dilated: Vec<f32> = from_neighbours(&highpass, w, 1, |near| {
            near.iter().copied().fold(0.0, f32::max)
        })
        .iter()
        .map(|v| v * scale)
        .collect();
        let mut sample = dilated.iter().copied().step_by(SUBSAMPLE_STRIDE).collect();
        let (median, noise) = median_and_noise(&mut sample);
        let above: Vec<f32> = dilated
            .iter()
            .map(|&v| f32::from(u8::from(v > median + 3.0 * noise)))
            .collect();
        from_neighbours(&above, w, 1, |near| {
            near.iter().copied().fold(1.0, f32::min)
        })
        .iter()
        .map(|&v| v as u8)
        .collect()
    }

    // The sizes end inside, at, and just after the blocks of rows and columns that the map
    // is computed in, and the smallest is narrower than the kernel.
    #[test]
    fn structure_map_is_the_same_as_one_step_at_a_time() {
        for (w, h, layers) in [
            (300, TASK_ROWS + 1, 3),
            (BLOCK_COLUMNS, TASK_ROWS, 5),
            (BLOCK_COLUMNS + 1, 2 * TASK_ROWS + 37, 3),
            (70, BLOCK_ROWS + 1, 5),
            (9, 40, 5),
        ] {
            let mut image: Vec<f32> = (0..w * h)
                .map(|i| 100.0 + (i * 7919 % 1009) as f32 / 50.0)
                .collect();
            for i in 0..w * h / 900 {
                let centre = ((i * 577 % w) as f64, (i * 331 % h) as f64);
                add_gaussian(&mut image, w, h, centre, 400.0, 1.5);
            }
            let bg = estimate_background(&image, w, h, 32).unwrap();
            let mask = build_structure_map(&image, &bg, layers);
            assert!(mask.contains(&1) || w < 70, "{w} x {h} has structure");
            assert_eq!(mask, plain_structure_map(&image, &bg, layers), "{w} x {h}");
        }
    }
}
