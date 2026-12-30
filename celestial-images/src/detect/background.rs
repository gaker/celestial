use super::stats::{mad, median_in_place, pixel_median};
use super::{DetectionError, Pixel};
use rayon::prelude::*;

/// Per-pixel background estimate across the image.
///
/// Produced by [`estimate_background`]. [`BackgroundMap::fill_row`] gives the estimate in
/// f64, a row at a time. `noise` is the sigma-clipped standard deviation of the
/// background residuals, used as an SNR denominator.
#[derive(Debug, Clone)]
pub struct BackgroundMap {
    // The cell medians of each mesh row, interpolated along x: one value for each column of
    // the image.
    mesh_rows: Vec<f64>,
    grid: MeshGrid,
    // The requested size, before MeshGrid clamps it to the image.
    mesh_size: usize,
    /// Sigma-clipped standard deviation of background residuals.
    pub(super) noise: f64,
    /// Image width in pixels.
    pub(super) width: usize,
    /// Image height in pixels.
    pub(super) height: usize,
}

impl BackgroundMap {
    pub fn width(&self) -> usize {
        self.width
    }

    pub fn height(&self) -> usize {
        self.height
    }

    pub fn mesh_size(&self) -> usize {
        self.mesh_size
    }

    pub fn noise(&self) -> f64 {
        self.noise
    }

    pub fn fill_row(&self, y: usize, row: &mut [f64]) -> Result<(), DetectionError> {
        if y >= self.height {
            return Err(DetectionError::InvalidParameter {
                name: "y",
                reason: format!("row {y} is outside the image of height {}", self.height),
            });
        }
        check_dimensions(row.len(), self.width, 1)?;
        self.interpolate_row(y, row);
        Ok(())
    }

    // Signed residuals in the original units. Blank pixels stay blank.
    pub fn subtract_row<T: Pixel>(
        &self,
        y: usize,
        pixels: &[T],
        out: &mut [f64],
    ) -> Result<(), DetectionError> {
        check_dimensions(pixels.len(), self.width, 1)?;
        self.fill_row(y, out)?;
        for (cell, &pixel) in out.iter_mut().zip(pixels) {
            let value = pixel.to_f64();
            *cell = value - *cell;
            if value.is_finite() && !cell.is_finite() {
                return Err(DetectionError::NonFiniteStatistic {
                    name: "background residual",
                });
            }
        }
        Ok(())
    }

    // Detection already knows the row and scratch space are in bounds.
    pub(super) fn interpolate_row(&self, y: usize, row: &mut [f64]) {
        let (above, below, ty) = self.mesh_rows_around(y);
        for ((cell, &top), &bot) in row.iter_mut().zip(above).zip(below) {
            *cell = top + ty * (bot - top);
        }
    }

    // The mesh rows that row `y` is between, and the interpolation weight of the second.
    fn mesh_rows_around(&self, y: usize) -> (&[f64], &[f64], f64) {
        let (ry0, ry1, ty) = self.grid.cells_around(y, self.grid.rows);
        let mesh_row = |r: usize| &self.mesh_rows[r * self.width..][..self.width];
        (mesh_row(ry0), mesh_row(ry1), ty)
    }

    // Whether the background of every pixel is finite. It is when both mesh rows around the
    // pixel are, and their difference does not overflow.
    fn is_finite(&self) -> bool {
        let below = self.mesh_rows.iter().skip(self.width);
        self.mesh_rows.iter().all(|v| v.is_finite())
            && self
                .mesh_rows
                .iter()
                .zip(below)
                .all(|(top, bot)| (bot - top).is_finite())
    }
}

/// Estimates per-pixel background across an image using tile medians.
///
/// Computes a `mesh_size × mesh_size` tile median grid, bilinearly interpolates it to
/// full resolution, then measures the residual noise with sigma-clipped statistics.
/// Non-finite pixels (NaN marks blank pixels) are left out of every statistic.
///
/// # Errors
///
/// [`DetectionError::InvalidDimensions`] for a zero width or height,
/// [`DetectionError::BufferLength`] when `image.len() != width * height`,
/// [`DetectionError::InvalidParameter`] for a zero `mesh_size`,
/// [`DetectionError::NoFinitePixels`] when every pixel is NaN or infinite, and
/// [`DetectionError::NonFiniteStatistic`] when the background or its noise overflows.
/// A `mesh_size` larger than both image dimensions gives a single mesh cell.
pub fn estimate_background<T: Pixel>(
    image: &[T],
    width: usize,
    height: usize,
    mesh_size: usize,
) -> Result<BackgroundMap, DetectionError> {
    check_geometry(image.len(), width, height, mesh_size)?;
    let grid = MeshGrid::new(width, height, mesh_size);
    let mut mesh = build_mesh(image, width, height, &grid);
    fill_empty_cells(&mut mesh)?;
    let mut background = BackgroundMap {
        mesh_rows: interpolate_mesh_rows(&mesh, width, &grid),
        grid,
        mesh_size,
        noise: 0.0,
        width,
        height,
    };
    if !background.is_finite() {
        return Err(DetectionError::NonFiniteStatistic { name: "background" });
    }
    background.noise = estimate_noise(image, &background);
    if !background.noise.is_finite() {
        return Err(DetectionError::NonFiniteStatistic {
            name: "background noise",
        });
    }
    Ok(background)
}

pub(super) fn check_geometry(
    len: usize,
    width: usize,
    height: usize,
    mesh_size: usize,
) -> Result<(), DetectionError> {
    check_dimensions(len, width, height)?;
    if mesh_size == 0 {
        return Err(DetectionError::InvalidParameter {
            name: "mesh_size",
            reason: "must be at least 1".to_string(),
        });
    }
    Ok(())
}

fn check_dimensions(len: usize, width: usize, height: usize) -> Result<(), DetectionError> {
    let expected = width.checked_mul(height);
    if width == 0 || height == 0 || expected.is_none() {
        return Err(DetectionError::InvalidDimensions { width, height });
    }
    if let Some(expected) = expected.filter(|&e| e != len) {
        return Err(DetectionError::BufferLength {
            width,
            height,
            expected,
            actual: len,
        });
    }
    Ok(())
}

#[derive(Debug, Clone)]
struct MeshGrid {
    size: usize,
    cols: usize,
    rows: usize,
}

impl MeshGrid {
    // Cells of `mesh_size` pixels, or one cell when it exceeds both image dimensions.
    fn new(width: usize, height: usize, mesh_size: usize) -> Self {
        let size = mesh_size.min(width.max(height));
        MeshGrid {
            size,
            cols: width.div_ceil(size),
            rows: height.div_ceil(size),
        }
    }

    // The two cells around `pixel` along an axis of `cells` cells, and the interpolation
    // weight of the second.
    fn cells_around(&self, pixel: usize, cells: usize) -> (usize, usize, f64) {
        let half = self.size as f64 * 0.5;
        let inv_mesh = 1.0 / self.size as f64;
        clamp_grid((pixel as f64 - half + 0.5) * inv_mesh, cells)
    }
}

// Cell medians, row-major. A cell with no finite pixels is NaN.
fn build_mesh<T: Pixel>(image: &[T], width: usize, height: usize, grid: &MeshGrid) -> Vec<f64> {
    let mut mesh = vec![0.0_f64; grid.rows * grid.cols];
    let size = grid.size;

    mesh.par_chunks_mut(grid.cols)
        .enumerate()
        .for_each(|(row, mesh_row)| {
            let y0 = row * size;
            let y1 = (y0 + size).min(height);
            let mut cell_buf: Vec<T> = Vec::with_capacity(size.min(width) * size.min(height));

            for (col, cell) in mesh_row.iter_mut().enumerate() {
                let x0 = col * size;
                let x1 = (x0 + size).min(width);

                cell_buf.clear();
                for y in y0..y1 {
                    cell_buf.extend_from_slice(&image[y * width + x0..y * width + x1]);
                }
                // Looking at every pixel first is faster, because few images have such pixels.
                if !cell_buf
                    .iter()
                    .fold(true, |all, v| all & v.to_f64().is_finite())
                {
                    cell_buf.retain(|v| v.to_f64().is_finite());
                }
                *cell = pixel_median(&mut cell_buf).unwrap_or(f64::NAN);
            }
        });
    mesh
}

// A cell with no finite pixels (a blank border or mask) takes the median of the other
// cells. Leaving it at 0 would make the finite pixels next to it look bright.
fn fill_empty_cells(mesh: &mut [f64]) -> Result<(), DetectionError> {
    if mesh.iter().all(|v| v.is_finite()) {
        return Ok(());
    }
    let mut finite: Vec<f64> = mesh.iter().copied().filter(|v| v.is_finite()).collect();
    let fill = median_in_place(&mut finite).ok_or(DetectionError::NoFinitePixels)?;
    for v in mesh.iter_mut().filter(|v| !v.is_finite()) {
        *v = fill;
    }
    Ok(())
}

// The mesh rows interpolated along x to the width of the image.
fn interpolate_mesh_rows(mesh: &[f64], width: usize, grid: &MeshGrid) -> Vec<f64> {
    let columns: Vec<_> = (0..width)
        .map(|x| grid.cells_around(x, grid.cols))
        .collect();
    mesh.chunks(grid.cols)
        .flat_map(|cells| {
            let at = |&(rx0, rx1, tx)| cells[rx0] + tx * (cells[rx1] - cells[rx0]);
            columns.iter().map(at)
        })
        .collect()
}

// The two neighbouring cell indices along one axis and the interpolation weight of the
// second. An axis with one cell returns that cell twice, so the value is not
// interpolated along that axis.
fn clamp_grid(f: f64, n: usize) -> (usize, usize, f64) {
    if n < 2 {
        return (0, 0, 0.0);
    }
    let max = n - 2;
    if f <= 0.0 {
        (0, 1, 0.0)
    } else if f >= max as f64 {
        (max, max + 1, 1.0)
    } else {
        let i = (f as usize).min(max);
        (i, i + 1, f - i as f64)
    }
}

fn estimate_noise<T: Pixel>(image: &[T], background: &BackgroundMap) -> f64 {
    let residuals =
        sampled_residuals(image, background).unwrap_or_else(|| finite_residuals(image, background));
    sigma_clipped_std(&residuals, 3.0, 5)
}

fn finite_residuals<T: Pixel>(image: &[T], background: &BackgroundMap) -> Vec<f64> {
    let width = background.width;
    let mut residuals = vec![0.0_f64; image.len()];
    residuals
        .par_chunks_mut(width)
        .zip(image.par_chunks(width))
        .enumerate()
        .for_each(|(y, (row, pixels))| {
            background.interpolate_row(y, row);
            for (residual, &px) in row.iter_mut().zip(pixels) {
                *residual = px.to_f64() - *residual;
            }
        });
    residuals.retain(|r| r.is_finite());
    residuals
}

// Maximum number of pixels to sample before checking whether enough are finite.
const NOISE_SAMPLE: usize = 1 << 16;

// The finite residuals of pixels spread evenly over a large image. `None` for a small
// image, and when a sample says too little about the others: when few of its pixels are
// finite, or when half of them are equal, because then the noise is that of a few others.
fn sampled_residuals<T: Pixel>(image: &[T], background: &BackgroundMap) -> Option<Vec<f64>> {
    if image.len() <= NOISE_SAMPLE {
        return None;
    }
    let width = background.width;
    // A fixed stride can land on the same phase of a repeating pattern. Take
    // one pixel per equal-sized interval (the last can be shorter), starting
    // xorshift64 from the same seed for each image.
    let interval = image.len().div_ceil(NOISE_SAMPLE);
    let mut residuals = Vec::with_capacity(image.len().div_ceil(interval));
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    for (i, pixels) in image.chunks(interval).enumerate() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        // Scale the fraction state / 2^64 to this interval without rounding up.
        let offset = ((state as u128 * pixels.len() as u128) >> 64) as usize;
        let index = i * interval + offset;
        let (x, y) = (index % width, index / width);
        let (above, below, ty) = background.mesh_rows_around(y);
        let level = above[x] + ty * (below[x] - above[x]);
        residuals.push(pixels[offset].to_f64() - level);
    }
    residuals.retain(|r| r.is_finite());

    let median = median_in_place(&mut residuals.clone())?;
    let is_enough = residuals.len() >= NOISE_SAMPLE / 2 && mad(&residuals, median) > 0.0;
    is_enough.then_some(residuals)
}

// Quantised data can hold most pixels at one value. Once clipping removes the pixels one
// step above it, the sigma is 0, so the last positive sigma is returned. That is the
// spread of the last pass, sqrt(f(1-f)) steps for a fraction f of pixels one step up, so
// on a nearly noiseless frame it can be far below the step itself. 0 means the first pass
// found every value equal. A non-finite sigma is returned as is for the caller to reject.
fn sigma_clipped_std(data: &[f64], kappa: f64, iterations: usize) -> f64 {
    let mut mask = vec![true; data.len()];
    let mut last_positive = 0.0;

    for _ in 0..iterations {
        let (mean, std) = masked_mean_std(data, &mask);
        if std == 0.0 {
            return last_positive;
        }
        if !std.is_finite() {
            return std;
        }
        last_positive = std;
        let changed = clip_outside(data, &mut mask, mean - kappa * std, mean + kappa * std);
        if changed == 0 {
            return std;
        }
    }

    let std = masked_mean_std(data, &mask).1;
    if std == 0.0 {
        last_positive
    } else {
        std
    }
}

// Masks out the values outside `[lo, hi]` and returns how many it masked.
fn clip_outside(data: &[f64], mask: &mut [bool], lo: f64, hi: f64) -> u64 {
    data.par_iter()
        .zip(mask.par_iter_mut())
        .map(|(&v, m)| {
            if *m && (v < lo || v > hi) {
                *m = false;
                1_u64
            } else {
                0
            }
        })
        .sum::<u64>()
}

fn masked_mean_std(data: &[f64], mask: &[bool]) -> (f64, f64) {
    let (sum, count) = ordered_masked_sum(data, mask, |v| v);
    if count < 2 {
        return (sum / count.max(1) as f64, 0.0);
    }
    let mean = sum / count as f64;
    let (var_sum, _) = ordered_masked_sum(data, mask, |v| {
        let d = v - mean;
        d * d
    });
    (mean, libm::sqrt(var_sum / (count - 1) as f64))
}

// Length of the fixed chunks that the parallel sums split the data into.
const SUM_CHUNK: usize = 1 << 14;

// Sum of `term(v)` over the masked-in values, and their count. Each chunk is summed
// sequentially and the chunk sums are added in index order, so the floating-point result
// does not depend on how rayon schedules the chunks.
fn ordered_masked_sum(data: &[f64], mask: &[bool], term: impl Fn(f64) -> f64 + Sync) -> (f64, u64) {
    let partials: Vec<(f64, u64)> = data
        .par_chunks(SUM_CHUNK)
        .zip(mask.par_chunks(SUM_CHUNK))
        .map(|(d, m)| {
            d.iter()
                .zip(m)
                .filter(|(_, &on)| on)
                .fold((0.0, 0), |(s, c), (&v, _)| (s + term(v), c + 1))
        })
        .collect();
    partials
        .iter()
        .fold((0.0, 0), |(s, c), &(ps, pc)| (s + ps, c + pc))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::detect::test_images::{gaussian_image, quantised_frame, sample_sigma_about_10};

    fn full_map(bg: &BackgroundMap) -> Vec<f64> {
        let mut map = vec![0.0; bg.width * bg.height];
        for (y, row) in map.chunks_mut(bg.width).enumerate() {
            bg.fill_row(y, row).unwrap();
        }
        map
    }

    #[test]
    fn flat_image_background_is_constant() {
        let width = 128;
        let height = 128;
        let image = vec![100.0_f32; width * height];
        let bg = estimate_background(&image, width, height, 32).unwrap();

        assert!(full_map(&bg).iter().all(|&v| v == 100.0));
        assert_eq!(bg.noise, 0.0);
    }

    #[test]
    fn gradient_background_is_smooth() {
        let width = 256;
        let height = 256;
        let mut image = vec![0.0_f32; width * height];
        for y in 0..height {
            for x in 0..width {
                image[y * width + x] = (x + y) as f32;
            }
        }

        let bg = estimate_background(&image, width, height, 32).unwrap();

        // The image value x + y at (128, 128).
        assert_eq!(full_map(&bg)[128 * width + 128], 256.0);
    }

    #[test]
    fn star_does_not_dominate_background() {
        let width = 128;
        let height = 128;
        let mut image = vec![100.0_f32; width * height];
        image[64 * width + 64] = 50000.0;

        let bg = estimate_background(&image, width, height, 32).unwrap();

        assert_eq!(full_map(&bg)[64 * width + 64], 100.0);
    }

    #[test]
    fn sigma_clipped_std_rejects_outliers() {
        let mut data = vec![0.0_f64; 1000];
        for (i, v) in data.iter_mut().enumerate() {
            *v = (i as f64 * 0.001) - 0.5;
        }
        data[500] = 1000.0;
        data[501] = -1000.0;

        // The sample standard deviation of the 998 values left once the two outliers
        // are clipped, the same to the last bit.
        assert_eq!(sigma_clipped_std(&data, 3.0, 5), 0.289108975119202);
    }

    // 1M values spread over eight decades, so the float sum depends on summation order.
    fn wide_range_data() -> Vec<f64> {
        let mut s: u64 = 7;
        (0..1_000_000)
            .map(|i| {
                s = s
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                let unit = (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5;
                unit * libm::pow(10.0, (i % 8) as f64)
            })
            .collect()
    }

    fn mean_std_bits_with_threads(data: &[f64], mask: &[bool], threads: usize) -> (u64, u64) {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let (mean, std) = pool.install(|| masked_mean_std(data, mask));
        (mean.to_bits(), std.to_bits())
    }

    #[test]
    fn masked_mean_std_is_independent_of_thread_count() {
        let data = wide_range_data();
        let mask: Vec<bool> = (0..data.len()).map(|i| i % 5 != 0).collect();
        let reference = mean_std_bits_with_threads(&data, &mask, 1);
        for threads in [2, 3, 4, 7, 8, 16] {
            for _ in 0..3 {
                assert_eq!(
                    mean_std_bits_with_threads(&data, &mask, threads),
                    reference,
                    "{threads} threads"
                );
            }
        }
    }

    // The cell medians are finite, and their difference is not.
    #[test]
    fn background_that_overflows_between_cells_is_an_error() {
        let mut image = [1.2e308_f64; 3 * 6];
        image[..3 * 3].fill(-1.2e308);
        assert!(matches!(
            estimate_background(&image, 3, 6, 3),
            Err(DetectionError::NonFiniteStatistic { name: "background" })
        ));
    }

    // Every ninth pixel of a 1024 x 512 image lands on the same phase of a
    // three-pixel pattern. On the smaller image, alternating one- and two-pixel
    // intervals would give the first phase twice the weight of either other phase.
    #[test]
    fn periodic_noise_keeps_the_same_minimum_peak_as_the_full_image() {
        for (width, height) in [(1024, 512), (384, 256)] {
            let peaks = [0, 1, 2].map(|quiet| {
                let mut state = 704_u32;
                let image: Vec<f64> = (0..width * height)
                    .map(|i| {
                        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                        let noise = f64::from(state) / f64::from(u32::MAX) - 0.5;
                        1000.0 + noise * if i % 3 == quiet { 10.0 } else { 30.0 }
                    })
                    .collect();
                let bg = estimate_background(&image, width, height, 64).unwrap();
                let full = sigma_clipped_std(&finite_residuals(&image, &bg), 3.0, 5);
                // The weakest whole-ADU peak that clears the 5-sigma noise floor.
                (libm::ceil(5.0 * bg.noise), libm::ceil(5.0 * full))
            });
            assert_eq!(peaks.map(|p| p.0), peaks.map(|p| p.1), "{width} x {height}");
        }
    }

    #[test]
    fn noise_sample_covers_all_four_bayer_positions() {
        let (width, height) = (1024, 512);
        let image: Vec<f64> = (0..width * height)
            .map(|i| (2 * (i / width % 2) + i % 2) as f64)
            .collect();
        let bg = estimate_background(&image, width, height, 64).unwrap();
        let sample = sampled_residuals(&image, &bg).unwrap();
        for residual in [-1.5, -0.5, 0.5, 1.5] {
            assert!(sample.contains(&residual));
        }
    }

    // A tilted sky with noise, so a residual from the wrong row or column is different.
    fn large_noisy_image(width: usize, height: usize) -> Vec<f32> {
        (0..width * height)
            .map(|i| (i % width) as f32 + (i as u64 * 40_503 % 65_521) as f32 / 1000.0)
            .collect()
    }

    #[test]
    fn noise_uses_one_residual_per_interval_including_the_short_last_one() {
        let (width, height) = (500, 700);
        let image = large_noisy_image(width, height);
        let bg = estimate_background(&image, width, height, 64).unwrap();
        let sample = sampled_residuals(&image, &bg).unwrap();
        let every = finite_residuals(&image, &bg);
        let intervals = every.chunks(image.len().div_ceil(NOISE_SAMPLE));
        assert_eq!(sample.len(), intervals.len());
        for (interval, residual) in intervals.zip(&sample) {
            assert!(interval.contains(residual));
        }
        assert_eq!(bg.noise, sigma_clipped_std(&sample, 3.0, 5));
    }

    #[test]
    fn sampled_noise_is_independent_of_thread_count() {
        let (width, height) = (500, 700);
        let image = large_noisy_image(width, height);
        let estimate = || {
            estimate_background(&image, width, height, 64)
                .unwrap()
                .noise
        };
        let noise = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(estimate)
        };
        assert_eq!(noise(1), noise(4));
    }

    // A flat sky with one star, and an image that is blank except for a small part.
    #[test]
    fn noise_is_of_every_pixel_when_a_sample_says_too_little() {
        let (width, height) = (500, 700);
        let flat = gaussian_image(width, height, (250.0, 350.0), 1000.0, 1.5, 100.0);
        let mut blank = vec![f32::NAN; width * height];
        blank[..20_000].copy_from_slice(&large_noisy_image(width, height)[..20_000]);
        for image in [flat, blank] {
            let bg = estimate_background(&image, width, height, 64).unwrap();
            let every = finite_residuals(&image, &bg);
            assert_eq!(bg.noise, sigma_clipped_std(&every, 3.0, 5));
            assert!(bg.noise > 0.0);
        }
    }

    #[test]
    fn single_mesh_cell_uses_the_cell_value() {
        let image = vec![1.0_f32; 32 * 32];
        let bg = estimate_background(&image, 32, 32, 64).unwrap();
        assert_eq!(full_map(&bg), vec![1.0; 32 * 32]);
        assert_eq!(bg.noise, 0.0);
    }

    // 2 x 2 cells of 2 x 2 pixels. Every cell median is 100, so the residuals are seven
    // -1, seven +1 and one 0, with mean 0 and sample standard deviation exactly 1.
    #[test]
    fn noise_skips_nan_pixels() {
        let image = [
            [99.0_f32, 101.0, 99.0, 101.0],
            [99.0, 101.0, 99.0, 101.0],
            [99.0, 101.0, 99.0, 101.0],
            [100.0, f32::NAN, 99.0, 101.0],
        ]
        .concat();
        let bg = estimate_background(&image, 4, 4, 2).unwrap();
        assert_eq!(bg.noise, 1.0);
    }

    #[test]
    fn all_nan_image_is_rejected() {
        let image = vec![f32::NAN; 128 * 128];
        let err = estimate_background(&image, 128, 128, 64).unwrap_err();
        assert!(matches!(err, DetectionError::NoFinitePixels));
    }

    // A NaN cell next to cells of 100 takes their median instead of 0.
    #[test]
    fn blank_cell_takes_the_median_of_the_other_cells() {
        let mut image = vec![100.0_f32; 4 * 4];
        for y in 0..2 {
            image[y * 4] = f32::NAN;
            image[y * 4 + 1] = f32::NAN;
        }
        let bg = estimate_background(&image, 4, 4, 2).unwrap();
        assert_eq!(full_map(&bg), vec![100.0; 4 * 4]);
    }

    #[test]
    fn invalid_geometry_is_rejected() {
        let image = vec![1.0_f32; 16];
        assert!(matches!(
            estimate_background(&image, 0, 16, 2).unwrap_err(),
            DetectionError::InvalidDimensions {
                width: 0,
                height: 16
            }
        ));
        assert!(matches!(
            estimate_background(&image, 4, 5, 2).unwrap_err(),
            DetectionError::BufferLength {
                width: 4,
                height: 5,
                expected: 20,
                actual: 16
            }
        ));
        assert!(matches!(
            estimate_background(&image, usize::MAX, 2, 2).unwrap_err(),
            DetectionError::InvalidDimensions {
                width: usize::MAX,
                height: 2
            }
        ));
        assert!(matches!(
            estimate_background(&image, 4, 4, 0).unwrap_err(),
            DetectionError::InvalidParameter {
                name: "mesh_size",
                ..
            }
        ));
    }

    #[test]
    fn huge_mesh_size_gives_one_cell() {
        let image = gaussian_image(256, 256, (128.0, 128.0), 5000.0, 2.0, 100.0);
        let one_cell = estimate_background(&image, 256, 256, 256).unwrap();
        for mesh in [1 << 32, usize::MAX] {
            let bg = estimate_background(&image, 256, 256, mesh).unwrap();
            assert_eq!(full_map(&bg), full_map(&one_cell), "mesh {mesh}");
            assert_eq!(bg.noise, one_cell.noise, "mesh {mesh}");
        }
    }

    // The first clipping pass removes every 11, which would leave sigma 0. The noise is
    // the sigma of that first pass, over all pixels.
    #[test]
    fn noise_of_a_quantised_frame_is_the_last_positive_sigma() {
        let image = quantised_frame(&[]);
        let bg = estimate_background(&image, 128, 128, 64).unwrap();
        assert_eq!(bg.noise, sample_sigma_about_10(&image));
    }

    #[test]
    fn overflowing_statistics_are_an_error() {
        let image: Vec<f64> = gaussian_image(128, 128, (64.0, 64.0), 5000.0, 2.0, 100.0)
            .iter()
            .map(|&v| v as f64 * 1e300)
            .collect();
        assert!(matches!(
            estimate_background(&image, 128, 128, 64).unwrap_err(),
            DetectionError::NonFiniteStatistic {
                name: "background noise"
            }
        ));
    }
}
