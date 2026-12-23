// The centre of a star under a Gaussian window that takes the width of the star: the
// iteration of SExtractor's XWIN_IMAGE and YWIN_IMAGE, with the adaptive window of the
// Sloan survey's moments (Bernstein and Jarvis 2002, section 3).

use super::super::components::StarRegion;
use super::super::Pixel;
use celestial_core::constants::PI;

// SExtractor's limits: the window ends at 4 sigma, and a step under 2e-4 px ends the
// iteration.
const WINDOW_RADIUS: f64 = 4.0;
const MAX_ITERATIONS: usize = 16;
const CONVERGED_PX: f64 = 2e-4;
const FWHM_PER_SIGMA: f64 = 2.354_820_045_030_949_3;
// The window of a star 2 px wide at half its peak, so that it always weights several
// pixels, and of one 40 px wide, so that nebulosity cannot widen it without end.
const MIN_SIGMA: f64 = 2.0 / FWHM_PER_SIGMA;
const MAX_SIGMA: f64 = 40.0 / FWHM_PER_SIGMA;

// Moves `start` to the centre of the star, or gives `None` when the window does not
// settle on one: it reaches a blank pixel or the edge of the image, it moves away from
// the star, or it still moves after `MAX_ITERATIONS`, as between two close stars.
pub(super) fn windowed_center<T: Pixel>(
    image: &[T],
    width: usize,
    height: usize,
    region: &StarRegion,
    local_bg: f64,
    start: (f64, f64),
) -> Option<(f64, f64)> {
    let (mut x, mut y) = start;
    let mut sigma = (width_at_half_peak(image, width, region, local_bg) / FWHM_PER_SIGMA)
        .clamp(MIN_SIGMA, MAX_SIGMA);
    for _ in 0..MAX_ITERATIONS {
        let columns = WindowAxis::new(x, sigma, width)?;
        let rows = WindowAxis::new(y, sigma, height)?;
        let light = light_under_window(image, width, &columns, &rows, local_bg)?;
        // A window as wide as a Gaussian star halves both its offset and its variance.
        x += 2.0 * light.dx;
        y += 2.0 * light.dy;
        sigma = libm::sqrt(2.0 * light.variance).clamp(MIN_SIGMA, MAX_SIGMA);
        if libm::hypot(x - start.0, y - start.1) > sigma * FWHM_PER_SIGMA {
            return None;
        }
        if 2.0 * libm::hypot(light.dx, light.dy) < CONVERGED_PX {
            return Some((x, y));
        }
    }
    None
}

// The diameter of the circle with as many pixels as the region has at or above half its
// peak.
fn width_at_half_peak<T: Pixel>(
    image: &[T],
    width: usize,
    region: &StarRegion,
    local_bg: f64,
) -> f64 {
    let half = 0.5 * (super::region_peak(image, width, region) - local_bg);
    let count = region
        .pixels
        .iter()
        .filter(|&&(px, py)| image[py * width + px].to_f64() - local_bg >= half)
        .count();
    2.0 * libm::sqrt(count as f64 / PI)
}

// The pixels of one axis under the window, with their offsets from its centre and their
// weights.
struct WindowAxis {
    first: usize,
    offsets: Vec<f64>,
    weights: Vec<f64>,
    radius: f64,
}

impl WindowAxis {
    // `None` when the window reaches past the image.
    fn new(center: f64, sigma: f64, len: usize) -> Option<Self> {
        let radius = WINDOW_RADIUS * sigma;
        let first = libm::ceil(center - radius);
        let last = libm::floor(center + radius);
        if first < 0.0 || last >= len as f64 {
            return None;
        }
        let first = first as usize;
        let offsets: Vec<f64> = (first..=last as usize).map(|p| p as f64 - center).collect();
        let weights = offsets
            .iter()
            .map(|d| libm::exp(-0.5 * (d / sigma) * (d / sigma)))
            .collect();
        Some(Self {
            first,
            offsets,
            weights,
            radius,
        })
    }
}

// The light under a window: its mean offset from the window's centre, and its variance
// about that mean, averaged over the two axes.
struct WindowedLight {
    dx: f64,
    dy: f64,
    variance: f64,
}

// `None` when a pixel under the window is blank, or when there is no light under it.
fn light_under_window<T: Pixel>(
    image: &[T],
    width: usize,
    columns: &WindowAxis,
    rows: &WindowAxis,
    local_bg: f64,
) -> Option<WindowedLight> {
    let mut sum = 0.0_f64;
    let mut sum_x = 0.0_f64;
    let mut sum_y = 0.0_f64;
    let mut sum_squares = 0.0_f64;
    for (j, (&dy, &wy)) in rows.offsets.iter().zip(&rows.weights).enumerate() {
        let start = (rows.first + j) * width + columns.first;
        let row = &image[start..start + columns.offsets.len()];
        for ((&dx, &wx), &v) in columns.offsets.iter().zip(&columns.weights).zip(row) {
            let squares = dx * dx + dy * dy;
            if squares > columns.radius * columns.radius {
                continue;
            }
            let light = wx * wy * (v.to_f64() - local_bg);
            sum += light;
            sum_x += dx * light;
            sum_y += dy * light;
            sum_squares += squares * light;
        }
    }
    let (dx, dy) = (sum_x / sum, sum_y / sum);
    let variance = 0.5 * (sum_squares / sum - dx * dx - dy * dy);
    (sum > 0.0 && variance.is_finite() && variance > 0.0).then_some(WindowedLight {
        dx,
        dy,
        variance,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::detect::test_images::{add_gaussian, gaussian_image};

    const SIZE: usize = 64;

    // The square of pixels within `reach` of `(x, y)`.
    fn square(x: usize, y: usize, reach: usize) -> StarRegion {
        let (x_min, x_max) = (x - reach, x + reach);
        let (y_min, y_max) = (y - reach, y + reach);
        StarRegion {
            x_min,
            y_min,
            x_max,
            y_max,
            pixels: (y_min..=y_max)
                .flat_map(|y| (x_min..=x_max).map(move |x| (x, y)))
                .collect(),
        }
    }

    // The centre found from the pixel `(x, y)`, on a background of 100.
    fn center_from(image: &[f32], (x, y): (usize, usize)) -> Option<(f64, f64)> {
        let start = (x as f64, y as f64);
        windowed_center(image, SIZE, SIZE, &square(x, y, 2), 100.0, start)
    }

    // Even noise of up to 50 on either side of 0.
    fn add_noise(image: &mut [f32]) {
        let mut state = 7_u64;
        for v in image {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            *v += ((state >> 33) as f64 / f64::from(u32::MAX >> 1) - 0.5) as f32 * 100.0;
        }
    }

    #[test]
    fn noisy_star_is_centred_between_its_pixels() {
        let mut image = gaussian_image(SIZE, SIZE, (32.4, 31.7), 1000.0, 1.5, 100.0);
        add_noise(&mut image);
        // 0.035 and 0.024 px from the true centre (32.4, 31.7).
        assert_eq!(
            center_from(&image, (32, 32)),
            Some((32.43494644229235, 31.723544179180134))
        );
    }

    // The region holds only the top of the star, which is 11.8 px wide at half its peak.
    #[test]
    fn window_widens_to_a_star_wider_than_its_region() {
        let mut image = gaussian_image(SIZE, SIZE, (32.4, 31.7), 1000.0, 5.0, 100.0);
        add_noise(&mut image);
        // 0.033 and 0.032 px from the true centre (32.4, 31.7).
        assert_eq!(
            center_from(&image, (32, 32)),
            Some((32.433314469258804, 31.73188889275462))
        );
    }

    // A star out of focus: the light is on a circle of radius 4 around (32.4, 31.7).
    #[test]
    fn ring_is_centred_on_its_hole() {
        let mut image = vec![100.0_f32; SIZE * SIZE];
        for (i, v) in image.iter_mut().enumerate() {
            let r = libm::hypot((i % SIZE) as f64 - 32.4, (i / SIZE) as f64 - 31.7);
            *v += 1000.0 * libm::exp(-0.5 * (r - 4.0) * (r - 4.0)) as f32;
        }
        assert_eq!(
            center_from(&image, (33, 31)),
            Some((32.400000344987674, 31.69999950491557))
        );
    }

    #[test]
    fn light_outside_the_window_does_not_move_the_centre() {
        let mut image = gaussian_image(SIZE, SIZE, (32.4, 31.7), 1000.0, 1.5, 100.0);
        let alone = center_from(&image, (32, 32));
        image[32 * SIZE + 40] = 50_000.0;
        assert_eq!(center_from(&image, (32, 32)), alone);
    }

    #[test]
    fn window_past_the_edge_of_the_image_has_no_centre() {
        let centers = [(32, 4), (4, 32), (32, 59), (59, 32)].map(|(x, y)| {
            let star = (x as f64, y as f64);
            center_from(
                &gaussian_image(SIZE, SIZE, star, 1000.0, 1.5, 100.0),
                (x, y),
            )
        });
        assert_eq!(centers, [None; 4]);
    }

    #[test]
    fn window_that_still_moves_between_two_stars_has_no_centre() {
        let mut image = gaussian_image(SIZE, SIZE, (32.0, 32.0), 1000.0, 1.27, 100.0);
        add_gaussian(&mut image, SIZE, SIZE, (36.0, 32.0), 500.0, 1.27);
        assert_eq!(center_from(&image, (32, 32)), None);
    }

    #[test]
    fn blank_pixel_under_the_window_has_no_centre() {
        let mut image = gaussian_image(SIZE, SIZE, (32.0, 32.0), 1000.0, 1.5, 100.0);
        image[34 * SIZE + 33] = f32::NAN;
        assert_eq!(center_from(&image, (32, 32)), None);
    }

    // The window starts on the flank of a much brighter star and climbs to it.
    #[test]
    fn window_that_leaves_for_a_brighter_star_has_no_centre() {
        let mut image = gaussian_image(SIZE, SIZE, (32.0, 32.0), 100.0, 1.0, 100.0);
        add_gaussian(&mut image, SIZE, SIZE, (38.0, 32.0), 50_000.0, 1.5);
        assert_eq!(center_from(&image, (32, 32)), None);
    }
}
