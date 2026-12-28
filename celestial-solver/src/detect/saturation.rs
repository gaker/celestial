use super::Pixel;
use rayon::prelude::*;

// 90% of the image maximum when two or more finite pixels share it and at least one of
// them is above the background there (a clipped sensor). Otherwise, for example on an
// all-zero or flat image, there is no saturation limit.
//
// `fill_background` writes the background of a row, `width` pixels wide.
pub(super) fn estimate_saturation<T: Pixel>(
    image: &[T],
    width: usize,
    fill_background: impl Fn(usize, &mut [f64]) + Sync,
) -> f64 {
    let largest_finite = |largest: f64, v: f64| {
        if v > largest && v < f64::INFINITY {
            v
        } else {
            largest
        }
    };
    let max_val = image
        .par_chunks(width)
        .map(|row| {
            let values = row.iter().map(|px| px.to_f64());
            values.fold(f64::NEG_INFINITY, largest_finite)
        })
        .reduce(|| f64::NEG_INFINITY, f64::max);
    // Few rows have a pixel at the maximum, so only those need their background.
    let (count_at_max, above_background) = image
        .par_chunks(width)
        .enumerate()
        .filter(|(_, row)| row.iter().any(|px| px.to_f64() == max_val))
        .map(|(y, row)| {
            let mut levels = vec![0.0; width];
            fill_background(y, &mut levels);
            let at_max = row.iter().zip(&levels);
            let at_max = at_max.filter(|(px, _)| px.to_f64() == max_val);
            at_max.fold((0_usize, false), |(count, above), (_, &bg)| {
                (count + 1, above | (max_val > bg))
            })
        })
        .reduce(|| (0, false), |(a, b), (c, d)| (a + c, b | d));
    if count_at_max >= 2 && above_background {
        max_val * 0.9
    } else {
        f64::INFINITY
    }
}

#[cfg(test)]
mod tests {
    // The limit of an image of one row, from the background of each pixel.
    fn estimate_saturation(image: &[f32], background: &[f64]) -> f64 {
        super::estimate_saturation(image, image.len().max(1), |_, row| {
            row.copy_from_slice(background)
        })
    }

    #[test]
    fn estimate_saturation_unique_max_returns_infinity() {
        let image: Vec<f32> = (0..100).map(|i| i as f32).collect();
        assert_eq!(
            estimate_saturation(&image, &vec![0.0; image.len()]),
            f64::INFINITY
        );
    }

    #[test]
    fn estimate_saturation_tied_max_returns_fraction() {
        let image = vec![10.0_f32, 50.0, 30.0, 50.0, 20.0];
        let limit = estimate_saturation(&image, &vec![0.0; image.len()]);
        assert_eq!(limit, 45.0);
    }

    #[test]
    fn estimate_saturation_many_at_max() {
        let mut image = vec![0.0_f32; 1000];
        for v in image.iter_mut().take(50) {
            *v = 65535.0;
        }
        let limit = estimate_saturation(&image, &vec![0.0; image.len()]);
        assert_eq!(limit, 65535.0 * 0.9);
    }

    #[test]
    fn estimate_saturation_empty_image() {
        let image: Vec<f32> = vec![];
        assert_eq!(
            estimate_saturation(&image, &vec![0.0; image.len()]),
            f64::INFINITY
        );
    }

    #[test]
    fn estimate_saturation_single_pixel() {
        let image = vec![1000.0_f32];
        assert_eq!(
            estimate_saturation(&image, &vec![0.0; image.len()]),
            f64::INFINITY
        );
    }

    #[test]
    fn estimate_saturation_needs_the_maximum_above_the_background() {
        let image = vec![10.0_f32, 50.0, 30.0, 50.0, 20.0];
        assert_eq!(estimate_saturation(&image, &[50.0; 5]), f64::INFINITY);
        assert_eq!(
            estimate_saturation(&image, &[49.0, 50.0, 50.0, 50.0, 50.0]),
            f64::INFINITY
        );
        assert_eq!(
            estimate_saturation(&image, &[0.0, 0.0, 0.0, 49.0, 0.0]),
            50.0 * 0.9
        );
    }

    #[test]
    fn estimate_saturation_skips_non_finite_pixels() {
        let image = vec![f32::INFINITY, 50.0, f32::NAN, 50.0, f32::INFINITY];
        assert_eq!(estimate_saturation(&image, &[0.0; 5]), 50.0 * 0.9);
    }

    #[test]
    fn estimate_saturation_all_zero() {
        let image = vec![0.0_f32; 100];
        let limit = estimate_saturation(&image, &vec![0.0; image.len()]);
        assert_eq!(limit, f64::INFINITY);
    }

    // The maximum is once in each of two rows, and above the background of the second.
    #[test]
    fn saturation_counts_the_maximum_in_every_row() {
        let image = [50.0_f32, 10.0, 20.0, 30.0, 10.0, 50.0];
        let levels = [50.0, 50.0, 0.0];
        let limit = super::estimate_saturation(&image, 2, |y, row| row.fill(levels[y]));
        assert_eq!(limit, 50.0 * 0.9);
    }
}
