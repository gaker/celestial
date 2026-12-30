// Separable Gaussian smoothing with clamped edges.

// The weights of a Gaussian blur along one axis, which add up to 1. It has an odd length.
pub(super) fn normalised_kernel(sigma: f64) -> Vec<f32> {
    let kernel = build_gaussian_kernel(sigma);
    let inv_wt = 1.0 / kernel.iter().sum::<f64>();
    kernel.iter().map(|&k| (k * inv_wt) as f32).collect()
}

// Blurs `row` along itself. `padded` has room for the row and half a kernel on each side.
pub(super) fn blur_row(row: &[f32], kernel: &[f32], padded: &mut [f32], out: &mut [f32]) {
    let (w, half) = (row.len(), kernel.len() / 2);
    padded[..half].fill(row[0]);
    padded[half..half + w].copy_from_slice(row);
    padded[half + w..].fill(row[w - 1]);
    weighted_sum(|tap| &padded[tap..tap + w], kernel, out);
}

// Writes the sum of the rows `row_at(tap)`, each times the weight of its tap, to `out`.
// Every pixel adds its taps in kernel order.
pub(super) fn weighted_sum<'a>(
    row_at: impl Fn(usize) -> &'a [f32],
    kernel: &[f32],
    out: &mut [f32],
) {
    // Several pixels at once, whose sums stay in registers.
    const BLOCK: usize = 32;
    let w = out.len();
    let rows: Vec<&[f32]> = (0..kernel.len()).map(|tap| &row_at(tap)[..w]).collect();
    let (blocks, rest) = out.as_chunks_mut::<BLOCK>();
    let start = blocks.len() * BLOCK;
    for (i, block) in blocks.iter_mut().enumerate() {
        let mut sums = [0.0_f32; BLOCK];
        for (row, &weight) in rows.iter().zip(kernel) {
            let values = &row[i * BLOCK..][..BLOCK];
            for (sum, &v) in sums.iter_mut().zip(values) {
                *sum += v * weight;
            }
        }
        *block = sums;
    }
    for (x, cell) in rest.iter_mut().enumerate() {
        *cell = rows
            .iter()
            .zip(kernel)
            .fold(0.0, |sum, (row, &weight)| sum + row[start + x] * weight);
    }
}

fn build_gaussian_kernel(sigma: f64) -> Vec<f64> {
    let radius = libm::ceil(3.0 * sigma) as usize;
    let size = 2 * radius + 1;
    let mut kernel = Vec::with_capacity(size);
    let inv_2sig2 = -1.0 / (2.0 * sigma * sigma);
    for i in 0..size {
        let d = i as f64 - radius as f64;
        kernel.push(libm::exp(d * d * inv_2sig2));
    }
    kernel
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaussian_kernel_is_symmetric() {
        let kernel = build_gaussian_kernel(3.0);
        let n = kernel.len();
        for i in 0..n / 2 {
            assert_eq!(kernel[i], kernel[n - 1 - i]);
        }
    }

    #[test]
    fn blur_row_adds_the_taps_of_each_pixel_in_order() {
        let kernel = normalised_kernel(1.5);
        let row: Vec<f32> = (0..53).map(|i| (i * 37 % 101) as f32 * 0.7).collect();
        let half = kernel.len() / 2;
        let mut out = vec![0.0; row.len()];
        blur_row(
            &row,
            &kernel,
            &mut vec![0.0; row.len() + 2 * half],
            &mut out,
        );
        let direct: Vec<f32> = (0..row.len())
            .map(|x| {
                (0..kernel.len()).fold(0.0, |sum, tap| {
                    let from = (x + tap).saturating_sub(half).min(row.len() - 1);
                    sum + row[from] * kernel[tap]
                })
            })
            .collect();
        assert_eq!(out, direct);
    }
}
