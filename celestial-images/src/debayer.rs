use crate::core::errors::{ImageError, Result};
use crate::ser::types::ColorId;

#[cfg(feature = "parallel")]
use rayon::prelude::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BayerPattern {
    Rggb,
    Grbg,
    Gbrg,
    Bggr,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Cfa {
    Red,
    Green,
    Blue,
}

// A CFA sample position, with a green site split by the colour of its left
// and right neighbours.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Site {
    Red,
    Blue,
    GreenInRedRow,
    GreenInBlueRow,
}

impl BayerPattern {
    pub fn from_color_id(color_id: ColorId) -> Option<Self> {
        match color_id {
            ColorId::BayerRggb => Some(Self::Rggb),
            ColorId::BayerGrbg => Some(Self::Grbg),
            ColorId::BayerGbrg => Some(Self::Gbrg),
            ColorId::BayerBggr => Some(Self::Bggr),
            _ => None,
        }
    }

    // The pattern names the 2x2 tile in row-major order: (0,0), (1,0), (0,1), (1,1).
    fn colour_at(self, x: usize, y: usize) -> Cfa {
        use Cfa::{Blue, Green, Red};
        let tile = match self {
            Self::Rggb => [Red, Green, Green, Blue],
            Self::Grbg => [Green, Red, Blue, Green],
            Self::Gbrg => [Green, Blue, Red, Green],
            Self::Bggr => [Blue, Green, Green, Red],
        };
        tile[(y % 2) * 2 + x % 2]
    }

    // The sites at even and odd x on row y.
    fn row_sites(self, y: usize) -> [Site; 2] {
        let site = |x: usize| match self.colour_at(x, y) {
            Cfa::Red => Site::Red,
            Cfa::Blue => Site::Blue,
            Cfa::Green if self.colour_at(x + 1, y) == Cfa::Red => Site::GreenInRedRow,
            Cfa::Green => Site::GreenInBlueRow,
        };
        [site(0), site(1)]
    }
}

pub fn debayer_bilinear_u8(
    raw: &[u8],
    width: usize,
    height: usize,
    pattern: BayerPattern,
) -> Result<Vec<u8>> {
    debayer_bilinear(raw, width, height, pattern)
}

pub fn debayer_bilinear_u16(
    raw: &[u16],
    width: usize,
    height: usize,
    pattern: BayerPattern,
) -> Result<Vec<u16>> {
    debayer_bilinear(raw, width, height, pattern)
}

// The mean of two or four mosaic samples, rounded down for integer types.
// Integers are summed in a wider type, so the sums cannot overflow, and the
// mean of samples of one type always fits that type.
pub(crate) trait MosaicSample: Copy + Default + Send + Sync {
    fn mean2(a: Self, b: Self) -> Self;
    fn mean4(a: Self, b: Self, c: Self, d: Self) -> Self;
}

macro_rules! integer_mosaic_sample {
    ($($t:ty => $wide:ty),*) => {$(
        impl MosaicSample for $t {
            fn mean2(a: Self, b: Self) -> Self {
                (<$wide>::from(a) + <$wide>::from(b)).div_euclid(2) as $t
            }

            fn mean4(a: Self, b: Self, c: Self, d: Self) -> Self {
                let sum = <$wide>::from(a) + <$wide>::from(b) + <$wide>::from(c) + <$wide>::from(d);
                sum.div_euclid(4) as $t
            }
        }
    )*};
}

integer_mosaic_sample!(
    u8 => u32, i8 => i32, u16 => u32, i16 => i32,
    u32 => u64, i32 => i64, u64 => u128, i64 => i128
);

// f32 means are taken in f64, where the sum cannot overflow, and rounded once.
impl MosaicSample for f32 {
    fn mean2(a: Self, b: Self) -> Self {
        ((f64::from(a) + f64::from(b)) * 0.5) as f32
    }

    fn mean4(a: Self, b: Self, c: Self, d: Self) -> Self {
        ((f64::from(a) + f64::from(b) + f64::from(c) + f64::from(d)) * 0.25) as f32
    }
}

// Each term is scaled before the sum, which keeps means of values near
// f64::MAX finite.
impl MosaicSample for f64 {
    fn mean2(a: Self, b: Self) -> Self {
        a * 0.5 + b * 0.5
    }

    fn mean4(a: Self, b: Self, c: Self, d: Self) -> Self {
        a * 0.25 + b * 0.25 + c * 0.25 + d * 0.25
    }
}

struct Mosaic<'a, T> {
    raw: &'a [T],
    width: usize,
    height: usize,
    pattern: BayerPattern,
}

pub(crate) fn debayer_bilinear<T: MosaicSample>(
    raw: &[T],
    width: usize,
    height: usize,
    pattern: BayerPattern,
) -> Result<Vec<T>> {
    let row_len = checked_rgb_row_len(raw.len(), width, height)?;
    let mosaic = Mosaic {
        raw,
        width,
        height,
        pattern,
    };
    let mut rgb = vec![T::default(); raw.len() * 3];
    #[cfg(feature = "parallel")]
    let rows = rgb.par_chunks_mut(row_len).enumerate();
    #[cfg(not(feature = "parallel"))]
    let rows = rgb.chunks_mut(row_len).enumerate();
    rows.for_each(|(y, row)| mosaic.fill_row(y, row));
    Ok(rgb)
}

// Returns the length of one RGB output row after checking that the mosaic
// holds exactly width x height samples. Every colour needs a 2 x 2 tile.
fn checked_rgb_row_len(len: usize, width: usize, height: usize) -> Result<usize> {
    let invalid = |reason: &str| {
        ImageError::InvalidDimensions(format!("Bayer mosaic {width}x{height}: {reason}"))
    };
    if width < 2 || height < 2 {
        return Err(invalid("a Bayer mosaic needs at least 2 x 2 samples"));
    }
    let samples = width
        .checked_mul(height)
        .ok_or_else(|| invalid("sample count overflows usize"))?;
    if len != samples {
        return Err(invalid(&format!("expected {samples} samples, got {len}")));
    }
    samples
        .checked_mul(3)
        .map(|_| width * 3)
        .ok_or_else(|| invalid("RGB sample count overflows usize"))
}

// The neighbour before and after `i` on an axis of length `len` (at least 2).
// Outside the mosaic the neighbour is mirrored about the edge sample, so it
// lies two samples from the mirror image of itself and has the same filter
// colour as the sample it stands for.
fn neighbours(i: usize, len: usize) -> [usize; 3] {
    let before = if i == 0 { 1 } else { i - 1 };
    let after = if i + 1 == len { len - 2 } else { i + 1 };
    [before, i, after]
}

// The 3x3 neighbourhood of one sample: rows above, at and below it, and
// columns left of, at and right of it.
struct Neighbours<'a, T> {
    rows: [&'a [T]; 3],
    cols: [usize; 3],
}

impl<T: MosaicSample> Neighbours<'_, T> {
    fn at(&self, row: usize, col: usize) -> T {
        self.rows[row][self.cols[col]]
    }

    fn horizontal(&self) -> T {
        T::mean2(self.at(1, 0), self.at(1, 2))
    }

    fn vertical(&self) -> T {
        T::mean2(self.at(0, 1), self.at(2, 1))
    }

    fn cross(&self) -> T {
        T::mean4(self.at(1, 0), self.at(1, 2), self.at(0, 1), self.at(2, 1))
    }

    fn diagonal(&self) -> T {
        T::mean4(self.at(0, 0), self.at(0, 2), self.at(2, 0), self.at(2, 2))
    }

    // Each site computes only the means its missing colours need.
    fn interpolate(&self, site: Site) -> [T; 3] {
        let centre = self.at(1, 1);
        match site {
            Site::Red => [centre, self.cross(), self.diagonal()],
            Site::Blue => [self.diagonal(), self.cross(), centre],
            Site::GreenInRedRow => [self.horizontal(), centre, self.vertical()],
            Site::GreenInBlueRow => [self.vertical(), centre, self.horizontal()],
        }
    }
}

impl<T: MosaicSample> Mosaic<'_, T> {
    fn row(&self, y: usize) -> &[T] {
        &self.raw[y * self.width..(y + 1) * self.width]
    }

    fn fill_row(&self, y: usize, out: &mut [T]) {
        let rows = neighbours(y, self.height).map(|r| self.row(r));
        let sites = self.pattern.row_sites(y);
        for (x, pixel) in out.as_chunks_mut::<3>().0.iter_mut().enumerate() {
            let cols = neighbours(x, self.width);
            *pixel = Neighbours { rows, cols }.interpolate(sites[x % 2]);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PATTERNS: [BayerPattern; 4] = [
        BayerPattern::Rggb,
        BayerPattern::Bggr,
        BayerPattern::Grbg,
        BayerPattern::Gbrg,
    ];

    fn mosaic_u8(n: usize) -> Vec<u8> {
        (0..n).map(|i| ((i * 37 + 11) % 251) as u8).collect()
    }

    #[test]
    fn bayer_pattern_from_color_id() {
        assert_eq!(
            BayerPattern::from_color_id(ColorId::BayerRggb),
            Some(BayerPattern::Rggb)
        );
        assert_eq!(
            BayerPattern::from_color_id(ColorId::BayerGrbg),
            Some(BayerPattern::Grbg)
        );
        assert_eq!(
            BayerPattern::from_color_id(ColorId::BayerGbrg),
            Some(BayerPattern::Gbrg)
        );
        assert_eq!(
            BayerPattern::from_color_id(ColorId::BayerBggr),
            Some(BayerPattern::Bggr)
        );
        assert_eq!(BayerPattern::from_color_id(ColorId::Mono), None);
        assert_eq!(BayerPattern::from_color_id(ColorId::Rgb), None);
    }

    #[test]
    fn debayer_2x2_rggb() {
        let raw: Vec<u8> = vec![
            100, 50, // R, G
            60, 200, // G, B
        ];

        let rgb = debayer_bilinear_u8(&raw, 2, 2, BayerPattern::Rggb).unwrap();

        assert_eq!(rgb.len(), 12);
        // Index layout: [R0,G0,B0, R1,G1,B1, R2,G2,B2, R3,G3,B3] for pixels (0,0), (1,0), (0,1), (1,1)
        assert_eq!(rgb[0], 100); // R at (0,0) - original R
        assert_eq!(rgb[11], 200); // B at (1,1) - original B (index 3*3+2=11)
    }

    #[test]
    fn debayer_4x4_output_size() {
        let raw: Vec<u8> = vec![0u8; 16];
        let rgb = debayer_bilinear_u8(&raw, 4, 4, BayerPattern::Rggb).unwrap();
        assert_eq!(rgb.len(), 48); // 4*4*3
    }

    #[test]
    fn debayer_u16() {
        let raw: Vec<u16> = vec![1000, 500, 600, 2000];

        let rgb = debayer_bilinear_u16(&raw, 2, 2, BayerPattern::Rggb).unwrap();

        assert_eq!(rgb.len(), 12);
        assert_eq!(rgb[0], 1000); // R at (0,0)
        assert_eq!(rgb[11], 2000); // B at (1,1) - index 3*3+2=11
    }

    #[test]
    fn debayer_2x2_rggb_exact_output() {
        let rgb = debayer_bilinear_u8(&[0, 100, 100, 0], 2, 2, BayerPattern::Rggb).unwrap();
        assert_eq!(rgb, [0, 100, 0, 0, 100, 0, 0, 100, 0, 0, 100, 0]);
    }

    // Expected values come from convolving each masked colour plane with the
    // bilinear kernels, with mirrored borders (scipy.ndimage.convolve,
    // mode='mirror'), and rounding down. The one blue site of the RGGB tile
    // holds 159, so every pixel's blue is 159.
    #[test]
    fn debayer_3x3_every_pattern_exact_output() {
        let expected: [[u8; 27]; 4] = [
            [
                11, 85, 159, 48, 48, 159, 85, 122, 159, 122, 122, 159, 96, 96, 159, 70, 196, 159,
                233, 70, 159, 144, 19, 159, 56, 107, 159,
            ],
            [
                159, 85, 11, 159, 48, 48, 159, 122, 85, 159, 122, 122, 159, 96, 96, 159, 196, 70,
                159, 70, 233, 159, 19, 144, 159, 107, 56,
            ],
            [
                48, 11, 122, 48, 103, 159, 48, 85, 196, 33, 140, 122, 33, 159, 159, 33, 114, 196,
                19, 233, 122, 19, 151, 159, 19, 56, 196,
            ],
            [
                122, 11, 48, 159, 103, 48, 196, 85, 48, 122, 140, 33, 159, 159, 33, 196, 114, 33,
                122, 233, 19, 159, 151, 19, 196, 56, 19,
            ],
        ];
        for (pattern, want) in PATTERNS.into_iter().zip(expected) {
            let rgb = debayer_bilinear_u8(&mosaic_u8(9), 3, 3, pattern).unwrap();
            assert_eq!(rgb, want, "{pattern:?}");
        }
    }

    // A pixel at the edge takes a missing neighbour from the mirrored
    // position inside the frame, which holds the same filter colour. An evenly
    // lit target then gives the same colour at every pixel, edges included.
    #[test]
    fn flat_field_debayers_to_one_colour_at_every_pixel() {
        for (width, height) in [(4, 4), (5, 3), (2, 2), (7, 6)] {
            for pattern in PATTERNS {
                let raw: Vec<u16> = (0..width * height)
                    .map(|i| match pattern.colour_at(i % width, i / width) {
                        Cfa::Red => 600,
                        Cfa::Green => 1000,
                        Cfa::Blue => 400,
                    })
                    .collect();
                let rgb = debayer_bilinear_u16(&raw, width, height, pattern).unwrap();
                let pixels: Vec<&[u16; 3]> = rgb.as_chunks::<3>().0.iter().collect();
                assert_eq!(
                    pixels,
                    vec![&[600, 1000, 400]; width * height],
                    "{pattern:?} {width}x{height}"
                );
            }
        }
    }

    #[test]
    fn a_mosaic_narrower_than_one_tile_is_rejected() {
        for (width, height) in [(1, 3), (3, 1), (1, 1)] {
            let result = debayer_bilinear_u8(&mosaic_u8(3), width, height, BayerPattern::Rggb);
            assert!(
                matches!(&result, Err(ImageError::InvalidDimensions(m))
                    if m.ends_with("a Bayer mosaic needs at least 2 x 2 samples")),
                "{width}x{height}: {result:?}"
            );
        }
    }

    #[test]
    fn debayer_bggr_pattern() {
        let raw: Vec<u8> = vec![
            200, 60, // B, G
            50, 100, // G, R
        ];

        let rgb = debayer_bilinear_u8(&raw, 2, 2, BayerPattern::Bggr).unwrap();

        assert_eq!(rgb[2], 200); // B at (0,0) - original B
        assert_eq!(rgb[9], 100); // R at (1,1) - original R
    }

    #[test]
    fn debayer_u16_edge_rows_match_the_bilinear_reference() {
        let raw: Vec<u16> = (0..80).map(|i| ((i * 7919) % 65521) as u16).collect();
        let rgb = debayer_bilinear_u16(&raw, 20, 4, BayerPattern::Rggb).unwrap();
        assert_eq!(
            &rgb[0..12],
            &[0, 17628, 35257, 7919, 7919, 35257, 15838, 29507, 43176, 23757, 23757, 51095]
        );
        assert_eq!(
            &rgb[180..192],
            &[54676, 16493, 24412, 29834, 43503, 24412, 4993, 32331, 32331, 12912, 26581, 40250]
        );
    }

    #[test]
    fn debayer_short_buffer_is_rejected() {
        let result = debayer_bilinear_u8(&[1, 2, 3], 4, 4, BayerPattern::Rggb);
        assert!(matches!(result, Err(ImageError::InvalidDimensions(_))));
        let result = debayer_bilinear_u8(&[0; 17], 4, 4, BayerPattern::Rggb);
        assert!(matches!(result, Err(ImageError::InvalidDimensions(_))));
    }

    #[test]
    fn debayer_zero_width_is_rejected() {
        let result = debayer_bilinear_u16(&[], 0, 3, BayerPattern::Rggb);
        assert!(matches!(result, Err(ImageError::InvalidDimensions(_))));
        let result = debayer_bilinear_u16(&[], 3, 0, BayerPattern::Rggb);
        assert!(matches!(result, Err(ImageError::InvalidDimensions(_))));
    }

    #[test]
    fn debayer_overflowing_dimensions_are_rejected() {
        let result = debayer_bilinear_u8(&[0; 4], usize::MAX, 2, BayerPattern::Rggb);
        assert!(matches!(result, Err(ImageError::InvalidDimensions(_))));
    }

    #[test]
    fn colour_at_follows_the_pattern_name() {
        use Cfa::{Blue, Green, Red};
        let tile = |p: BayerPattern| {
            [
                p.colour_at(0, 0),
                p.colour_at(1, 0),
                p.colour_at(0, 1),
                p.colour_at(1, 1),
            ]
        };
        assert_eq!(tile(BayerPattern::Rggb), [Red, Green, Green, Blue]);
        assert_eq!(tile(BayerPattern::Grbg), [Green, Red, Blue, Green]);
        assert_eq!(tile(BayerPattern::Gbrg), [Green, Blue, Red, Green]);
        assert_eq!(tile(BayerPattern::Bggr), [Blue, Green, Green, Red]);
        assert_eq!(BayerPattern::Rggb.colour_at(3, 5), Blue);
    }

    #[test]
    fn row_sites_split_green_by_its_row() {
        use Site::{Blue, GreenInBlueRow, GreenInRedRow, Red};
        assert_eq!(BayerPattern::Rggb.row_sites(0), [Red, GreenInRedRow]);
        assert_eq!(BayerPattern::Rggb.row_sites(1), [GreenInBlueRow, Blue]);
        assert_eq!(BayerPattern::Grbg.row_sites(2), [GreenInRedRow, Red]);
        assert_eq!(BayerPattern::Gbrg.row_sites(3), [Red, GreenInRedRow]);
        assert_eq!(BayerPattern::Bggr.row_sites(0), [Blue, GreenInBlueRow]);
    }

    #[test]
    fn debayer_larger_image() {
        let raw: Vec<u8> = (0..64).collect();
        let rgb = debayer_bilinear_u8(&raw, 8, 8, BayerPattern::Rggb).unwrap();
        assert_eq!(rgb.len(), 192); // 8*8*3
    }
}
