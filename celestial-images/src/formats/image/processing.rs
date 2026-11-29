use super::Image;
use crate::core::errors::{ImageError, Result};
use crate::core::sample_order::{to_interleaved, to_planar};
use crate::debayer::{debayer_bilinear, BayerPattern};
use crate::formats::pixel_data::normalize::UnitRescale;
use crate::formats::pixel_data::{map_samples, with_samples, PixelData, Sample};

impl Image {
    // Only a three-axis image with three planes is RGB. Images with more axes
    // keep their planes in stored order.
    pub(super) fn has_rgb_planes(&self) -> bool {
        self.dimensions.len() == 3 && self.channels() == 3
    }

    pub fn interleaved_to_planar(&mut self) {
        if !self.has_rgb_planes() {
            return;
        }
        with_samples!(&mut self.pixels, data => *data = to_planar(data, 3));
    }

    pub fn planar_to_interleaved(&mut self) {
        if !self.has_rgb_planes() {
            return;
        }
        with_samples!(&mut self.pixels, data => *data = to_interleaved(data, 3));
    }

    // F32 and F64 keep their type. Integer variants become F64, because the
    // scaled values lie in [0, 1] and an integer type would round them to 0 or 1.
    pub fn normalize(&mut self) {
        self.blank_to_nan();
        let rescale = with_samples!(&self.pixels, data => UnitRescale::of_data(data));
        let scale = |v: f64| rescale.apply(v);
        match &mut self.pixels {
            PixelData::F32(data) => {
                for v in data.iter_mut() {
                    *v = scale(*v as f64) as f32;
                }
            }
            PixelData::F64(data) => {
                for v in data.iter_mut() {
                    *v = scale(*v);
                }
            }
            other => {
                let scaled =
                    with_samples!(other, data => data.iter().map(|v| scale(v.to_f64())).collect());
                self.pixels = PixelData::F64(scaled);
            }
        }
    }

    pub fn normalize_to_f32(&mut self) {
        self.blank_to_nan();
        let rescale = with_samples!(&self.pixels, data => UnitRescale::of_data(data));
        let normalized: Vec<f32> = with_samples!(&self.pixels, data => data
            .iter()
            .map(|v| rescale.apply(v.to_f64()) as f32)
            .collect());
        self.pixels = PixelData::F32(normalized);
    }

    // A BLANK pixel has no measured value, and a float array marks that with
    // NaN. The card is dropped because a float array has no use for BLANK.
    fn blank_to_nan(&mut self) {
        let Some(flags) = self.blank_flags() else {
            return;
        };
        let masked = with_samples!(&self.pixels, data => data
            .iter()
            .zip(&flags)
            .map(|(v, &blank)| if blank { f64::NAN } else { v.to_f64() })
            .collect());
        self.pixels = PixelData::F64(masked);
        self.remove_keyword("BLANK");
    }

    // One flag per sample, set where an integer sample equals BLANK. None
    // when the image has no BLANK card or holds float samples.
    pub(crate) fn blank_flags(&self) -> Option<Vec<bool>> {
        let blank = i128::from(self.get_last("BLANK").as_i64()?);
        with_samples!(&self.pixels, data => equals_blank(data, blank))
    }

    // Replaces a mono Bayer mosaic of any sample type with interleaved RGB of
    // the same type. The Bayer keywords describe the mosaic, so they are
    // removed. An image of more than one channel, or with axes other than
    // [width, height] or [width, height, 1], is refused.
    pub fn debayer(&mut self, pattern: BayerPattern) -> Result<()> {
        let mono = match self.dimensions.as_slice() {
            [_, _] => true,
            [_, _, planes] => *planes == 1,
            _ => false,
        };
        if !mono {
            return Err(ImageError::InvalidDimensions(format!(
                "debayer needs a mono image of two axes, got dimensions {:?}",
                self.dimensions
            )));
        }
        let (width, height) = (self.width(), self.height());
        self.pixels =
            map_samples!(&self.pixels, data => debayer_bilinear(data, width, height, pattern)?);
        self.dimensions = vec![width, height, 3];
        for name in BAYER_KEYWORDS {
            self.remove_keyword(name);
        }
        Ok(())
    }
}

// The cards capture programs write to describe a colour filter mosaic.
const BAYER_KEYWORDS: [&str; 3] = ["BAYERPAT", "XBAYROFF", "YBAYROFF"];

// The comparison runs in i128 so that 64-bit values above 2^53 match exactly.
// Float types have no integer form, so they return None before any sample
// is read, even when `data` is empty.
fn equals_blank<T: Sample>(data: &[T], blank: i128) -> Option<Vec<bool>> {
    T::default().to_i128()?;
    Some(data.iter().map(|v| v.to_i128() == Some(blank)).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fits::header::keywords::Keyword;

    fn rgb_interleaved_u8() -> Image {
        // Two pixels, RGB values (1,2,3) and (4,5,6) — 2x1 RGB.
        Image::new(PixelData::U8(vec![1, 2, 3, 4, 5, 6]), vec![2usize, 1, 3])
    }

    fn rgb_planar_u8() -> Image {
        // Two pixels in planar: R=[1,4], G=[2,5], B=[3,6]
        Image::new(PixelData::U8(vec![1, 4, 2, 5, 3, 6]), vec![2usize, 1, 3])
    }

    #[test]
    fn interleaved_to_planar_rearranges_channels() {
        let mut img = rgb_interleaved_u8();
        img.interleaved_to_planar();
        assert_eq!(img.pixels.as_u8().unwrap(), &vec![1u8, 4, 2, 5, 3, 6]);
    }

    #[test]
    fn planar_to_interleaved_rearranges_channels() {
        let mut img = rgb_planar_u8();
        img.planar_to_interleaved();
        assert_eq!(img.pixels.as_u8().unwrap(), &vec![1u8, 2, 3, 4, 5, 6]);
    }

    #[test]
    fn interleaved_planar_roundtrip() {
        let original = rgb_interleaved_u8();
        let mut img = original.clone();
        img.interleaved_to_planar();
        img.planar_to_interleaved();
        assert_eq!(
            img.pixels.as_u8().unwrap(),
            original.pixels.as_u8().unwrap()
        );
    }

    #[test]
    fn interleaved_to_planar_skips_non_rgb() {
        let mut mono = Image::new(PixelData::U8(vec![1, 2, 3, 4]), vec![2usize, 2]);
        let before = mono.pixels.as_u8().unwrap().clone();
        mono.interleaved_to_planar();
        assert_eq!(mono.pixels.as_u8().unwrap(), &before);
    }

    #[test]
    fn planar_to_interleaved_skips_non_rgb() {
        let mut mono = Image::new(PixelData::U8(vec![1, 2, 3, 4]), vec![2usize, 2]);
        let before = mono.pixels.as_u8().unwrap().clone();
        mono.planar_to_interleaved();
        assert_eq!(mono.pixels.as_u8().unwrap(), &before);
    }

    #[test]
    fn interleaved_to_planar_handles_all_variants() {
        let shapes = vec![2usize, 1, 3];
        for pd in [
            PixelData::U8(vec![1, 2, 3, 4, 5, 6]),
            PixelData::I8(vec![1, 2, 3, 4, 5, 6]),
            PixelData::U16(vec![1, 2, 3, 4, 5, 6]),
            PixelData::I16(vec![1, 2, 3, 4, 5, 6]),
            PixelData::U32(vec![1, 2, 3, 4, 5, 6]),
            PixelData::I32(vec![1, 2, 3, 4, 5, 6]),
            PixelData::U64(vec![1, 2, 3, 4, 5, 6]),
            PixelData::I64(vec![1, 2, 3, 4, 5, 6]),
            PixelData::F32(vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0]),
            PixelData::F64(vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0]),
        ] {
            let mut img = Image::new(pd, shapes.clone());
            img.interleaved_to_planar();
            img.planar_to_interleaved();
            // After roundtrip the data should be unchanged.
            match &img.pixels {
                PixelData::U8(v) => assert_eq!(v, &vec![1u8, 2, 3, 4, 5, 6]),
                PixelData::I8(v) => assert_eq!(v, &vec![1i8, 2, 3, 4, 5, 6]),
                PixelData::U16(v) => assert_eq!(v, &vec![1u16, 2, 3, 4, 5, 6]),
                PixelData::I16(v) => assert_eq!(v, &vec![1i16, 2, 3, 4, 5, 6]),
                PixelData::U32(v) => assert_eq!(v, &vec![1u32, 2, 3, 4, 5, 6]),
                PixelData::U64(v) => assert_eq!(v, &vec![1u64, 2, 3, 4, 5, 6]),
                PixelData::I64(v) => assert_eq!(v, &vec![1i64, 2, 3, 4, 5, 6]),
                PixelData::I32(v) => assert_eq!(v, &vec![1i32, 2, 3, 4, 5, 6]),
                PixelData::F32(v) => assert_eq!(v, &vec![1.0f32, 2.0, 3.0, 4.0, 5.0, 6.0]),
                PixelData::F64(v) => assert_eq!(v, &vec![1.0f64, 2.0, 3.0, 4.0, 5.0, 6.0]),
            }
        }
    }

    #[test]
    fn normalize_scales_u8_to_full_range() {
        let mut img = Image::new(PixelData::U8(vec![50, 100, 150, 200]), vec![2usize, 2]);
        img.normalize();
        assert_eq!(
            img.pixels.as_f64(),
            Some(&vec![0.0, 50.0 / 150.0, 100.0 / 150.0, 1.0])
        );
    }

    #[test]
    fn normalize_converts_integer_data_to_f64() {
        let mut img = Image::new(PixelData::U16(vec![0, 1000, 30000, 65535]), vec![4usize]);
        img.normalize();
        assert_eq!(
            img.pixels.as_f64(),
            Some(&vec![0.0, 1000.0 / 65535.0, 30000.0 / 65535.0, 1.0])
        );
    }

    fn with_blank(pixels: PixelData, blank: i64) -> Image {
        let mut img = Image::new(pixels, vec![4usize]);
        img.set_keyword(crate::fits::header::keywords::Keyword::integer(
            "BLANK", blank,
        ));
        img
    }

    #[test]
    fn blank_flags_use_the_last_blank_card() {
        let mut img = with_blank(PixelData::I16(vec![5, 6, 7, 8]), 5);
        img.keywords
            .push(crate::fits::header::keywords::Keyword::integer("BLANK", 6));
        assert_eq!(img.blank_flags(), Some(vec![false, true, false, false]));
    }

    #[test]
    fn normalize_turns_blank_pixels_into_nan() {
        let mut img = with_blank(PixelData::I16(vec![0, i16::MIN, 100, 50]), -32768);
        img.normalize();
        let bits: Vec<u64> = img
            .pixels
            .as_f64()
            .unwrap()
            .iter()
            .map(|v| v.to_bits())
            .collect();
        assert_eq!(bits, [0.0, f64::NAN, 1.0, 0.5].map(f64::to_bits));
        assert!(img.get_keyword("BLANK").is_none());
    }

    #[test]
    fn normalize_to_f32_turns_blank_pixels_into_nan() {
        let mut img = with_blank(PixelData::U16(vec![0, 7, 100, 50]), 7);
        img.normalize_to_f32();
        let bits: Vec<u32> = img
            .pixels
            .as_f32()
            .unwrap()
            .iter()
            .map(|v| v.to_bits())
            .collect();
        assert_eq!(bits, [0.0, f32::NAN, 1.0, 0.5].map(f32::to_bits));
        assert!(img.get_keyword("BLANK").is_none());
    }

    #[test]
    fn normalize_scales_f32_into_unit_range() {
        let mut img = Image::new(
            PixelData::F32(vec![10.0, 20.0, 30.0, 40.0]),
            vec![2usize, 2],
        );
        img.normalize();
        // min = 10 and range = 30, so the quotients are 0, 1/3, 2/3 and 1,
        // each rounded to f64 and then to f32. 1/3 is 1.0101...b x 2^-2 and
        // 2/3 is the same mantissa x 2^-1. The bits after the 23rd are
        // 1010..., so both roundings go up to mantissa 0x2AAAAB: 0x3EAAAAAB
        // and 0x3F2AAAAB. The f64 rounding is far from the f32 halfway
        // point, so it does not change the f32 result.
        let third = f32::from_bits(0x3EAA_AAAB);
        let two_thirds = f32::from_bits(0x3F2A_AAAB);
        assert_eq!(
            img.pixels.as_f32().unwrap(),
            &vec![0.0, third, two_thirds, 1.0]
        );
    }

    #[test]
    fn normalize_to_f32_replaces_variant() {
        let mut img = Image::new(
            PixelData::U16(vec![0, 32768, 65535, 16384]),
            vec![2usize, 2],
        );
        img.normalize_to_f32();
        assert!(matches!(img.pixels, PixelData::F32(_)));
        // min = 0 and range = 65535 = 2^16 - 1. 2^15 / (2^16 - 1) is
        // 2^-1 * (1 + 2^-16 + 2^-32 + ...), so its mantissa has ones at bits
        // 16, 32, 48 and so on. Rounding to f64 (52 bits) and then to f32
        // (23 bits) both drop bits 32 and up, which are less than half a
        // unit, leaving 0.5 + 2^-17. 2^14 / (2^16 - 1) gives 0.25 + 2^-18
        // the same way.
        let expected = vec![0.0f32, 0.5 + 1.0 / 131072.0, 1.0, 0.25 + 1.0 / 262144.0];
        assert_eq!(img.pixels.as_f32().unwrap(), &expected);
    }

    // Infinities do not set the range, as in `to_f64_normalized`, and stay
    // infinite.
    #[test]
    fn normalize_ignores_infinities_for_its_range() {
        let data = vec![1.0f32, 2.0, f32::INFINITY, 3.0, f32::NEG_INFINITY];
        let expected = [0.0f32, 0.5, f32::INFINITY, 1.0, f32::NEG_INFINITY];
        let mut img = Image::new(PixelData::F32(data.clone()), vec![5usize]);
        img.normalize();
        assert_eq!(img.pixels.as_f32().unwrap(), &expected);
        let mut img = Image::new(
            PixelData::F64(data.iter().map(|&v| v.into()).collect()),
            vec![5usize],
        );
        img.normalize_to_f32();
        assert_eq!(img.pixels.as_f32().unwrap(), &expected);
    }

    // max - min overflows for these values, so the range is taken in halves.
    #[test]
    fn normalize_spans_the_whole_f64_range() {
        let mut img = Image::new(PixelData::F64(vec![-f64::MAX, 0.0, f64::MAX]), vec![3usize]);
        img.normalize();
        assert_eq!(img.pixels.as_f64().unwrap(), &vec![0.0, 0.5, 1.0]);
    }

    #[test]
    fn normalize_handles_constant_image_without_division_by_zero() {
        let mut img = Image::new(PixelData::U8(vec![7; 4]), vec![2usize, 2]);
        img.normalize();
        // All values equal, so min == max; division-by-zero is guarded by MIN_POSITIVE.
        assert_eq!(img.pixels.as_f64(), Some(&vec![0.0; 4]));
    }

    #[test]
    fn normalize_covers_every_variant() {
        for pd in [
            PixelData::U8(vec![0, 255]),
            PixelData::I8(vec![-128, 127]),
            PixelData::U16(vec![0, 65535]),
            PixelData::I16(vec![-100, 100]),
            PixelData::U32(vec![0, u32::MAX]),
            PixelData::U64(vec![0, u64::MAX]),
            PixelData::I64(vec![i64::MIN, i64::MAX]),
            PixelData::I32(vec![-1000, 1000]),
            PixelData::F32(vec![1.0, 10.0]),
            PixelData::F64(vec![-5.0, 5.0]),
        ] {
            let mut img = Image::new(pd, vec![2usize]);
            img.normalize();
        }
    }

    #[test]
    fn normalize_to_f32_covers_every_variant() {
        for pd in [
            PixelData::U8(vec![0, 255]),
            PixelData::I8(vec![-128, 127]),
            PixelData::U16(vec![0, 65535]),
            PixelData::I16(vec![-100, 100]),
            PixelData::U32(vec![0, u32::MAX]),
            PixelData::U64(vec![0, u64::MAX]),
            PixelData::I64(vec![i64::MIN, i64::MAX]),
            PixelData::I32(vec![-1000, 1000]),
            PixelData::F32(vec![1.0, 10.0]),
            PixelData::F64(vec![-5.0, 5.0]),
        ] {
            let mut img = Image::new(pd, vec![2usize]);
            img.normalize_to_f32();
            assert!(matches!(img.pixels, PixelData::F32(_)));
        }
    }

    #[test]
    fn debayer_refuses_an_image_that_is_not_a_mono_mosaic() {
        for dimensions in [vec![2usize, 2, 3], vec![2, 2, 1, 2], vec![4]] {
            let len = dimensions.iter().product();
            let mut img = Image::new(PixelData::U8(vec![0; len]), dimensions.clone());
            let result = img.debayer(BayerPattern::Rggb);
            assert!(
                matches!(&result, Err(ImageError::InvalidDimensions(m))
                    if m.starts_with("debayer needs a mono image of two axes")),
                "{dimensions:?}: {result:?}"
            );
            assert_eq!(img.dimensions, dimensions);
        }
    }

    // A [width, height, 1] image is mono too.
    #[test]
    fn debayer_takes_a_single_plane_cube() {
        let mut img = Image::new(PixelData::U8(vec![0; 16]), vec![4usize, 4, 1]);
        img.debayer(BayerPattern::Rggb).unwrap();
        assert_eq!(img.dimensions, vec![4usize, 4, 3]);
    }

    #[test]
    fn debayer_expands_u8_mono_to_rgb() {
        let mut img = Image::new(PixelData::U8(vec![0; 16]), vec![4usize, 4]);
        img.debayer(BayerPattern::Rggb).unwrap();
        assert_eq!(img.channels(), 3);
        assert_eq!(img.dimensions, vec![4usize, 4, 3]);
        assert_eq!(img.pixels.as_u8().unwrap().len(), 4 * 4 * 3);
    }

    #[test]
    fn debayer_expands_u16_mono_to_rgb() {
        let mut img = Image::new(PixelData::U16(vec![0; 16]), vec![4usize, 4]);
        img.debayer(BayerPattern::Rggb).unwrap();
        assert_eq!(img.channels(), 3);
        assert_eq!(img.pixels.as_u16().unwrap().len(), 4 * 4 * 3);
    }

    #[test]
    fn debayer_rejects_pixels_that_do_not_fill_the_dimensions() {
        let mut img = Image::new(PixelData::U16(vec![0; 15]), vec![4usize, 4]);
        let result = img.debayer(BayerPattern::Rggb);
        assert!(matches!(
            result,
            Err(crate::core::errors::ImageError::InvalidDimensions(_))
        ));
        assert_eq!(img.dimensions, vec![4usize, 4]);
    }

    // Flat-field mosaic samples: red sites 0.6, green 1.0, blue 0.4.
    fn flat_rggb<T>(width: usize, height: usize, value: impl Fn(f64) -> T) -> Vec<T> {
        (0..width * height)
            .map(|i| match ((i % width) % 2, (i / width) % 2) {
                (0, 0) => value(0.6),
                (1, 1) => value(0.4),
                _ => value(1.0),
            })
            .collect()
    }

    #[test]
    fn debayer_interpolates_float_mosaics() {
        let mut img = Image::new(PixelData::F32(flat_rggb(4, 3, |v| v as f32)), [4, 3]);
        img.debayer(BayerPattern::Rggb).unwrap();
        assert_eq!(img.dimensions, vec![4usize, 3, 3]);
        assert_eq!(img.pixels.as_f32().unwrap(), &[0.6f32, 1.0, 0.4].repeat(12));

        let mut img = Image::new(PixelData::F64(flat_rggb(3, 4, |v| v)), [3, 4]);
        img.debayer(BayerPattern::Rggb).unwrap();
        assert_eq!(img.pixels.as_f64().unwrap(), &[0.6, 1.0, 0.4].repeat(12));
    }

    #[test]
    fn debayer_interpolates_every_integer_type() {
        let scaled = |v: f64| (v * 1000.0) as i64;
        let want: Vec<i64> = [600, 1000, 400].repeat(16);
        let cases = [
            PixelData::I8(flat_rggb(4, 4, |v| (v * 100.0) as i8)),
            PixelData::I16(flat_rggb(4, 4, |v| scaled(v) as i16)),
            PixelData::U32(flat_rggb(4, 4, |v| scaled(v) as u32)),
            PixelData::I32(flat_rggb(4, 4, |v| scaled(v) as i32)),
            PixelData::U64(flat_rggb(4, 4, |v| scaled(v) as u64)),
            PixelData::I64(flat_rggb(4, 4, scaled)),
        ];
        for pixels in cases {
            let mut img = Image::new(pixels, [4, 4]);
            img.debayer(BayerPattern::Rggb).unwrap();
            let values = with_samples!(&img.pixels, data => data
                .iter()
                .map(|v| v.to_i128().unwrap() as i64)
                .collect::<Vec<i64>>());
            let expected: Vec<i64> = match img.pixels {
                PixelData::I8(_) => want.iter().map(|v| v / 10).collect(),
                _ => want.clone(),
            };
            assert_eq!(values, expected);
        }
    }

    // Signed means round down, toward negative infinity, as unsigned ones do.
    #[test]
    fn debayer_rounds_signed_means_down() {
        let mut img = Image::new(PixelData::I16(vec![0, -3, -4, 0]), [2, 2]);
        img.debayer(BayerPattern::Rggb).unwrap();
        // The red site's green is the mean of -3, -4, -3 and -4.
        assert_eq!(img.pixels.as_i16().unwrap()[1], -4);
    }

    #[test]
    fn debayer_removes_the_bayer_keywords() {
        let mut img = Image::new(PixelData::U16(vec![0; 16]), [4, 4]);
        img.set_keyword(Keyword::string("BAYERPAT", "RGGB"));
        img.set_keyword(Keyword::integer("XBAYROFF", 0));
        img.set_keyword(Keyword::integer("YBAYROFF", 0));
        img.set_keyword(Keyword::string("ROWORDER", "TOP-DOWN"));
        img.debayer(BayerPattern::Rggb).unwrap();
        let names: Vec<&str> = img.keywords.iter().map(|k| k.name.as_str()).collect();
        assert_eq!(names, ["ROWORDER"]);
    }

    #[test]
    fn a_stacked_float_mosaic_debayers() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/test_data/cygnus.fit");
        let mut img = Image::open(path).unwrap();
        assert_eq!(img.get("BAYERPAT").as_str(), Some("RGGB"));
        img.debayer(BayerPattern::Rggb).unwrap();
        assert_eq!(img.dimensions, vec![512usize, 512, 3]);
        assert_eq!(img.pixels.as_f32().map(Vec::len), Some(512 * 512 * 3));
        assert!(!img.get("BAYERPAT").exists());
    }
}
