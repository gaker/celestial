use super::image::fits_scaling::stored_keywords;
use crate::core::types::BitPix;
use crate::fits::data::array::DataArray;
use crate::fits::data::scaling::{I8_OFFSET, U16_OFFSET, U32_OFFSET, U64_OFFSET};
use crate::fits::errors::{FitsError, Result};
use crate::fits::header::keywords::Keyword;
use std::borrow::Cow;

// Callers can name `FitsPixel` in bounds but cannot implement it: the
// DataArray types are sealed, and the offset types are listed here.
mod sealed {
    use crate::core::types::{BitPix, ByteOrder};
    use crate::fits::data::array::DataArray;
    use crate::xisf::errors::{Result, XisfError};
    use crate::xisf::writer::data_type::XisfDataType;
    use crate::xisf::writer::XisfWriter;
    use std::io::Cursor;

    pub trait Sealed {}

    impl<T: crate::fits::data::array::DataArray> Sealed for T {}
    impl Sealed for i8 {}
    impl Sealed for u16 {}
    impl Sealed for u32 {}
    impl Sealed for u64 {}

    // Adds an image of these samples to an XISF file, so an image
    // extension can be written to XISF as well as FITS.
    pub trait XisfImage: Sized {
        fn add_xisf_image(
            data: &[Self],
            writer: &mut XisfWriter<Cursor<Vec<u8>>>,
            shape: (usize, usize, usize),
        ) -> Result<()>;
    }

    // XISF 1.0 section 11.5.1, Table 11, has no signed integer sample
    // format.
    fn no_sample_format(name: &str) -> XisfError {
        XisfError::UnsupportedFormat(format!("XISF has no sample format for {name} pixels"))
    }

    // A DataArray type is known by its BITPIX, and its little-endian bytes
    // are the XISF samples.
    impl<T: DataArray> XisfImage for T {
        fn add_xisf_image(
            data: &[Self],
            writer: &mut XisfWriter<Cursor<Vec<u8>>>,
            (width, height, channels): (usize, usize, usize),
        ) -> Result<()> {
            let bytes = T::to_bytes(data, ByteOrder::LittleEndian)
                .map_err(|e| XisfError::InvalidFormat(e.to_string()))?;
            match T::BITPIX {
                BitPix::U8 => writer.add_image(&bytes, width, height, channels),
                BitPix::F32 => writer.add_image(
                    &<f32 as XisfDataType>::from_le_bytes(&bytes),
                    width,
                    height,
                    channels,
                ),
                BitPix::F64 => writer.add_image(
                    &<f64 as XisfDataType>::from_le_bytes(&bytes),
                    width,
                    height,
                    channels,
                ),
                BitPix::I16 | BitPix::I32 | BitPix::I64 => {
                    Err(no_sample_format(std::any::type_name::<T>()))
                }
            }
        }
    }

    impl XisfImage for i8 {
        fn add_xisf_image(
            _: &[Self],
            _: &mut XisfWriter<Cursor<Vec<u8>>>,
            _: (usize, usize, usize),
        ) -> Result<()> {
            Err(no_sample_format("i8"))
        }
    }

    macro_rules! unsigned_xisf_samples {
        ($($t:ty),*) => {$(
            impl XisfImage for $t {
                fn add_xisf_image(
                    data: &[Self],
                    writer: &mut XisfWriter<Cursor<Vec<u8>>>,
                    (width, height, channels): (usize, usize, usize),
                ) -> Result<()> {
                    writer.add_image(data, width, height, channels)
                }
            }
        )*};
    }

    unsigned_xisf_samples!(u16, u32, u64);
}

// A sample type a FITS file can hold. FITS 4.0 Table 11 stores i8, u16, u32
// and u64 as the signed or unsigned type of the same width, shifted by
// `BZERO`; the other types are stored as they are.
pub trait FitsPixel: sealed::Sealed + sealed::XisfImage + Sized {
    type Stored: DataArray + Clone;
    // The Table 11 BZERO, or None for a type stored as it is.
    const OFFSET: Option<i128>;

    fn stored(data: &[Self]) -> Cow<'_, [Self::Stored]>;

    fn name() -> &'static str {
        std::any::type_name::<Self>()
    }

    fn stored_bitpix() -> BitPix {
        Self::Stored::BITPIX
    }
}

// Every DataArray type is stored as it is.
impl<T: DataArray + Clone> FitsPixel for T {
    type Stored = T;
    const OFFSET: Option<i128> = None;

    fn stored(data: &[Self]) -> Cow<'_, [Self::Stored]> {
        Cow::Borrowed(data)
    }
}

// Flipping the top bit adds the offset modulo 2^n.
macro_rules! stored_with_offset {
    ($($t:ty => $stored:ty, $offset:expr, $flip:expr);*) => {$(
        impl FitsPixel for $t {
            type Stored = $stored;
            const OFFSET: Option<i128> = Some($offset);

            fn stored(data: &[Self]) -> Cow<'_, [Self::Stored]> {
                Cow::Owned(data.iter().map(|&v| (v ^ $flip) as $stored).collect())
            }
        }
    )*};
}

stored_with_offset!(
    i8 => u8, I8_OFFSET, i8::MIN;
    u16 => i16, U16_OFFSET, 1 << 15;
    u32 => i32, U32_OFFSET, 1 << 31;
    u64 => i64, U64_OFFSET, 1 << 63
);

// The cards written over `T` pixels: `keywords` plus the Table 11 BZERO
// and BSCALE for an offset type. A scaling card from the caller would
// describe the stored values a second time, so an offset type refuses one.
pub(super) fn stored_fits_keywords<T: FitsPixel>(keywords: Vec<Keyword>) -> Result<Vec<Keyword>> {
    let Some(offset) = T::OFFSET else {
        return Ok(keywords);
    };
    let scaling =
        |k: &Keyword| k.name.eq_ignore_ascii_case("BZERO") || k.name.eq_ignore_ascii_case("BSCALE");
    if keywords.iter().any(scaling) {
        return Err(FitsError::InvalidFormat(format!(
            "{} pixels are written with BZERO = {offset} and BSCALE = 1; \
             remove the BZERO and BSCALE keywords",
            T::name()
        )));
    }
    Ok(stored_keywords(&keywords, Some(offset), T::stored_bitpix()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn offset_types_store_the_shifted_values() {
        assert_eq!(*i8::stored(&[-128, -1, 0, 127]), [0u8, 127, 128, 255]);
        assert_eq!(*u16::stored(&[0, 32768, 65535]), [-32768i16, 0, 32767]);
        assert_eq!(
            *u32::stored(&[0, 1 << 31, u32::MAX]),
            [i32::MIN, 0, i32::MAX]
        );
        assert_eq!(
            *u64::stored(&[0, 1 << 63, u64::MAX]),
            [i64::MIN, 0, i64::MAX]
        );
        assert_eq!(u16::stored_bitpix(), BitPix::I16);
        assert_eq!(i8::stored_bitpix(), BitPix::U8);
    }

    #[test]
    fn other_types_are_borrowed_unchanged() {
        assert!(matches!(f32::stored(&[1.5]), Cow::Borrowed([1.5])));
        assert_eq!(f64::OFFSET, None);
    }
}
