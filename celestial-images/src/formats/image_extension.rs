use super::fits_pixel::{stored_fits_keywords, FitsPixel};
use super::image::xisf::describing_keywords;
use crate::core::shape::plane_shape_with_axes;
use crate::fits::errors::Result;
use crate::fits::header::keywords::{set_keyword, Keyword};
use crate::fits::io::writer::image_extension_bytes;
use crate::xisf::errors::XisfError;
use crate::xisf::writer::XisfWriter;
use std::io::Cursor;

// An IMAGE extension (FITS 4.0 §7.1) that `AstroImage::write_fits` writes
// after the primary HDU. Pixels are stored like the primary image's: i8,
// u16, u32 and u64 get the Table 11 BZERO, the other types are stored as
// they are. `AstroImage::write_xisf` writes it as a later Image element,
// which XISF allows only for unsigned and float samples.
pub struct ImageExtension<'a> {
    pixels: Box<dyn ExtensionPixels + 'a>,
    dimensions: Vec<usize>,
    keywords: Vec<Keyword>,
}

impl<'a> ImageExtension<'a> {
    pub fn new<T: FitsPixel>(data: &'a [T], dimensions: impl Into<Vec<usize>>) -> Self {
        Self {
            pixels: Box::new(data),
            dimensions: dimensions.into(),
            keywords: Vec::new(),
        }
    }

    // Sets EXTNAME, the name readers use to find the extension. In XISF the
    // name is also the Image id, which must be an XISF identifier.
    pub fn name(self, extname: &str) -> Self {
        self.keyword(Keyword::string("EXTNAME", extname).with_comment("extension name"))
    }

    // Replaces every card of the same name with one card, except commentary
    // keywords, which are appended.
    pub fn keyword(mut self, kw: Keyword) -> Self {
        set_keyword(&mut self.keywords, kw);
        self
    }

    pub fn keywords(self, keywords: impl IntoIterator<Item = Keyword>) -> Self {
        keywords.into_iter().fold(self, Self::keyword)
    }

    pub(super) fn hdu_bytes(&self) -> Result<Vec<u8>> {
        self.pixels.hdu_bytes(&self.dimensions, &self.keywords)
    }

    // Adds the extension as image `index` of `writer`, with its keywords as
    // FITSKeyword children and EXTNAME as the id.
    pub(super) fn add_to_xisf(
        &self,
        writer: &mut XisfWriter<Cursor<Vec<u8>>>,
        index: usize,
    ) -> crate::xisf::errors::Result<()> {
        let shape = plane_shape_with_axes(&self.dimensions, XisfError::InvalidGeometry)?;
        self.pixels.add_xisf_image(writer, shape)?;
        for keyword in describing_keywords(&self.keywords) {
            writer.add_image_keyword(index, keyword)?;
        }
        let extname = self.keywords.iter().rev().find(|k| k.name == "EXTNAME");
        if let Some(name) = extname.and_then(|k| k.value.as_ref()?.as_string()) {
            writer.set_image_id(index, name.trim_end())?;
        }
        Ok(())
    }
}

// Lets one file hold extensions of different pixel types.
trait ExtensionPixels {
    fn hdu_bytes(&self, dimensions: &[usize], keywords: &[Keyword]) -> Result<Vec<u8>>;

    fn add_xisf_image(
        &self,
        writer: &mut XisfWriter<Cursor<Vec<u8>>>,
        shape: (usize, usize, usize),
    ) -> crate::xisf::errors::Result<()>;
}

impl<T: FitsPixel> ExtensionPixels for &[T] {
    fn hdu_bytes(&self, dimensions: &[usize], keywords: &[Keyword]) -> Result<Vec<u8>> {
        let keywords = stored_fits_keywords::<T>(keywords.to_vec())?;
        image_extension_bytes(&T::stored(self), dimensions, &keywords)
    }

    fn add_xisf_image(
        &self,
        writer: &mut XisfWriter<Cursor<Vec<u8>>>,
        shape: (usize, usize, usize),
    ) -> crate::xisf::errors::Result<()> {
        T::add_xisf_image(self, writer, shape)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fits::compression::CompressionAlgorithm;
    use crate::fits::errors::FitsError;
    use crate::fits::hdu::Hdu;
    use crate::fits::io::reader::FitsFile;
    use crate::formats::astro_image::AstroImage;
    use crate::formats::image::Image;
    use crate::xisf::errors::XisfError;

    const STACK: [f32; 6] = [0.0, 0.25, 0.5, 0.75, 1.0, -1.5];
    const COUNTS: [u32; 6] = [0, 1, 7, 1 << 31, u32::MAX - 1, u32::MAX];

    fn tmp_fits() -> tempfile::NamedTempFile {
        tempfile::Builder::new().suffix(".fits").tempfile().unwrap()
    }

    fn stack_with_counts(path: &std::path::Path) {
        AstroImage::new(&STACK[..], [3, 2])
            .keyword(Keyword::integer("NCOMBINE", 12))
            .extension(ImageExtension::new(&COUNTS[..], [3, 2]).name("COUNTS"))
            .write_fits(path)
            .unwrap();
    }

    fn card_names(header: &crate::fits::header::parser::Header) -> Vec<&str> {
        header.keywords().iter().map(|k| k.name.as_str()).collect()
    }

    #[test]
    fn u32_extension_round_trips_after_an_f32_primary() {
        let tmp = tmp_fits();
        stack_with_counts(tmp.path());
        let mut fits = FitsFile::open(tmp.path()).unwrap();
        assert!(fits.scan_error().is_none());
        assert_eq!(fits.num_hdus(), 2);

        let (_, primary): (_, Vec<f32>) = fits.primary_hdu_with_data().unwrap();
        assert_eq!(primary, STACK);
        let header = fits.get_header(0).unwrap();
        assert_eq!(header.get("EXTEND").as_bool(), Some(true));
        assert_eq!(header.get("NCOMBINE").as_i64(), Some(12));

        let (hdu, stored): (_, Vec<i32>) = fits.read_hdu_with_data(1).unwrap();
        assert!(matches!(hdu, Hdu::Image(_)));
        let counts: Vec<u32> = stored.iter().map(|&v| (v as u32) ^ (1 << 31)).collect();
        assert_eq!(counts, COUNTS);
        let header = fits.get_header(1).unwrap();
        assert_eq!(header.get("EXTNAME").as_str(), Some("COUNTS"));
        assert_eq!(header.get("BITPIX").as_i64(), Some(32));
        assert_eq!(header.get("BZERO").as_i64(), Some(2147483648));
        assert_eq!(header.get("BSCALE").as_i64(), Some(1));
        assert_eq!(
            fits.get_image_info(1).unwrap(),
            (vec![3, 2], crate::core::types::BitPix::I32)
        );
    }

    #[test]
    fn extension_header_opens_with_the_mandatory_cards() {
        let tmp = tmp_fits();
        stack_with_counts(tmp.path());
        let header = FitsFile::open(tmp.path()).unwrap().get_header(1).unwrap();
        assert_eq!(
            card_names(&header),
            [
                "XTENSION", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "PCOUNT", "GCOUNT", "EXTNAME",
                "BZERO", "BSCALE", "DATASUM", "CHECKSUM",
            ]
        );
        assert_eq!(header.get("XTENSION").as_str(), Some("IMAGE"));
        assert_eq!(header.get("PCOUNT").as_i64(), Some(0));
        assert_eq!(header.get("GCOUNT").as_i64(), Some(1));
    }

    #[test]
    fn every_hdu_has_valid_checksums() {
        let tmp = tmp_fits();
        stack_with_counts(tmp.path());
        assert_eq!(std::fs::metadata(tmp.path()).unwrap().len() % 2880, 0);
        let mut fits = FitsFile::open(tmp.path()).unwrap();
        for index in 0..2 {
            let result = fits.validate_hdu_checksum(index).unwrap();
            assert!(result.has_checksums() && result.all_valid(), "HDU {index}");
        }
    }

    #[test]
    fn extensions_are_written_in_the_order_added() {
        let tmp = tmp_fits();
        let mask = [1u8, 0, 1, 0];
        let weights = [0.5f64, 1.0, 1.5, 2.0];
        AstroImage::new(&[1i16, 2, 3, 4][..], [2, 2])
            .extension(ImageExtension::new(&mask[..], [2, 2]).name("MASK"))
            .extension(ImageExtension::new(&weights[..], [4]).name("WEIGHTS"))
            .write_fits(tmp.path())
            .unwrap();
        let mut fits = FitsFile::open(tmp.path()).unwrap();
        assert_eq!(fits.num_hdus(), 3);
        let (_, read): (_, Vec<u8>) = fits.read_hdu_with_data(1).unwrap();
        assert_eq!(read, mask);
        let (_, read): (_, Vec<f64>) = fits.read_hdu_with_data(2).unwrap();
        assert_eq!(read, weights);
        assert_eq!(
            fits.get_header(2).unwrap().get("EXTNAME").as_str(),
            Some("WEIGHTS")
        );
        assert!(!fits.get_header(1).unwrap().get("BZERO").exists());
    }

    #[test]
    fn open_selected_reads_the_counts_as_u32() {
        use crate::formats::image::ImageSelector;

        let tmp = tmp_fits();
        stack_with_counts(tmp.path());
        let counts = Image::open_selected(tmp.path(), ImageSelector::Name("COUNTS")).unwrap();
        assert_eq!(counts.pixels.as_u32(), Some(&COUNTS.to_vec()));
        assert_eq!(counts.dimensions, vec![3, 2]);
        assert!(counts.get_keyword("BZERO").is_none());
    }

    #[test]
    fn image_open_reads_the_primary_image() {
        let tmp = tmp_fits();
        stack_with_counts(tmp.path());
        let image = Image::open(tmp.path()).unwrap();
        assert_eq!(image.pixels.as_f32(), Some(&STACK.to_vec()));
        assert_eq!(image.dimensions, vec![3, 2]);
    }

    // Structural cards come from the data. EXTEND and SIMPLE belong to the
    // primary header, and a stale checksum describes other bytes.
    #[test]
    fn caller_structural_and_checksum_cards_are_dropped() {
        let tmp = tmp_fits();
        let extension = ImageExtension::new(&COUNTS[..], [3, 2]).keywords([
            Keyword::logical("SIMPLE", true),
            Keyword::logical("EXTEND", true),
            Keyword::integer("NAXIS1", 99),
            Keyword::integer("PCOUNT", 5),
            Keyword::string("CHECKSUM", "9aa2FaX19aa1CaW1"),
        ]);
        AstroImage::new(&STACK[..], [3, 2])
            .extension(extension)
            .write_fits(tmp.path())
            .unwrap();
        let mut fits = FitsFile::open(tmp.path()).unwrap();
        let header = fits.get_header(1).unwrap();
        assert_eq!(
            &card_names(&header)[..7],
            ["XTENSION", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "PCOUNT", "GCOUNT"]
        );
        assert!(!header.get("SIMPLE").exists());
        assert!(!header.get("EXTEND").exists());
        assert_eq!(header.get("NAXIS1").as_i64(), Some(3));
        assert_eq!(header.get("PCOUNT").as_i64(), Some(0));
        assert!(fits.validate_hdu_checksum(1).unwrap().all_valid());
    }

    #[test]
    fn failed_extension_leaves_existing_file_untouched() {
        let tmp = tmp_fits();
        std::fs::write(tmp.path(), b"original contents").unwrap();
        let attempts = [
            AstroImage::new(&STACK[..], [3, 2])
                .extension(ImageExtension::new(&COUNTS[..], [2, 2]))
                .write_fits(tmp.path()),
            AstroImage::new(&STACK[..], [3, 2])
                .extension(
                    ImageExtension::new(&COUNTS[..], [3, 2]).keyword(Keyword::integer("BZERO", 0)),
                )
                .write_fits(tmp.path()),
        ];
        match &attempts[0] {
            Err(FitsError::InvalidFormat(m)) => {
                assert_eq!(m, "data has 6 values but dimensions 2x2 need 4")
            }
            other => panic!("{other:?}"),
        }
        match &attempts[1] {
            Err(FitsError::InvalidFormat(m)) => assert!(m.starts_with("u32 pixels"), "{m}"),
            other => panic!("{other:?}"),
        }
        assert_eq!(std::fs::read(tmp.path()).unwrap(), b"original contents");
    }

    #[test]
    fn extensions_are_refused_for_compressed_output() {
        let tmp = tmp_fits();
        let err = AstroImage::new(&STACK[..], [3, 2])
            .compressed(CompressionAlgorithm::Rice)
            .extension(ImageExtension::new(&COUNTS[..], [3, 2]))
            .write_fits(tmp.path())
            .unwrap_err();
        assert!(matches!(err, FitsError::UnsupportedCompression(_)), "{err}");
    }

    fn xisf_path(dir: &tempfile::TempDir) -> std::path::PathBuf {
        dir.path().join("stack.xisf")
    }

    #[test]
    fn xisf_writes_extensions_as_later_images_with_ids() {
        use crate::formats::image::ImageSelector;
        use crate::xisf::reader::XisfFile;

        let dir = tempfile::tempdir().unwrap();
        let path = xisf_path(&dir);
        AstroImage::new(&STACK[..], [3, 2])
            .keyword(Keyword::integer("NCOMBINE", 12))
            .xisf_bounds(-2.0, 65535.0)
            .extension(
                ImageExtension::new(&COUNTS[..], [3, 2])
                    .name("COUNTS")
                    .keyword(Keyword::string("BUNIT", "frames")),
            )
            .write_xisf(&path)
            .unwrap();

        let file = XisfFile::open(&path).unwrap();
        assert_eq!(file.num_images(), 2);
        assert_eq!(file.image_info(0).unwrap().bounds, (-2.0, 65535.0));
        assert_eq!(file.image_info(1).unwrap().id.as_deref(), Some("COUNTS"));
        let names = |i| -> Vec<String> {
            let keywords = file.image_keywords(i).unwrap();
            keywords.iter().map(|k| k.name.clone()).collect()
        };
        assert_eq!(names(0), ["NCOMBINE"]);
        assert_eq!(names(1), ["EXTNAME", "BUNIT"]);

        let stack = Image::open(&path).unwrap();
        assert_eq!(stack.pixels.as_f32(), Some(&STACK.to_vec()));
        let counts = Image::open_selected(&path, ImageSelector::Name("COUNTS")).unwrap();
        assert_eq!(counts.pixels.as_u32(), Some(&COUNTS.to_vec()));
        assert_eq!(counts.dimensions, vec![3, 2]);
    }

    #[test]
    fn write_to_xisf_writes_extensions_of_every_unsigned_and_float_type() {
        use crate::formats::image::ImageSelector;

        let dir = tempfile::tempdir().unwrap();
        let path = xisf_path(&dir);
        let (u8s, u16s, u64s, f64s) = ([1u8, 2], [3u16, 4], [5u64, u64::MAX], [0.5f64, 1.5]);
        AstroImage::new(&[0.25f32, 0.75][..], [2])
            .extension(ImageExtension::new(&u8s[..], [2]))
            .extension(ImageExtension::new(&u16s[..], [2]))
            .extension(ImageExtension::new(&u64s[..], [2]))
            .extension(ImageExtension::new(&f64s[..], [2]).name("_weights2"))
            .write_to(&path)
            .unwrap();
        let read = |i| {
            Image::open_selected(&path, ImageSelector::Index(i))
                .unwrap()
                .pixels
        };
        assert_eq!(read(1).as_u8(), Some(&u8s.to_vec()));
        assert_eq!(read(2).as_u16(), Some(&u16s.to_vec()));
        assert_eq!(read(3).as_u64(), Some(&u64s.to_vec()));
        assert_eq!(read(4).as_f64(), Some(&f64s.to_vec()));
    }

    #[test]
    fn xisf_refuses_signed_extensions_and_names_that_are_not_identifiers() {
        let dir = tempfile::tempdir().unwrap();
        let path = xisf_path(&dir);
        let signed = [-1i16, 1];
        let err = AstroImage::new(&[0.5f32, 1.0][..], [2])
            .extension(ImageExtension::new(&signed[..], [2]))
            .write_xisf(&path)
            .unwrap_err();
        assert!(
            matches!(&err, XisfError::UnsupportedFormat(m) if m == "XISF has no sample format for i16 pixels"),
            "{err}"
        );
        let err = AstroImage::new(&[0.5f32, 1.0][..], [2])
            .extension(ImageExtension::new(&COUNTS[..2], [2]).name("SCI-1"))
            .write_xisf(&path)
            .unwrap_err();
        assert!(
            err.to_string()
                .contains("'SCI-1' is not an XISF identifier"),
            "{err}"
        );
        let err = AstroImage::new(&[0.5f32, 1.0][..], [2])
            .xisf_bounds(1.0, 0.0)
            .write_xisf(&path)
            .unwrap_err();
        assert!(matches!(err, XisfError::InvalidFormat(_)), "{err}");
        assert!(!path.exists());
    }

    #[test]
    fn fits_ignores_xisf_bounds() {
        let (plain, bounded) = (tmp_fits(), tmp_fits());
        stack_with_counts(plain.path());
        AstroImage::new(&STACK[..], [3, 2])
            .keyword(Keyword::integer("NCOMBINE", 12))
            .xisf_bounds(0.0, 1.0)
            .extension(ImageExtension::new(&COUNTS[..], [3, 2]).name("COUNTS"))
            .write_fits(bounded.path())
            .unwrap();
        assert_eq!(
            std::fs::read(plain.path()).unwrap(),
            std::fs::read(bounded.path()).unwrap()
        );
    }
}
