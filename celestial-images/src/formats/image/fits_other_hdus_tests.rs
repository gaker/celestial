// The HDUs of a FITS file other than the image `Image` reads, which a FITS
// save writes back after the image.
use super::{Image, ImageSelector};
use crate::fits::compression::CompressionAlgorithm;
use crate::fits::header::keywords::Keyword;
use crate::fits::io::reader::FitsFile;
use crate::formats::astro_image::AstroImage;
use crate::formats::image_extension::ImageExtension;
use std::path::{Path, PathBuf};

const STACK: [f32; 6] = [0.0, 0.25, 0.5, 0.75, 1.0, -1.5];
const COUNTS: [u32; 6] = [0, 1, 7, 1 << 31, u32::MAX - 1, u32::MAX];

fn stack_with_counts(dir: &Path) -> PathBuf {
    let path = dir.join("stack.fits");
    AstroImage::new(&STACK[..], [3, 2])
        .keyword(Keyword::integer("NCOMBINE", 12))
        .extension(ImageExtension::new(&COUNTS[..], [3, 2]).name("COUNTS"))
        .write_fits(&path)
        .unwrap();
    path
}

fn hdu_bytes(path: &Path, index: usize) -> Vec<u8> {
    FitsFile::open(path).unwrap().read_hdu_bytes(index).unwrap()
}

fn all_checksums_valid(path: &Path) -> bool {
    let mut fits = FitsFile::open(path).unwrap();
    (0..fits.num_hdus()).all(|i| fits.validate_hdu_checksum(i).unwrap().all_valid())
}

fn f32_bits(image: &Image) -> Vec<u32> {
    image
        .pixels
        .as_f32()
        .unwrap()
        .iter()
        .map(|v| v.to_bits())
        .collect()
}

#[test]
fn save_writes_the_other_hdus_back_unchanged() {
    let dir = tempfile::tempdir().unwrap();
    let original = stack_with_counts(dir.path());
    let mut image = Image::open(&original).unwrap();
    assert!(image.has_other_hdus());
    image.set_keyword(Keyword::string("OBJECT", "M81"));
    let saved = dir.path().join("saved.fits");
    image.save(&saved).unwrap();

    let mut fits = FitsFile::open(&saved).unwrap();
    assert!(fits.scan_error().is_none());
    assert_eq!(fits.num_hdus(), 2);
    assert_eq!(
        fits.get_header(0).unwrap().get("OBJECT").as_str(),
        Some("M81")
    );
    assert_eq!(hdu_bytes(&saved, 1), hdu_bytes(&original, 1));
    assert!(all_checksums_valid(&saved));
    let counts = Image::open_selected(&saved, ImageSelector::Name("COUNTS")).unwrap();
    assert_eq!(counts.pixels.as_u32(), Some(&COUNTS.to_vec()));
}

// The counts become the primary image, and the stack that was the primary
// image follows as an IMAGE extension with its keywords.
#[test]
fn saving_a_selected_extension_moves_the_primary_image_to_an_extension() {
    let dir = tempfile::tempdir().unwrap();
    let original = stack_with_counts(dir.path());
    let counts = Image::open_selected(&original, ImageSelector::Name("COUNTS")).unwrap();
    let saved = dir.path().join("counts_first.fits");
    counts.save(&saved).unwrap();

    let mut fits = FitsFile::open(&saved).unwrap();
    assert_eq!(fits.num_hdus(), 2);
    let primary = fits.get_header(0).unwrap();
    assert_eq!(primary.get("BITPIX").as_i64(), Some(32));
    assert_eq!(primary.get("BZERO").as_i64(), Some(1 << 31));

    let moved = fits.get_header(1).unwrap();
    let names: Vec<&str> = moved.keywords().iter().map(|k| k.name.as_str()).collect();
    assert_eq!(
        names[..7],
        ["XTENSION", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "PCOUNT", "GCOUNT"]
    );
    assert!(!names.contains(&"SIMPLE") && !names.contains(&"EXTEND"));
    assert_eq!(moved.get("BITPIX").as_i64(), Some(-32));
    assert_eq!(moved.get("NCOMBINE").as_i64(), Some(12));
    assert!(all_checksums_valid(&saved));

    let (_, stack): (_, Vec<f32>) = fits.read_hdu_with_data(1).unwrap();
    assert_eq!(stack, STACK);
}

#[test]
fn compressed_mef_saved_uncompressed_keeps_the_other_compressed_image() {
    let dir = tempfile::tempdir().unwrap();
    let mef = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("test_data/compressed/mef.fits.fz");
    let saved = dir.path().join("mef.fits");
    Image::open(&mef).unwrap().save(&saved).unwrap();

    let mut fits = FitsFile::open(&saved).unwrap();
    assert_eq!(fits.num_hdus(), 2);
    assert_eq!(hdu_bytes(&saved, 1), hdu_bytes(&mef, 2));
    let flt = |path: &Path| Image::open_selected(path, ImageSelector::Name("FLT")).unwrap();
    assert_eq!(f32_bits(&flt(&saved)), f32_bits(&flt(&mef)));
    assert!(fits.validate_hdu_checksum(0).unwrap().all_valid());
}

#[test]
fn compressed_save_writes_the_other_hdus_after_the_compressed_image() {
    let dir = tempfile::tempdir().unwrap();
    let original = stack_with_counts(dir.path());
    let saved = dir.path().join("stack.fits.fz");
    Image::open(&original)
        .unwrap()
        .save_fits_compressed(&saved, CompressionAlgorithm::Gzip, None)
        .unwrap();

    assert_eq!(FitsFile::open(&saved).unwrap().num_hdus(), 3);
    assert_eq!(hdu_bytes(&saved, 2), hdu_bytes(&original, 1));
    assert!(all_checksums_valid(&saved));
    assert_eq!(
        f32_bits(&Image::open(&saved).unwrap()),
        STACK.map(f32::to_bits)
    );
    let counts = Image::open_selected(&saved, ImageSelector::Index(2)).unwrap();
    assert_eq!(counts.pixels.as_u32(), Some(&COUNTS.to_vec()));
}

#[test]
fn dropped_other_hdus_are_not_saved() {
    let dir = tempfile::tempdir().unwrap();
    let original = stack_with_counts(dir.path());
    let mut image = Image::open(&original).unwrap();
    image.drop_other_hdus();
    assert!(!image.has_other_hdus());
    let saved = dir.path().join("alone.fits");
    image.save(&saved).unwrap();
    assert_eq!(FitsFile::open(&saved).unwrap().num_hdus(), 1);
}

#[test]
fn only_fits_files_have_other_hdus() {
    let dir = tempfile::tempdir().unwrap();
    let original = stack_with_counts(dir.path());
    let image = Image::open(&original).unwrap();
    let xisf = dir.path().join("stack.xisf");
    image.save(&xisf).unwrap();
    assert!(!Image::open(&xisf).unwrap().has_other_hdus());
    assert!(!Image::new(image.pixels.clone(), [3, 2]).has_other_hdus());
}
