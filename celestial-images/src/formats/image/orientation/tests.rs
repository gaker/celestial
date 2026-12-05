use super::*;
use crate::fits::header::keywords::KeywordValue;
use crate::xisf::solution::celestial_wcs;
use celestial_wcs::coordinate::PixelCoord;

const ALL: [Orientation; 8] = [
    Orientation::Identity,
    Orientation::FlipHorizontal,
    Orientation::FlipVertical,
    Orientation::Rotate180,
    Orientation::Rotate90Ccw,
    Orientation::Rotate90Cw,
    Orientation::Transpose,
    Orientation::Transverse,
];

// A 3x2 image with samples a b c / d e f.
fn abc_def(orientation: Orientation) -> Image {
    let mut image = Image::new(PixelData::U8(b"abcdef".to_vec()), vec![3usize, 2]);
    image.set_orientation(orientation);
    image
}

fn text(image: &Image) -> String {
    let width = image.width();
    image
        .pixels
        .as_u8()
        .unwrap()
        .chunks(width)
        .map(|row| String::from_utf8(row.to_vec()).unwrap())
        .collect::<Vec<_>>()
        .join("/")
}

#[test]
fn apply_orientation_moves_pixels_into_display_order() {
    let expected = [
        "abc/def", "cba/fed", "def/abc", "fed/cba", "cf/be/ad", "da/eb/fc", "ad/be/cf", "fc/eb/da",
    ];
    for (orientation, want) in ALL.into_iter().zip(expected) {
        let mut image = abc_def(orientation);
        image.apply_orientation().unwrap();
        assert_eq!(text(&image), want, "{orientation:?}");
        assert_eq!(image.orientation(), Orientation::Identity);
        assert_eq!(image.dimensions.len(), 2);
    }
}

#[test]
fn rgb_pixels_move_whole_and_other_planes_move_one_by_one() {
    // 2x1 RGB, interleaved in memory: (1,2,3) (4,5,6)
    let mut rgb = Image::new(PixelData::U16(vec![1, 2, 3, 4, 5, 6]), vec![2usize, 1, 3]);
    rgb.set_orientation(Orientation::Rotate90Cw);
    rgb.apply_orientation().unwrap();
    assert_eq!(rgb.dimensions, vec![1, 2, 3]);
    assert_eq!(rgb.pixels.as_u16().unwrap(), &vec![1, 2, 3, 4, 5, 6]);
    rgb.set_orientation(Orientation::FlipVertical);
    rgb.apply_orientation().unwrap();
    assert_eq!(rgb.pixels.as_u16().unwrap(), &vec![4, 5, 6, 1, 2, 3]);

    // 2x1 with two planes, stored one after the other
    let mut planes = Image::new(
        PixelData::F32(vec![1.0, 2.0, 10.0, 20.0]),
        vec![2usize, 1, 2],
    );
    planes.set_orientation(Orientation::FlipHorizontal);
    planes.apply_orientation().unwrap();
    assert_eq!(planes.pixels.as_f32().unwrap(), &vec![2.0, 1.0, 20.0, 10.0]);
}

#[test]
fn an_image_that_does_not_fill_its_planes_is_refused_unchanged() {
    let mut image = Image::new(PixelData::U8(vec![1, 2, 3]), vec![2usize, 2]);
    image.set_orientation(Orientation::Rotate180);
    let err = image.apply_orientation().unwrap_err();
    assert!(matches!(err, ImageError::InvalidDimensions(_)), "{err}");
    assert_eq!(image.orientation(), Orientation::Rotate180);

    let mut line = Image::new(PixelData::U8(vec![1, 2, 3]), vec![3usize]);
    line.set_orientation(Orientation::FlipHorizontal);
    assert!(line.apply_orientation().is_err());
}

fn number_of(image: &Image, name: &str) -> Option<f64> {
    image.get_last(name).as_f64()
}

// Display pixel p' of a stored width x height image shows stored pixel
// p = A p' + b, 1-based.
fn stored_of(orientation: Orientation, p: (f64, f64), width: usize, height: usize) -> (f64, f64) {
    let axes = orientation.axes();
    let (along_x, along_y) = if axes.swap { (p.1, p.0) } else { p };
    let x = if axes.mirror_x {
        width as f64 + 1.0 - along_x
    } else {
        along_x
    };
    let y = if axes.mirror_y {
        height as f64 + 1.0 - along_y
    } else {
        along_y
    };
    (x, y)
}

fn tan_header(linear: &[(&str, f64)]) -> Vec<Keyword> {
    let mut keywords = vec![
        Keyword::string("CTYPE1", "RA---TAN"),
        Keyword::string("CTYPE2", "DEC--TAN"),
        Keyword::real("CRVAL1", 148.8882),
        Keyword::real("CRVAL2", 69.0653),
        Keyword::real("CRPIX1", 3.25),
        Keyword::real("CRPIX2", 2.75),
    ];
    keywords.extend(
        linear
            .iter()
            .map(|&(name, value)| Keyword::real(name, value)),
    );
    keywords
}

// The sky position of every display pixel after apply_orientation equals
// that of the stored pixel it shows.
fn assert_same_sky(keywords: Vec<Keyword>, width: usize, height: usize) {
    for orientation in ALL {
        let mut image = Image::new(PixelData::U8(vec![0; width * height]), vec![width, height]);
        image.keywords = keywords.clone();
        image.set_orientation(orientation);
        let before = celestial_wcs(&image.keywords).unwrap().unwrap();
        image.apply_orientation().unwrap();
        let after = celestial_wcs(&image.keywords).unwrap().unwrap();
        for p in [
            (1.0, 1.0),
            (2.5, 1.0),
            (image.width() as f64, image.height() as f64),
            (1.0, 3.5),
        ] {
            let (sx, sy) = stored_of(orientation, p, width, height);
            let want = before.pixel_to_celestial(PixelCoord::new(sx, sy)).unwrap();
            let got = after.pixel_to_celestial(PixelCoord::new(p.0, p.1)).unwrap();
            assert_eq!(
                (got.alpha_deg(), got.delta_deg()),
                (want.alpha_deg(), want.delta_deg()),
                "{orientation:?} at {p:?}"
            );
        }
    }
}

#[test]
fn cd_wcs_follows_the_pixels() {
    let cd = [
        ("CD1_1", -3.25e-4),
        ("CD1_2", 6.5e-5),
        ("CD2_1", 7.0e-5),
        ("CD2_2", 3.5e-4),
    ];
    assert_same_sky(tan_header(&cd), 5, 4);
}

#[test]
fn pc_wcs_follows_the_pixels() {
    let pc = [
        ("CDELT1", -3.25e-4),
        ("CDELT2", 3.5e-4),
        ("PC1_1", 0.75),
        ("PC1_2", 0.25),
        ("PC2_1", -0.25),
    ];
    assert_same_sky(tan_header(&pc), 5, 4);
}

#[test]
fn cdelt_wcs_without_a_matrix_follows_the_pixels() {
    assert_same_sky(
        tan_header(&[("CDELT1", -3.25e-4), ("CDELT2", 3.5e-4)]),
        4,
        5,
    );
}

#[test]
fn crota_wcs_follows_the_pixels_and_keeps_its_form() {
    let crota = [("CDELT1", -3.25e-4), ("CDELT2", 3.5e-4), ("CROTA2", 30.0)];
    assert_same_sky(tan_header(&crota), 5, 4);

    let mut image = Image::new(PixelData::U8(vec![0; 20]), vec![5usize, 4]);
    image.keywords = tan_header(&crota);
    image.set_orientation(Orientation::Rotate90Cw);
    image.apply_orientation().unwrap();
    assert_eq!(number_of(&image, "CROTA2"), Some(120.0));
    assert_eq!(number_of(&image, "CDELT1"), Some(-3.5e-4));
    assert_eq!(number_of(&image, "CDELT2"), Some(3.25e-4));
    assert!(!image
        .keywords
        .iter()
        .any(|k| cards::cell(&k.name, "PC").is_some() || cards::cell(&k.name, "CD").is_some()));
}

#[test]
fn cd_beside_crota_keeps_both_consistent() {
    let both = [
        ("CDELT1", -3.25e-4),
        ("CDELT2", 3.25e-4),
        ("CROTA2", -90.0),
        ("CD1_1", 0.0),
        ("CD1_2", 3.25e-4),
        ("CD2_1", 3.25e-4),
        ("CD2_2", 0.0),
    ];
    let mut image = Image::new(PixelData::U8(vec![0; 20]), vec![5usize, 4]);
    image.keywords = tan_header(&both);
    image.set_orientation(Orientation::Rotate90Ccw);
    image.apply_orientation().unwrap();
    let cd_only: Vec<Keyword> = image
        .keywords
        .iter()
        .filter(|k| !k.name.starts_with("CROTA") && !k.name.starts_with("CDELT"))
        .cloned()
        .collect();
    let crota_only: Vec<Keyword> = image
        .keywords
        .iter()
        .filter(|k| cards::cell(&k.name, "CD").is_none())
        .cloned()
        .collect();
    let a = celestial_wcs(&cd_only).unwrap().unwrap();
    let b = celestial_wcs(&crota_only).unwrap().unwrap();
    for p in [(1.0, 1.0), (4.0, 5.0)] {
        let (x, y) = (
            a.pixel_to_celestial(PixelCoord::new(p.0, p.1)).unwrap(),
            b.pixel_to_celestial(PixelCoord::new(p.0, p.1)).unwrap(),
        );
        assert_eq!(
            (x.alpha_deg(), x.delta_deg()),
            (y.alpha_deg(), y.delta_deg()),
            "{p:?}"
        );
    }
}

#[test]
fn sip_coefficients_follow_the_pixels() {
    let mut keywords = tan_header(&[("CD1_1", -3.25e-4), ("CD2_2", 3.5e-4)]);
    keywords[0] = Keyword::string("CTYPE1", "RA---TAN-SIP");
    keywords[1] = Keyword::string("CTYPE2", "DEC--TAN-SIP");
    keywords.extend([
        Keyword::integer("A_ORDER", 2),
        Keyword::real("A_2_0", 1.5e-5),
        Keyword::real("A_1_1", -2.5e-5),
        Keyword::integer("B_ORDER", 3),
        Keyword::real("B_0_2", 3.0e-5),
        Keyword::real("B_1_2", 4.0e-7),
    ]);

    let mut image = Image::new(PixelData::U8(vec![0; 20]), vec![5usize, 4]);
    image.keywords = keywords.clone();
    image.set_orientation(Orientation::Rotate90Cw);
    image.apply_orientation().unwrap();
    // (u, v) = (v', -u'): A'_q_p = -(-1)^q B_p_q and B'_q_p = (-1)^q A_p_q
    let terms = |prefix: &str| -> Vec<(String, f64)> {
        image
            .keywords
            .iter()
            .filter(|k| k.name.starts_with(prefix) && !k.name.ends_with("ORDER"))
            .map(|k| {
                (
                    k.name.clone(),
                    k.value.as_ref().and_then(KeywordValue::as_real).unwrap(),
                )
            })
            .collect()
    };
    assert_eq!(
        terms("A_"),
        [
            ("A_2_0".to_string(), -3.0e-5),
            ("A_2_1".to_string(), -4.0e-7)
        ]
    );
    assert_eq!(
        terms("B_"),
        [("B_0_2".to_string(), 1.5e-5), ("B_1_1".to_string(), 2.5e-5)]
    );
    assert_eq!(image.get("A_ORDER").as_i64(), Some(3));
    assert_eq!(image.get("B_ORDER").as_i64(), Some(2));

    assert_same_sky(keywords, 5, 4);
}

// BAYERPAT and its offsets name the colour at each pixel of the displayed
// image. A sensor of odd and even sizes is stored in each orientation, and
// after apply_orientation the unchanged cards name the colour at every pixel.
#[test]
fn bayer_cards_describe_the_displayed_image_and_stay() {
    let colour = |x: usize, y: usize, offset: (usize, usize)| {
        b"GRBG"[((y + offset.1) % 2) * 2 + (x + offset.0) % 2]
    };
    for (width, height) in [(4, 6), (5, 6), (4, 7), (5, 7)] {
        for orientation in ALL {
            for offset in [(0, 0), (1, 0), (0, 1)] {
                // Stored pixel (sx, sy) shows display pixel (x, y), so it
                // holds that pixel's colour.
                let axes = orientation.axes();
                let (display_width, display_height) = orientation.display_size(width, height);
                let mut stored = vec![0u8; width * height];
                for y in 0..display_height {
                    for x in 0..display_width {
                        let (sx, sy) = axes.stored_pixel((x, y), width, height);
                        stored[sy * width + sx] = colour(x, y, offset);
                    }
                }
                let mut image = Image::new(PixelData::U8(stored), vec![width, height]);
                image.set_keyword(Keyword::string("BAYERPAT", "GRBG"));
                image.set_keyword(Keyword::integer("XBAYROFF", offset.0 as i64));
                image.set_keyword(Keyword::integer("YBAYROFF", offset.1 as i64));
                image.set_orientation(orientation);
                image.apply_orientation().unwrap();

                assert_eq!(image.get("BAYERPAT").as_str(), Some("GRBG"));
                assert_eq!(image.get("XBAYROFF").as_i64(), Some(offset.0 as i64));
                let pixels = image.pixels.as_u8().unwrap();
                for y in 0..display_height {
                    for x in 0..display_width {
                        assert_eq!(
                            pixels[y * display_width + x],
                            colour(x, y, offset),
                            "{orientation:?} {width}x{height} {offset:?} at ({x}, {y})"
                        );
                    }
                }
            }
        }
    }
}

// A signed permutation moves each element without arithmetic, so a negative
// zero keeps its sign; cfitsio's ffgics reads the angle from it.
#[test]
fn matrix_elements_keep_the_sign_of_zero() {
    let mut image = Image::new(PixelData::U8(vec![0; 20]), vec![5usize, 4]);
    image.keywords = tan_header(&[
        ("CD1_1", -2.8e-4),
        ("CD1_2", -0.0),
        ("CD2_1", -0.0),
        ("CD2_2", 2.8e-4),
    ]);
    image.set_orientation(Orientation::FlipVertical);
    image.apply_orientation().unwrap();
    let bits = |name: &str| number_of(&image, name).map(f64::to_bits);
    assert_eq!(bits("CD1_1"), Some((-2.8e-4f64).to_bits()));
    assert_eq!(bits("CD1_2"), Some(0.0f64.to_bits()));
    assert_eq!(bits("CD2_1"), Some((-0.0f64).to_bits()));
    assert_eq!(bits("CD2_2"), Some((-2.8e-4f64).to_bits()));
}

// A header with only CDELT keeps that form, as CDELT with CROTA2 = 0: a
// mirror negates CDELT, and a quarter turn adds CROTA2. cfitsio's ffgics
// reads a PC matrix only as a rotation, so a PC reflection would be lost.
#[test]
fn cdelt_only_header_gains_no_pc_matrix() {
    let cdelt = [("CDELT1", -3.25e-4), ("CDELT2", 3.5e-4)];
    let has_pc = |image: &Image| {
        image
            .keywords
            .iter()
            .any(|k| cards::cell(&k.name, "PC").is_some())
    };

    let mut flipped = Image::new(PixelData::U8(vec![0; 20]), vec![5usize, 4]);
    flipped.keywords = tan_header(&cdelt);
    flipped.set_orientation(Orientation::FlipVertical);
    flipped.apply_orientation().unwrap();
    assert!(!has_pc(&flipped));
    assert_eq!(number_of(&flipped, "CDELT1"), Some(-3.25e-4));
    assert_eq!(number_of(&flipped, "CDELT2"), Some(-3.5e-4));
    assert_eq!(flipped.get_keyword("CROTA2"), None);

    let mut turned = Image::new(PixelData::U8(vec![0; 20]), vec![5usize, 4]);
    turned.keywords = tan_header(&cdelt);
    turned.set_orientation(Orientation::Rotate90Cw);
    turned.apply_orientation().unwrap();
    assert!(!has_pc(&turned));
    assert_eq!(number_of(&turned, "CROTA2"), Some(90.0));
    assert_eq!(number_of(&turned, "CDELT1"), Some(-3.5e-4));
    assert_eq!(number_of(&turned, "CDELT2"), Some(3.25e-4));
}

#[test]
fn quarter_turns_swap_the_x_and_y_cards() {
    let mut image = abc_def(Orientation::Transpose);
    image.set_keyword(Keyword::integer("XBINNING", 1));
    image.set_keyword(Keyword::integer("YBINNING", 2));
    image.set_keyword(Keyword::real("XPIXSZ", 3.76));
    image.apply_orientation().unwrap();
    assert_eq!(image.get("XBINNING").as_i64(), Some(2));
    assert_eq!(image.get("YBINNING").as_i64(), Some(1));
    assert_eq!(image.get_keyword("XPIXSZ"), None);
    assert_eq!(image.get("YPIXSZ").as_f64(), Some(3.76));
}

#[test]
fn row_order_card_becomes_top_down() {
    let mut image = abc_def(Orientation::FlipVertical);
    image.set_keyword(Keyword::string("ROWORDER", "BOTTOM-UP").with_comment("capture order"));
    image.apply_orientation().unwrap();
    let card = image.get_keyword("ROWORDER").unwrap();
    assert_eq!(card.value, Some(KeywordValue::String("TOP-DOWN".into())));
    assert_eq!(card.comment.as_deref(), Some("capture order"));
}

#[test]
fn cards_without_a_rule_are_refused_and_the_image_is_unchanged() {
    let refused: [(&[Keyword], &str); 6] = [
        (&[Keyword::real("CRPIX1A", 3.0)], "CRPIX1A"),
        (&[Keyword::real("CD1_2B", 1e-4)], "CD1_2B"),
        (&[Keyword::real("LTV2", 10.0)], "LTV2"),
        (&[Keyword::string("DATASEC", "[1:3,1:2]")], "DATASEC"),
        (&[Keyword::integer("XORGSUBF", 100)], "XORGSUBF"),
        (&[Keyword::real("LTM1_1", 1.0)], "LTM1_1"),
    ];
    for (cards, name) in refused {
        let mut image = abc_def(Orientation::Rotate180);
        image.keywords = cards.to_vec();
        let err = image.apply_orientation().unwrap_err();
        assert!(err.to_string().contains(name), "{err}");
        assert_eq!(text(&image), "abc/def");
        assert_eq!(image.orientation(), Orientation::Rotate180);
    }

    let mut zero_offset = abc_def(Orientation::Rotate180);
    zero_offset.set_keyword(Keyword::integer("XORGSUBF", 0));
    zero_offset.apply_orientation().unwrap();

    let mut solution = abc_def(Orientation::FlipVertical);
    solution.add_xisf_property(crate::xisf::header::property::XisfProperty::string(
        "PCL:AstrometricSolution:SplineWorldTransformation:ControlPoints:Image",
        "",
    ));
    assert!(solution.apply_orientation().is_err());
}

#[test]
fn malformed_wcs_cards_are_refused() {
    let cases: [(Vec<Keyword>, &str); 2] = [
        (
            vec![Keyword::string("CRPIX1", "middle")],
            "CRPIX1 holds no number",
        ),
        (
            vec![Keyword::real("PC1_1", 1.0), Keyword::real("CROTA2", 10.0)],
            "CROTA2 beside PC",
        ),
    ];
    for (keywords, message) in cases {
        let mut image = abc_def(Orientation::FlipHorizontal);
        image.keywords = keywords;
        let err = image.apply_orientation().unwrap_err();
        assert!(err.to_string().contains(message), "{err}");
    }
}

#[test]
fn identity_moves_nothing_and_checks_nothing() {
    let mut image = abc_def(Orientation::Identity);
    image.set_keyword(Keyword::real("LTV1", 4.0));
    image.apply_orientation().unwrap();
    assert_eq!(text(&image), "abc/def");
}

#[test]
fn row_order_values() {
    let with = |value: KeywordValue| vec![Keyword::new("ROWORDER".into()).with_value(value)];
    assert_eq!(fits_orientation(&[]).unwrap(), Orientation::FlipVertical);
    for (text, want) in [
        ("TOP-DOWN", Orientation::Identity),
        ("top-down  ", Orientation::Identity),
        ("BOTTOM-UP", Orientation::FlipVertical),
        ("Bottom-Up ", Orientation::FlipVertical),
    ] {
        assert_eq!(
            fits_orientation(&with(text.to_string().into())).unwrap(),
            want,
            "{text:?}"
        );
    }
    for value in [
        KeywordValue::String("LEFT-RIGHT".into()),
        KeywordValue::Integer(5),
    ] {
        assert!(fits_orientation(&with(value)).is_err());
    }
}

mod files {
    use super::*;
    use crate::fits::compression::CompressionAlgorithm;
    use crate::fits::io::reader::FitsFile;
    use crate::formats::astro_image::AstroImage;
    use std::path::Path;

    fn fits_with(path: &Path, row_order: Option<&str>) {
        let mut image = AstroImage::new(b"abcdef".as_slice(), [3, 2]);
        if let Some(value) = row_order {
            image = image.keyword(Keyword::string("ROWORDER", value));
        }
        image.write_fits(path).unwrap();
    }

    fn stored_row_order(path: &Path) -> Option<String> {
        let header = FitsFile::open(path).unwrap().get_header(0).unwrap();
        header.get("ROWORDER").as_str().map(str::to_string)
    }

    #[test]
    fn fits_open_reads_the_row_order_and_keeps_stored_order() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("rows.fits");
        for (value, want) in [
            (None, Orientation::FlipVertical),
            (Some("BOTTOM-UP"), Orientation::FlipVertical),
            (Some("top-down"), Orientation::Identity),
        ] {
            fits_with(&path, value);
            let image = Image::open(&path).unwrap();
            assert_eq!(image.orientation(), want, "{value:?}");
            assert_eq!(text(&image), "abc/def", "{value:?}");
        }
        fits_with(&path, Some("SIDEWAYS"));
        let err = Image::open(&path).unwrap_err();
        assert!(err.to_string().contains("'SIDEWAYS'"), "{err}");
    }

    #[test]
    fn fits_save_states_the_row_order_only_when_it_must() {
        let dir = tempfile::tempdir().unwrap();
        let (bottom_up, out) = (dir.path().join("in.fits"), dir.path().join("out.fits"));
        fits_with(&bottom_up, None);
        Image::open(&bottom_up).unwrap().save(&out).unwrap();
        assert_eq!(stored_row_order(&out), None);

        abc_def(Orientation::Identity).save(&out).unwrap();
        assert_eq!(stored_row_order(&out).as_deref(), Some("TOP-DOWN"));
        assert_eq!(
            Image::open(&out).unwrap().orientation(),
            Orientation::Identity
        );

        let mut flipped = Image::open(&bottom_up).unwrap();
        flipped.apply_orientation().unwrap();
        flipped.save(&out).unwrap();
        assert_eq!(stored_row_order(&out).as_deref(), Some("TOP-DOWN"));
        assert_eq!(text(&Image::open(&out).unwrap()), "def/abc");

        let tiled = dir.path().join("tiled.fits");
        abc_def(Orientation::FlipVertical)
            .save_fits_compressed(&tiled, CompressionAlgorithm::Rice, None)
            .unwrap();
        assert_eq!(
            Image::open(&tiled).unwrap().orientation(),
            Orientation::FlipVertical
        );
    }

    #[test]
    fn fits_save_refuses_orientations_fits_cannot_record() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("turned.fits");
        let image = abc_def(Orientation::Rotate90Cw);
        let err = image.save(&path).unwrap_err();
        assert!(err.to_string().contains("apply_orientation"), "{err}");
        assert!(image
            .save_fits_compressed(&path, CompressionAlgorithm::Rice, None)
            .is_err());
        assert!(!path.exists());
    }

    #[test]
    fn xisf_orientation_attribute_round_trips() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("turned.xisf");
        for orientation in ALL {
            abc_def(orientation).save(&path).unwrap();
            let xml = String::from_utf8_lossy(&std::fs::read(&path).unwrap()).into_owned();
            let attribute = format!("orientation=\"{}\"", orientation.xisf_value());
            assert_eq!(
                xml.contains(&attribute),
                orientation != Orientation::Identity,
                "{orientation:?}"
            );
            let back = Image::open(&path).unwrap();
            assert_eq!(back.orientation(), orientation);
            assert_eq!(text(&back), "abc/def");
        }
    }

    #[test]
    fn xisf_open_refuses_an_unknown_orientation() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("odd.xisf");
        abc_def(Orientation::FlipHorizontal).save(&path).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        let text =
            String::from_utf8_lossy(&bytes).replace("orientation=\"flip\"", "orientation=\"FLIP\"");
        std::fs::write(&path, text.as_bytes()).unwrap();
        let err = Image::open(&path).unwrap_err();
        assert!(err.to_string().contains("\"FLIP\""), "{err}");
    }

    #[cfg(feature = "standard-formats")]
    #[test]
    fn tiff_orientation_tag_round_trips() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("turned.tiff");
        for orientation in ALL {
            abc_def(orientation).save(&path).unwrap();
            let mut decoder =
                tiff::decoder::Decoder::new(std::fs::File::open(&path).unwrap()).unwrap();
            let tag = decoder
                .find_tag_unsigned::<u16>(tiff::tags::Tag::Orientation)
                .unwrap();
            let want = (orientation != Orientation::Identity).then(|| orientation.tiff_value());
            assert_eq!(tag, want, "{orientation:?}");
            let back = Image::open(&path).unwrap();
            assert_eq!(back.orientation(), orientation);
            assert_eq!(text(&back), "abc/def");
        }
    }

    #[cfg(feature = "standard-formats")]
    #[test]
    fn tiff_open_refuses_an_unknown_orientation() {
        use tiff::encoder::{colortype, TiffEncoder};
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("odd.tiff");
        let mut bytes = std::io::Cursor::new(Vec::new());
        let mut encoder = TiffEncoder::new(&mut bytes).unwrap();
        let mut image = encoder.new_image::<colortype::Gray8>(3, 2).unwrap();
        image
            .encoder()
            .write_tag(tiff::tags::Tag::Orientation, 9u16)
            .unwrap();
        image.write_data(b"abcdef").unwrap();
        std::fs::write(&path, bytes.into_inner()).unwrap();
        let err = Image::open(&path).unwrap_err();
        assert!(err.to_string().contains("Orientation = 9"), "{err}");
    }

    #[cfg(feature = "standard-formats")]
    #[test]
    fn png_save_writes_display_order() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("view.png");
        let image = abc_def(Orientation::Rotate90Cw);
        image.save(&path).unwrap();
        let back = Image::open(&path).unwrap();
        assert_eq!(back.orientation(), Orientation::Identity);
        assert_eq!(back.dimensions, vec![2, 3]);
        assert_eq!(text(&back), "da/eb/fc");
        assert_eq!(text(&image), "abc/def");
    }
}
