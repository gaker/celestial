#![cfg(feature = "parallel")]

use celestial_images::detect::background::estimate_background;
use celestial_images::detect::{
    find_bright_stars, find_bright_stars_in_image, find_bright_stars_with_background, DetectedStar,
    DetectionError, DetectionParams,
};
use celestial_images::formats::image::Image;

#[test]
fn image_detection_accepts_a_flat_plane_and_rejects_multiple_channels() {
    let params = DetectionParams::default();
    let blank = Image::new(vec![0u16; 12].into(), [4, 3]);
    assert!(find_bright_stars_in_image(&blank, &params)
        .unwrap()
        .is_empty());
    let rgb = Image::new(vec![0u16; 36].into(), [4, 3, 3]);
    assert!(matches!(
        find_bright_stars_in_image(&rgb, &params),
        Err(DetectionError::BufferLength {
            width: 4,
            height: 3,
            expected: 12,
            actual: 36
        })
    ));
}

#[test]
fn rows_interpolate_cell_medians_and_keep_signed_residuals() {
    // Nine 2x2 cells. One cell to the right adds 4, one down adds 8.
    let pixels: Vec<u16> = (0..36)
        .map(|i| 10 + 4 * ((i % 6) / 2) + 8 * (i / 12))
        .collect();
    let bg = estimate_background(&pixels, 6, 6, 2).unwrap();
    assert_eq!((bg.width(), bg.height(), bg.mesh_size()), (6, 6, 2));
    let mut row = [0.0; 6];
    bg.fill_row(1, &mut row).unwrap();
    assert_eq!(&row[..3], &[12.0, 13.0, 15.0]);
    bg.fill_row(5, &mut row).unwrap();
    assert_eq!((row[0], row[5]), (26.0, 34.0));
    bg.subtract_row(1, &pixels[6..12], &mut row).unwrap();
    assert_eq!(&row[..3], &[-2.0, -3.0, -1.0]);
    bg.subtract_row(2, &pixels[12..18], &mut row).unwrap();
    assert_eq!(&row[..3], &[2.0, 1.0, 3.0]);
}

#[test]
fn blanks_do_not_affect_noise_and_stay_blank_in_residuals() {
    let pixels = [99.0, 101.0, 100.0, f64::NAN];
    let bg = estimate_background(&pixels, 4, 1, usize::MAX).unwrap();
    assert_eq!(bg.noise(), 1.0);
    assert_eq!(bg.mesh_size(), usize::MAX);
    let mut row = [0.0; 4];
    bg.subtract_row(0, &pixels, &mut row).unwrap();
    assert_eq!(&row[..3], &[-1.0, 1.0, 0.0]);
    assert!(row[3].is_nan());
}

#[test]
fn row_bounds_and_both_buffer_lengths_are_checked_before_writing() {
    let bg = estimate_background(&[0; 6], 3, 2, 2).unwrap();
    let mut row = [7.0; 3];
    assert!(matches!(
        bg.fill_row(2, &mut row),
        Err(DetectionError::InvalidParameter { name: "y", .. })
    ));
    assert!(bg.subtract_row(usize::MAX, &[0; 3], &mut row).is_err());
    assert!(bg.fill_row(0, &mut row[..2]).is_err());
    assert!(bg.fill_row(0, &mut [0.0; 4]).is_err());
    assert!(bg.subtract_row(0, &[0; 3], &mut row[..2]).is_err());
    assert!(bg.subtract_row(0, &[0; 4], &mut row).is_err());
    assert_eq!(row, [7.0; 3]);

    let huge = estimate_background(&[-f64::MAX], 1, 1, 1).unwrap();
    assert!(matches!(
        huge.subtract_row(0, &[f64::MAX], &mut [0.0]),
        Err(DetectionError::NonFiniteStatistic {
            name: "background residual"
        })
    ));
}

#[test]
fn reuse_checks_inputs_even_when_noise_is_zero() {
    let pixels = [0.0; 6];
    let bg = estimate_background(&pixels, 3, 2, 64).unwrap();
    let mut params = DetectionParams::default();
    let detect = |p: &[f64], w, h, params: &DetectionParams| {
        find_bright_stars_with_background(p, w, h, params, &bg)
    };
    assert!(detect(&pixels, 3, 2, &params).unwrap().is_empty());
    assert!(matches!(
        detect(&pixels, 2, 3, &params),
        Err(DetectionError::InvalidParameter {
            name: "background",
            ..
        })
    ));
    assert!(matches!(
        detect(&pixels[..5], 3, 2, &params),
        Err(DetectionError::BufferLength { .. })
    ));
    assert!(matches!(
        detect(&pixels, usize::MAX, 2, &params),
        Err(DetectionError::InvalidDimensions { .. })
    ));
    assert!(matches!(
        detect(&[f64::NAN; 6], 3, 2, &params),
        Err(DetectionError::NoFinitePixels)
    ));
    for mesh in [0, 32] {
        params.mesh_size = mesh;
        assert!(matches!(
            detect(&pixels, 3, 2, &params),
            Err(DetectionError::InvalidParameter {
                name: "mesh_size",
                ..
            })
        ));
    }
    params.mesh_size = bg.mesh_size();
    params.min_snr = f64::NAN;
    assert!(matches!(
        detect(&pixels, 3, 2, &params),
        Err(DetectionError::InvalidParameter {
            name: "min_snr",
            ..
        })
    ));
}

#[test]
fn reusing_the_map_preserves_every_star_field_and_order() {
    let (w, h) = (144, 128);
    let pixels: Vec<f64> = (0..w * h)
        .map(|i| {
            let x = (i % w) as f64;
            let y = (i / w) as f64;
            let star = |cx, cy| {
                let dx = x - cx;
                let dy = y - cy;
                libm::exp(-(dx * dx + dy * dy) / 8.0)
            };
            100.0 + x * 0.125 + 500.0 * star(38.3, 80.2) + 1000.0 * star(99.6, 45.8)
        })
        .collect();
    let mut params = DetectionParams {
        mesh_size: 32,
        saturation_adu: Some(900.0),
        ..DetectionParams::default()
    };
    let bg = estimate_background(&pixels, w, h, params.mesh_size).unwrap();
    let fields = |s: &DetectedStar| {
        (
            s.x,
            s.y,
            s.flux,
            s.snr,
            s.saturated,
            s.saturated_count,
            s.background,
        )
    };
    for (limit, count) in [(500, 2), (0, 1)] {
        params.max_saturated_pixels = limit;
        let direct = find_bright_stars(&pixels, w, h, &params).unwrap();
        let reused = find_bright_stars_with_background(&pixels, w, h, &params, &bg).unwrap();
        assert_eq!(direct.len(), count);
        assert_eq!(
            direct.iter().map(fields).collect::<Vec<_>>(),
            reused.iter().map(fields).collect::<Vec<_>>()
        );
    }
}
