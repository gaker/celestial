use celestial_images::detect as images;
use celestial_solver::detect::pixel::Pixel;
use celestial_solver::detect::{find_bright_stars, DetectedStar, DetectionParams};
use celestial_solver::error::SolveError;
use celestial_solver::solve::SolveParams;

#[derive(Clone, Copy, PartialEq, PartialOrd)]
struct Sample(f32);

impl Pixel for Sample {
    fn to_f64(self) -> f64 {
        self.0 as f64
    }
}

#[test]
fn both_paths_accept_the_same_pixels_parameters_and_stars() {
    let pixels: Vec<_> = (0..128 * 128)
        .map(|i| {
            let dx = (i % 128) as f64 - 64.25;
            let dy = (i / 128) as f64 - 63.75;
            Sample(100.0 + 5000.0 * libm::exp(-(dx * dx + dy * dy) / 8.0) as f32)
        })
        .collect();
    let params: DetectionParams = SolveParams {
        detection: images::DetectionParams {
            saturation_adu: Some(4500.0),
            ..DetectionParams::default()
        },
        ..SolveParams::default()
    }
    .detection;
    let result: Result<Vec<DetectedStar>, SolveError> =
        find_bright_stars(&pixels, 128, 128, &params);
    let old: Vec<images::DetectedStar> = result.unwrap();
    let shared: Vec<DetectedStar> = images::find_bright_stars(&pixels, 128, 128, &params).unwrap();
    assert_eq!(old.len(), 1);
    assert!(old[0].saturated);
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
    assert_eq!(
        old.iter().map(fields).collect::<Vec<_>>(),
        shared.iter().map(fields).collect::<Vec<_>>()
    );
}

#[test]
fn solver_preserves_detection_error_variants_and_fields() {
    let params = DetectionParams::default();
    let detect = |pixels: &[f64], w, h| find_bright_stars(pixels, w, h, &params).unwrap_err();
    assert!(matches!(
        detect(&[], usize::MAX, 2),
        SolveError::InvalidDimensions {
            width: usize::MAX,
            height: 2
        }
    ));
    assert!(matches!(
        detect(&[0.0], 2, 3),
        SolveError::BufferLength {
            width: 2,
            height: 3,
            expected: 6,
            actual: 1
        }
    ));
    assert!(matches!(
        detect(&[f64::NAN, f64::INFINITY], 2, 1),
        SolveError::NoFinitePixels
    ));
    assert!(matches!(
        detect(&[-1e200, 0.0, 1e200], 3, 1),
        SolveError::NonFiniteStatistic {
            name: "background noise"
        }
    ));
    let invalid = DetectionParams {
        mesh_size: 0,
        ..params
    };
    assert!(matches!(
        find_bright_stars(&[0u8], 1, 1, &invalid),
        Err(SolveError::InvalidParameter { name: "mesh_size", reason }) if reason == "must be at least 1"
    ));
}
