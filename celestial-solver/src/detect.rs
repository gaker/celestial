//! Star detection and centroiding.
//!
//! [`find_bright_stars`] runs the full detection pipeline: tiled background estimation,
//! wavelet structure map, connected components, centroiding, SNR filtering, and
//! deduplication. It's generic over [`Pixel`] — no pixel-type conversion is required
//! at the call site.
//!
//! ```rust,ignore
//! use celestial_solver::detect::{find_bright_stars, DetectionParams};
//!
//! let image: Vec<u16> = vec![/* raw16 from an astro camera */];
//! let stars = find_bright_stars(&image, 4656, 3520, &DetectionParams::default())?;
//! ```

pub use celestial_images::detect::{pixel, DetectedStar, DetectionParams};

use crate::error::SolveError;
use pixel::Pixel;

/// Detects stars in an image. The main entry point to this module.
///
/// Runs background estimation, structure-map construction, connected-components
/// labeling, centroiding, SNR filtering, and deduplication. Output is sorted by
/// descending flux. Non-finite pixels (NaN marks blank pixels) are ignored, and no
/// star is reported with its centroid on one.
///
/// Generic over any type implementing [`Pixel`]: `u8`, `i8`, `u16`, `i16`, `u32`,
/// `i32`, `u64`, `i64`, `f32` and `f64` are all supported.
///
/// # Errors
///
/// [`SolveError::InvalidDimensions`] for a zero width or height,
/// [`SolveError::BufferLength`] when `image.len() != width * height`,
/// [`SolveError::NoFinitePixels`] when every pixel is NaN or infinite,
/// [`SolveError::NonFiniteStatistic`] when the background or its noise overflows, and
/// [`SolveError::InvalidParameter`] when a field of `params` is out of range:
/// `mesh_size` of 0, `structure_layers` above 10,
/// `min_structure_size` above `max_structure_size`, `min_coverage` outside 0 to 1,
/// `min_snr` or `min_spacing` negative or not finite, or `saturation_adu` negative or
/// NaN. `saturation_adu` of `+inf` means no pixel counts as saturated.
///
/// # Examples
///
/// ```rust,ignore
/// use celestial_solver::detect::{find_bright_stars, DetectionParams};
///
/// // u16 raw from an astro camera
/// let image: Vec<u16> = vec![0; 4656 * 3520];
/// let stars = find_bright_stars(&image, 4656, 3520, &DetectionParams::default())?;
/// ```
pub fn find_bright_stars<T: Pixel>(
    image: &[T],
    width: usize,
    height: usize,
    params: &DetectionParams,
) -> Result<Vec<DetectedStar>, SolveError> {
    celestial_images::detect::find_bright_stars(image, width, height, params).map_err(Into::into)
}
