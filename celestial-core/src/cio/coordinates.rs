//! CIP (Celestial Intermediate Pole) coordinates for the IAU 2000/2006 precession-nutation model.
//!
//! The Celestial Intermediate Pole defines the axis around which Earth rotates in the
//! Celestial Intermediate Reference System (CIRS). Its position relative to the GCRS
//! is described by two small angles X and Y, which encode the combined effects of
//! precession and nutation.
//!
//! # When to use this
//!
//! CIP coordinates are needed when:
//! - Converting between GCRS (geocentric celestial) and CIRS (intermediate) frames
//! - Computing Earth Rotation Angle for sidereal time
//! - Implementing the full IAU 2000/2006 transformation chain
//!
//! For most high-precision applications, you'll extract CIP coordinates from a
//! precession-nutation matrix rather than computing them directly.
//!
//! # Coordinate ranges
//!
//! X and Y are stored in radians. X grows by about 2000 arcseconds per century, so in
//! 2026 it is about 2.5e-3 radians (523 arcseconds) and Y about 3e-5 radians. The
//! validation threshold of 0.2 radians (~11 degrees) catches invalid matrices while
//! allowing for the drift over the models' 20-century range, where X reaches about 0.19.

use crate::angle::Angle;
use crate::errors::{AstroError, AstroResult};
use crate::matrix::RotationMatrix3;

/// Position of the Celestial Intermediate Pole in the GCRS.
///
/// X and Y are the direction cosines of the CIP unit vector projected onto
/// the GCRS equatorial plane. They're extracted from elements `[2][0]` and `[2][1]`
/// of the NPB (nutation-precession-bias) matrix.
///
/// Units are radians internally. Use [`to_arcseconds`](Self::to_arcseconds) for display.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CipCoordinates {
    pub x: f64,
    pub y: f64,
}

impl CipCoordinates {
    /// Creates CIP coordinates from X and Y values in radians.
    ///
    /// No validation is performed. For coordinates extracted from a real
    /// precession-nutation matrix, use [`from_npb_matrix`](Self::from_npb_matrix).
    pub fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    /// Extracts CIP coordinates from a nutation-precession-bias matrix.
    ///
    /// The NPB matrix transforms GCRS to mean-of-date coordinates. X and Y
    /// are taken from the third row (elements `[2][0]` and `[2][1]`), which
    /// represents the CIP direction in GCRS.
    ///
    /// # Errors
    ///
    /// Returns an error if X or Y exceeds 0.2 radians, indicating the matrix
    /// doesn't represent a valid Earth orientation.
    pub fn from_npb_matrix(npb_matrix: &RotationMatrix3) -> AstroResult<Self> {
        let matrix = npb_matrix.elements();

        let x = matrix[2][0];
        let y = matrix[2][1];

        let in_range = libm::fabs(x) <= 0.2 && libm::fabs(y) <= 0.2;
        if !in_range {
            return Err(AstroError::math_error(
                "CIP coordinate extraction",
                crate::errors::MathErrorKind::InvalidInput,
                &format!(
                    "CIP coordinates out of reasonable range: X={:.6}, Y={:.6}",
                    x, y
                ),
            ));
        }

        Ok(Self { x, y })
    }

    /// Distance of the CIP from the GCRS pole, in radians.
    ///
    /// This is sqrt(X^2 + Y^2), useful for gauging the total pole offset.
    pub fn magnitude(&self) -> f64 {
        libm::sqrt(self.x * self.x + self.y * self.y)
    }

    /// Returns (X, Y) converted to degrees.
    pub fn to_degrees(&self) -> (f64, f64) {
        (
            Angle::from_radians(self.x).degrees(),
            Angle::from_radians(self.y).degrees(),
        )
    }

    /// Returns (X, Y) converted to arcseconds.
    ///
    /// Arcseconds are the conventional unit for reporting CIP coordinates
    /// in publications and IERS bulletins.
    pub fn to_arcseconds(&self) -> (f64, f64) {
        (
            Angle::from_radians(self.x).arcseconds(),
            Angle::from_radians(self.y).arcseconds(),
        )
    }
}

impl std::fmt::Display for CipCoordinates {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (x_as, y_as) = self.to_arcseconds();
        write!(f, "CIP(X={:.3}\", Y={:.3}\")", x_as, y_as)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::RotationMatrix3;

    #[test]
    fn test_cip_coordinates_creation() {
        let cip = CipCoordinates::new(1e-6, -2e-6);
        assert_eq!(cip.x, 1e-6);
        assert_eq!(cip.y, -2e-6);
    }

    #[test]
    fn test_cip_magnitude() {
        let cip = CipCoordinates::new(3e-6, 4e-6);
        assert_eq!(cip.magnitude(), 5e-6);
    }

    // Inputs where the raw RAD_TO_DEG product (and RAD_TO_DEG * 3600) lands 1 ULP off the
    // correctly rounded conversion.
    #[test]
    fn test_cip_unit_conversions_are_correctly_rounded() {
        let cip = CipCoordinates::new(0.003, 0.006);
        assert_eq!(cip.to_degrees(), (0.17188733853924695, 0.3437746770784939));
        let cip = CipCoordinates::new(1e-7, 2e-7);
        assert_eq!(
            cip.to_arcseconds(),
            (0.020626480624709634, 0.04125296124941927)
        );
    }

    #[test]
    fn test_cip_display() {
        let cip = CipCoordinates::new(1e-6, -1e-6);
        let display = format!("{}", cip);
        assert!(display.contains("CIP"));
        assert!(display.contains("0.206")); // ~1e-6 radians in arcseconds
    }

    #[test]
    fn test_cip_from_identity_matrix() {
        let identity = RotationMatrix3::identity();
        let cip = CipCoordinates::from_npb_matrix(&identity).unwrap();
        assert_eq!(cip.x, 0.0);
        assert_eq!(cip.y, 0.0);
    }

    #[test]
    fn test_cip_validation_error() {
        // CIP X is matrix[2][0]; a 0.3 rad tilt puts sin(0.3) there, past the 0.2 rad limit.
        let mut invalid_matrix = RotationMatrix3::identity();
        invalid_matrix.rotate_y(0.3);

        let result = CipCoordinates::from_npb_matrix(&invalid_matrix);
        assert!(result.is_err());

        let error_message = format!("{}", result.unwrap_err());
        assert!(error_message.contains("CIP coordinates out of reasonable range"));
    }

    #[test]
    fn test_cip_reasonable_values() {
        let reasonable_cip = CipCoordinates::new(1e-6, 1e-6);
        assert_eq!(reasonable_cip.x, 1e-6);
        assert_eq!(reasonable_cip.y, 1e-6);
        assert_eq!(reasonable_cip.magnitude(), libm::sqrt(2e-12_f64));
    }

    #[test]
    fn test_from_npb_matrix_rejects_nan() {
        let mut nan = RotationMatrix3::identity();
        nan.rotate_y(f64::NAN);
        assert!(CipCoordinates::from_npb_matrix(&nan).is_err());
    }
}
