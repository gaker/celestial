#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use celestial_core::constants::{HALF_PI, PI};

use crate::astrometry::{apparent_hadec, finite, observed_hadec, Refraction};
use crate::error::{Error, Result};

// The side of the pier the telescope is on. Beyond the pole, the mechanical
// declination exceeds 90 degrees in magnitude.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub enum PierSide {
    Normal,
    BeyondPole,
}

// A raw mount reading: mechanical hour angle and declination in radians. A
// declination beyond +-90 degrees means the telescope is beyond the pole, and
// it may reach +-270 degrees.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct MountReading {
    h: f64,
    d: f64,
}

impl MountReading {
    pub fn new(h: f64, d: f64) -> Result<Self> {
        finite("mechanical hour angle", h)?;
        finite("mechanical declination", d)?;
        if libm::fabs(d) > PI + HALF_PI {
            return Err(Error::MechanicalDeclination(d));
        }
        Ok(Self { h, d })
    }

    pub fn h(&self) -> f64 {
        self.h
    }

    pub fn d(&self) -> f64 {
        self.d
    }

    pub fn pier_side(&self) -> PierSide {
        if libm::fabs(self.d) > HALF_PI {
            PierSide::BeyondPole
        } else {
            PierSide::Normal
        }
    }
}

// A refracted topocentric hour angle and declination in radians: where a star
// is seen, or where the model says the mount points.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct ObservedPlace {
    h: f64,
    d: f64,
}

impl ObservedPlace {
    pub fn new(h: f64, d: f64) -> Result<Self> {
        finite("observed hour angle", h)?;
        finite("observed declination", d)?;
        Ok(Self { h, d })
    }

    pub fn h(&self) -> f64 {
        self.h
    }

    pub fn d(&self) -> f64 {
        self.d
    }

    // The place before refraction at a site at `latitude` radians: the
    // inverse of `ApparentPlace::observed`.
    pub fn apparent(&self, latitude: f64, refraction: &Refraction) -> Result<ApparentPlace> {
        let (h, d) = apparent_hadec(self.h, self.d, latitude, refraction)?;
        ApparentPlace::new(h, d)
    }
}

// Where the vertical terms (FLOP, TF, TX) compute their shift. With
// ObservedStar the shift is computed at the observed star, as fitting does.
// With FixedPoint it is computed at the result: the place where computing the
// shift gives the result again, which `sky_to_mount` inverts.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub enum VerticalAnchor {
    ObservedStar(ObservedPlace),
    FixedPoint,
}

// An unrefracted topocentric hour angle and declination in radians: a star's
// apparent place before refraction.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct ApparentPlace {
    h: f64,
    d: f64,
}

impl ApparentPlace {
    pub fn new(h: f64, d: f64) -> Result<Self> {
        finite("apparent hour angle", h)?;
        finite("apparent declination", d)?;
        Ok(Self { h, d })
    }

    pub fn h(&self) -> f64 {
        self.h
    }

    pub fn d(&self) -> f64 {
        self.d
    }

    // The place after refraction at a site at `latitude` radians.
    pub fn observed(&self, latitude: f64, refraction: &Refraction) -> Result<ObservedPlace> {
        let (h, d) = observed_hadec(self.h, self.d, latitude, refraction)?;
        ObservedPlace::new(h, d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mount_reading_checks_finiteness_and_the_declination_range() {
        let limit = PI + HALF_PI;
        assert!(MountReading::new(0.5, limit).is_ok());
        assert!(MountReading::new(0.5, -limit).is_ok());
        assert!(matches!(
            MountReading::new(0.5, 4.8),
            Err(Error::MechanicalDeclination(d)) if d == 4.8
        ));
        assert!(matches!(
            MountReading::new(f64::NAN, 0.2),
            Err(Error::NotFinite { .. })
        ));
        assert!(matches!(
            MountReading::new(0.1, f64::INFINITY),
            Err(Error::NotFinite { .. })
        ));
    }

    #[test]
    fn pier_side_comes_from_the_declination() {
        let side = |d: f64| MountReading::new(2.0, d).unwrap().pier_side();
        assert_eq!(side(HALF_PI), PierSide::Normal);
        assert_eq!(side(-HALF_PI), PierSide::Normal);
        assert_eq!(side(0.3), PierSide::Normal);
        assert_eq!(side(1.9600575607439155), PierSide::BeyondPole);
        assert_eq!(side(-2.979079025550682), PierSide::BeyondPole);
    }

    // Observation 37 of the cgx-l star reduction: the unrefracted place, then
    // the observed place with the cgx-l refraction constants.
    #[test]
    fn removing_refraction_inverts_adding_it() {
        use celestial_core::constants::ARCSEC_TO_RAD;
        let latitude = 0.680804459834877;
        let refraction = Refraction::new(52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD).unwrap();
        let apparent = ApparentPlace::new(2.072074777448936, 1.2568780041391552).unwrap();
        let observed = ObservedPlace::new(2.0709100032933936, 1.2571675791320553).unwrap();
        assert_eq!(apparent.observed(latitude, &refraction).unwrap(), observed);
        // 1 and 2 ulp from `apparent`: the az/el conversions round.
        let removed = observed.apparent(latitude, &refraction).unwrap();
        assert_eq!(
            (removed.h(), removed.d()),
            (2.072074777448935, 1.2568780041391547)
        );
        let none = Refraction::new(0.0, 0.0).unwrap();
        let unrefracted = observed.apparent(latitude, &none).unwrap();
        assert_eq!(unrefracted.observed(latitude, &none).unwrap(), observed);
    }

    #[test]
    fn places_reject_non_finite_values() {
        assert!(ObservedPlace::new(f64::NAN, 0.1).is_err());
        assert!(ObservedPlace::new(0.1, f64::NEG_INFINITY).is_err());
        assert!(ApparentPlace::new(f64::INFINITY, 0.1).is_err());
        assert!(ApparentPlace::new(0.1, f64::NAN).is_err());
        let place = ObservedPlace::new(-1.3, 0.4).unwrap();
        assert_eq!((place.h(), place.d()), (-1.3, 0.4));
    }
}
