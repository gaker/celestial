use std::sync::Arc;

use celestial_coords::eop::EopProvider;
use celestial_coords::frames::icrs::ICRSPosition;
use celestial_core::location::Location;
use celestial_time::scales::utc::UTC;

use crate::astrometry::Refraction;
use crate::error::Result;
use crate::frames::{MountReading, PierSide, VerticalAnchor};
use crate::model::Model;
use crate::site_frame::{utc_mjd, SiteFrame};

// Applies a pointing model at a site: where to send the mount for a star,
// and where a mount reading really points. `eop` gives UT1-UTC and polar
// motion for each UTC a method is given; without it they are zero. A UTC
// outside the provider's table is an error.
#[derive(Clone)]
pub struct Pointer {
    pub model: Model,
    pub site: Location,
    pub refraction: Refraction,
    pub eop: Option<Arc<EopProvider>>,
}

impl std::fmt::Debug for Pointer {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Pointer")
            .field("model", &self.model)
            .field("site", &self.site)
            .field("refraction", &self.refraction)
            .field(
                "eop",
                &self.eop.as_ref().map(|provider| provider.time_span()),
            )
            .finish()
    }
}

impl Pointer {
    // The mount reading on pier side `side` that points at the ICRS
    // direction `target` at `utc`: ICRS to the apparent place, refraction
    // added, then `Model::sky_to_mount`. The caller chooses the side.
    pub fn mount_for(
        &self,
        target: &ICRSPosition,
        utc: &UTC,
        side: PierSide,
    ) -> Result<MountReading> {
        let latitude = self.site.latitude();
        let apparent = self.frame(utc)?.apparent(target)?;
        let observed = apparent.observed(latitude, &self.refraction)?;
        self.model.sky_to_mount(observed, side, latitude)
    }

    // The ICRS direction the mount points at when it reads `reading` at
    // `utc`: `Model::mount_to_sky` at the fixed point, which `sky_to_mount`
    // inverts, then refraction removed and the apparent place taken to ICRS.
    pub fn sky_for(&self, reading: MountReading, utc: &UTC) -> Result<ICRSPosition> {
        let latitude = self.site.latitude();
        let observed = self
            .model
            .mount_to_sky(reading, VerticalAnchor::FixedPoint, latitude)?;
        let apparent = observed.apparent(latitude, &self.refraction)?;
        self.frame(utc)?.icrs(apparent)
    }

    fn frame(&self, utc: &UTC) -> Result<SiteFrame> {
        let eop = match &self.eop {
            Some(provider) => Some(provider.get(utc_mjd(utc)?)?),
            None => None,
        };
        SiteFrame::new(utc, &self.site, eop.as_ref())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evaluate::INVERSE_TOLERANCE;
    use crate::model::model_from_names;
    use celestial_core::angle::Angle;
    use celestial_core::constants::ARCSEC_TO_RAD;
    use celestial_time::scales::utc::utc_from_calendar;

    fn site() -> Location {
        Location::from_degrees(39.007222, -104.881, 1840.0).unwrap()
    }

    fn utc() -> UTC {
        utc_from_calendar(2024, 7, 14, 4, 17, 31.25).unwrap()
    }

    fn refraction() -> Refraction {
        Refraction::new(52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD).unwrap()
    }

    // The 6-term cgx-l fit, rounded, plus a tube flexure and a harmonic.
    fn model() -> Model {
        let mut terms = model_from_names(&["IH", "ID", "NP", "CH", "ME", "MA", "TF", "HDSH"]);
        let values = [
            -18808.9, -3443.5, -608.9, -1385.1, 471.4, -3063.3, 164.3, 25.0,
        ];
        for (term, value) in terms.iter_mut().zip(values) {
            term.value = value;
        }
        Model::new(terms).unwrap()
    }

    fn pointer(model: Model) -> Pointer {
        Pointer {
            model,
            site: site(),
            refraction: refraction(),
            eop: None,
        }
    }

    // ICRS RA (hours) and Dec (degrees), all above 25 deg elevation at the
    // site and time.
    fn stars() -> Vec<ICRSPosition> {
        [
            (19.0, 45.0),
            (17.6, -10.0),
            (14.5, 20.0),
            (2.53, 89.26),
            (22.0, 70.0),
        ]
        .iter()
        .map(|&(ra, dec)| {
            ICRSPosition::new(Angle::from_hours(ra), Angle::from_degrees(dec)).unwrap()
        })
        .collect()
    }

    #[test]
    fn sky_for_inverts_mount_for_on_both_pier_sides() {
        let pointer = pointer(model());
        let mut largest = 0.0_f64;
        for star in stars() {
            for side in [PierSide::Normal, PierSide::BeyondPole] {
                let reading = pointer.mount_for(&star, &utc(), side).unwrap();
                assert_eq!(reading.pier_side(), side);
                let back = pointer.sky_for(reading, &utc()).unwrap();
                let miss = star.angular_separation(&back).radians();
                largest = largest.max(miss);
                assert!(miss <= INVERSE_TOLERANCE, "{side:?}: {miss} rad");
            }
        }
        eprintln!("largest round-trip miss {largest:e} rad");
    }

    // With no terms, sky_to_mount's Newton iteration returns the target to
    // within its tolerance; for one of these stars the declination is 1 ulp
    // off, so the reading is compared with the target to that tolerance.
    #[test]
    fn empty_model_points_at_the_refracted_apparent_place() {
        let pointer = pointer(Model::default());
        let latitude = site().latitude();
        for star in stars() {
            let reading = pointer.mount_for(&star, &utc(), PierSide::Normal).unwrap();
            let frame = SiteFrame::new(&utc(), &site(), None).unwrap();
            let apparent = frame.apparent(&star).unwrap();
            let observed = apparent.observed(latitude, &refraction()).unwrap();
            let expected = Model::default()
                .sky_to_mount(observed, PierSide::Normal, latitude)
                .unwrap();
            assert_eq!(reading, expected);
            let miss = libm::hypot(reading.h() - observed.h(), reading.d() - observed.d());
            assert!(miss <= INVERSE_TOLERANCE, "{miss} rad");
        }
    }

    #[test]
    fn the_model_moves_the_mount_away_from_the_star() {
        let star = &stars()[0];
        let plain = pointer(Model::default()).mount_for(star, &utc(), PierSide::Normal);
        let modelled = pointer(model()).mount_for(star, &utc(), PierSide::Normal);
        assert_ne!(plain.unwrap(), modelled.unwrap());
    }

    // Two records a day apart, with different UT1-UTC and polar motion.
    fn provider() -> Arc<EopProvider> {
        use celestial_coords::eop::record::EopRecord;
        let records = vec![
            EopRecord::new(60505.0, 0.1234567, 0.3456789, -0.1234567).unwrap(),
            EopRecord::new(60506.0, 0.1334567, 0.3356789, -0.1244567).unwrap(),
        ];
        Arc::new(EopProvider::from_records(records).unwrap())
    }

    // Each UTC gets the provider's EOP for that instant: the reading equals
    // the one from a frame built with that EOP, and differs between two
    // times whose EOP differ.
    #[test]
    fn eop_is_looked_up_for_each_utc() {
        let with_eop = Pointer {
            eop: Some(provider()),
            ..pointer(model())
        };
        let star = &stars()[0];
        let latitude = site().latitude();
        for (hour, minute) in [(4, 17), (20, 45)] {
            let utc = utc_from_calendar(2024, 7, 14, hour, minute, 31.25).unwrap();
            let eop = provider().get(utc_mjd(&utc).unwrap()).unwrap();
            let reading = with_eop.mount_for(star, &utc, PierSide::Normal).unwrap();
            let frame = SiteFrame::new(&utc, &site(), Some(&eop)).unwrap();
            let apparent = frame.apparent(star).unwrap();
            let observed = apparent.observed(latitude, &refraction()).unwrap();
            let expected = model()
                .sky_to_mount(observed, PierSide::Normal, latitude)
                .unwrap();
            assert_eq!(reading, expected, "{hour}:{minute}");
            let without = pointer(model()).mount_for(star, &utc, PierSide::Normal);
            assert_ne!(reading, without.unwrap());
        }
    }

    #[test]
    fn a_utc_outside_the_eop_table_is_an_error() {
        let pointer = Pointer {
            eop: Some(provider()),
            ..pointer(model())
        };
        let late = utc_from_calendar(2024, 7, 20, 0, 0, 0.0).unwrap();
        assert!(pointer
            .mount_for(&stars()[0], &late, PierSide::Normal)
            .is_err());
        let reading = MountReading::new(0.3, 0.7).unwrap();
        assert!(pointer.sky_for(reading, &late).is_err());
    }
}
