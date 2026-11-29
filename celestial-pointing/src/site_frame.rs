use celestial_coords::astrom::earth::EarthRotation;
use celestial_coords::astrom::Astrom;
use celestial_coords::eop::record::{EopParameters, EopRecord};
use celestial_coords::frames::icrs::ICRSPosition;
use celestial_coords::frames::itrs::ITRSPosition;
use celestial_core::angle::wrap_pm_pi;
use celestial_core::constants::MJD_ZERO_POINT;
use celestial_core::location::Location;
use celestial_core::matrix::{RotationMatrix3, Vector3};
use celestial_time::scales::conversions::utc_ut1::ToUT1WithDUT1;
use celestial_time::scales::conversions::{ToTAI, ToTT};
use celestial_time::scales::utc::UTC;
use celestial_time::sidereal::gast::GAST;

use crate::astrometry::finite;
use crate::error::Result;
use crate::frames::ApparentPlace;

// The UTC as a modified Julian date. Fails when it is not finite.
pub(crate) fn utc_mjd(utc: &UTC) -> Result<f64> {
    let jd = utc.to_julian_date();
    finite("UTC Julian date", jd.jd1())?;
    finite("UTC Julian date", jd.jd2())?;
    Ok(jd.jd1() - MJD_ZERO_POINT + jd.jd2())
}

// The Earth's position, motion and orientation at one UTC instant, seen from
// one site: everything that turns an ICRS direction into the site's
// unrefracted hour angle and declination, and back.
//
// ICRS goes to CIRS with light deflection and aberration for the site, whose
// velocity is the Earth's plus its own from the Earth's rotation. CIRS then
// goes through the Earth rotation angle and polar motion to the ITRS, then
// about the polar axis by the site's east longitude to the local hour-angle
// frame, whose x axis is the site's meridian and whose y axis points to hour
// angle -6h. Without EOP, UT1-UTC and polar motion are zero. `last` is the
// local apparent sidereal time.
pub(crate) struct SiteFrame {
    astrom: Astrom,
    rotation: EarthRotation,
    to_local: RotationMatrix3,
    last: f64,
}

impl SiteFrame {
    pub(crate) fn new(utc: &UTC, site: &Location, eop: Option<&EopParameters>) -> Result<Self> {
        let mjd = utc_mjd(utc)?;
        let tt = utc.to_tai()?.to_tt()?;
        let zero;
        let eop = match eop {
            Some(eop) => eop,
            None => {
                zero = EopRecord::new(mjd, 0.0, 0.0, 0.0)?.to_parameters();
                &zero
            }
        };
        let astrom = Astrom::for_site(&tt, eop, site)?;
        let rotation = EarthRotation::new(&tt, eop)?;
        let mut to_local = RotationMatrix3::identity();
        to_local.rotate_z(site.longitude());
        let ut1 = utc.to_ut1_with_dut1(eop.ut1_utc)?;
        let last = GAST::from_ut1_and_tt(&ut1, &tt)?.to_last(site)?;
        Ok(Self {
            astrom,
            rotation,
            to_local,
            last: last.radians(),
        })
    }

    // The local apparent sidereal time in [0, 2pi): the IAU 2006/2000A
    // Greenwich apparent sidereal time, the Earth rotation angle minus the
    // equation of the origins, plus the east longitude. Polar motion does
    // not enter it.
    pub(crate) fn local_angle(&self) -> f64 {
        self.last
    }

    // The unrefracted hour angle and declination of an ICRS direction, the
    // hour angle in [-pi, pi]. Proper motion and parallax are the caller's:
    // `star` is the direction at the observation epoch, and any distance on
    // it is ignored. Diurnal aberration is not applied.
    pub(crate) fn apparent(&self, star: &ICRSPosition) -> Result<ApparentPlace> {
        let direction = ICRSPosition::new(star.ra(), star.dec())?;
        let cirs = self.astrom.icrs_to_cirs(&direction)?;
        let tirs = self.rotation.cirs_to_tirs(&cirs)?;
        let itrs = self.rotation.tirs_to_itrs(&tirs)?;
        let local = self.to_local * itrs.position_vector();
        let (minus_h, d) = local.to_spherical();
        ApparentPlace::new(wrap_pm_pi(-minus_h)?, d)
    }

    // The ICRS direction of an unrefracted hour angle and declination: the
    // inverse of `apparent`.
    pub(crate) fn icrs(&self, place: ApparentPlace) -> Result<ICRSPosition> {
        let local = Vector3::from_spherical(-place.h(), place.d());
        let epoch = self.rotation.epoch();
        let itrs = ITRSPosition::from_position_vector(self.to_local.transpose() * local, epoch)?;
        let tirs = self.rotation.itrs_to_tirs(&itrs)?;
        let cirs = self.rotation.tirs_to_cirs(&tirs)?;
        Ok(self.astrom.cirs_to_icrs(&cirs)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use celestial_core::angle::Angle;
    use celestial_time::julian::JulianDate;
    use celestial_time::scales::utc::utc_from_calendar;

    fn north_site() -> Location {
        Location::from_degrees(39.007222, -104.881, 1840.0).unwrap()
    }

    fn south_site() -> Location {
        Location::from_degrees(-30.2446, -70.7494, 2700.0).unwrap()
    }

    fn eop_at(utc: &UTC) -> EopParameters {
        let jd = utc.to_julian_date();
        let mjd = jd.jd1() - MJD_ZERO_POINT + jd.jd2();
        EopRecord::new(mjd, 0.1234567, 0.3456789, -0.1234567)
            .unwrap()
            .to_parameters()
    }

    fn icrs(ra: f64, dec: f64) -> ICRSPosition {
        ICRSPosition::new(Angle::from_radians(ra), Angle::from_radians(dec)).unwrap()
    }

    // Cases from the erfa-sys comparison with eraAtco13 at zero pressure:
    // site, UTC, whether EOP is given, ICRS RA and Dec, then the hour angle
    // and declination. eraAtco13 gives hour angles that differ by up to
    // 1.4e-15 rad and declinations by up to 2.2e-18 rad: the rounding of its
    // separate angle rotations against the composed matrices here.
    struct Case {
        site: Location,
        utc: UTC,
        with_eop: bool,
        star: (f64, f64),
        place: (f64, f64),
    }

    impl Case {
        fn eop(&self) -> Option<EopParameters> {
            self.with_eop.then(|| eop_at(&self.utc))
        }
    }

    fn cases() -> [Case; 3] {
        let july = utc_from_calendar(2024, 7, 14, 4, 17, 31.25).unwrap();
        let january = utc_from_calendar(2026, 1, 20, 9, 33, 7.5).unwrap();
        [
            Case {
                site: north_site(),
                utc: july,
                with_eop: true,
                star: (0.7899796526839334, 1.5598723110066641),
                place: (-2.8523514786306676, 1.5613445891494329),
            },
            Case {
                site: south_site(),
                utc: january,
                with_eop: false,
                star: (4.60766922526503, -0.6475171524898963),
                place: (-1.2588219530857079, -0.6477960165326437),
            },
            Case {
                site: north_site(),
                utc: january,
                with_eop: true,
                star: (4.267330021126136, 0.004363323129985824),
                place: (-1.5123233773011566, 0.003216405950067148),
            },
        ]
    }

    #[test]
    fn apparent_place_matches_the_erfa_runs() {
        for case in cases() {
            let star = icrs(case.star.0, case.star.1);
            let frame = SiteFrame::new(&case.utc, &case.site, case.eop().as_ref()).unwrap();
            let place = frame.apparent(&star).unwrap();
            assert_eq!((place.h(), place.d()), case.place);
        }
    }

    // The ICRS direction differs from the one the place came from by up to
    // 9.3e-13 rad: CIRS to ICRS removes aberration and light deflection by
    // iteration, as eraAtoc13 does. eraAtoc13 from the same places gives RA
    // within 8.3e-15 rad and declination within 1.2e-16 rad.
    #[test]
    fn icrs_inverts_the_apparent_place() {
        let back = [
            (0.7899796526830072, 1.5598723110066428),
            (4.607669225264699, -0.6475171524898387),
            (4.267330021125753, 0.0043633231298552105),
        ];
        for (case, expected) in cases().into_iter().zip(back) {
            let place = ApparentPlace::new(case.place.0, case.place.1).unwrap();
            let frame = SiteFrame::new(&case.utc, &case.site, case.eop().as_ref()).unwrap();
            let star = frame.icrs(place).unwrap();
            assert_eq!((star.ra().radians(), star.dec().radians()), expected);
        }
    }

    // anp(eraGst06a(UT1, TT) + elong) for each case, with eraUtcut1 and
    // eraUtctai/eraTaitt giving UT1 and TT.
    #[test]
    fn local_angle_is_the_local_apparent_sidereal_time() {
        let expected = [4.398721780044365, 3.356512973733392, 2.7607951721549537];
        for (case, expected) in cases().into_iter().zip(expected) {
            let frame = SiteFrame::new(&case.utc, &case.site, case.eop().as_ref()).unwrap();
            assert_eq!(frame.local_angle(), expected);
        }
    }

    #[test]
    fn rejects_a_non_finite_time_and_stale_eop() {
        let [july, january, _] = cases();
        let (site, utc) = (july.site, july.utc);
        let star = icrs(1.0, 0.5);
        for bad in [f64::NAN, f64::INFINITY] {
            let jd = utc.to_julian_date();
            let utc = UTC::from_julian_date(JulianDate::new(jd.jd1(), bad));
            let frame = SiteFrame::new(&utc, &site, None);
            assert!(frame.as_ref().map_or(true, |f| f.apparent(&star).is_err()));
            let place = ApparentPlace::new(0.1, 0.2).unwrap();
            assert!(frame.map_or(true, |f| f.icrs(place).is_err()));
        }
        let stale = eop_at(&january.utc);
        let frame = SiteFrame::new(&utc, &site, Some(&stale));
        assert!(frame.map_or(true, |f| f.apparent(&star).is_err()));
    }
}
