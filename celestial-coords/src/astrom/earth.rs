use super::check_epoch;
use crate::eop::record::EopParameters;
use crate::errors::{CoordError, CoordResult};
use crate::frames::cirs::CIRSPosition;
use crate::frames::itrs::ITRSPosition;
use crate::frames::tirs::TIRSPosition;
use crate::frames::topocentric::HourAnglePosition;
use celestial_core::angle::{wrap_0_2pi, Angle};
use celestial_core::constants::{ARCSEC_TO_RAD, MJD_ZERO_POINT, SECONDS_PER_DAY_F64, TWOPI};
use celestial_core::location::Location;
use celestial_core::matrix::{RotationMatrix3, Vector3};
use celestial_core::utils::jd_to_centuries;
use celestial_time::scales::conversions::utc_ut1::ToUT1WithDUT1;
use celestial_time::scales::conversions::{ToTAI, ToUTC};
use celestial_time::scales::tt::TT;
use celestial_time::transforms::rotation::earth_rotation_angle;

// UT1-UTC changes by up to a few milliseconds a day, so a record more than a
// day from the epoch is treated as missing rather than silently used.
const MAX_EOP_AGE_DAYS: f64 = 1.0;

// The Earth's rotation rate in radians per second of UT1: the rate of the
// IERS 2003 Earth rotation angle, 1.00273781191135448 turns per UT1 day.
const ROTATION_RATE: f64 = 1.002_737_811_911_354_6 * TWOPI / SECONDS_PER_DAY_F64;

// The Earth's orientation at one epoch: the Earth rotation angle that turns
// CIRS into TIRS, and the polar motion that turns TIRS into ITRS. `s_prime`
// is the TIO locator, and `x_p` and `y_p` are the pole coordinates in
// radians.
#[derive(Debug, Clone, PartialEq)]
pub struct EarthRotation {
    epoch: TT,
    era: f64,
    s_prime: f64,
    x_p: f64,
    y_p: f64,
    cirs_to_tirs: RotationMatrix3,
    tirs_to_itrs: RotationMatrix3,
}

impl EarthRotation {
    pub fn new(epoch: &TT, eop: &EopParameters) -> CoordResult<Self> {
        check_eop(epoch, eop)?;
        let era = earth_rotation_angle_at(epoch, eop.ut1_utc)?;
        let mut cirs_to_tirs = RotationMatrix3::identity();
        cirs_to_tirs.rotate_z(era);
        let s_prime = tio_locator(epoch);
        let (x_p, y_p) = (eop.x_p * ARCSEC_TO_RAD, eop.y_p * ARCSEC_TO_RAD);
        Ok(Self {
            epoch: *epoch,
            era,
            s_prime,
            x_p,
            y_p,
            cirs_to_tirs,
            tirs_to_itrs: polar_motion(s_prime, x_p, y_p),
        })
    }

    pub fn epoch(&self) -> TT {
        self.epoch
    }

    pub fn era(&self) -> f64 {
        self.era
    }

    pub fn cirs_to_tirs(&self, cirs: &CIRSPosition) -> CoordResult<TIRSPosition> {
        check_epoch(self.epoch, cirs.epoch())?;
        let p = match cirs.distance() {
            Some(distance) => cirs.unit_vector() * distance.au(),
            None => cirs.unit_vector(),
        };
        TIRSPosition::from_position_vector(self.cirs_to_tirs * p, self.epoch)
    }

    pub fn tirs_to_cirs(&self, tirs: &TIRSPosition) -> CoordResult<CIRSPosition> {
        check_epoch(self.epoch, tirs.epoch())?;
        let p = self.cirs_to_tirs.transpose() * tirs.position_vector();
        CIRSPosition::from_unit_vector(p, self.epoch)
    }

    pub fn tirs_to_itrs(&self, tirs: &TIRSPosition) -> CoordResult<ITRSPosition> {
        check_epoch(self.epoch, tirs.epoch())?;
        let p = self.tirs_to_itrs * tirs.position_vector();
        ITRSPosition::from_position_vector(p, self.epoch)
    }

    pub fn itrs_to_tirs(&self, itrs: &ITRSPosition) -> CoordResult<TIRSPosition> {
        check_epoch(self.epoch, itrs.epoch())?;
        let p = self.tirs_to_itrs.transpose() * itrs.position_vector();
        TIRSPosition::from_position_vector(p, self.epoch)
    }

    // The geocentric position (m) and velocity (m/s) of a site fixed to the
    // ITRS, in CIRS axes: the WGS84 site vector turned back through polar
    // motion and the Earth rotation angle, moving at the rotation rate about
    // the CIRS pole.
    pub(crate) fn site_motion(&self, site: &Location) -> CoordResult<(Vector3, Vector3)> {
        let itrs = ITRSPosition::from_geodetic(
            site.longitude_angle(),
            site.latitude_angle(),
            site.height(),
            self.epoch,
        )?;
        let tirs = self.tirs_to_itrs.transpose() * itrs.position_vector();
        let p = self.cirs_to_tirs.transpose() * tirs;
        let v = Vector3::new(-p.y, p.x, 0.0) * ROTATION_RATE;
        Ok((p, v))
    }

    // The hour angle and declination about the ITRS pole, measured from the
    // observer's meridian: the CIRS place turned by the local Earth rotation
    // angle, then by polar motion about the local meridian.
    pub fn cirs_to_hour_angle(
        &self,
        cirs: &CIRSPosition,
        observer: &Location,
    ) -> CoordResult<HourAnglePosition> {
        check_epoch(self.epoch, cirs.epoch())?;
        let local = self.local_frame(observer)?;
        let minus_ha = cirs.ra().radians() - local.era;
        let v = local.polar_motion * Vector3::from_spherical(minus_ha, cirs.dec().radians());
        let (minus_ha, dec) = v.to_spherical();
        let mut position = HourAnglePosition::new(
            Angle::from_radians(-minus_ha),
            Angle::from_radians(dec),
            *observer,
            self.epoch,
        )?;
        if let Some(distance) = cirs.distance() {
            position.set_distance(distance);
        }
        Ok(position)
    }

    pub fn hour_angle_to_cirs(&self, position: &HourAnglePosition) -> CoordResult<CIRSPosition> {
        check_epoch(self.epoch, position.epoch())?;
        let local = self.local_frame(position.observer())?;
        let v = Vector3::from_spherical(
            -position.hour_angle().radians(),
            position.declination().radians(),
        );
        let (minus_ha, dec) = (local.polar_motion.transpose() * v).to_spherical();
        let ra = wrap_0_2pi(local.era + minus_ha)?;
        let mut cirs = CIRSPosition::new(
            Angle::from_radians(ra),
            Angle::from_radians(dec),
            self.epoch,
        )?;
        if let Some(distance) = position.distance() {
            cirs.set_distance(distance);
        }
        Ok(cirs)
    }

    // The CIRS-to-ITRS rotation followed by a turn by the observer's east
    // longitude, split into a rotation about the CIP by the local Earth
    // rotation angle and a residual rotation: the polar motion with respect
    // to the local meridian.
    fn local_frame(&self, observer: &Location) -> CoordResult<LocalFrame> {
        let mut r = RotationMatrix3::identity();
        r.rotate_z(self.era + self.s_prime);
        r.rotate_y(-self.x_p);
        r.rotate_x(-self.y_p);
        r.rotate_z(observer.longitude());
        let e = r.elements();
        let (a, b) = (e[0][0], e[0][1]);
        let era = if a != 0.0 || b != 0.0 {
            libm::atan2(b, a)
        } else {
            0.0
        };
        let x_p = libm::atan2(e[0][2], libm::sqrt(a * a + b * b));
        let y_p = if e[1][2] != 0.0 || e[2][2] != 0.0 {
            -libm::atan2(e[1][2], e[2][2])
        } else {
            0.0
        };
        let (sx, cx) = libm::sincos(x_p);
        let (sy, cy) = libm::sincos(y_p);
        let polar_motion = RotationMatrix3::from_array([
            [cx, 0.0, sx],
            [sx * sy, cy, -(cx * sy)],
            [-(sx * cy), sy, cx * cy],
        ])?;
        Ok(LocalFrame { era, polar_motion })
    }
}

// `era` is the angle from the CIO to the observer's meridian. `polar_motion`
// turns a direction in -HA,Dec axes about the CIP to the same axes about the
// ITRS pole.
struct LocalFrame {
    era: f64,
    polar_motion: RotationMatrix3,
}

fn check_eop(epoch: &TT, eop: &EopParameters) -> CoordResult<()> {
    let age = epoch.to_julian_date().to_f64() - (eop.mjd + MJD_ZERO_POINT);
    if age.is_nan() || libm::fabs(age) > MAX_EOP_AGE_DAYS {
        return Err(CoordError::data_unavailable(format!(
            "EOP record at MJD {} is more than {MAX_EOP_AGE_DAYS} day from the epoch",
            eop.mjd
        )));
    }
    for (name, value) in [("UT1-UTC", eop.ut1_utc), ("x_p", eop.x_p), ("y_p", eop.y_p)] {
        if !value.is_finite() {
            return Err(CoordError::invalid_coordinate(format!(
                "EOP {name} {value} is not finite"
            )));
        }
    }
    Ok(())
}

fn earth_rotation_angle_at(epoch: &TT, ut1_utc: f64) -> CoordResult<f64> {
    let ut1 = epoch.to_tai()?.to_utc()?.to_ut1_with_dut1(ut1_utc)?;
    Ok(earth_rotation_angle(&ut1.to_julian_date())?)
}

// The TIO locator s' from its IERS 2003 linear model, -47 microarcseconds
// per Julian century of TT.
fn tio_locator(epoch: &TT) -> f64 {
    let jd = epoch.to_julian_date();
    -47e-6 * jd_to_centuries(jd.jd1(), jd.jd2()) * ARCSEC_TO_RAD
}

// W = R1(-yp) R2(-xp) R3(s').
fn polar_motion(s_prime: f64, xp: f64, yp: f64) -> RotationMatrix3 {
    let mut w = RotationMatrix3::identity();
    w.rotate_z(s_prime);
    w.rotate_y(-xp);
    w.rotate_x(-yp);
    w
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eop::record::EopRecord;
    use celestial_core::constants::{J2000_JD, MJD_ZERO_POINT};
    use celestial_core::matrix::Vector3;

    fn eop_at_j2000(ut1_utc: f64) -> EopParameters {
        EopRecord::new(J2000_JD - MJD_ZERO_POINT, 0.0, 0.0, ut1_utc)
            .unwrap()
            .to_parameters()
    }

    #[test]
    fn era_matches_erfa_at_j2000() {
        // eraTttai, eraTaiutc, eraUtcut1 with DUT1 = 0.3 s, then eraEra00.
        let rotation = EarthRotation::new(&TT::j2000(), &eop_at_j2000(0.3)).unwrap();
        assert_eq!(rotation.era(), 4.890302717983435);
    }

    #[test]
    fn cirs_origin_turns_westward_by_era() {
        let epoch = TT::j2000();
        let rotation = EarthRotation::new(&epoch, &eop_at_j2000(0.3)).unwrap();
        let origin =
            CIRSPosition::new(Angle::from_radians(0.0), Angle::from_radians(0.0), epoch).unwrap();

        let tirs = rotation.cirs_to_tirs(&origin).unwrap();

        let (s, c) = libm::sincos(rotation.era());
        assert_eq!(tirs.position_vector(), Vector3::new(c, -s, 0.0));
    }

    fn north_site() -> Location {
        Location::from_degrees(39.007222, -104.881, 1840.0).unwrap()
    }

    // 2024-07-14 04:17:31.25 UTC, with UT1-UTC -0.1234567 s, x_p 0.1234567"
    // and y_p 0.3456789".
    fn july_2024() -> (TT, EopParameters) {
        use celestial_time::scales::conversions::ToTT;
        use celestial_time::scales::utc::utc_from_calendar;
        let utc = utc_from_calendar(2024, 7, 14, 4, 17, 31.25).unwrap();
        let jd = utc.to_julian_date();
        let mjd = jd.jd1() - MJD_ZERO_POINT + jd.jd2();
        let eop = EopRecord::new(mjd, 0.1234567, 0.3456789, -0.1234567)
            .unwrap()
            .to_parameters();
        (utc.to_tai().unwrap().to_tt().unwrap(), eop)
    }

    // CIRS (ra, dec), then the hour angle and declination from eraApco13 at
    // zero pressure and eraAtioq with the site latitude set to 90 degrees:
    // the place after the Earth rotation angle and polar motion, with no
    // horizon round trip and no refraction.
    const POLAR_MOTION_CASES: [([f64; 2], [f64; 2]); 3] = [
        ([1.234, 0.567], [-3.1239382113638445, 0.5670014479420674]),
        ([4.0, 1.5], [0.3932253755471536, 1.4999990324838117]),
        ([0.3, -0.9], [-2.1899411123660824, -0.8999999708209253]),
    ];

    #[test]
    fn hour_angle_applies_polar_motion_as_erfa_does() {
        let (tt, eop) = july_2024();
        let rotation = EarthRotation::new(&tt, &eop).unwrap();
        for ([ra, dec], expected) in POLAR_MOTION_CASES {
            let cirs =
                CIRSPosition::new(Angle::from_radians(ra), Angle::from_radians(dec), tt).unwrap();
            let place = rotation.cirs_to_hour_angle(&cirs, &north_site()).unwrap();
            assert_eq!(
                [place.hour_angle().radians(), place.declination().radians()],
                expected,
                "({ra}, {dec})"
            );
        }
    }

    // The places above taken back to CIRS by eraS2c, the transpose of
    // Rx(-ypl) Ry(-xpl) from eraApco13's polar motion, eraC2s and eraAnp:
    // the steps of eraAtoiq without its trip through azimuth and zenith
    // distance. Each trip through a vector moves the place by an ULP or two.
    #[test]
    fn hour_angle_to_cirs_removes_polar_motion() {
        let (tt, eop) = july_2024();
        let rotation = EarthRotation::new(&tt, &eop).unwrap();
        let expected = [
            [1.2339999999999998, 0.5669999999999998],
            [3.9999999999999996, 1.5],
            [0.30000000000000004, -0.8999999999999999],
        ];
        for ((_, [ha, dec]), cirs) in POLAR_MOTION_CASES.into_iter().zip(expected) {
            let place = HourAnglePosition::new(
                Angle::from_radians(ha),
                Angle::from_radians(dec),
                north_site(),
                tt,
            )
            .unwrap();
            let back = rotation.hour_angle_to_cirs(&place).unwrap();
            assert_eq!([back.ra().radians(), back.dec().radians()], cirs);
        }
    }

    #[test]
    fn stale_eop_is_rejected() {
        let eop = EopRecord::new(51542.0, 0.0, 0.0, 0.3)
            .unwrap()
            .to_parameters();
        assert!(EarthRotation::new(&TT::j2000(), &eop).is_err());
    }

    #[test]
    fn position_at_another_epoch_is_rejected() {
        let rotation = EarthRotation::new(&TT::j2000(), &eop_at_j2000(0.3)).unwrap();
        let later = TT::from_julian_date(celestial_time::julian::JulianDate::new(J2000_JD, 0.25));
        let tirs = TIRSPosition::new(1.0, 0.0, 0.0, later).unwrap();
        assert!(rotation.tirs_to_cirs(&tirs).is_err());
        assert!(rotation.tirs_to_itrs(&tirs).is_err());
    }
}
