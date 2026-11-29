pub mod earth;

use crate::aberration::{
    aberrate, apply_light_deflection, compute_earth_state, observer_motion,
    remove_light_deflection, unaberrate,
};
use crate::distance::Distance;
use crate::eop::record::EopParameters;
use crate::errors::{CoordError, CoordResult};
use crate::frames::cirs::CIRSPosition;
use crate::frames::gcrs::GCRSPosition;
use crate::frames::icrs::ICRSPosition;
use celestial_core::cio::{gcrs_to_cirs_matrix, CioSolution};
use celestial_core::constants::{AU_M, SECONDS_PER_DAY_F64};
use celestial_core::location::Location;
use celestial_core::matrix::{RotationMatrix3, Vector3};
use celestial_core::precession::PrecessionIAU2006;
use celestial_core::utils::jd_to_centuries;
use celestial_time::scales::tt::TT;
use celestial_time::transforms::nutation::NutationCalculator;
use earth::EarthRotation;

// One AU per day, in metres per second.
const AU_PER_DAY_M_PER_S: f64 = AU_M / SECONDS_PER_DAY_F64;

// Everything about the Earth's position, motion and orientation that the
// ICRS, GCRS and CIRS conversions need at one epoch, computed once.
#[derive(Debug, Clone, PartialEq)]
pub struct Astrom {
    epoch: TT,
    sun_to_observer: Vector3,
    sun_distance_au: f64,
    velocity_c: Vector3,
    bm1: f64,
    gcrs_to_cirs: RotationMatrix3,
}

impl Astrom {
    pub fn new(epoch: &TT) -> CoordResult<Self> {
        let gcrs_to_cirs = celestial_to_intermediate(epoch, None)?;
        Self::with_observer(epoch, gcrs_to_cirs, Vector3::zeros(), Vector3::zeros())
    }

    pub fn with_eop(epoch: &TT, eop: &EopParameters) -> CoordResult<Self> {
        let gcrs_to_cirs = celestial_to_intermediate(epoch, Some(eop))?;
        Self::with_observer(epoch, gcrs_to_cirs, Vector3::zeros(), Vector3::zeros())
    }

    // For an observer at `site` rather than the geocentre. Light deflection
    // uses the observer's distance from the Sun, and aberration uses the
    // Earth's barycentric velocity plus the site's velocity from the Earth's
    // rotation, which adds diurnal aberration of up to 0.32".
    pub fn for_site(epoch: &TT, eop: &EopParameters, site: &Location) -> CoordResult<Self> {
        let gcrs_to_cirs = celestial_to_intermediate(epoch, Some(eop))?;
        let (p, v) = EarthRotation::new(epoch, eop)?.site_motion(site)?;
        let cirs_to_gcrs = gcrs_to_cirs.transpose();
        let position_au = (cirs_to_gcrs * p) / AU_M;
        let velocity_au_day = (cirs_to_gcrs * v) / AU_PER_DAY_M_PER_S;
        Self::with_observer(epoch, gcrs_to_cirs, position_au, velocity_au_day)
    }

    // `position_au` and `velocity_au_day` are the observer's geocentric
    // position and velocity in GCRS axes; zero for the geocentre.
    fn with_observer(
        epoch: &TT,
        gcrs_to_cirs: RotationMatrix3,
        position_au: Vector3,
        velocity_au_day: Vector3,
    ) -> CoordResult<Self> {
        let earth = compute_earth_state(epoch)?;
        let sun_to_observer = earth.heliocentric_position + position_au;
        let (velocity_c, bm1) = observer_motion(earth.barycentric_velocity + velocity_au_day);
        Ok(Self {
            epoch: *epoch,
            sun_to_observer: sun_to_observer.normalize()?,
            sun_distance_au: sun_to_observer.magnitude(),
            velocity_c,
            bm1,
            gcrs_to_cirs,
        })
    }

    pub fn epoch(&self) -> TT {
        self.epoch
    }

    // Unit vector from the Sun to the observer, BCRS axes.
    pub fn sun_to_observer(&self) -> Vector3 {
        self.sun_to_observer
    }

    pub fn sun_distance_au(&self) -> f64 {
        self.sun_distance_au
    }

    // The observer's barycentric velocity in units of c.
    pub fn velocity_c(&self) -> Vector3 {
        self.velocity_c
    }

    // sqrt(1 - v²) for `velocity_c`: the reciprocal of the Lorentz factor.
    pub fn bm1(&self) -> f64 {
        self.bm1
    }

    pub fn icrs_to_gcrs(&self, icrs: &ICRSPosition) -> CoordResult<GCRSPosition> {
        let mut gcrs = GCRSPosition::from_unit_vector(self.apparent(icrs)?, self.epoch)?;
        if let Some(distance) = icrs.distance() {
            gcrs.set_distance(distance);
        }
        Ok(gcrs)
    }

    pub fn gcrs_to_icrs(&self, gcrs: &GCRSPosition) -> CoordResult<ICRSPosition> {
        check_epoch(self.epoch, gcrs.epoch())?;
        let mut icrs = ICRSPosition::from_unit_vector(self.natural(gcrs.unit_vector())?)?;
        if let Some(distance) = gcrs.distance() {
            icrs.set_distance(distance);
        }
        Ok(icrs)
    }

    pub fn gcrs_to_cirs(&self, gcrs: &GCRSPosition) -> CoordResult<CIRSPosition> {
        check_epoch(self.epoch, gcrs.epoch())?;
        self.cirs_from_gcrs_vector(gcrs.unit_vector(), gcrs.distance())
    }

    pub fn cirs_to_gcrs(&self, cirs: &CIRSPosition) -> CoordResult<GCRSPosition> {
        check_epoch(self.epoch, cirs.epoch())?;
        let p = self.gcrs_to_cirs.transpose() * cirs.unit_vector();
        let mut gcrs = GCRSPosition::from_unit_vector(p, self.epoch)?;
        if let Some(distance) = cirs.distance() {
            gcrs.set_distance(distance);
        }
        Ok(gcrs)
    }

    pub fn icrs_to_cirs(&self, icrs: &ICRSPosition) -> CoordResult<CIRSPosition> {
        self.cirs_from_gcrs_vector(self.apparent(icrs)?, icrs.distance())
    }

    pub fn cirs_to_icrs(&self, cirs: &CIRSPosition) -> CoordResult<ICRSPosition> {
        check_epoch(self.epoch, cirs.epoch())?;
        let p = self.gcrs_to_cirs.transpose() * cirs.unit_vector();
        let mut icrs = ICRSPosition::from_unit_vector(self.natural(p)?)?;
        if let Some(distance) = cirs.distance() {
            icrs.set_distance(distance);
        }
        Ok(icrs)
    }

    // ICRS catalogue direction to the GCRS direction seen from the geocentre:
    // light deflection by the Sun, then annual aberration.
    fn apparent(&self, icrs: &ICRSPosition) -> CoordResult<Vector3> {
        let p = icrs.unit_vector().normalize()?;
        let deflected = apply_light_deflection(p, self.sun_to_observer, self.sun_distance_au);
        Ok(aberrate(
            deflected,
            self.velocity_c,
            self.sun_distance_au,
            self.bm1,
        ))
    }

    fn natural(&self, apparent: Vector3) -> CoordResult<Vector3> {
        let deflected = unaberrate(apparent, self.velocity_c, self.sun_distance_au, self.bm1)?;
        remove_light_deflection(deflected, self.sun_to_observer, self.sun_distance_au)
    }

    fn cirs_from_gcrs_vector(
        &self,
        p: Vector3,
        distance: Option<Distance>,
    ) -> CoordResult<CIRSPosition> {
        let mut cirs = CIRSPosition::from_unit_vector(self.gcrs_to_cirs * p, self.epoch)?;
        if let Some(distance) = distance {
            cirs.set_distance(distance);
        }
        Ok(cirs)
    }
}

fn check_epoch(context: TT, epoch: TT) -> CoordResult<()> {
    if epoch == context {
        return Ok(());
    }
    Err(CoordError::invalid_coordinate(format!(
        "position epoch {epoch:?} does not match the context epoch {context:?}"
    )))
}

// IAU 2006/2000A GCRS-to-CIRS matrix. With EOP, the observed celestial pole
// offsets dX and dY are added to the model CIP; s stays the model value.
fn celestial_to_intermediate(
    epoch: &TT,
    eop: Option<&EopParameters>,
) -> CoordResult<RotationMatrix3> {
    let jd = epoch.to_julian_date();
    let t = jd_to_centuries(jd.jd1(), jd.jd2());
    let nutation = epoch.nutation_iau2006a()?;
    let npb = PrecessionIAU2006::new().npb_matrix_iau2006a(
        t,
        nutation.nutation_longitude(),
        nutation.nutation_obliquity(),
    )?;
    let cio = CioSolution::calculate(&npb, t)?;
    let (x, y) = match eop {
        Some(eop) => (
            eop.corrected_cip_x(cio.cip.x),
            eop.corrected_cip_y(cio.cip.y),
        ),
        None => (cio.cip.x, cio.cip.y),
    };
    Ok(gcrs_to_cirs_matrix(x, y, cio.s)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eop::record::EopRecord;
    use celestial_core::constants::MJD_ZERO_POINT;
    use celestial_time::scales::conversions::{ToTAI, ToTT};
    use celestial_time::scales::utc::utc_from_calendar;

    fn north_site() -> Location {
        Location::from_degrees(39.007222, -104.881, 1840.0).unwrap()
    }

    fn july_2024() -> (TT, f64) {
        let utc = utc_from_calendar(2024, 7, 14, 4, 17, 31.25).unwrap();
        let jd = utc.to_julian_date();
        let mjd = jd.jd1() - MJD_ZERO_POINT + jd.jd2();
        (utc.to_tai().unwrap().to_tt().unwrap(), mjd)
    }

    // eraApco13 with UT1-UTC -0.1234567 s, x_p 0.1234567", y_p 0.3456789".
    #[test]
    fn site_astrom_matches_erfa_apco13() {
        let (tt, mjd) = july_2024();
        let eop = EopRecord::new(mjd, 0.1234567, 0.3456789, -0.1234567)
            .unwrap()
            .to_parameters();
        let astrom = Astrom::for_site(&tt, &eop, &north_site()).unwrap();
        assert_eq!(
            astrom.sun_to_observer(),
            Vector3::new(
                0.37288584979677325,
                -0.8513453968495343,
                -0.3690083444645219
            )
        );
        assert_eq!(astrom.sun_distance_au(), 1.0165027078850666);
        assert_eq!(
            astrom.velocity_c(),
            Vector3::new(
                9.174834778833092e-5,
                3.32734512255452e-5,
                1.4587618819053157e-5
            )
        );
        assert_eq!(astrom.bm1(), 0.9999999951311597);
    }

    #[test]
    fn site_astrom_rejects_stale_eop() {
        let (tt, mjd) = july_2024();
        let stale = EopRecord::new(mjd - 2.0, 0.0, 0.0, 0.0)
            .unwrap()
            .to_parameters();
        assert!(Astrom::for_site(&tt, &stale, &north_site()).is_err());
    }
}
