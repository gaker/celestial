use std::collections::HashSet;
use std::path::Path;

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use celestial_coords::eop::record::EopParameters;
use celestial_coords::frames::icrs::ICRSPosition;
use celestial_core::constants::{DEG_TO_RAD, HALF_PI};
use celestial_core::location::Location;
use celestial_time::scales::utc::UTC;

use crate::astrometry::{hadec_to_azel, Refraction, RunRefraction};
use crate::error::{Error, Result};
use crate::evaluate::{model_sky, ParsedTerm};
use crate::frames::{ApparentPlace, MountReading, ObservedPlace, VerticalAnchor};
use crate::geometry::{mount_to_sky, wrap_difference, BasicParams};
use crate::indat::{parse_indat, read_indat, IndatData};
use crate::indat_writer::format_indat;
use crate::model::Model;
use crate::run_params::RunParams;
use crate::site_frame::SiteFrame;
use crate::terms::Position;

// Reading rejects a star at or below HORIZON elevation, nearer the zenith
// than ZENITH_LIMIT, or nearer a celestial pole than POLE_LIMIT, unless the
// run is all-sky. All three use the unrefracted star place; the mount reading
// is not used.
pub(crate) const HORIZON: f64 = 10.0 * DEG_TO_RAD;
const ZENITH_LIMIT: f64 = 0.2 * DEG_TO_RAD;
const POLE_LIMIT: f64 = 0.2 * DEG_TO_RAD;
const ALL_SKY_OPTION: &str = "ALLSKY";

// An observation's identifier: the INDAT sequence number, or the order in
// which a live run added it. It is never renumbered.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct ObsId(pub usize);

impl std::fmt::Display for ObsId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

// A star's apparent place and the mount reading taken on it. `local_angle`
// is the local apparent sidereal time in radians that both hour angles are
// measured from: the sidereal-time column of an INDAT record, or the IAU
// 2006/2000A value at the site for an observation made with `from_icrs`.
// Only the hour angles enter a fit; the INDAT writer prints `local_angle` in
// the sidereal-time column and each RA as `local_angle` minus the hour
// angle, so an RA is apparent (equinox-based). `aux` holds the auxiliary
// readings.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct Observation {
    pub id: ObsId,
    pub star: ApparentPlace,
    pub reading: MountReading,
    pub local_angle: f64,
    pub aux: Vec<f64>,
}

impl Observation {
    // An observation of the ICRS direction `star` at `utc` from `site`, with
    // no auxiliary readings. The star's place comes from
    // `SiteFrame::apparent`.
    //
    // `encoder_reading` must be the raw position the mount's encoders report.
    // It must never include the corrections of a pointing model, whether this
    // crate's `Pointer` or the mount's own: a fit needs the raw reading to
    // recover the model from scratch.
    pub fn from_icrs(
        id: ObsId,
        star: &ICRSPosition,
        utc: &UTC,
        site: &Location,
        eop: Option<&EopParameters>,
        encoder_reading: MountReading,
    ) -> Result<Self> {
        let frame = SiteFrame::new(utc, site, eop)?;
        Ok(Self {
            id,
            star: frame.apparent(star)?,
            reading: encoder_reading,
            local_angle: frame.local_angle(),
            aux: Vec::new(),
        })
    }
}

// The observations of one run with one `refraction`. `run` holds the site
// latitude in radians, the UTC date and the weather; `caption` and `options`
// are the INDAT caption and options. `observations` holds the observations
// kept on reading and `rejected` the others.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct ObservationSet {
    pub caption: String,
    pub options: Vec<String>,
    pub run: RunParams,
    pub refraction: Refraction,
    pub observations: Vec<Observation>,
    pub rejected: Vec<Observation>,
}

impl ObservationSet {
    // The observations of an INDAT file, split on reading as the INDAT
    // command splits them. `refraction` may compute the constants from the
    // file's run record; see `RunRefraction`.
    pub fn read_indat(path: &Path, refraction: RunRefraction) -> Result<Self> {
        Self::from_indat_data(read_indat(path)?, refraction)
    }

    // The same from the text of an INDAT file.
    pub fn from_indat(text: &str, refraction: RunRefraction) -> Result<Self> {
        Self::from_indat_data(parse_indat(text)?, refraction)
    }

    fn from_indat_data(data: IndatData, refraction: RunRefraction) -> Result<Self> {
        let observations = data.observations()?;
        Self::new(
            data.caption,
            data.options,
            data.run,
            refraction,
            observations,
        )
    }

    // A set of `observations` split on reading as INDAT splits them: a star
    // at or below 10 deg unrefracted elevation, or within 0.2 deg of the
    // zenith or a celestial pole, goes to `rejected`, unless `options` has
    // ALLSKY. The checks use the star's unrefracted place and the latitude
    // of `run`. `refraction` may compute the constants from the weather of
    // `run`.
    pub fn new(
        caption: String,
        options: Vec<String>,
        run: RunParams,
        refraction: RunRefraction,
        observations: Vec<Observation>,
    ) -> Result<Self> {
        let refraction = refraction.constants(&run)?;
        let all_sky = has_all_sky(&options);
        let (observations, rejected) = split_on_reading(observations, run.latitude, all_sky)?;
        Ok(Self {
            caption,
            options,
            run,
            refraction,
            observations,
            rejected,
        })
    }

    // The set as INDAT Format 1 text that `from_indat` reads back: the
    // caption, the options, the run record, then every observation, kept and
    // rejected, in id order. The refraction constants are not written.
    pub fn to_indat(&self) -> Result<String> {
        let mut observations: Vec<&Observation> =
            self.observations.iter().chain(&self.rejected).collect();
        observations.sort_by_key(|obs| obs.id);
        format_indat(&self.caption, &self.options, &self.run, &observations)
    }

    // The observed star place and the reading of every kept observation. Each
    // is numbered from 1 in order; MASK and the listings use that number.
    pub fn reduce(&self) -> Result<ReducedSet> {
        let latitude = self.run.latitude;
        let mut observations = Vec::with_capacity(self.observations.len());
        for (index, obs) in self.observations.iter().enumerate() {
            let observed = obs.star.observed(latitude, &self.refraction)?;
            let (h_mech, d_mech) = (obs.reading.h(), obs.reading.d());
            observations.push(ReducedObservation {
                id: obs.id,
                number: index + 1,
                h_star: observed.h(),
                d_star: observed.d(),
                position: Position::from_mechanical(h_mech, d_mech, latitude)?,
            });
        }
        Ok(ReducedSet {
            latitude,
            observations,
            rejected: self.rejected.iter().map(|obs| obs.id).collect(),
        })
    }
}

// Whether the options hold ALLSKY, which keeps every star on reading.
pub(crate) fn has_all_sky(options: &[String]) -> bool {
    options
        .iter()
        .any(|option| option.trim().eq_ignore_ascii_case(ALL_SKY_OPTION))
}

// Splits observations into those kept on reading and those rejected. A star
// is kept when it passes the horizon, zenith and pole checks, or when
// `all_sky` is set.
pub(crate) fn split_on_reading(
    observations: Vec<Observation>,
    latitude: f64,
    all_sky: bool,
) -> Result<(Vec<Observation>, Vec<Observation>)> {
    let mut kept = Vec::with_capacity(observations.len());
    let mut rejected = Vec::new();
    for obs in observations {
        if all_sky || passes_reading_checks(&obs.star, latitude)? {
            kept.push(obs);
        } else {
            rejected.push(obs);
        }
    }
    Ok((kept, rejected))
}

fn passes_reading_checks(star: &ApparentPlace, latitude: f64) -> Result<bool> {
    let elevation = star_elevation(star, latitude)?;
    let zenith_distance = HALF_PI - elevation;
    let polar_distance = HALF_PI - star.d().abs();
    Ok(elevation > HORIZON && zenith_distance >= ZENITH_LIMIT && polar_distance >= POLE_LIMIT)
}

// The star's unrefracted elevation in radians.
pub fn star_elevation(star: &ApparentPlace, latitude: f64) -> Result<f64> {
    let (_, elevation) = hadec_to_azel(star.h(), star.d(), latitude)?;
    Ok(elevation)
}

// `number` counts the observations kept on reading from 1. `h_star` and
// `d_star` are the observed (refracted) place in radians.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) struct ReducedObservation {
    pub(crate) id: ObsId,
    pub(crate) number: usize,
    pub(crate) h_star: f64,
    pub(crate) d_star: f64,
    pub(crate) position: Position,
}

impl ReducedObservation {
    // The model's sky place for this mount reading. The vertical terms (FLOP,
    // TF, TX) compute their shift at the observed star.
    pub(crate) fn model_position(
        &self,
        latitude: f64,
        terms: &[ParsedTerm],
        values: &[f64],
    ) -> Result<(f64, f64)> {
        model_sky(&self.position, latitude, terms, values, self.anchor()?)
    }

    // The observed star, where the vertical terms compute their shift.
    pub(crate) fn anchor(&self) -> Result<VerticalAnchor> {
        Ok(VerticalAnchor::ObservedStar(ObservedPlace::new(
            self.h_star,
            self.d_star,
        )?))
    }

    // The model's sky place for this mount reading from the basic parameters
    // the model's terms sum to, with the vertical shift at `anchor`.
    pub(crate) fn sky_from(
        &self,
        latitude: f64,
        params: &BasicParams,
        anchor: VerticalAnchor,
    ) -> Result<(f64, f64)> {
        let p = &self.position;
        mount_to_sky(p.h_mech, p.d_mech, params, latitude, anchor)
    }

    // The east-west and north-south residuals in radians of the model place
    // (h, d), model minus star. The east-west residual scales the hour-angle
    // difference by cos of the mean of the star and model declinations.
    pub(crate) fn residual(&self, (h, d): (f64, f64)) -> (f64, f64) {
        let mean_d = 0.5 * (self.d_star + d);
        (
            wrap_difference(h - self.h_star) * libm::cos(mean_d),
            d - self.d_star,
        )
    }
}

// The reduced observations a fit uses. `rejected` holds the ids of the
// observations rejected on reading.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct ReducedSet {
    pub(crate) latitude: f64,
    pub(crate) observations: Vec<ReducedObservation>,
    pub(crate) rejected: Vec<ObsId>,
}

impl ReducedSet {
    pub(crate) fn latitude(&self) -> f64 {
        self.latitude
    }

    pub fn len(&self) -> usize {
        self.observations.len()
    }

    pub fn is_empty(&self) -> bool {
        self.observations.is_empty()
    }

    pub fn ids(&self) -> Vec<ObsId> {
        self.observations.iter().map(|obs| obs.id).collect()
    }

    pub fn rejected(&self) -> &[ObsId] {
        &self.rejected
    }

    // The set without the observations `ids`. Every id must be in the set.
    pub fn masked(&self, ids: &[ObsId]) -> Result<Self> {
        let present: HashSet<ObsId> = self.observations.iter().map(|obs| obs.id).collect();
        let missing: Vec<ObsId> = ids
            .iter()
            .copied()
            .filter(|id| !present.contains(id))
            .collect();
        if !missing.is_empty() {
            return Err(Error::ObservationsNotInSet { ids: missing });
        }
        let observations = self
            .observations
            .iter()
            .filter(|obs| !ids.contains(&obs.id))
            .copied()
            .collect();
        Ok(Self {
            latitude: self.latitude,
            observations,
            rejected: self.rejected.clone(),
        })
    }

    // The model's sky hour angle and declination (radians) for each
    // observation's mount reading.
    pub(crate) fn model_positions(&self, model: &Model) -> Result<Vec<(f64, f64)>> {
        self.observations
            .iter()
            .map(|obs| obs.model_position(self.latitude, model.parsed(), model.values()))
            .collect()
    }
}

// The reduced set of an INDAT text, for tests.
#[cfg(test)]
pub(crate) fn reduced_from_indat(text: &str, refraction: Refraction) -> ReducedSet {
    ObservationSet::from_indat(text, RunRefraction::Constants(refraction))
        .unwrap()
        .reduce()
        .unwrap()
}

#[cfg(test)]
mod tests {
    use super::*;
    use celestial_core::constants::ARCSEC_TO_RAD;

    // Observations 37, 97 and 125 of cgx-l-data.dat.
    const CGXL_EXCERPT: &str = "ASCOM Mount
+39 00 26 2024 7 14 29.20 987.00 231.65  0.94 0.5500 0.0065
08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 49 12.784  16 42.409
20 14 04.6282 +48 48 10.880 07 58 37.0641 +132 51 01.789  17 10.190
20 24 16.0419 -04 48 45.457 08 04 16.5024 -173 33 50.216  17 25.865
";

    fn cgxl_reduced() -> ReducedSet {
        let refraction = Refraction::new(52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD).unwrap();
        reduced_from_indat(CGXL_EXCERPT, refraction)
    }

    fn numbers_and_ids(reduced: &ReducedSet) -> Vec<(usize, usize)> {
        reduced
            .observations
            .iter()
            .map(|o| (o.number, o.id.0))
            .collect()
    }

    #[test]
    fn reduce_matches_cgxl_star_places() {
        let reduced = cgxl_reduced();
        assert_eq!(numbers_and_ids(&reduced), [(1, 1), (2, 2), (3, 3)]);
        let first = reduced.observations[0];
        assert_eq!(
            [first.h_star, first.d_star],
            [2.0709100032933936, 1.2571675791320553]
        );
        let last = reduced.observations[2];
        assert_eq!(
            [last.h_star, last.d_star],
            [-0.7781471233281106, -0.08365165670482679]
        );
        assert_eq!(
            [last.position.h_mech, last.position.d_mech],
            [2.450398462035814, -3.0292623708742648]
        );
        assert!(last.position.beyond_pole());
        assert!(!first.position.beyond_pole());
    }

    #[test]
    fn from_icrs_stores_the_encoder_reading_unchanged() {
        use celestial_core::angle::Angle;
        use celestial_time::scales::utc::utc_from_calendar;
        let utc = utc_from_calendar(2024, 7, 14, 4, 17, 31.25).unwrap();
        let site = Location::from_degrees(39.007222, -104.881, 1840.0).unwrap();
        let star = ICRSPosition::new(
            Angle::from_radians(4.267330021126136),
            Angle::from_radians(0.004363323129985824),
        )
        .unwrap();
        let reading = MountReading::new(-1.5123456789012345, 3.0292623708742648).unwrap();
        let obs = Observation::from_icrs(ObsId(7), &star, &utc, &site, None, reading).unwrap();
        assert_eq!(obs.id, ObsId(7));
        assert_eq!(obs.reading, reading);
        let frame = SiteFrame::new(&utc, &site, None).unwrap();
        assert_eq!(obs.star, frame.apparent(&star).unwrap());
        assert_eq!(obs.local_angle, frame.local_angle());
        assert!(obs.aux.is_empty());
    }

    #[test]
    fn masked_drops_by_id_and_keeps_numbers() {
        let reduced = cgxl_reduced();
        let masked = reduced.masked(&[ObsId(2)]).unwrap();
        assert_eq!(numbers_and_ids(&masked), [(1, 1), (3, 3)]);
        assert_eq!(masked.observations[1], reduced.observations[2]);
        assert_eq!(reduced.masked(&[]).unwrap(), reduced);
    }

    #[test]
    fn masked_rejects_ids_not_in_the_set() {
        let reduced = cgxl_reduced();
        assert!(matches!(
            reduced.masked(&[ObsId(0), ObsId(2), ObsId(4)]),
            Err(Error::ObservationsNotInSet { ids }) if ids == [ObsId(0), ObsId(4)]
        ));
        let masked = reduced.masked(&[ObsId(2)]).unwrap();
        assert!(masked.masked(&[ObsId(2)]).is_err());
    }

    // Header and rows 1, 36, 37 and 49 of synthetic tx-low.dat: stars at 6,
    // 10, 12 and 15 deg unrefracted elevation. Row 36 is 1.8e-6 rad below 10 deg.
    const TX_LOW_EXCERPT: &str = "synthetic pointing data
:NODA
:EQUAT
+39 00 26 2026 11 24 10.00 1.00 231.65 0.50 0.5500 0.0065
10 15 15.2178 +54 19 05.061 22 14 25.1102 +125 16 44.986  00 00.000
00 01 58.3866 +58 02 49.032 00 03 11.4803 +58 23 06.088  10 06.807
20 22 55.1624 +59 53 18.010 08 22 25.7500 +119 55 58.805  10 24.145
23 40 30.6352 +62 36 46.000 11 40 03.6991 +117 15 32.431  13 52.193
";

    fn unrefracted(text: &str) -> ReducedSet {
        reduced_from_indat(text, Refraction::new(0.0, 0.0).unwrap())
    }

    #[test]
    fn reading_rejects_stars_at_or_below_ten_degrees() {
        let reduced = unrefracted(TX_LOW_EXCERPT);
        assert_eq!(reduced.rejected, [ObsId(1), ObsId(2)]);
        assert_eq!(numbers_and_ids(&reduced), [(1, 3), (2, 4)]);
    }

    // Rows 30 and 31 of synthetic pole-edge.dat (dec exactly 89.8 deg, kept;
    // 89.8001 deg, rejected) and rows 61 and 67 of zenith.dat (0.0001" inside
    // the 0.2 deg zenith limit, rejected; 0.0006" outside, kept).
    const POLE_ZENITH_EXCERPT: &str = "synthetic pointing data
+39 00 26 2026 11 24 10.00 1.00 231.65 0.50 0.5500 0.0065
04 47 53.6400 +89 48 00.000 04 47 54.4348 +89 48 00.072  14 47.894
01 18 30.6600 +89 48 00.360 13 18 29.8648 +90 11 59.568  15 18.511
17 20 30.4913 +39 12 01.398 05 20 30.4913 +140 47 58.602  17 20.241
19 03 59.9560 +38 48 50.465 19 03 59.9560 +38 48 50.465  19 04.265
";

    #[test]
    fn reading_rejects_stars_near_the_pole_or_zenith() {
        let reduced = unrefracted(POLE_ZENITH_EXCERPT);
        assert_eq!(reduced.rejected, [ObsId(2), ObsId(3)]);
        assert_eq!(numbers_and_ids(&reduced), [(1, 1), (2, 4)]);
    }

    #[test]
    fn pole_check_is_symmetric_in_declination() {
        let south = POLE_ZENITH_EXCERPT.replace("+89 48 00.360", "-89 48 00.360");
        let data = crate::indat::parse_indat(&south).unwrap();
        let observations = data.observations().unwrap();
        let latitude = data.run.latitude;
        assert!(!passes_reading_checks(&observations[1].star, latitude).unwrap());
    }

    #[test]
    fn allsky_keeps_every_star() {
        let text = TX_LOW_EXCERPT.replace(":EQUAT", ":EQUAT\n:ALLSKY");
        let reduced = unrefracted(&text);
        assert!(reduced.rejected.is_empty());
        assert_eq!(reduced.ids(), [ObsId(1), ObsId(2), ObsId(3), ObsId(4)]);
    }

    fn indat_parts(text: &str) -> IndatData {
        parse_indat(text).unwrap()
    }

    #[test]
    fn new_splits_observations_as_indat_does() {
        let data = indat_parts(POLE_ZENITH_EXCERPT);
        let none = RunRefraction::Constants(Refraction::new(0.0, 0.0).unwrap());
        let set = ObservationSet::new(
            "by hand".into(),
            Vec::new(),
            data.run.clone(),
            none,
            data.observations().unwrap(),
        )
        .unwrap();
        let from_indat = ObservationSet::from_indat(POLE_ZENITH_EXCERPT, none).unwrap();
        assert_eq!(set.observations, from_indat.observations);
        assert_eq!(set.rejected, from_indat.rejected);
        let ids = |list: &[Observation]| list.iter().map(|obs| obs.id).collect::<Vec<_>>();
        assert_eq!(ids(&set.rejected), [ObsId(2), ObsId(3)]);

        let all_sky = ObservationSet::new(
            "by hand".into(),
            vec![" allsky ".into()],
            data.run.clone(),
            none,
            data.observations().unwrap(),
        )
        .unwrap();
        assert!(all_sky.rejected.is_empty());
        assert_eq!(all_sky.observations.len(), 4);
    }

    #[test]
    fn new_resolves_the_refraction_from_the_run() {
        let data = indat_parts(CGXL_EXCERPT);
        let ciddor = RunRefraction::FromWeather(crate::astrometry::RefractionModelKind::Ciddor);
        let set = ObservationSet::new("x".into(), Vec::new(), data.run.clone(), ciddor, Vec::new())
            .unwrap();
        assert_eq!(set.refraction, ciddor.constants(&data.run).unwrap());
        let mut bare = data.run;
        bare.weather.temperature_c = None;
        assert!(matches!(
            ObservationSet::new("x".into(), Vec::new(), bare, ciddor, Vec::new()),
            Err(Error::MissingWeather { .. })
        ));
    }

    #[test]
    fn masking_keeps_the_numbers_and_the_rejections() {
        let reduced = unrefracted(TX_LOW_EXCERPT);
        let masked = reduced.masked(&[ObsId(3)]).unwrap();
        assert_eq!(numbers_and_ids(&masked), [(2, 4)]);
        assert_eq!(masked.rejected, [ObsId(1), ObsId(2)]);
        assert!(matches!(
            reduced.masked(&[ObsId(1)]),
            Err(Error::ObservationsNotInSet { .. })
        ));
    }

    #[test]
    fn model_positions_give_one_place_per_observation() {
        let reduced = cgxl_reduced();
        let mut terms = crate::model::model_from_names(&["IH", "ID"]);
        terms[1].value = 12.0;
        let model = Model::new(terms).unwrap();
        let positions = reduced.model_positions(&model).unwrap();
        assert_eq!(positions.len(), 3);
    }

    #[test]
    fn model_positions_compute_the_vertical_shift_at_the_star() {
        let reduced = cgxl_reduced();
        let mut terms = crate::model::model_from_names(&["IH", "FLOP", "TF", "TX"]);
        for (t, value) in terms.iter_mut().zip([-18804.8, 30.0, 164.3, -12.5]) {
            t.value = value;
        }
        let models = reduced
            .model_positions(&Model::new(terms.clone()).unwrap())
            .unwrap();
        for (obs, model) in reduced.observations.iter().zip(models) {
            let p = obs.position;
            let reading = MountReading::new(p.h_mech, p.d_mech).unwrap();
            let star = ObservedPlace::new(obs.h_star, obs.d_star).unwrap();
            let evaluated = crate::model::Model::new(terms.clone()).unwrap();
            let sky = |at| {
                let place = evaluated
                    .mount_to_sky(reading, at, reduced.latitude)
                    .unwrap();
                (place.h(), place.d())
            };
            assert_eq!(model, sky(VerticalAnchor::ObservedStar(star)));
            assert_ne!(model, sky(VerticalAnchor::FixedPoint));
        }
    }
}
