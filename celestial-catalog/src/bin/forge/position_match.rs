// Pairs each Hipparcos record that has no cross-match, whose source_id is its negated HIP
// number, with a Gaia record at its place. merge requires both inputs at one epoch, J2017.5,
// so the stored places compare directly.

use celestial_catalog::query::catalog::{StarRecord, FLAG_GAIA_FULL_ASTROMETRY};
use celestial_core::constants::{ARCSEC_TO_RAD, DEG_TO_RAD};
use celestial_core::math::angular_separation;
use std::collections::HashMap;

// The radius covers the error of a Hipparcos place moved 26.25 years from J1991.25. From the
// hip2.dat errors, that is 19 mas at the median and 94 mas at the 99th percentile for the
// stars brighter than Hp 7.5 without a cross-match. A linear motion also leaves out orbital
// acceleration: 0.5 * g * 26.25^2 is 0.34" for g = 1 mas/yr^2 and 2.2" for 6.5 mas/yr^2, and
// 10% of those stars have a Hipparcos acceleration solution. Gaia position errors add little:
// under 0.1 mas for a full solution brighter than G 13. On the 18,396 pairs that the
// cross-match links, 99.995% are closer than 2" and the farthest is 2.2".
const MATCH_RADIUS_ARCSEC: f64 = 2.0;

// Hp and G are different bands. G reaches further into the red than Hp, so Hp - G grows with
// colour: near 0 for blue stars and up to about +2 for the reddest giants. Hp - G falls below
// 0 when Gaia resolves a pair that Hipparcos measured as one star: each star of an equal pair
// is 0.75 mag fainter than the two together, and -1.0 adds 0.25 mag for photometric error and
// variability. On the pairs that the cross-match links, 99.8% fall in this window.
const MIN_HP_MINUS_G: f64 = -1.0;
const MAX_HP_MINUS_G: f64 = 2.0;

// The nearest qualifying Gaia record so far. Ties go to the smaller source ID, so the result
// does not depend on the order of the Gaia file.
#[derive(Clone, Copy)]
struct Nearest {
    separation_rad: f64,
    gaia_id: i64,
    gaia_wins: bool,
}

struct Unlinked {
    record: StarRecord,
    nearest: Option<Nearest>,
    qualifying: u32,
}

pub(crate) struct PositionMatcher {
    // Sorted by Dec, so the records within the radius of a Gaia place are one slice.
    stars: Vec<Unlinked>,
    // No Gaia record fainter than this can pass the magnitude test for any star.
    faintest_g: f64,
}

// The outcome of the fallback. A Gaia record replaces the Hipparcos record when it has a
// parallax and proper motion, and is dropped otherwise, as for a cross-matched pair.
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct PositionMatches {
    // HIP-numbered source IDs of the Hipparcos records that a Gaia record replaces.
    pub(crate) hipparcos_replaced: Vec<i64>,
    // Gaia records dropped: matches without a parallax and proper motion, and records that
    // more than one Hipparcos star picked.
    pub(crate) gaia_dropped: Vec<i64>,
    // Hipparcos stars with two or more qualifying Gaia records, paired with the nearest.
    pub(crate) ambiguous: u64,
    // Gaia records that more than one Hipparcos star picked; those stars keep their records.
    pub(crate) contested: u64,
}

impl PositionMatcher {
    pub(crate) fn new(hipparcos: impl IntoIterator<Item = StarRecord>) -> Self {
        let mut stars: Vec<Unlinked> = hipparcos
            .into_iter()
            .filter(|record| record.source_id < 0)
            .map(|record| Unlinked {
                record,
                nearest: None,
                qualifying: 0,
            })
            .collect();
        stars.sort_by(|a, b| a.record.dec.total_cmp(&b.record.dec));
        let faintest_hp = stars
            .iter()
            .map(|s| f64::from(s.record.mag))
            .reduce(f64::max);
        Self {
            stars,
            faintest_g: faintest_hp.map_or(f64::NEG_INFINITY, |hp| hp - MIN_HP_MINUS_G),
        }
    }

    pub(crate) fn unlinked_count(&self) -> usize {
        self.stars.len()
    }

    // False for a Gaia record too faint for every star's magnitude test. Most Gaia records
    // fail this one comparison, so the caller checks it before any lookup.
    pub(crate) fn may_match(&self, gaia: &StarRecord) -> bool {
        f64::from(gaia.mag) <= self.faintest_g
    }

    // Offers a Gaia record that has no cross-match of its own.
    pub(crate) fn offer(&mut self, gaia: &StarRecord) {
        if !self.may_match(gaia) {
            return;
        }
        let g = f64::from(gaia.mag);
        let radius_deg = MATCH_RADIUS_ARCSEC / 3600.0;
        // Twice the radius, so rounding in the Dec difference cannot drop a star that the
        // separation test would keep.
        let first = self
            .stars
            .partition_point(|s| s.record.dec < gaia.dec - 2.0 * radius_deg);
        for star in &mut self.stars[first..] {
            if star.record.dec > gaia.dec + 2.0 * radius_deg {
                break;
            }
            star.offer(gaia, g);
        }
    }

    pub(crate) fn finish(self) -> PositionMatches {
        let mut matches = PositionMatches::default();
        let mut picks: HashMap<i64, (Nearest, Vec<i64>)> = HashMap::new();
        for star in &self.stars {
            if star.qualifying > 1 {
                matches.ambiguous += 1;
            }
            if let Some(nearest) = star.nearest {
                let entry = picks
                    .entry(nearest.gaia_id)
                    .or_insert((nearest, Vec::new()));
                entry.1.push(star.record.source_id);
            }
        }
        for (gaia_id, (nearest, hipparcos_ids)) in picks {
            match hipparcos_ids.as_slice() {
                [hip_id] if nearest.gaia_wins => matches.hipparcos_replaced.push(*hip_id),
                [_] => matches.gaia_dropped.push(gaia_id),
                _ => {
                    matches.contested += 1;
                    matches.gaia_dropped.push(gaia_id);
                }
            }
        }
        matches.hipparcos_replaced.sort_unstable();
        matches.gaia_dropped.sort_unstable();
        matches
    }
}

impl Unlinked {
    fn offer(&mut self, gaia: &StarRecord, g: f64) {
        let hp_minus_g = f64::from(self.record.mag) - g;
        if !(MIN_HP_MINUS_G..=MAX_HP_MINUS_G).contains(&hp_minus_g) {
            return;
        }
        let separation_rad = angular_separation(
            self.record.ra * DEG_TO_RAD,
            self.record.dec * DEG_TO_RAD,
            gaia.ra * DEG_TO_RAD,
            gaia.dec * DEG_TO_RAD,
        );
        if separation_rad > MATCH_RADIUS_ARCSEC * ARCSEC_TO_RAD {
            return;
        }
        self.qualifying += 1;
        let candidate = Nearest {
            separation_rad,
            gaia_id: gaia.source_id,
            gaia_wins: gaia.flags & FLAG_GAIA_FULL_ASTROMETRY != 0,
        };
        let closer = |n: &Nearest| (separation_rad, gaia.source_id) < (n.separation_rad, n.gaia_id);
        if self.nearest.as_ref().is_none_or(closer) {
            self.nearest = Some(candidate);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::intermediate::tests::star;
    use celestial_catalog::query::catalog::FLAG_SOURCE_HIPPARCOS;

    const ARCSEC: f64 = 1.0 / 3600.0;

    fn matches(hipparcos: &[StarRecord], gaia: &[StarRecord]) -> PositionMatches {
        let mut matcher = PositionMatcher::new(hipparcos.iter().copied());
        for record in gaia {
            matcher.offer(record);
        }
        matcher.finish()
    }

    #[test]
    fn test_hipparcos_records_with_a_cross_match_are_not_matched() {
        let hip = [star(5, 10.0, 30.0, 6.0, FLAG_SOURCE_HIPPARCOS)];
        let gaia = [star(6, 10.0, 30.0, 6.0, FLAG_GAIA_FULL_ASTROMETRY)];
        assert_eq!(matches(&hip, &gaia), PositionMatches::default());
    }

    // RA 359 and RA 1 are 2 degrees apart across RA 0. At Dec 89.9999 that is 0.0126".
    #[test]
    fn test_match_across_ra_zero_near_the_pole() {
        let hip = [star(-1, 359.0, 89.9999, 6.0, FLAG_SOURCE_HIPPARCOS)];
        let gaia = [star(7, 1.0, 89.9999, 6.0, FLAG_GAIA_FULL_ASTROMETRY)];
        assert_eq!(matches(&hip, &gaia).hipparcos_replaced, [-1]);
    }

    #[test]
    fn test_equal_separations_pick_the_smaller_source_id() {
        let hip = [star(-1, 10.0, 30.0, 6.0, FLAG_SOURCE_HIPPARCOS)];
        let gaia = [
            star(9, 10.0, 30.0 + ARCSEC, 6.0, 0),
            star(8, 10.0, 30.0 + ARCSEC, 6.0, 0),
        ];
        let found = matches(&hip, &gaia);
        assert_eq!((found.gaia_dropped, found.ambiguous), (vec![8], 1));
    }

    #[test]
    fn test_gaia_record_fainter_than_every_window_is_skipped() {
        let hip = [star(-1, 10.0, 30.0, 6.0, FLAG_SOURCE_HIPPARCOS)];
        let mut matcher = PositionMatcher::new(hip);
        assert_eq!(matcher.faintest_g, 7.0);
        matcher.offer(&star(3, 10.0, 30.0, 7.01, FLAG_GAIA_FULL_ASTROMETRY));
        assert_eq!(matcher.finish(), PositionMatches::default());
    }
}
