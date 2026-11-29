use super::record::{EopFlags, EopQuality, EopRecord, EopSource};
use crate::errors::CoordResult;

pub fn load_bundled_c04() -> CoordResult<Vec<EopRecord>> {
    let entries = celestial_eop_data::c04_data();
    convert_entries(entries, EopSource::IersC04)
}

pub(crate) fn load_bundled_combined() -> CoordResult<Vec<EopRecord>> {
    let c04_end = c04_end();
    let mut records = convert_entries(celestial_eop_data::c04_data(), EopSource::IersC04)?;
    let finals = celestial_eop_data::finals_data();
    for entry in finals.iter().filter(|e| e.mjd > c04_end) {
        records.push(convert_entry(entry, EopSource::IersFinals)?);
    }
    Ok(records)
}

// C04 is the IERS reference series, so finals values only fill in after it ends.
fn c04_end() -> f64 {
    match celestial_eop_data::c04_data().last() {
        Some(entry) => entry.mjd,
        None => f64::NEG_INFINITY,
    }
}

pub(super) fn after_c04(records: Vec<EopRecord>) -> Vec<EopRecord> {
    let c04_end = c04_end();
    records.into_iter().filter(|r| r.mjd > c04_end).collect()
}

pub fn bundled_time_span() -> (f64, f64) {
    celestial_eop_data::data_time_span()
}

pub fn bundled_timestamp() -> &'static str {
    celestial_eop_data::data_timestamp()
}

fn convert_entries(
    entries: &[celestial_eop_data::EopEntry],
    source: EopSource,
) -> CoordResult<Vec<EopRecord>> {
    let mut records = Vec::with_capacity(entries.len());
    for entry in entries {
        records.push(convert_entry(entry, source)?);
    }
    Ok(records)
}

fn convert_entry(
    entry: &celestial_eop_data::EopEntry,
    source: EopSource,
) -> CoordResult<EopRecord> {
    let record = record_with_present_columns(entry)?;
    let flags = EopFlags {
        source,
        quality: bundled_quality(&record, source),
        has_polar_motion: true,
        has_ut1_utc: true,
        has_cip_offsets: record.dx_encoded.is_some(),
        has_pole_rates: false,
    };
    Ok(record.with_flags(flags))
}

// The bundled data drops the finals2000A I/P flags. A finals2000A row gives LOD only for
// days with IERS values, so a finals row without LOD is a prediction. The last row of IERS
// values also has no LOD, so it is labelled a prediction too.
fn bundled_quality(record: &EopRecord, source: EopSource) -> EopQuality {
    if source == EopSource::IersFinals && record.lod_encoded.is_none() {
        EopQuality::Predicted
    } else {
        EopQuality::HighPrecision
    }
}

// The bundled data stores a blank column as zero, so a zero reads as absent. C04 also
// holds zero dX and dY through 1983.
fn record_with_present_columns(entry: &celestial_eop_data::EopEntry) -> CoordResult<EopRecord> {
    let mut record = EopRecord::new(entry.mjd, entry.x_p, entry.y_p, entry.ut1_utc)?;
    if entry.lod != 0.0 {
        record = record.with_lod(entry.lod)?;
    }
    if entry.dx != 0.0 || entry.dy != 0.0 {
        record = record.with_cip_offsets(entry.dx, entry.dy)?;
    }
    Ok(record)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_load_bundled_c04() {
        let records = load_bundled_c04().unwrap();
        assert!(records.len() > 20000);

        for window in records.windows(2) {
            assert!(window[0].mjd < window[1].mjd);
        }

        let first = &records[0];
        assert_eq!(first.flags.source, EopSource::IersC04);
        assert_eq!(first.flags.quality, EopQuality::HighPrecision);
    }

    #[test]
    fn test_load_bundled_combined() {
        let combined = load_bundled_combined().unwrap();
        let c04_only = load_bundled_c04().unwrap();
        assert!(combined.len() > c04_only.len());

        for window in combined.windows(2) {
            assert!(window[0].mjd < window[1].mjd);
        }
    }

    // The bundled finals2000A rows past the end of C04 run from IERS rapid
    // values into predictions. The last row is always a prediction.
    #[test]
    fn test_bundled_predictions_are_labelled_predicted() {
        let combined = load_bundled_combined().unwrap();
        let last = combined.last().unwrap();
        assert_eq!(last.flags.source, EopSource::IersFinals);
        assert_eq!(last.flags.quality, EopQuality::Predicted);
        let finals = combined
            .iter()
            .filter(|r| r.flags.source == EopSource::IersFinals);
        for record in finals {
            let predicted = record.flags.quality == EopQuality::Predicted;
            assert_eq!(
                predicted,
                record.lod_encoded.is_none(),
                "MJD {}",
                record.mjd
            );
        }
    }

    #[test]
    fn test_bundled_time_span() {
        let (start, end) = bundled_time_span();
        assert!(start <= 37665.0); // 1962-01-01
        assert!(end >= 60000.0); // ~2023
    }

    #[test]
    fn test_bundled_timestamp() {
        let ts = bundled_timestamp();
        assert_eq!(ts.len(), 10); // YYYY-MM-DD
        assert!(ts.starts_with("20"));
    }

    #[test]
    fn test_precision_preservation() {
        let records = load_bundled_c04().unwrap();
        for record in records.iter().take(100) {
            let params = record.to_parameters();
            assert!(libm::fabs(params.x_p) < 1.0);
            assert!(libm::fabs(params.y_p) < 1.0);
            assert!(libm::fabs(params.ut1_utc) < 1.0);
            assert!(params.lod.is_some_and(|lod| libm::fabs(lod) < 0.01));
        }
    }
}
