use std::path::Path;

use celestial_core::constants::RAD_TO_DEG;

use crate::astrometry::finite;
use crate::error::{Error, Result};
use crate::listing::ListingRow;
use crate::sexagesimal::signed_sexagesimal;

const HOUR_ANGLE_DECIMALS: u32 = 4;
const DECLINATION_DECIMALS: u32 = 3;

pub(crate) fn write_flist(path: &Path, rows: &[ListingRow]) -> Result<()> {
    let text = format_flist(rows)?;
    std::fs::write(path, text).map_err(|source| Error::Io {
        context: format!("writing FLIST file {}", path.display()),
        source,
    })
}

// One record per row in the manual's FLIST layout, then "END". The fields
// are the observation number (%4d), 'b' for a mount reading beyond the pole,
// a space, the star's hour angle as sign, hours, minutes and seconds
// (+hh mm ss.ssss), a space, its declination (+dd mm ss.sss), its azimuth
// north through east (%9.3f) and zenith distance (%8.3f) in degrees, then dX
// dD dS dZ dR in arcseconds (%9.3f each). A value too wide for its field
// widens it and joins the field before, as in the manual's C layout.
pub(crate) fn format_flist(rows: &[ListingRow]) -> Result<String> {
    let mut text = String::new();
    for row in rows {
        text.push_str(&flist_record(row)?);
        text.push('\n');
    }
    text.push_str("END\n");
    Ok(text)
}

fn flist_record(row: &ListingRow) -> Result<String> {
    let flag = if row.beyond_pole { 'b' } else { ' ' };
    let hour_angle = signed_sexagesimal(row.hour_angle_hours(), HOUR_ANGLE_DECIMALS)?;
    let declination = signed_sexagesimal(row.d_star * RAD_TO_DEG, DECLINATION_DECIMALS)?;
    let mut record = format!(
        "{:4}{flag} {hour_angle} {declination}{:9.3}{:8.3}",
        row.number,
        finite("azimuth", row.azimuth)? * RAD_TO_DEG,
        finite("zenith distance", row.zd)? * RAD_TO_DEG,
    );
    for (name, value) in [
        ("dX", row.dx),
        ("dD", row.dd),
        ("dS", row.ds),
        ("dZ", row.dz),
        ("dR", row.dr),
    ] {
        record.push_str(&format!("{:9.3}", finite(name, value)?));
    }
    Ok(record)
}

#[cfg(test)]
mod tests {
    use celestial_core::constants::DEG_TO_RAD;

    use super::*;
    use crate::listing::DEGREES_PER_HOUR;

    // cgx-l observation 1 as the reference program's FLIST prints it.
    const OBSERVATION_1: &str = "   1b -05 19 56.6945 +72 29 13.382   22.709  50.141   64.497  -46.441  -51.368  -60.676   79.496";

    fn degrees_from(whole: f64, minutes: f64, seconds: f64) -> f64 {
        whole + minutes / 60.0 + seconds / 3600.0
    }

    fn observation_1() -> ListingRow {
        let hours = -degrees_from(5.0, 19.0, 56.6945);
        ListingRow {
            number: 1,
            h_star: hours * DEGREES_PER_HOUR * DEG_TO_RAD,
            d_star: degrees_from(72.0, 29.0, 13.382) * DEG_TO_RAD,
            azimuth: 22.709 * DEG_TO_RAD,
            zd: 50.141 * DEG_TO_RAD,
            beyond_pole: true,
            dh: 0.0,
            dx: 64.497,
            dd: -46.441,
            da: 0.0,
            ds: -51.368,
            dz: -60.676,
            dr: 79.496,
        }
    }

    #[test]
    fn record_matches_the_reference_layout() {
        assert_eq!(
            format_flist(&[observation_1()]).unwrap(),
            format!("{OBSERVATION_1}\nEND\n")
        );
    }

    // A residual of 10000" or more fills its field and joins the one before.
    #[test]
    fn wide_residuals_join_the_field_before() {
        let row = ListingRow {
            number: 12,
            beyond_pole: false,
            dx: -1798.64,
            dd: -10965.3231,
            ds: -0.0001,
            ..observation_1()
        };
        assert_eq!(
            flist_record(&row).unwrap(),
            "  12  -05 19 56.6945 +72 29 13.382   22.709  50.141-1798.640-10965.323   -0.000  -60.676   79.496"
        );
    }

    #[test]
    fn empty_listing_is_only_end() {
        assert_eq!(format_flist(&[]).unwrap(), "END\n");
    }

    #[test]
    fn rejects_non_finite_values() {
        let row = ListingRow {
            dz: f64::INFINITY,
            ..observation_1()
        };
        assert!(matches!(
            format_flist(&[row]),
            Err(Error::NotFinite { quantity }) if quantity == "dZ"
        ));
    }
}
