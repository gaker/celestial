// The residual tables of SLIST and LOO.

use celestial_core::constants::RAD_TO_DEG;
use celestial_pointing::error::Result;
use celestial_pointing::listing::{ResidualRms, Slist, SlistRow};
use celestial_pointing::quality::LeaveOneOut;
use celestial_pointing::sexagesimal::signed_sexagesimal;

// The columns before dX: number, flags, hour angle, declination, azimuth
// and zenith distance.
const PLACE_WIDTH: usize = 43;

// FLIST's columns at lower resolution between a heading and the RMS of the
// unmasked observations. After the number, 'b' marks a mount reading beyond
// the pole and 'M' a masked observation. The star's hour angle is in hours,
// its declination in degrees, its azimuth (north through east) and zenith
// distance in degrees, and the residuals in arcseconds.
pub(super) fn slist(listing: &Slist) -> Result<String> {
    let mut text = format!(
        "\n   #   {:<11} {:<9}{:>8}{:>7}{:>9}{:>9}{:>9}{:>9}{:>9}\n\n",
        "HA", "Dec", "Az", "ZD", "dX", "dD", "dS", "dZ", "dR"
    );
    for row in &listing.rows {
        text.push_str(&slist_row(row)?);
    }
    text.push('\n');
    match listing.rms {
        Some(rms) => text.push_str(&rms_line(&rms)),
        None => text.push_str("No unmasked observations\n"),
    }
    if listing.threshold > 0.0 {
        text.push_str(&format!(
            "Observations with dR below {:.2}\" are not listed\n",
            listing.threshold
        ));
    }
    text.push('\n');
    Ok(text)
}

fn slist_row(row: &SlistRow) -> Result<String> {
    let r = &row.residuals;
    let pole = if r.beyond_pole { 'b' } else { ' ' };
    let masked = if row.masked { 'M' } else { ' ' };
    Ok(format!(
        "{:4}{pole}{masked} {} {}{:8.2}{:7.2}{:9.2}{:9.2}{:9.2}{:9.2}{:9.2}\n",
        r.number,
        signed_sexagesimal(r.hour_angle_hours(), 1)?,
        signed_sexagesimal(r.d_star * RAD_TO_DEG, 0)?,
        r.azimuth * RAD_TO_DEG,
        r.zd * RAD_TO_DEG,
        r.dx,
        r.dd,
        r.ds,
        r.dz,
        r.dr
    ))
}

// The RMS of dX, dD and dR under their columns.
fn rms_line(rms: &ResidualRms) -> String {
    format!(
        "{:<PLACE_WIDTH$}{:9.2}{:9.2}{:18}{:9.2}\n",
        format!("RMS of {} unmasked observations", rms.count),
        rms.dx,
        rms.dd,
        "",
        rms.dr
    )
}

// The leave-one-out residuals in arcseconds and their RMS length.
pub(super) fn leave_one_out(residuals: &[LeaveOneOut], jackknife_psd: f64) -> String {
    let mut text = String::from("\n    #        dX       dD\n\n");
    for residual in residuals {
        text.push_str(&format!(
            "{:>5}{:>10.2}{:>9.2}\n",
            residual.number, residual.x, residual.d
        ));
    }
    text.push_str(&format!("\nJackknife PSD = {jackknife_psd:>6.2}\n\n"));
    text
}

#[cfg(test)]
mod tests {
    use celestial_core::constants::DEG_TO_RAD;
    use celestial_pointing::listing::{ListingRow, DEGREES_PER_HOUR};

    use super::*;

    fn row(number: usize, beyond_pole: bool, masked: bool) -> SlistRow {
        SlistRow {
            residuals: ListingRow {
                number,
                h_star: -1.5 * DEGREES_PER_HOUR * DEG_TO_RAD,
                d_star: 45.25 * DEG_TO_RAD,
                azimuth: 300.0 * DEG_TO_RAD,
                zd: 30.5 * DEG_TO_RAD,
                beyond_pole,
                dh: 1.5,
                dx: 1.234,
                dd: -0.5,
                da: 13.0,
                ds: 12.0,
                dz: -100.456,
                dr: 2.0,
            },
            masked,
        }
    }

    const HEADING: &str =
        "   #   HA          Dec            Az     ZD       dX       dD       dS       dZ       dR";

    #[test]
    fn slist_rows_and_rms() {
        let listing = Slist {
            threshold: 0.0,
            rows: vec![row(12, true, false), row(13, false, true)],
            rms: Some(ResidualRms {
                count: 1,
                dx: 1.234,
                dd: 0.5,
                dr: 2.0,
            }),
        };
        assert_eq!(
            slist(&listing).unwrap(),
            format!(
                "\n{HEADING}\n\n\
                 \x20 12b  -01 30 00.0 +45 15 00  300.00  30.50     1.23    -0.50    12.00  -100.46     2.00\n\
                 \x20 13 M -01 30 00.0 +45 15 00  300.00  30.50     1.23    -0.50    12.00  -100.46     2.00\n\n\
                 RMS of 1 unmasked observations                  1.23     0.50                       2.00\n\n"
            )
        );
    }

    #[test]
    fn slist_threshold_and_no_active_observations() {
        let listing = Slist {
            threshold: 300.0,
            rows: Vec::new(),
            rms: None,
        };
        assert_eq!(
            slist(&listing).unwrap(),
            format!(
                "\n{HEADING}\n\n\nNo unmasked observations\n\
                 Observations with dR below 300.00\" are not listed\n\n"
            )
        );
    }

    #[test]
    fn leave_one_out_rows_and_psd() {
        let residuals = [
            LeaveOneOut {
                number: 1,
                x: 1.5,
                d: -2.25,
            },
            LeaveOneOut {
                number: 2,
                x: -0.125,
                d: 10.0,
            },
        ];
        assert_eq!(
            leave_one_out(&residuals, 7.891),
            "
    #        dX       dD

    1      1.50    -2.25
    2     -0.12    10.00

Jackknife PSD =   7.89

"
        );
    }
}
