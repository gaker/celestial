// Sexagesimal text for the listings and the INDAT writer. A value is rounded
// to the printed step before it is split, so a value just below a boundary
// carries into the minutes and never prints 60 seconds.

use crate::astrometry::finite;
use crate::error::{Error, Result};

const SECONDS_PER_UNIT: f64 = 3600.0;
// 10^9 steps per second still leaves i64 room for angles of 2.5e6 hours.
const MAX_DECIMALS: u32 = 9;

// `seconds` counted in steps of 10^-`decimals` seconds, rounded to the
// nearest step.
pub(crate) fn steps(seconds: f64, decimals: u32) -> i64 {
    libm::round(seconds * steps_per_second(decimals) as f64) as i64
}

fn steps_per_second(decimals: u32) -> i64 {
    10_i64.pow(decimals)
}

// "uu mm ss.fff" from a non-negative count of steps, with `decimals` digits
// after the point and none without decimals. Units beyond 99 take more
// digits.
pub(crate) fn fields(steps: i64, decimals: u32) -> String {
    let per_second = steps_per_second(decimals);
    let (whole, fraction) = (steps / per_second, steps % per_second);
    let mut text = format!(
        "{:02} {:02} {:02}",
        whole / 3600,
        whole / 60 % 60,
        whole % 60
    );
    if decimals > 0 {
        text.push_str(&format!(".{fraction:0width$}", width = decimals as usize));
    }
    text
}

// `value` in hours or degrees as "+uu mm ss.fff", with `decimals` digits of
// the seconds after the point. The sign is '-' for a negative value, also
// when it rounds to zero. Fails for a non-finite value or more than 9
// decimals.
pub fn signed_sexagesimal(value: f64, decimals: u32) -> Result<String> {
    if decimals > MAX_DECIMALS {
        return Err(Error::Sexagesimal {
            text: value.to_string(),
            reason: format!("{decimals} decimals requested, at most {MAX_DECIMALS} are printed"),
        });
    }
    let sign = if finite("sexagesimal value", value)? < 0.0 {
        '-'
    } else {
        '+'
    };
    let steps = steps(libm::fabs(value) * SECONDS_PER_UNIT, decimals);
    Ok(format!("{sign}{}", fields(steps, decimals)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_values_round_before_splitting() {
        assert_eq!(
            signed_sexagesimal(-5.332415138, 4).unwrap(),
            "-05 19 56.6945"
        );
        assert_eq!(signed_sexagesimal(0.5, 4).unwrap(), "+00 30 00.0000");
        assert_eq!(signed_sexagesimal(-0.25, 0).unwrap(), "-00 15 00");
        let just_below_one = 1.0 - 0.4e-3 / SECONDS_PER_UNIT;
        assert_eq!(
            signed_sexagesimal(just_below_one, 3).unwrap(),
            "+01 00 00.000"
        );
        assert_eq!(
            signed_sexagesimal(-just_below_one, 3).unwrap(),
            "-01 00 00.000"
        );
        assert_eq!(signed_sexagesimal(-1e-9, 1).unwrap(), "-00 00 00.0");
        assert_eq!(signed_sexagesimal(123.5, 1).unwrap(), "+123 30 00.0");
    }

    #[test]
    fn rejects_non_finite_values_and_too_many_decimals() {
        assert!(matches!(
            signed_sexagesimal(f64::NAN, 3),
            Err(Error::NotFinite { .. })
        ));
        assert!(matches!(
            signed_sexagesimal(1.0, 10),
            Err(Error::Sexagesimal { .. })
        ));
    }
}
