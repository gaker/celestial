use crate::julian::JulianDate;
use crate::scales::common::{validate_calendar_date, MIN_CALENDAR_YEAR};
use crate::{TimeError, TimeResult};
use std::fmt;

#[derive(Debug, Clone)]
pub(crate) struct ParsedDateTime {
    pub(crate) year: i32,
    pub(crate) month: u8,
    pub(crate) day: u8,
    pub(crate) hour: u8,
    pub(crate) minute: u8,
    pub(crate) second: f64,
}

impl ParsedDateTime {
    pub(crate) fn to_julian_date(&self) -> TimeResult<JulianDate> {
        JulianDate::from_calendar(
            self.year,
            self.month,
            self.day,
            self.hour,
            self.minute,
            self.second,
        )
    }
}

// Whether the string may end in the UTC designator Z. RFC 3339 allows Z and the
// T separator in either case. Only the UTC parser accepts Z.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum UtcDesignator {
    Accepted,
    Rejected,
}

pub(crate) fn parse_iso8601(s: &str, designator: UtcDesignator) -> TimeResult<ParsedDateTime> {
    let s = s.trim();
    let body = strip_utc_designator(s, designator)?;
    let (date, time) = split_date_and_time(body).ok_or_else(|| {
        TimeError::ParseError(format!(
            "Invalid datetime format: '{}'. Expected YYYY-MM-DDTHH:MM:SS",
            s
        ))
    })?;
    let [year, month, day] = split_date(date)?;
    let [hour, minute, second] = split_fields(time, ':', "time", "HH:MM:SS")?;
    let parsed = ParsedDateTime {
        year: parse_year(year)?,
        month: digits(month, 2, "month")? as u8,
        day: digits(day, 2, "day")? as u8,
        hour: digits(hour, 2, "hour")? as u8,
        minute: digits(minute, 2, "minute")? as u8,
        second: parse_seconds(second)?,
    };
    check_ranges(&parsed)?;
    Ok(parsed)
}

fn strip_utc_designator(s: &str, designator: UtcDesignator) -> TimeResult<&str> {
    if designator == UtcDesignator::Rejected {
        if s.ends_with(['Z', 'z']) {
            return Err(TimeError::ParseError(format!(
                "Only UTC takes a Z suffix: '{}'",
                s
            )));
        }
        return Ok(s);
    }
    let Some(z) = s.find(['Z', 'z']) else {
        return Ok(s);
    };
    let after = &s[z + 1..];
    if !after.is_empty() {
        return Err(TimeError::ParseError(format!(
            "Unexpected text '{}' after the Z suffix: '{}'",
            after, s
        )));
    }
    Ok(&s[..z])
}

// The separator is T, t or a space right after the date's last digit. Taking any
// lowercase t would split "invalid-date" in the middle of a word.
fn split_date_and_time(s: &str) -> Option<(&str, &str)> {
    let at = s.char_indices().find_map(|(i, c)| {
        let after_digit = s[..i].ends_with(|d: char| d.is_ascii_digit());
        (matches!(c, 'T' | 't' | ' ') && after_digit).then_some(i)
    })?;
    Some((&s[..at], &s[at + 1..]))
}

// Splitting from the right keeps the sign of an expanded year with the year.
fn split_date(date: &str) -> TimeResult<[&str; 3]> {
    let mut fields = date.rsplitn(3, '-');
    match (fields.next(), fields.next(), fields.next()) {
        (Some(day), Some(month), Some(year)) => Ok([year, month, day]),
        _ => Err(TimeError::ParseError(format!(
            "Invalid date format: '{}'. Expected YYYY-MM-DD",
            date
        ))),
    }
}

// A plain year has four digits. ISO 8601's expanded form adds a sign and
// allows more digits, which reaches years before 0 and after 9999.
fn parse_year(field: &str) -> TimeResult<i32> {
    let (negative, magnitude) = match field.as_bytes().first() {
        Some(b'+') => (false, &field[1..]),
        Some(b'-') => (true, &field[1..]),
        _ => return digits(field, 4, "year").map(i32::from),
    };
    if magnitude.len() < 4 || !magnitude.bytes().all(|b| b.is_ascii_digit()) {
        return Err(TimeError::ParseError(format!("Invalid year: '{}'", field)));
    }
    let shown = if negative { field } else { magnitude };
    let out_of_range = || {
        TimeError::ParseError(format!(
            "Year {} is out of range: years must be from {} to {}",
            shown,
            MIN_CALENDAR_YEAR,
            i32::MAX
        ))
    };
    // All digits, so parsing fails only on overflow.
    let magnitude = magnitude.parse::<i64>().map_err(|_| out_of_range())?;
    let year = if negative { -magnitude } else { magnitude };
    if year < i64::from(MIN_CALENDAR_YEAR) {
        return Err(out_of_range());
    }
    i32::try_from(year).map_err(|_| out_of_range())
}

fn split_fields<'a>(
    s: &'a str,
    separator: char,
    name: &str,
    shape: &str,
) -> TimeResult<[&'a str; 3]> {
    let mut fields = s.split(separator);
    match (fields.next(), fields.next(), fields.next(), fields.next()) {
        (Some(a), Some(b), Some(c), None) => Ok([a, b, c]),
        _ => Err(TimeError::ParseError(format!(
            "Invalid {} format: '{}'. Expected {}",
            name, s, shape
        ))),
    }
}

// ISO 8601 fields have a fixed width, so `2000-1-1T0:0:0` is not a date.
fn digits(field: &str, width: usize, name: &str) -> TimeResult<u16> {
    if field.len() != width || !field.bytes().all(|b| b.is_ascii_digit()) {
        return Err(TimeError::ParseError(format!(
            "Invalid {}: '{}'",
            name, field
        )));
    }
    Ok(field.bytes().fold(0, |n, b| n * 10 + u16::from(b - b'0')))
}

// A UTC minute can hold a leap second, so 60.x is syntactically valid; each
// scale then checks whether the day it names has that second.
fn check_ranges(parsed: &ParsedDateTime) -> TimeResult<()> {
    validate_calendar_date(parsed.year, parsed.month.into(), parsed.day.into())?;
    if parsed.hour > 23 {
        return Err(out_of_range("Hour", parsed.hour));
    }
    if parsed.minute > 59 {
        return Err(out_of_range("Minute", parsed.minute));
    }
    if parsed.second >= 61.0 {
        return Err(out_of_range("Second", parsed.second));
    }
    Ok(())
}

fn out_of_range(name: &str, value: impl fmt::Display) -> TimeError {
    TimeError::ParseError(format!("{} out of range: {}", name, value))
}

// f64's FromStr also takes signs, exponents, "NaN" and "inf", none of which
// belong in an ISO 8601 time, so check the shape before converting. The
// fraction may have any number of digits.
fn parse_seconds(s: &str) -> TimeResult<f64> {
    let is_digits = |part: &str| !part.is_empty() && part.bytes().all(|b| b.is_ascii_digit());
    let well_formed = match s.split_once('.') {
        Some((whole, fraction)) => whole.len() == 2 && is_digits(whole) && is_digits(fraction),
        None => s.len() == 2 && is_digits(s),
    };
    let invalid = || TimeError::ParseError(format!("Invalid second: '{}'", s));
    if !well_formed {
        return Err(invalid());
    }
    s.parse::<f64>().map_err(|_| invalid())
}

#[cfg(test)]
mod tests;
