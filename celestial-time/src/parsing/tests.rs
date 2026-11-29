use super::*;

fn parse(s: &str) -> TimeResult<ParsedDateTime> {
    parse_iso8601(s, UtcDesignator::Rejected)
}

#[test]
fn test_iso8601() {
    let dt = parse("2000-01-01T12:00:00").unwrap();
    assert_eq!(dt.year, 2000);
    assert_eq!(dt.month, 1);
    assert_eq!(dt.day, 1);
    assert_eq!(dt.hour, 12);
    assert_eq!(dt.minute, 0);
    assert_eq!(dt.second, 0.0);
}

#[test]
fn test_iso8601_with_fractional_seconds() {
    let dt = parse("2000-01-01T12:00:00.123").unwrap();
    assert_eq!(dt.second, 0.123);
}

#[test]
fn test_z_suffix_is_rejected() {
    for input in ["2000-01-01T12:00:00Z", " 2000-01-01T12:00:00.123Z "] {
        assert_eq!(
            parse(input).unwrap_err(),
            TimeError::ParseError(format!("Only UTC takes a Z suffix: '{}'", input.trim()))
        );
    }
}

#[test]
fn test_iso8601_space_separator() {
    let dt = parse("2000-01-01 12:00:00").unwrap();
    assert_eq!(dt.year, 2000);
    assert_eq!(dt.hour, 12);
}

#[test]
fn test_invalid_format() {
    assert!(parse("not-a-date").is_err());
    assert!(parse("2000-01-01").is_err());
    assert!(parse("12:00:00").is_err());
}

#[test]
fn test_invalid_ranges() {
    assert!(parse("2000-13-01T12:00:00").is_err());
    assert!(parse("2000-01-32T12:00:00").is_err());
    assert!(parse("2000-01-01T25:00:00").is_err());
    assert!(parse("2000-01-01T12:60:00").is_err());
    assert_eq!(
        parse("2000-01-01T12:00:61").unwrap_err(),
        TimeError::ParseError("Second out of range: 61".to_string())
    );
}

#[test]
fn test_leap_second_is_left_to_the_scale() {
    let dt = parse("2016-12-31T23:59:60.5").unwrap();
    assert_eq!(dt.second, 60.5);
    assert_eq!(
        dt.to_julian_date(),
        Err(TimeError::InvalidDate(
            "time 23:59:60.5 is out of range".to_string()
        ))
    );
}

#[test]
fn test_to_julian_date() {
    let dt = parse("2000-01-01T12:00:00").unwrap();
    let jd = dt.to_julian_date().unwrap();
    assert_eq!(jd.to_f64(), celestial_core::constants::J2000_JD);
}

#[test]
fn test_long_fractions_are_accepted() {
    for (input, expected) in [
        ("2000-01-01T12:00:00.123456789012", 0.123456789012),
        ("2000-01-01T12:00:59.99999999999999", 59.99999999999999),
        ("2000-01-01T12:00:00.000000000000000000001", 1e-21),
    ] {
        assert_eq!(parse(input).unwrap().second, expected, "{}", input);
    }
    assert!(parse(&"2000-01-01T12:00:00.".repeat(10)).is_err());
}

#[test]
fn test_invalid_date_component_counts() {
    assert!(parse("2000T12:00:00").is_err());
    assert!(parse("2000-01T12:00:00").is_err());
    assert!(parse("2000-01-01-01T12:00:00").is_err());
}

#[test]
fn test_invalid_year_formats() {
    assert!(parse("20a0-01-01T12:00:00").is_err());
    assert!(parse("200-01-01T12:00:00").is_err());
    assert!(parse("20000-01-01T12:00:00").is_err());
}

#[test]
fn test_invalid_month_formats() {
    assert!(parse("2000-a-01T12:00:00").is_err());
    assert!(parse("2000-ab-01T12:00:00").is_err());
    assert!(parse("2000-123-01T12:00:00").is_err());
}

#[test]
fn test_invalid_day_formats() {
    assert!(parse("2000-01-aT12:00:00").is_err());
    assert!(parse("2000-01-abT12:00:00").is_err());
    assert!(parse("2000-01-123T12:00:00").is_err());
}

#[test]
fn test_invalid_time_component_counts() {
    assert!(parse("2000-01-01T12").is_err());
    assert!(parse("2000-01-01T12:00").is_err());
    assert!(parse("2000-01-01T12:00:00:00").is_err());
}

#[test]
fn test_invalid_hour_formats() {
    assert!(parse("2000-01-01Ta:00:00").is_err());
    assert!(parse("2000-01-01Tab:00:00").is_err());
    assert!(parse("2000-01-01T123:00:00").is_err());
}

#[test]
fn test_invalid_minute_formats() {
    assert!(parse("2000-01-01T12:a:00").is_err());
    assert!(parse("2000-01-01T12:ab:00").is_err());
    assert!(parse("2000-01-01T12:123:00").is_err());
}

#[test]
fn test_invalid_second_format() {
    assert!(parse("2000-01-01T12:00:ab").is_err());
    assert!(parse("2000-01-01T12:00:").is_err());
}

#[test]
fn test_seconds_accept_only_digits_and_one_decimal_point() {
    for seconds in [
        "NaN", "nan", "inf", "-inf", "infinity", "-1", "+5", "-0", "1e1", "5.", ".5", "123",
        "5.5.5", "0x1", "5,5", "1_0", "5", "5.25", "059",
    ] {
        let input = format!("2000-01-01T12:00:{}", seconds);
        match parse(&input) {
            Err(TimeError::ParseError(msg)) => {
                assert_eq!(msg, format!("Invalid second: '{}'", seconds))
            }
            other => panic!("{}: expected ParseError, got {:?}", input, other),
        }
    }
}

#[test]
fn test_seconds_values() {
    for (seconds, expected) in [
        ("05", 5.0),
        ("05.25", 5.25),
        ("59.999999999", 59.999999999),
        ("00.000000000001", 1e-12),
    ] {
        let input = format!("2000-01-01T12:00:{}", seconds);
        assert_eq!(parse(&input).unwrap().second, expected, "{}", input);
    }
}

#[test]
fn test_fields_must_be_zero_padded() {
    for (input, message) in [
        ("2000-1-01T00:00:00", "Invalid month: '1'"),
        ("2000-01-1T00:00:00", "Invalid day: '1'"),
        ("2000-01-01T0:00:00", "Invalid hour: '0'"),
        ("2000-01-01T00:0:00", "Invalid minute: '0'"),
        ("2000-01-01T00:00:0", "Invalid second: '0'"),
        ("2000-1-1T0:0:0", "Invalid month: '1'"),
    ] {
        assert_eq!(
            parse(input).unwrap_err(),
            TimeError::ParseError(message.to_string()),
            "{}",
            input
        );
    }
}

#[test]
fn test_edge_case_ranges() {
    assert!(parse("2000-00-01T12:00:00").is_err());
    assert!(parse("2000-01-00T12:00:00").is_err());
    assert!(parse("2000-12-31T23:59:59.999").is_ok());
}

#[test]
fn test_whitespace_handling() {
    let dt = parse("  2000-01-01T12:00:00  ").unwrap();
    assert_eq!(dt.year, 2000);
    assert_eq!(dt.hour, 12);
}

#[test]
fn test_expanded_years_are_accepted() {
    use crate::scales::tt::{tt_from_calendar, TT};
    use std::str::FromStr;

    for (input, (year, month, day)) in [
        ("-0500-03-01T00:00:00", (-500, 3, 1)),
        ("+12000-01-01T00:00:00", (12000, 1, 1)),
        ("+2026-03-20T00:00:00", (2026, 3, 20)),
        ("-4799-01-01T00:00:00", (-4799, 1, 1)),
        ("+0000-01-01T00:00:00", (0, 1, 1)),
    ] {
        assert_eq!(
            TT::from_str(input),
            tt_from_calendar(year, month, day, 0, 0, 0.0),
            "{input}"
        );
    }
}

#[test]
fn test_out_of_range_years_name_the_range() {
    use crate::scales::tt::TT;
    use std::str::FromStr;

    for (input, year) in [
        ("-4800-12-31T00:00:00", "-4800"),
        ("+2147483648-01-01T00:00:00", "2147483648"),
        (
            "+99999999999999999999-01-01T00:00:00",
            "99999999999999999999",
        ),
    ] {
        assert_eq!(
            TT::from_str(input),
            Err(TimeError::ParseError(format!(
                "Year {year} is out of range: years must be from -4799 to 2147483647"
            ))),
            "{input}"
        );
    }
}

#[test]
fn test_signed_years_need_four_digits() {
    use crate::scales::tt::TT;
    use std::str::FromStr;

    for (input, field) in [
        ("+026-01-01T00:00:00", "+026"),
        ("-12-01-01T00:00:00", "-12"),
        ("+-2026-01-01T00:00:00", "+-2026"),
        ("+20a6-01-01T00:00:00", "+20a6"),
    ] {
        assert_eq!(
            TT::from_str(input),
            Err(TimeError::ParseError(format!("Invalid year: '{field}'"))),
            "{input}"
        );
    }
}

#[test]
fn test_lowercase_t_separator_is_accepted() {
    // RFC 3339 section 5.6 allows the T separator in either case, as it does Z.
    let upper = parse("2026-03-20T04:30:00.25").unwrap();
    let lower = parse("2026-03-20t04:30:00.25").unwrap();
    assert_eq!(
        lower.to_julian_date().unwrap().parts(),
        upper.to_julian_date().unwrap().parts()
    );
    let utc = parse_iso8601("2026-03-20t04:30:00z", UtcDesignator::Accepted).unwrap();
    assert_eq!((utc.year, utc.hour, utc.minute), (2026, 4, 30));
}
