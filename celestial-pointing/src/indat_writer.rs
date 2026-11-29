use std::fmt::Write;

use celestial_core::angle::Angle;

use crate::astrometry::finite;
use crate::error::{Error, Result};
use crate::indat::{
    check_mount_option, default_aux, sidereal_time, CAPTION_WIDTH, DEFAULT_HUMIDITY,
    DEFAULT_LAPSE_RATE, DEFAULT_WAVELENGTH_UM, FORMAT1_MAX_PLAIN_AUX,
};
use crate::observation::Observation;
use crate::run_params::RunParams;
use crate::sexagesimal;

// Printed precision of each Format 1 column: RA to 1e-4 s of time,
// declination and latitude to 1e-3 arcsec, sidereal time to 1e-3 min of time.
const RA_DECIMALS: u32 = 4;
const RA_UNITS_PER_SECOND: i64 = 10_000;
const DEC_DECIMALS: u32 = 3;
const SIDEREAL_UNITS_PER_MINUTE: i64 = 1_000;
const SECONDS_PER_DAY: i64 = 86_400;
const MINUTES_PER_DAY: i64 = 1_440;

// The INDAT Format 1 text of a run. Each observation's RA columns are
// written relative to its `local_angle` after rounding it to the printed
// precision: star RA = angle - h and mount RA = angle - h_mech. The reader
// subtracts the RA from the same printed angle, so the angle's rounding
// cancels in the hour angles. Each RA is then rounded to its own column.
// Auxiliary readings equal to those the reader gives a record without any
// are left out.
pub(crate) fn format_indat(
    caption: &str,
    options: &[String],
    run: &RunParams,
    observations: &[&Observation],
) -> Result<String> {
    let mut text = caption_record(caption)?;
    for option in options {
        text.push_str(&option_record(option)?);
    }
    text.push_str(&run_record(run)?);
    for (index, obs) in observations.iter().enumerate() {
        text.push_str(&observation_record(index + 1, obs)?);
    }
    Ok(text)
}

fn caption_record(caption: &str) -> Result<String> {
    let caption: String = caption.trim().chars().take(CAPTION_WIDTH).collect();
    let caption = caption.trim_end();
    if caption.is_empty() || caption.contains(['\n', '\r']) {
        return Err(write_error(format!(
            "the caption must be one non-empty line: {caption:?}"
        )));
    }
    if caption.starts_with('!') || caption.ends_with('\\') || caption.eq_ignore_ascii_case("END") {
        return Err(write_error(format!(
            "the reader would not take {caption:?} as the caption"
        )));
    }
    Ok(format!("{caption}\n"))
}

fn option_record(option: &str) -> Result<String> {
    let option = option.trim();
    if option.is_empty() || option.contains(['\n', '\r']) || option.ends_with('\\') {
        return Err(write_error(format!("invalid option {option:?}")));
    }
    check_mount_option(0, &option.to_uppercase()).map_err(|e| write_error(e.to_string()))?;
    Ok(format!(":{option}\n"))
}

fn run_record(run: &RunParams) -> Result<String> {
    let mut record = dms(run.latitude, "latitude")?;
    let weather = weather_fields(run)?;
    match (run.date, weather.is_empty()) {
        (Some((year, month, day)), _) => {
            write_fields(&mut record, &[year.into(), month.into(), day.into()])
        }
        (None, true) => {}
        (None, false) => {
            return Err(write_error(
                "the run record needs a date to carry weather".to_string(),
            ))
        }
    }
    for value in weather {
        write!(record, " {value}").map_err(fmt_error)?;
    }
    record.push('\n');
    Ok(record)
}

fn write_fields(record: &mut String, fields: &[i64]) {
    for field in fields {
        record.push(' ');
        record.push_str(&field.to_string());
    }
}

// The weather fields in record order, up to the last one that is given or
// differs from its default. The reader fills fields by position, so a field
// that is not given cannot be followed by one that is.
fn weather_fields(run: &RunParams) -> Result<Vec<f64>> {
    let fields = [
        run.weather.temperature_c,
        run.weather.pressure_hpa,
        run.weather.height_m,
        Some(run.weather.humidity).filter(|v| *v != DEFAULT_HUMIDITY),
        Some(run.weather.wavelength_um).filter(|v| *v != DEFAULT_WAVELENGTH_UM),
        Some(run.weather.lapse_rate).filter(|v| *v != DEFAULT_LAPSE_RATE),
    ];
    let defaults = [
        None,
        None,
        None,
        Some(run.weather.humidity),
        Some(run.weather.wavelength_um),
        Some(run.weather.lapse_rate),
    ];
    let count = fields
        .iter()
        .rposition(Option::is_some)
        .map_or(0, |i| i + 1);
    (0..count)
        .map(|i| match fields[i].or(defaults[i]) {
            Some(value) if value.is_finite() => Ok(value),
            Some(value) => Err(write_error(format!("weather field {} is {value}", i + 1))),
            None => Err(write_error(format!(
                "weather field {} is not given but a later field is",
                i + 1
            ))),
        })
        .collect()
}

// `seq` is the sequence number the reader gives the record.
fn observation_record(seq: usize, obs: &Observation) -> Result<String> {
    let (hours, minutes) = sidereal_fields(obs.local_angle)?;
    let angle = sidereal_time(&[hours.as_str(), minutes.as_str()])?;
    let mut record = format!(
        "{} {} {} {}  {hours} {minutes}",
        hms(angle - obs.star.h(), "star RA")?,
        dms(obs.star.d(), "star declination")?,
        hms(angle - obs.reading.h(), "mount RA")?,
        dms(obs.reading.d(), "mount declination")?,
    );
    if obs.aux != default_aux(seq) {
        record.push_str(&aux_fields(&obs.aux)?);
    }
    record.push('\n');
    Ok(record)
}

// Up to FORMAT1_MAX_PLAIN_AUX readings are written plainly; the reader needs
// '&' before any more.
fn aux_fields(aux: &[f64]) -> Result<String> {
    let mut text = String::new();
    for (index, value) in aux.iter().enumerate() {
        if !value.is_finite() {
            return Err(write_error(format!(
                "auxiliary reading {} is {value}",
                index + 1
            )));
        }
        if index == FORMAT1_MAX_PLAIN_AUX {
            text.push_str(" &");
        }
        write!(text, " {value}").map_err(fmt_error)?;
    }
    Ok(text)
}

// "hh mm.mmm", wrapped to [0, 24h).
fn sidereal_fields(radians: f64) -> Result<(String, String)> {
    let minutes = Angle::from_radians(finite("sidereal angle", radians)?).hours() * 60.0;
    let units = rounded(minutes, SIDEREAL_UNITS_PER_MINUTE)
        .rem_euclid(MINUTES_PER_DAY * SIDEREAL_UNITS_PER_MINUTE);
    let (whole, fraction) = (
        units / SIDEREAL_UNITS_PER_MINUTE,
        units % SIDEREAL_UNITS_PER_MINUTE,
    );
    Ok((
        format!("{:02}", whole / 60),
        format!("{:02}.{fraction:03}", whole % 60),
    ))
}

// "hh mm ss.ssss", wrapped to [0, 24h).
fn hms(radians: f64, quantity: &str) -> Result<String> {
    let seconds = Angle::from_radians(finite(quantity, radians)?).hours() * 3600.0;
    let steps =
        sexagesimal::steps(seconds, RA_DECIMALS).rem_euclid(SECONDS_PER_DAY * RA_UNITS_PER_SECOND);
    Ok(sexagesimal::fields(steps, RA_DECIMALS))
}

// "+dd mm ss.sss"; the degrees take more digits beyond 99.
fn dms(radians: f64, quantity: &str) -> Result<String> {
    let degrees = Angle::from_radians(finite(quantity, radians)?).degrees();
    sexagesimal::signed_sexagesimal(degrees, DEC_DECIMALS)
}

// `value` counted in units of 1/`per_unit`, rounded to the nearest unit.
fn rounded(value: f64, per_unit: i64) -> i64 {
    libm::round(value * per_unit as f64) as i64
}

fn write_error(reason: String) -> Error {
    Error::IndatWrite { reason }
}

fn fmt_error(error: std::fmt::Error) -> Error {
    write_error(error.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::astrometry::{Refraction, RunRefraction};
    use crate::frames::{ApparentPlace, MountReading};
    use crate::observation::{ObsId, ObservationSet};
    use celestial_core::constants::{ARCSEC_TO_RAD, PI, TWOPI};

    // Header and observations 37, 97 and 125 of cgx-l-data.dat.
    const CGXL_EXCERPT: &str = "ASCOM Mount
:NODA
:EQUAT
+39 00 26 2024 7 14 29.20 987.00 231.65  0.94 0.5500 0.0065
08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 49 12.784  16 42.409
20 14 04.6282 +48 48 10.880 07 58 37.0641 +132 51 01.789  17 10.190
20 24 16.0419 -04 48 45.457 08 04 16.5024 -173 33 50.216  17 25.865
";

    const CGXL_WRITTEN: &str = "ASCOM Mount
:NODA
:EQUAT
+39 00 26.000 2024 7 14 29.2 987 231.65 0.94
08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 49 12.784  16 42.409
20 14 04.6282 +48 48 10.880 07 58 37.0641 +132 51 01.789  17 10.190
20 24 16.0419 -04 48 45.457 08 04 16.5024 -173 33 50.216  17 25.865
";

    // One unit of the last printed digit of each column, in radians.
    const RA_UNIT: f64 = TWOPI / (86_400.0 * 10_000.0);
    const DEC_UNIT: f64 = 1e-3 * ARCSEC_TO_RAD;
    const SIDEREAL_UNIT: f64 = TWOPI / (1_440.0 * 1_000.0);

    fn no_refraction() -> Refraction {
        Refraction::new(0.0, 0.0).unwrap()
    }

    fn unrefracted() -> RunRefraction {
        RunRefraction::Constants(no_refraction())
    }

    #[test]
    fn cgxl_excerpt_is_written_as_read() {
        let set = ObservationSet::from_indat(CGXL_EXCERPT, unrefracted()).unwrap();
        let text = set.to_indat().unwrap();
        assert_eq!(text, CGXL_WRITTEN);
        assert_eq!(
            ObservationSet::from_indat(&text, unrefracted()).unwrap(),
            set
        );
    }

    // Observations spread over every column's range, including mount
    // declinations beyond the pole and angles that wrap past 24h.
    fn spread_observations(count: usize) -> Vec<Observation> {
        (0..count)
            .map(|k| {
                let x = k as f64;
                let fraction = |step: f64| (x * step).fract();
                let star_d = (fraction(0.618_033_988_749_894_9) - 0.5) * 3.1;
                let mount_d = (fraction(0.414_213_562_373_095_1) - 0.5) * 3.0 * PI * 0.999;
                Observation {
                    id: ObsId(k + 1),
                    star: ApparentPlace::new(
                        (fraction(0.754_877_666_246_692_7) - 0.5) * TWOPI,
                        star_d,
                    )
                    .unwrap(),
                    reading: MountReading::new(
                        (fraction(0.569_840_290_998_053_2) - 0.5) * TWOPI,
                        mount_d,
                    )
                    .unwrap(),
                    local_angle: fraction(0.267_949_192_431_122_8) * TWOPI,
                    aux: if k % 3 == 0 {
                        vec![x * 0.1, -2.5, 7.0]
                    } else {
                        Vec::new()
                    },
                }
            })
            .collect()
    }

    fn spread_set() -> ObservationSet {
        let run = ObservationSet::from_indat(CGXL_EXCERPT, unrefracted())
            .unwrap()
            .run;
        ObservationSet {
            caption: "spread".into(),
            options: vec!["ALLSKY".into()],
            run,
            refraction: no_refraction(),
            observations: spread_observations(500),
            rejected: Vec::new(),
        }
    }

    // The largest difference in each column, in units of its last printed
    // digit: star RA (as hour angle), star Dec, mount RA, mount Dec,
    // sidereal time.
    fn largest_differences(written: &[Observation], read: &[Observation]) -> [f64; 5] {
        let wrapped = |a: f64| libm::fabs(libm::remainder(a, TWOPI));
        let mut largest = [0.0_f64; 5];
        for (a, b) in written.iter().zip(read) {
            let differences = [
                wrapped(a.star.h() - b.star.h()) / RA_UNIT,
                libm::fabs(a.star.d() - b.star.d()) / DEC_UNIT,
                wrapped(a.reading.h() - b.reading.h()) / RA_UNIT,
                libm::fabs(a.reading.d() - b.reading.d()) / DEC_UNIT,
                wrapped(a.local_angle - b.local_angle) / SIDEREAL_UNIT,
            ];
            for (l, d) in largest.iter_mut().zip(differences) {
                *l = l.max(d);
            }
        }
        largest
    }

    #[test]
    fn round_trip_keeps_each_column_to_its_printed_precision() {
        let set = spread_set();
        let read = ObservationSet::from_indat(&set.to_indat().unwrap(), unrefracted()).unwrap();
        assert!(read.rejected.is_empty());
        assert_eq!(read.observations.len(), set.observations.len());
        let largest = largest_differences(&set.observations, &read.observations);
        eprintln!("largest differences in printed units: {largest:?}");
        for (column, value) in ["star RA", "star Dec", "mount RA", "mount Dec", "sidereal"]
            .iter()
            .zip(largest)
        {
            assert!(value <= 0.5, "{column}: {value} units");
        }
        for (a, b) in set.observations.iter().zip(&read.observations) {
            assert_eq!(a.id, b.id);
            let expected = if a.aux.is_empty() {
                default_aux(a.id.0)
            } else {
                a.aux.clone()
            };
            assert_eq!(b.aux, expected);
        }
    }

    // Observations made from ICRS places carry the local apparent sidereal
    // time. Written and read back, each hour angle is kept to half a unit
    // of the RA columns, and the sidereal time to half a unit of its own.
    #[test]
    fn observations_from_icrs_keep_their_hour_angles() {
        use celestial_coords::frames::icrs::ICRSPosition;
        use celestial_core::location::Location;
        use celestial_time::scales::utc::utc_from_calendar;
        let site = Location::from_degrees(39.007222, -104.881, 1840.0).unwrap();
        let mut observations = Vec::new();
        for (k, (ra_hours, dec_deg)) in [(3.0175, 89.3741), (16.3, 0.25), (19.0, 45.0)]
            .into_iter()
            .enumerate()
        {
            for (m, hour) in [2, 9, 15].into_iter().enumerate() {
                let utc = utc_from_calendar(2026, 1, 20, hour, 33, 7.5).unwrap();
                let star =
                    ICRSPosition::new(Angle::from_hours(ra_hours), Angle::from_degrees(dec_deg))
                        .unwrap();
                let reading = MountReading::new(0.3 * m as f64 - 0.4, 1.9).unwrap();
                let id = ObsId(3 * k + m + 1);
                observations
                    .push(Observation::from_icrs(id, &star, &utc, &site, None, reading).unwrap());
            }
        }
        let set = ObservationSet {
            options: vec!["ALLSKY".into()],
            observations,
            ..spread_set()
        };
        let read = ObservationSet::from_indat(&set.to_indat().unwrap(), unrefracted()).unwrap();
        let largest = largest_differences(&set.observations, &read.observations);
        eprintln!("largest differences in printed units: {largest:?}");
        for (column, value) in ["star h", "star Dec", "mount h", "mount Dec", "sidereal"]
            .iter()
            .zip(largest)
        {
            assert!(value <= 0.5, "{column}: {value} units");
        }
    }

    #[test]
    fn rejected_observations_are_written_in_id_order() {
        let mut set = spread_set();
        let rejected = set.observations.split_off(400);
        set.rejected = rejected.into_iter().rev().collect();
        let read = ObservationSet::from_indat(&set.to_indat().unwrap(), unrefracted()).unwrap();
        let ids: Vec<usize> = read.observations.iter().map(|obs| obs.id.0).collect();
        assert_eq!(ids, (1..=500).collect::<Vec<_>>());
    }

    #[test]
    fn sexagesimal_fields_carry_instead_of_printing_sixty() {
        let just_below = |unit: f64| TWOPI - 0.4 * unit;
        assert_eq!(hms(just_below(RA_UNIT), "ra").unwrap(), "00 00 00.0000");
        assert_eq!(hms(-1.4 * RA_UNIT, "ra").unwrap(), "23 59 59.9999");
        let (hours, minutes) = sidereal_fields(just_below(SIDEREAL_UNIT)).unwrap();
        assert_eq!((hours.as_str(), minutes.as_str()), ("00", "00.000"));
        let one_degree = Angle::from_degrees(1.0).radians();
        assert_eq!(
            dms(one_degree - 0.4 * DEC_UNIT, "d").unwrap(),
            "+01 00 00.000"
        );
        assert_eq!(dms(-4.5, "d").unwrap(), "-257 49 51.628");
    }

    fn run_with(edit: impl Fn(&mut RunParams)) -> Result<String> {
        let mut run = spread_set().run;
        edit(&mut run);
        run_record(&run)
    }

    #[test]
    fn run_record_writes_weather_up_to_the_last_field_given() {
        assert_eq!(
            run_with(|_| {}).unwrap(),
            "+39 00 26.000 2024 7 14 29.2 987 231.65 0.94\n"
        );
        let defaults = run_with(|run| {
            run.weather.humidity = DEFAULT_HUMIDITY;
            run.weather.height_m = None;
        });
        assert_eq!(defaults.unwrap(), "+39 00 26.000 2024 7 14 29.2 987\n");
        let lapse = run_with(|run| run.weather.lapse_rate = 0.006);
        assert_eq!(
            lapse.unwrap(),
            "+39 00 26.000 2024 7 14 29.2 987 231.65 0.94 0.55 0.006\n"
        );
        let bare = run_with(|run| {
            run.date = None;
            run.weather.temperature_c = None;
            run.weather.pressure_hpa = None;
            run.weather.height_m = None;
            run.weather.humidity = DEFAULT_HUMIDITY;
            run.latitude = -run.latitude;
        });
        assert_eq!(bare.unwrap(), "-39 00 26.000\n");
    }

    #[test]
    fn run_record_rejects_what_the_reader_cannot_read_back() {
        assert!(matches!(
            run_with(|run| run.weather.pressure_hpa = None),
            Err(Error::IndatWrite { .. })
        ));
        assert!(run_with(|run| run.date = None).is_err());
        assert!(run_with(|run| run.weather.temperature_c = Some(f64::NAN)).is_err());
        assert!(run_with(|run| run.latitude = f64::INFINITY).is_err());
    }

    #[test]
    fn rejects_captions_options_and_values_the_reader_cannot_read_back() {
        let set = spread_set();
        for caption in ["", "  ", "! comment", "END", "two\nlines", "continued \\"] {
            let set = ObservationSet {
                caption: caption.into(),
                ..set.clone()
            };
            assert!(set.to_indat().is_err(), "{caption:?}");
        }
        for option in ["", "ALTAZ", "gimbal 0 0 0", "A\nB"] {
            let set = ObservationSet {
                options: vec![option.into()],
                ..set.clone()
            };
            assert!(set.to_indat().is_err(), "{option:?}");
        }
        let mut bad = set.clone();
        bad.observations[1].aux = vec![1.0, f64::NAN];
        assert!(bad.to_indat().is_err());
        let mut bad = set.clone();
        bad.observations[0].local_angle = f64::INFINITY;
        assert!(matches!(bad.to_indat(), Err(Error::NotFinite { .. })));
    }

    #[test]
    fn long_captions_are_cut_as_the_reader_cuts_them() {
        let caption = "x".repeat(90);
        let set = ObservationSet {
            caption: caption.clone(),
            ..spread_set()
        };
        let read = ObservationSet::from_indat(&set.to_indat().unwrap(), unrefracted()).unwrap();
        assert_eq!(read.caption, caption[..CAPTION_WIDTH]);
    }
}
