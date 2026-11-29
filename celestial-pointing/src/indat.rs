use std::path::Path;

use celestial_core::angle::{parse_dms, parse_hms, Angle};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};
use crate::frames::{ApparentPlace, MountReading};
use crate::observation::{has_all_sky, split_on_reading, ObsId, Observation};
use crate::run_params::{RunParams, RunWeather};

const FORMAT1_FIELDS: usize = 14;
pub(crate) const FORMAT1_MAX_PLAIN_AUX: usize = 2;
const AUX_SEPARATOR: &str = "&";
pub(crate) const CAPTION_WIDTH: usize = 80;
const RUN_WEATHER_FIELDS: usize = 6;

pub(crate) const DEFAULT_HUMIDITY: f64 = 0.5;
pub(crate) const DEFAULT_WAVELENGTH_UM: f64 = 0.55;
pub(crate) const DEFAULT_LAPSE_RATE: f64 = 0.0065;

#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) struct IndatRecord {
    pub(crate) seq: usize,
    pub(crate) star_ra: f64,
    pub(crate) star_dec: f64,
    pub(crate) tel_ra: f64,
    pub(crate) tel_dec: f64,
    pub(crate) sidereal_time: f64,
    pub(crate) aux: Vec<f64>,
}

#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub(crate) struct IndatData {
    pub(crate) caption: String,
    pub(crate) options: Vec<String>,
    pub(crate) run: RunParams,
    pub(crate) observations: Vec<IndatRecord>,
}

impl IndatData {
    // Each record as a typed observation: the star's apparent hour angle is
    // the sidereal time minus its RA, and the mount's mechanical hour angle
    // the sidereal time minus the mount's RA. The id is the sequence number.
    pub(crate) fn observations(&self) -> Result<Vec<Observation>> {
        self.observations
            .iter()
            .map(|record| {
                let st = record.sidereal_time;
                Ok(Observation {
                    id: ObsId(record.seq),
                    star: ApparentPlace::new(st - record.star_ra, record.star_dec)?,
                    reading: MountReading::new(st - record.tel_ra, record.tel_dec)?,
                    local_angle: st,
                    aux: record.aux.clone(),
                })
            })
            .collect()
    }

    // The observations split into those kept on reading and the ids of those
    // rejected. The ALLSKY option keeps every star.
    pub(crate) fn split_on_reading(&self) -> Result<(Vec<Observation>, Vec<Observation>)> {
        let all_sky = has_all_sky(&self.options);
        split_on_reading(self.observations()?, self.run.latitude, all_sky)
    }
}

pub(crate) fn read_indat(path: &Path) -> Result<IndatData> {
    parse_indat(&read_indat_text(path)?)
}

pub(crate) fn read_indat_text(path: &Path) -> Result<String> {
    std::fs::read_to_string(path).map_err(|source| Error::Io {
        context: format!("reading INDAT file {}", path.display()),
        source,
    })
}

pub(crate) fn parse_indat(text: &str) -> Result<IndatData> {
    let records = logical_records(text)?;
    let Some(first) = records.first() else {
        return Err(indat_error(1, "no caption record"));
    };
    let caption: String = first.chars().take(CAPTION_WIDTH).collect();
    let mut index = 1;
    let mut options = Vec::new();
    while let Some(option) = records.get(index).and_then(|r| r.strip_prefix(':')) {
        let option = option.trim().to_uppercase();
        check_mount_option(index + 1, &option)?;
        options.push(option);
        index += 1;
    }
    let Some(run_record) = records.get(index) else {
        return Err(indat_error(index + 1, "no run parameters record"));
    };
    let run = parse_run_params(index + 1, run_record)?;
    let observations = records[index + 1..]
        .iter()
        .enumerate()
        .map(|(offset, record)| parse_observation(index + 2 + offset, offset + 1, record))
        .collect::<Result<Vec<_>>>()?;
    Ok(IndatData {
        caption: caption.trim_end().to_string(),
        options,
        run,
        observations,
    })
}

// The model is for equatorial mounts only, so a run from another mount type
// is refused instead of being fitted as equatorial.
pub(crate) fn check_mount_option(record: usize, option: &str) -> Result<()> {
    match option.split_whitespace().next() {
        Some(mount @ ("ALTAZ" | "GIMBAL")) => Err(indat_error(
            record,
            &format!("{mount} mounts are not supported: only equatorial mounts can be fitted"),
        )),
        _ => Ok(()),
    }
}

// Joins backslash continuations, drops blank and '!' comment lines, and stops at END.
fn logical_records(text: &str) -> Result<Vec<String>> {
    let mut records = Vec::new();
    let mut pending = String::new();
    for raw in text.lines() {
        let line = raw.replace('\t', " ");
        let line = line.trim_end();
        if let Some(head) = line.strip_suffix('\\') {
            pending.push_str(head);
            continue;
        }
        pending.push_str(line);
        let record = pending.trim().to_string();
        pending.clear();
        if record.is_empty() || record.starts_with('!') {
            continue;
        }
        if record.eq_ignore_ascii_case("END") {
            return Ok(records);
        }
        records.push(record);
    }
    if !pending.trim().is_empty() {
        return Err(indat_error(
            records.len() + 1,
            "the last line ends with a continuation backslash",
        ));
    }
    Ok(records)
}

fn parse_run_params(record_number: usize, record: &str) -> Result<RunParams> {
    let fields: Vec<&str> = record.split_whitespace().collect();
    if fields.len() < 3 {
        return Err(indat_error(
            record_number,
            &format!("run parameters record needs a latitude (d m s): {record:?}"),
        ));
    }
    let mut run = RunParams {
        latitude: sexagesimal_degrees(&fields[0..3])?,
        date: None,
        weather: RunWeather::default(),
    };
    let rest = &fields[3..];
    if rest.is_empty() {
        return Ok(run);
    }
    if rest.len() < 3 {
        return Err(indat_error(
            record_number,
            &format!("run parameters date needs year, month and day: {record:?}"),
        ));
    }
    run.date = Some(parse_date(record_number, &rest[0..3])?);
    let weather = &rest[3..];
    if weather.len() > RUN_WEATHER_FIELDS {
        return Err(indat_error(
            record_number,
            &format!(
                "run parameters record has {} weather fields, at most {RUN_WEATHER_FIELDS} are defined: {record:?}",
                weather.len()
            ),
        ));
    }
    apply_weather(record_number, &mut run, weather)?;
    Ok(run)
}

fn parse_date(record_number: usize, fields: &[&str]) -> Result<(i32, u32, u32)> {
    let bad = || indat_error(record_number, &format!("invalid date fields {fields:?}"));
    let year = fields[0].parse::<i32>().map_err(|_| bad())?;
    let month = fields[1].parse::<u32>().map_err(|_| bad())?;
    let day = fields[2].parse::<u32>().map_err(|_| bad())?;
    Ok((year, month, day))
}

// Weather fields in record order: temperature, pressure, height, humidity,
// wavelength, lapse rate.
fn apply_weather(record_number: usize, run: &mut RunParams, fields: &[&str]) -> Result<()> {
    for (position, text) in fields.iter().enumerate() {
        let value = finite_number(record_number, text)?;
        match position {
            0 => run.weather.temperature_c = Some(value),
            1 => run.weather.pressure_hpa = Some(value),
            2 => run.weather.height_m = Some(value),
            3 => run.weather.humidity = value,
            4 => run.weather.wavelength_um = value,
            _ => run.weather.lapse_rate = value,
        }
    }
    Ok(())
}

fn parse_observation(record_number: usize, seq: usize, record: &str) -> Result<IndatRecord> {
    let normalized = record.replace(',', " ");
    let fields: Vec<&str> = normalized.split_whitespace().collect();
    let first = fields.first().copied().unwrap_or_default();
    if first.to_uppercase().starts_with('D') || first.starts_with('*') {
        return Err(indat_error(
            record_number,
            &format!("observation {seq}: subsets and catalog stars are not supported: {record:?}"),
        ));
    }
    if fields.len() < FORMAT1_FIELDS {
        return Err(indat_error(
            record_number,
            &format!(
                "observation {seq}: expected {FORMAT1_FIELDS} Format 1 fields, got {}: {record:?}",
                fields.len()
            ),
        ));
    }
    Ok(IndatRecord {
        seq,
        star_ra: sexagesimal_hours(&fields[0..3])?,
        star_dec: sexagesimal_degrees(&fields[3..6])?,
        tel_ra: sexagesimal_hours(&fields[6..9])?,
        tel_dec: sexagesimal_degrees(&fields[9..12])?,
        sidereal_time: sidereal_time(&fields[12..14])?,
        aux: parse_aux(record_number, seq, &fields[FORMAT1_FIELDS..])?,
    })
}

// Without auxiliary readings, aux1 is seq/100 and aux2 its square.
fn parse_aux(record_number: usize, seq: usize, tail: &[&str]) -> Result<Vec<f64>> {
    if tail.len() > FORMAT1_MAX_PLAIN_AUX && !tail.contains(&AUX_SEPARATOR) {
        return Err(indat_error(
            record_number,
            &format!(
                "observation {seq}: more than {FORMAT1_MAX_PLAIN_AUX} trailing fields without '&'; \
                 Format 2 is not supported"
            ),
        ));
    }
    let aux = tail
        .iter()
        .filter(|field| **field != AUX_SEPARATOR)
        .map(|field| finite_number(record_number, field))
        .collect::<Result<Vec<_>>>()?;
    if !aux.is_empty() {
        return Ok(aux);
    }
    Ok(default_aux(seq))
}

// The auxiliary readings of record `seq` when it gives none.
pub(crate) fn default_aux(seq: usize) -> Vec<f64> {
    let aux1 = seq as f64 / 100.0;
    vec![aux1, aux1 * aux1]
}

fn sexagesimal_hours(fields: &[&str]) -> Result<f64> {
    let text = fields.join(" ");
    parse_hms(&text)
        .map(Angle::radians)
        .map_err(|e| sexagesimal_error(&text, e.to_string()))
}

fn sexagesimal_degrees(fields: &[&str]) -> Result<f64> {
    let text = fields.join(" ");
    parse_dms(&text)
        .map(Angle::radians)
        .map_err(|e| sexagesimal_error(&text, e.to_string()))
}

// Sidereal time is "h m.mmm": hours and decimal minutes. The sign comes from the
// text of the hours field, so "-00 30.0" is negative.
pub(crate) fn sidereal_time(fields: &[&str]) -> Result<f64> {
    let text = fields.join(" ");
    let (sign, hours_text) = match fields[0].strip_prefix('-') {
        Some(rest) => (-1.0, rest),
        None => (1.0, fields[0].strip_prefix('+').unwrap_or(fields[0])),
    };
    let unsigned = |field: &str| -> Result<f64> {
        let starts_with_digit = field.starts_with(|c: char| c.is_ascii_digit() || c == '.');
        match field.parse::<f64>() {
            Ok(value) if starts_with_digit && value.is_finite() => Ok(value),
            _ => Err(sexagesimal_error(
                &text,
                "expected an unsigned number".into(),
            )),
        }
    };
    let hours = unsigned(hours_text)? + unsigned(fields[1])? / 60.0;
    Ok(Angle::from_hours(sign * hours).radians())
}

fn finite_number(record_number: usize, text: &str) -> Result<f64> {
    match text.parse::<f64>() {
        Ok(value) if value.is_finite() => Ok(value),
        _ => Err(indat_error(
            record_number,
            &format!("expected a finite number, got {text:?}"),
        )),
    }
}

fn sexagesimal_error(text: &str, reason: String) -> Error {
    Error::Sexagesimal {
        text: text.to_string(),
        reason,
    }
}

fn indat_error(record: usize, reason: &str) -> Error {
    Error::Indat {
        record,
        reason: reason.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Header and observations 37, 97 and 125 of cgx-l-data.dat. These are rows
    // where the reference's degree and hour conversions round the same way as
    // celestial-core's.
    const CGXL_EXCERPT: &str = "! exported pointing run\r
ASCOM Mount\r
:NODA\r
:EQUAT\r
+39 00 26 2024 7 14 29.20 987.00 231.65  0.94 0.5500 0.0065\r
08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 49 12.784  16 42.409 \r
20 14 04.6282 +48 48 10.880 07 58 37.0641 +132 51 01.789  17 10.190 \r
20 24 16.0419 -04 48 45.457 08 04 16.5024 -173 33 50.216  17 25.865 \r
";

    // star_ra, star_dec, tel_ra, tel_dec, sidereal_time in radians.
    const CGXL_PARSED: [[f64; 5]; 3] = [
        [
            2.301759597957024,
            1.2568780041391552,
            2.1705321894015666,
            1.2884058547614738,
            4.37383437540596,
        ],
        [
            5.297410852004627,
            0.8517734227017375,
            2.0883638335469255,
            2.318678584591222,
            4.495051855280096,
        ],
        [
            5.341874110991297,
            -0.08399618585074978,
            2.1130484833068097,
            -3.0292623708742648,
            4.563446945342624,
        ],
    ];

    fn obs_line(tail: &str) -> String {
        format!(
            "c\n+39 00 26\n08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 49 12.784 16 42.409{tail}\n"
        )
    }

    #[test]
    fn parses_cgxl_header_and_observations() {
        let data = parse_indat(CGXL_EXCERPT).unwrap();
        assert_eq!(data.caption, "ASCOM Mount");
        assert_eq!(data.options, ["NODA", "EQUAT"]);
        assert_eq!(
            data.run,
            RunParams {
                latitude: 0.680804459834877,
                date: Some((2024, 7, 14)),
                weather: RunWeather {
                    temperature_c: Some(29.2),
                    pressure_hpa: Some(987.0),
                    height_m: Some(231.65),
                    humidity: 0.94,
                    wavelength_um: 0.55,
                    lapse_rate: 0.0065,
                },
            }
        );
        let parsed: Vec<[f64; 5]> = data
            .observations
            .iter()
            .map(|o| [o.star_ra, o.star_dec, o.tel_ra, o.tel_dec, o.sidereal_time])
            .collect();
        assert_eq!(parsed, CGXL_PARSED);
        let seqs: Vec<usize> = data.observations.iter().map(|o| o.seq).collect();
        assert_eq!(seqs, [1, 2, 3]);
        assert_eq!(data.observations[2].aux, [0.03, 0.03 * 0.03]);
    }

    #[test]
    fn run_record_with_latitude_only_uses_defaults() {
        let data = parse_indat("caption\n-00 30 00\n").unwrap();
        assert_eq!(data.run.latitude, -Angle::from_degrees(0.5).radians());
        assert_eq!(data.run.date, None);
        assert_eq!(data.run.weather.temperature_c, None);
        assert_eq!(
            [
                data.run.weather.humidity,
                data.run.weather.wavelength_um,
                data.run.weather.lapse_rate
            ],
            [0.5, 0.55, 0.0065]
        );
        assert!(data.observations.is_empty());
    }

    #[test]
    fn continuation_comments_and_end_are_honoured() {
        let text = "caption\n! comment\n\n+39 00 26 \\\n2024 7 14 29.2\nEND\nnot a record\n";
        let data = parse_indat(text).unwrap();
        assert_eq!(data.run.date, Some((2024, 7, 14)));
        assert_eq!(data.run.weather.temperature_c, Some(29.2));
        assert!(data.observations.is_empty());
    }

    #[test]
    fn negative_zero_sidereal_hours_keep_their_sign() {
        let text =
            "c\n+39 00 26\n08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 49 12.784 -00 30.0\n";
        let data = parse_indat(text).unwrap();
        assert_eq!(
            data.observations[0].sidereal_time,
            Angle::from_hours(-0.5).radians()
        );
    }

    #[test]
    fn explicit_aux_readings_replace_the_defaults() {
        let data = parse_indat(&obs_line(" 1.5 2.5")).unwrap();
        assert_eq!(data.observations[0].aux, [1.5, 2.5]);
        let data = parse_indat(&obs_line(" 1 2 & 3")).unwrap();
        assert_eq!(data.observations[0].aux, [1.0, 2.0, 3.0]);
    }

    #[test]
    fn rejects_empty_input_and_missing_run_record() {
        assert!(matches!(
            parse_indat(""),
            Err(Error::Indat { record: 1, .. })
        ));
        assert!(matches!(
            parse_indat("caption\n:NODA\n"),
            Err(Error::Indat { record: 3, .. })
        ));
    }

    #[test]
    fn rejects_bad_run_records() {
        for text in [
            "c\n+39 00\n",
            "c\n+39 00 26 2024 7\n",
            "c\n+39 00 26 2024 7.5 14\n",
            "c\n+39 00 26 2024 7 14 NaN\n",
            "c\n+39 00 26 2024 7 14 1 2 3 4 5 6 7\n",
            "c\n+39 xx 26\n",
        ] {
            assert!(parse_indat(text).is_err(), "{text:?}");
        }
    }

    #[test]
    fn rejects_unsupported_and_malformed_observations() {
        for tail in [" 1 2 3", " inf", " 1 nan"] {
            let text = obs_line(tail);
            assert!(
                matches!(parse_indat(&text), Err(Error::Indat { record: 3, .. })),
                "{text:?}"
            );
        }
        for record in [
            "D 1 2",
            "* HIP 1234 08 17 26.9601 +73 49 12.784 16 42.409",
            "08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 49 12.784 16",
        ] {
            let text = format!("c\n+39 00 26\n{record}\n");
            assert!(
                matches!(parse_indat(&text), Err(Error::Indat { record: 3, .. })),
                "{record:?}"
            );
        }
    }

    #[test]
    fn rejects_non_equatorial_mounts() {
        for option in [":ALTAZ", ": altaz ", ":GIMBAL 0 0 0"] {
            let text = format!("c\n:NODA\n{option}\n+39 00 26\n");
            assert!(
                matches!(parse_indat(&text), Err(Error::Indat { record: 3, .. })),
                "{option:?}"
            );
        }
        let text = format!("c\n:EQUAT\n{}", obs_line("").trim_start_matches("c\n"));
        assert!(parse_indat(&text).is_ok(), "{text:?}");
    }

    #[test]
    fn rejects_bad_sexagesimal_fields() {
        for record in [
            "08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 49 12.784 16 -42.4",
            "08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 49 12.784 16 inf",
            "08 47 31.4665 +72 00 49.698 08 17 26.9601 +73 -49 12.784 16 42.4",
            "08 47 xx +72 00 49.698 08 17 26.9601 +73 49 12.784 16 42.4",
        ] {
            let text = format!("c\n+39 00 26\n{record}\n");
            assert!(
                matches!(parse_indat(&text), Err(Error::Sexagesimal { .. })),
                "{record:?}"
            );
        }
    }

    #[test]
    fn rejects_dangling_continuation() {
        assert!(parse_indat("c\n+39 00 26 \\").is_err());
    }

    #[test]
    fn read_indat_reports_missing_file() {
        let path = Path::new("/nonexistent/indat.dat");
        assert!(matches!(read_indat(path), Err(Error::Io { .. })));
    }

    fn weather(temperature: Option<f64>, pressure: Option<f64>, height: Option<f64>) -> RunParams {
        RunParams {
            latitude: 0.680804459834877,
            date: Some((2024, 7, 14)),
            weather: RunWeather {
                temperature_c: temperature,
                pressure_hpa: pressure,
                height_m: height,
                humidity: 0.94,
                wavelength_um: 0.55,
                lapse_rate: 0.0065,
            },
        }
    }

    #[test]
    fn site_values_given_are_returned_unchanged() {
        let run = weather(Some(29.2), Some(987.0), Some(231.65));
        assert_eq!(run.site_pressure().unwrap(), Some(987.0));
        assert_eq!(run.site_height().unwrap(), Some(231.65));
    }

    #[test]
    fn site_pressure_is_estimated_from_height() {
        let run = weather(Some(29.2), None, Some(166.0));
        assert_eq!(run.site_pressure().unwrap(), Some(994.5064521471757));
        assert_eq!(run.site_height().unwrap(), Some(166.0));
    }

    #[test]
    fn site_height_is_estimated_from_pressure() {
        let run = weather(Some(29.2), Some(987.0), None);
        assert_eq!(run.site_height().unwrap(), Some(233.69747656760603));
        assert_eq!(run.site_pressure().unwrap(), Some(987.0));
    }

    #[test]
    fn site_values_are_absent_without_temperature_or_both() {
        let no_temperature = weather(None, Some(987.0), None);
        assert_eq!(no_temperature.site_pressure().unwrap(), None);
        assert_eq!(no_temperature.site_height().unwrap(), None);
        let neither = weather(Some(29.2), None, None);
        assert_eq!(neither.site_pressure().unwrap(), None);
        assert_eq!(neither.site_height().unwrap(), None);
        let height_only = weather(None, None, Some(166.0));
        assert_eq!(height_only.site_pressure().unwrap(), None);
        assert_eq!(height_only.site_height().unwrap(), Some(166.0));
    }

    #[test]
    fn site_height_rejects_non_positive_pressure() {
        let run = weather(Some(29.2), Some(0.0), None);
        assert!(matches!(run.site_height(), Err(Error::Atmosphere { .. })));
    }
}
