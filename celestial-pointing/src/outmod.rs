use std::path::Path;

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};
use crate::model::ModelTerm;

#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct OutmodFile {
    pub caption: String,
    pub method: String,
    pub count: usize,
    pub rms: f64,
    pub refraction_a: f64,
    pub refraction_b: f64,
    pub terms: Vec<ModelTerm>,
    pub sampled_psd: Option<f64>,
}

// The statistics record holds method, count, RMS, refraction A and B, and an
// optional sampled PSD.
const STATS_MIN_FIELDS: usize = 5;
const STATS_MAX_FIELDS: usize = 6;
const CAPTION_WIDTH: usize = 80;
const NAME_WIDTH: usize = 8;

pub fn read_outmod(path: &Path) -> Result<OutmodFile> {
    let text = std::fs::read_to_string(path).map_err(|source| Error::Io {
        context: format!("reading OUTMOD file {}", path.display()),
        source,
    })?;
    parse_outmod(&text)
}

pub fn parse_outmod(text: &str) -> Result<OutmodFile> {
    let lines: Vec<&str> = text.lines().map(str::trim_end).collect();
    let [caption, stats_line, term_lines @ ..] = lines.as_slice() else {
        return Err(outmod_error(
            "needs a caption and a statistics record".into(),
        ));
    };
    let stats: Vec<&str> = stats_line.split_whitespace().collect();
    if !(STATS_MIN_FIELDS..=STATS_MAX_FIELDS).contains(&stats.len()) {
        return Err(outmod_error(format!(
            "malformed statistics record: {stats_line:?}"
        )));
    }
    let count = stats[1]
        .parse::<usize>()
        .map_err(|_| outmod_error(format!("invalid observation count {:?}", stats[1])))?;
    let mut terms = Vec::new();
    for line in term_lines {
        if line.trim().eq_ignore_ascii_case("END") {
            break;
        }
        if !line.trim().is_empty() {
            terms.push(parse_term_record(line)?);
        }
    }
    Ok(OutmodFile {
        caption: caption.to_string(),
        method: stats[0].to_string(),
        count,
        rms: finite_field(stats[2])?,
        refraction_a: finite_field(stats[3])?,
        refraction_b: finite_field(stats[4])?,
        terms,
        sampled_psd: stats.get(5).map(|text| finite_field(text)).transpose()?,
    })
}

// Column 1 is the chain flag ('&' parallel), column 2 the fixed flag ('='),
// then the name, the value and an optional sigma.
fn parse_term_record(line: &str) -> Result<ModelTerm> {
    let mut chars = line.chars();
    let parallel = flag(chars.next(), '&', line)?;
    let fixed = flag(chars.next(), '=', line)?;
    let fields: Vec<&str> = chars.as_str().split_whitespace().collect();
    let (name, value, sigma) = match fields.as_slice() {
        [name, value] => (name, value, None),
        [name, value, sigma] => (name, value, Some(finite_field(sigma)?)),
        _ => return Err(outmod_error(format!("malformed term record: {line:?}"))),
    };
    Ok(ModelTerm {
        name: name.to_uppercase(),
        value: finite_field(value)?,
        fixed,
        parallel,
        sigma,
    })
}

fn flag(column: Option<char>, set: char, line: &str) -> Result<bool> {
    match column {
        Some(c) if c == set => Ok(true),
        Some(' ') | None => Ok(false),
        Some(_) => Err(outmod_error(format!(
            "unexpected flag character in term record: {line:?}"
        ))),
    }
}

fn finite_field(text: &str) -> Result<f64> {
    match text.parse::<f64>() {
        Ok(value) if value.is_finite() => Ok(value),
        _ => Err(outmod_error(format!(
            "expected a finite number, got {text:?}"
        ))),
    }
}

pub(crate) fn write_outmod(path: &Path, model: &OutmodFile) -> Result<()> {
    let text = format_outmod(model)?;
    std::fs::write(path, text).map_err(|source| Error::Io {
        context: format!("writing OUTMOD file {}", path.display()),
        source,
    })
}

// The fixed-width layout of the manual's section 2.3. A value too wide for
// its field widens the field, as for coefficients of 10000 arcsec or more,
// with one space before it when it would otherwise join the field before.
// The caption is cut to 80 characters. A fixed term has no sigma.
pub fn format_outmod(model: &OutmodFile) -> Result<String> {
    check_word("method", &model.method)?;
    if model.caption.contains(['\n', '\r']) {
        return Err(outmod_error("caption contains a line break".into()));
    }
    let caption: String = model.caption.chars().take(CAPTION_WIDTH).collect();
    let mut lines = vec![caption, stats_record(model)?];
    for term in &model.terms {
        lines.push(term_record(term)?);
    }
    lines.push("END".into());
    Ok(lines.join("\n") + "\n")
}

fn stats_record(model: &OutmodFile) -> Result<String> {
    let mut fields = vec![
        model.method.clone(),
        format!("{:5}", model.count),
        format!("{:9.4}", finite_value("RMS", model.rms)?),
        format!("{:9.3}", finite_value("refraction A", model.refraction_a)?),
        format!("{:9.4}", finite_value("refraction B", model.refraction_b)?),
    ];
    if let Some(psd) = model.sampled_psd {
        fields.push(format!("{:9.4}", finite_value("sampled PSD", psd)?));
    }
    Ok(joined(&fields))
}

fn term_record(term: &ModelTerm) -> Result<String> {
    check_word("term name", &term.name)?;
    let mut fields = vec![
        format!(
            "{}{}{:<width$}",
            if term.parallel { '&' } else { ' ' },
            if term.fixed { '=' } else { ' ' },
            term.name,
            width = NAME_WIDTH,
        ),
        format!("{:+10.4}", finite_value(&term.name, term.value)?),
    ];
    if let (Some(sigma), false) = (term.sigma, term.fixed) {
        fields.push(format!("{:12.5}", finite_value(&term.name, sigma)?));
    }
    Ok(joined(&fields))
}

// A value that fills its field would join the field before it, and the
// reader splits on whitespace, so one space goes between them.
fn joined(fields: &[String]) -> String {
    let mut record = String::new();
    for field in fields {
        if !(record.is_empty() || record.ends_with(' ') || field.starts_with(' ')) {
            record.push(' ');
        }
        record.push_str(field);
    }
    record
}

// The reader splits records on whitespace, so a word must be non-empty and
// have none.
fn check_word(what: &str, word: &str) -> Result<()> {
    if word.is_empty() || word.contains(char::is_whitespace) {
        return Err(outmod_error(format!(
            "{what} {word:?} is empty or has spaces"
        )));
    }
    Ok(())
}

fn finite_value(what: &str, value: f64) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(outmod_error(format!("{what} value {value} is not finite")))
    }
}

fn outmod_error(reason: String) -> Error {
    Error::Outmod { reason }
}

#[cfg(test)]
mod tests {
    use super::*;

    // outmods/cgxl-automodel.dat: a parallel group and two fixed terms.
    const AUTOMODEL: &str = "ASCOM Mount
T  147 156.4886   52.838  -0.0635
  IH      -18801.2871    19.30419
  ID      -3400.9700    35.72808
  HDCD6     -77.0437    19.23790
& HDSH    -3110.7942    49.08647
& HDCH     +606.6938    45.44542
& HDCH3CD8 +125.9283    27.63981
& HDCH7     -40.3376    17.70018
 =NP         +0.0000
  HPCH    +3043.6211    45.14978
  CH       -388.8332    69.26594
  DAF     +1486.0239    90.08490
  ME       -178.7286    41.06905
 =MA         +0.0000
END
";

    fn term(name: &str, value: f64, fixed: bool, parallel: bool, sigma: Option<f64>) -> ModelTerm {
        ModelTerm {
            name: name.into(),
            value,
            fixed,
            parallel,
            sigma,
        }
    }

    #[test]
    fn parses_automodel_outmod() {
        let outmod = parse_outmod(AUTOMODEL).unwrap();
        assert_eq!(outmod.caption, "ASCOM Mount");
        assert_eq!(outmod.method, "T");
        assert_eq!(outmod.count, 147);
        assert_eq!(
            [outmod.rms, outmod.refraction_a, outmod.refraction_b],
            [156.4886, 52.838, -0.0635]
        );
        assert_eq!(outmod.terms.len(), 13);
        assert_eq!(
            outmod.terms[0],
            term("IH", -18801.2871, false, false, Some(19.30419))
        );
        assert_eq!(
            outmod.terms[4],
            term("HDCH", 606.6938, false, true, Some(45.44542))
        );
        assert_eq!(outmod.terms[7], term("NP", 0.0, true, false, None));
        let parallel: Vec<bool> = outmod.terms.iter().map(|t| t.parallel).collect();
        assert_eq!(parallel.iter().filter(|p| **p).count(), 4);
    }

    #[test]
    fn rejects_malformed_files() {
        for text in [
            "",
            "caption only",
            "c\nT 148 237.2 52.8\n",
            "c\nT x 237.2 52.8 -0.06\n",
            "c\nT 148 NaN 52.8 -0.06\n",
            "c\nT 148 237.2 52.8 -0.06\n  IH\n",
            "c\nT 148 237.2 52.8 -0.06\n  IH inf\n",
            "c\nT 148 237.2 52.8 -0.06\n  IH 1.0 2.0 3.0\n",
            "c\nT 148 237.2 52.8 -0.06\nIH 1.0\n",
            "c\nT 148 237.2 52.8 -0.06\n#= IH 1.0\n",
        ] {
            assert!(
                matches!(parse_outmod(text), Err(Error::Outmod { .. })),
                "{text:?}"
            );
        }
    }

    #[test]
    fn stops_at_end_and_skips_blank_lines() {
        let text = "c\nT 1 2.0 3.0 4.0 5.0\n\n  IH 1.0\nEND\n  ID 2.0\n";
        let outmod = parse_outmod(text).unwrap();
        assert_eq!(outmod.terms, [term("IH", 1.0, false, false, None)]);
    }

    #[test]
    fn read_outmod_reports_missing_file() {
        let path = Path::new("/nonexistent/model.dat");
        assert!(matches!(read_outmod(path), Err(Error::Io { .. })));
    }

    // outmods/warp-astron.dat: positive values carry a '+'.
    const WARP_ASTRON: &str = "ASCOM Mount
T   98 109.1057   42.100  -0.0499
  IH      +8512.5584    14.88345
  NP        -22.6852    30.82211
  MA        +64.3841    25.28561
END
";

    #[test]
    fn format_round_trips_outmod_files() {
        for text in [AUTOMODEL, WARP_ASTRON] {
            assert_eq!(format_outmod(&parse_outmod(text).unwrap()).unwrap(), text);
        }
    }

    #[test]
    fn sampled_psd_is_the_sixth_stats_field() {
        let text = "c\nT  147 156.4886   52.838  -0.0635 160.1234\nEND\n";
        let outmod = parse_outmod(text).unwrap();
        assert_eq!(outmod.sampled_psd, Some(160.1234));
        assert_eq!(format_outmod(&outmod).unwrap(), text);
        assert_eq!(parse_outmod(WARP_ASTRON).unwrap().sampled_psd, None);
    }

    fn one_term_model(term: ModelTerm) -> OutmodFile {
        OutmodFile {
            caption: "c".into(),
            method: "T".into(),
            count: 148,
            rms: 156.48865,
            refraction_a: 52.8385,
            refraction_b: -0.06345,
            terms: vec![term],
            sampled_psd: Some(12.03125),
        }
    }

    // Ties in the exact binary value round to even; other values round to
    // the nearer decimal.
    #[test]
    fn format_rounds_the_exact_binary_value() {
        let cases = [
            (0.03125, 0.015625, "  IH         +0.0312     0.01562"),
            (-2.00005, 5e-6, "  IH         -2.0000     0.00001"),
            (1.00015, 2.000005, "  IH         +1.0002     2.00000"),
            (-5e-5, 0.0, "  IH         -0.0001     0.00000"),
        ];
        for (value, sigma, record) in cases {
            let text = format_outmod(&one_term_model(term(
                "IH",
                value,
                false,
                false,
                Some(sigma),
            )))
            .unwrap();
            assert_eq!(
                text,
                format!("c\nT  148 156.4887   52.839  -0.0635  12.0312\n{record}\nEND\n")
            );
        }
    }

    #[test]
    fn format_omits_the_sigma_of_fixed_terms_and_cuts_the_caption() {
        let mut model = one_term_model(term("NP", 0.0, true, true, Some(3.0)));
        model.caption = "x".repeat(90);
        let text = format_outmod(&model).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0].len(), 80);
        assert_eq!(lines[2], "&=NP         +0.0000");
    }

    #[test]
    fn format_rejects_what_the_reader_cannot_read_back() {
        let bad = [
            one_term_model(term("IH", f64::NAN, false, false, None)),
            one_term_model(term("IH", 1.0, false, false, Some(f64::INFINITY))),
            one_term_model(term("", 1.0, false, false, None)),
            one_term_model(term("I H", 1.0, false, false, None)),
            OutmodFile {
                caption: "two\nlines".into(),
                ..one_term_model(term("IH", 1.0, false, false, None))
            },
            OutmodFile {
                method: String::new(),
                ..one_term_model(term("IH", 1.0, false, false, None))
            },
            OutmodFile {
                sampled_psd: Some(f64::NAN),
                ..one_term_model(term("IH", 1.0, false, false, None))
            },
        ];
        for model in bad {
            assert!(
                matches!(format_outmod(&model), Err(Error::Outmod { .. })),
                "{model:?}"
            );
        }
    }

    // A value wider than its field gets one space before it, and reads back.
    #[test]
    fn overflowing_values_get_a_separating_space() {
        let model = OutmodFile {
            rms: 1234.5678,
            ..one_term_model(term("HDCH3CD8", -1234.5678, false, false, Some(1e7)))
        };
        let text = format_outmod(&model).unwrap();
        assert_eq!(
            text,
            "c\nT  148 1234.5678   52.839  -0.0635  12.0312\n  HDCH3CD8 -1234.5678 10000000.00000\nEND\n"
        );
        let back = parse_outmod(&text).unwrap();
        assert_eq!(back.rms, 1234.5678);
        assert_eq!(back.count, 148);
        assert_eq!(
            back.terms,
            [term("HDCH3CD8", -1234.5678, false, false, Some(1e7))]
        );
        let wide = one_term_model(term("IH", 123456.78905, false, false, Some(0.5)));
        let text = format_outmod(&wide).unwrap();
        assert!(
            text.contains("\n  IH      +123456.7891     0.50000\n"),
            "{text}"
        );
        assert_eq!(parse_outmod(&text).unwrap().terms[0].value, 123456.7891);
        let fits = one_term_model(term("HDCH3CD", -1234.5678, false, false, None));
        assert!(format_outmod(&fits)
            .unwrap()
            .contains("  HDCH3CD -1234.5678\n"));
    }

    #[test]
    fn write_outmod_reports_unwritable_path() {
        let model = parse_outmod(WARP_ASTRON).unwrap();
        let path = Path::new("/nonexistent/dir/model.dat");
        assert!(matches!(write_outmod(path, &model), Err(Error::Io { .. })));
    }
}
