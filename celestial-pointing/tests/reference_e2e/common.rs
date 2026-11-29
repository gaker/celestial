use std::path::PathBuf;

use celestial_pointing::commands::{execute, CommandOutput};
use celestial_pointing::error::Result;
use celestial_pointing::progress::NoProgress;
use celestial_pointing::session::Session;

// Splits `line` at whitespace and runs the command its first word names.
pub fn dispatch(session: &mut Session, line: &str) -> Result<CommandOutput> {
    let mut words = line.split_whitespace();
    let Some(first) = words.next() else {
        return Ok(CommandOutput::None);
    };
    let args: Vec<&str> = words.collect();
    execute(session, first, &args, &mut NoProgress)
}

pub fn data_path(relative: &str) -> PathBuf {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(relative);
    assert!(
        path.exists(),
        "missing local test data file {}",
        path.display()
    );
    path
}

pub struct Reference {
    pub header: Vec<String>,
    pub rows: Vec<Vec<String>>,
}

impl Reference {
    pub fn read(name: &str) -> Self {
        let path = data_path(&format!("reference/{name}.txt"));
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("reading {}: {e}", path.display()));
        let mut header = Vec::new();
        let mut rows = Vec::new();
        for line in text.lines() {
            match line.strip_prefix("# ") {
                Some(comment) => header.push(comment.to_string()),
                None => rows.push(line.split_whitespace().map(str::to_string).collect()),
            }
        }
        Self { header, rows }
    }

    pub fn column(&self, name: &str) -> usize {
        let columns: Vec<&str> = self
            .header
            .last()
            .expect("reference file has a column header")
            .split_whitespace()
            .collect();
        columns
            .iter()
            .position(|c| *c == name)
            .unwrap_or_else(|| panic!("no column {name} in {columns:?}"))
    }
}

impl Reference {
    pub fn header_value(&self, prefix: &str, key: &str) -> f64 {
        let line = self
            .header
            .iter()
            .find(|line| line.starts_with(prefix))
            .unwrap_or_else(|| panic!("no header line starting {prefix:?}"));
        let words: Vec<&str> = line.split_whitespace().collect();
        let at = words
            .iter()
            .position(|w| *w == key)
            .unwrap_or_else(|| panic!("no {key:?} in header line {line:?}"));
        number(words[at + 1].trim_end_matches(';'))
    }

    pub fn value(&self, row: &[String], name: &str) -> f64 {
        number(&row[self.column(name)])
    }
}

pub fn number(text: &str) -> f64 {
    text.parse()
        .unwrap_or_else(|_| panic!("not a number: {text:?}"))
}

// libm vs the reference's math library rounding.
pub const ANGLE_TOLERANCE: f64 = 1e-14;
// libm vs the reference's math library rounding, in arcseconds.
pub const ARCSEC_TOLERANCE: f64 = 1e-9;
// Relative: libm's exp and log differ from the reference's by up to 1 ulp, about 4 ulps after the arithmetic.
pub const ATMOSPHERE_RELATIVE_TOLERANCE: f64 = 1e-15;
// Near the optimum the sum of squares is flat to rounding, so the last sub-1e-7" steps depend on it.
pub const FIT_COEFFICIENT_TOLERANCE: f64 = 1e-5;
// Sigmas come from the final Jacobian, taken at coefficients that differ by rounding as above.
pub const FIT_SIGMA_TOLERANCE: f64 = 1e-8;
// Relative: singular values of the final Jacobian, taken at those same coefficients.
pub const FIT_SINGULAR_VALUE_TOLERANCE: f64 = 1e-9;
// The noise-floor stop compares relative changes in S of about 1e-14, so the step count depends on rounding.
pub const FIT_ITERATION_TOLERANCE: f64 = 1.0;

// Largest absolute difference between paired values, with the row label where
// it occurs. `failures` counts differences above `tolerance`, which scales
// with the larger magnitude when `relative` is set.
#[derive(Debug)]
pub struct MaxDiff {
    pub value: f64,
    pub at: String,
    pub mismatches: usize,
    pub failures: usize,
    pub tolerance: f64,
    pub relative: bool,
}

impl MaxDiff {
    pub fn within(tolerance: f64) -> Self {
        Self {
            value: 0.0,
            at: String::new(),
            mismatches: 0,
            failures: 0,
            tolerance,
            relative: false,
        }
    }

    pub fn relative(tolerance: f64) -> Self {
        Self {
            relative: true,
            ..Self::within(tolerance)
        }
    }

    pub fn exact() -> Self {
        Self::within(0.0)
    }

    pub fn angle() -> Self {
        Self::within(ANGLE_TOLERANCE)
    }

    pub fn arcsec() -> Self {
        Self::within(ARCSEC_TOLERANCE)
    }

    pub fn add(&mut self, label: &str, ours: f64, reference: f64) {
        let diff = (ours - reference).abs();
        if ours != reference {
            self.mismatches += 1;
            let limit = if self.relative {
                self.tolerance * ours.abs().max(reference.abs())
            } else {
                self.tolerance
            };
            if diff.is_nan() || diff > limit {
                self.failures += 1;
            }
        }
        if diff > self.value || (diff.is_nan() && !self.value.is_nan()) {
            self.value = diff;
            self.at = label.to_string();
        }
    }
}

// Checks every quantity, printing all measured differences before failing.
pub fn assert_all_within<S: AsRef<str>>(stage: &str, diffs: &[(S, MaxDiff)]) {
    let mut failed = false;
    for (quantity, diff) in diffs {
        println!(
            "{stage} {}: max |diff| {:e} at {} ({} values differ, {} above {}{:e})",
            quantity.as_ref(),
            diff.value,
            diff.at,
            diff.mismatches,
            diff.failures,
            if diff.relative { "relative " } else { "" },
            diff.tolerance
        );
        failed |= diff.failures > 0;
    }
    assert!(
        !failed,
        "{stage}: values differ from the reference beyond tolerance, see output"
    );
}
