// The coefficient table of FIT and FAUTO, and the MVET report.

use celestial_pointing::automodel::AutomodelResult;
use celestial_pointing::commands::FitReport;
use celestial_pointing::fit::FitOutcome;
use celestial_pointing::quality::{OutlierCandidate, OutlierGrade};
use celestial_pointing::vetting::{MvetReport, TermStrength};

const TABLE_HEADING: &str = "       coeff       change     value    sigma";

pub(super) fn fit_report(report: &FitReport) -> String {
    let mut text = coefficient_table(&report.fit, Some(&report.changes));
    text.push_str(&statistics(&report.fit));
    if let Some(candidate) = &report.least_typical {
        text.push_str(&outlier_line(candidate));
    }
    text.push('\n');
    text
}

// The terms with their changes and values and, for floating terms, sigmas.
// Without `changes` the change column is blank.
fn coefficient_table(fit: &FitOutcome, changes: Option<&[f64]>) -> String {
    let mut text = format!("\n{TABLE_HEADING}\n\n");
    for (index, term) in fit.model.terms().iter().enumerate() {
        let change = match changes.and_then(|c| c.get(index)) {
            Some(change) => format!("{change:>+9.3}"),
            None => " ".repeat(9),
        };
        let sigma = term.sigma.map(|s| format!("{s:>9.3}")).unwrap_or_default();
        let row = format!(
            "{:>3}     {:<8}{change}{:>+10.2}{sigma}",
            index + 1,
            term.name,
            term.value
        );
        text.push_str(row.trim_end());
        text.push('\n');
    }
    text
}

// The sky RMS and, when it is defined, the population SD.
fn statistics(fit: &FitOutcome) -> String {
    let mut text = format!("\nSky RMS = {:>6.2}\n", fit.rms);
    if fit.psd.is_finite() {
        text.push_str(&format!("Popn SD = {:>6.2}\n\n", fit.psd));
    }
    text
}

fn outlier_line(candidate: &OutlierCandidate) -> String {
    let grade = match candidate.grade() {
        OutlierGrade::VeryWeak => "a very weak",
        OutlierGrade::Weak => "a weak",
        OutlierGrade::Possible => "a possible",
        OutlierGrade::Strong => "a strong",
    };
    format!(
        "Observation #{} is {grade} outlier candidate.\n",
        candidate.number
    )
}

// Each ranking, separated by the removal that led to it, then a closing
// line when no weak term is left.
pub(super) fn mvet_report(report: &MvetReport) -> String {
    let mut text = String::from("\nModel terms, strongest first:\n\n");
    for (index, ranking) in report.rankings.iter().enumerate() {
        if let Some(removed) = index.checked_sub(1).and_then(|i| report.removed.get(i)) {
            let now = if index > 1 { "now " } else { "" };
            text.push_str(&format!(
                "Model term {removed} is {now}the weakest, and has been removed.\n\n"
            ));
        }
        text.push_str(&ranking_lines(ranking));
        text.push('\n');
    }
    let last = report
        .rankings
        .last()
        .map(Vec::as_slice)
        .unwrap_or_default();
    if last.iter().all(|term| !term.weak) {
        text.push_str("No weak terms detected.\n\n");
    }
    text
}

fn ranking_lines(ranking: &[TermStrength]) -> String {
    ranking
        .iter()
        .map(|term| {
            let mark = if term.weak { '|' } else { ' ' };
            format!("{mark} {}\n", term.name)
        })
        .collect()
}

// The search log, the masked observations and the final model.
pub(super) fn automodel(result: &AutomodelResult) -> String {
    let mut text: String = result.log.iter().map(|line| format!("{line}\n")).collect();
    if !result.masked.is_empty() {
        let ids: Vec<String> = result.masked.iter().map(|id| id.0.to_string()).collect();
        text.push_str(&format!("Masked observations: {}\n", ids.join(", ")));
    }
    text.push_str(&coefficient_table(&result.fit, None));
    text.push_str(&statistics(&result.fit));
    text
}

#[cfg(test)]
mod tests {
    use celestial_pointing::model::{Model, ModelTerm};
    use celestial_pointing::observation::ObsId;

    use super::*;

    fn term(name: &str, value: f64, sigma: Option<f64>) -> ModelTerm {
        ModelTerm {
            name: name.into(),
            value,
            fixed: sigma.is_none(),
            parallel: false,
            sigma,
        }
    }

    fn outcome(terms: Vec<ModelTerm>, rms: f64, psd: f64) -> FitOutcome {
        FitOutcome {
            model: Model::new(terms).unwrap(),
            residual_x: vec![],
            residual_d: vec![],
            rms,
            psd,
            iterations: 1,
            singular_values: vec![],
        }
    }

    fn candidate(number: usize, probability: f64) -> Option<OutlierCandidate> {
        Some(OutlierCandidate {
            number,
            statistic: 1.0,
            probability,
        })
    }

    // Ramp step 2 of the April run: the change overflows its column and
    // pushes the rest of the row right.
    #[test]
    fn fit_table_without_psd() {
        let report = FitReport {
            fit: outcome(
                vec![
                    term("IH", 14047.159, Some(1215.285)),
                    term("ID", 7040.227, Some(337.326)),
                ],
                477.23,
                f64::INFINITY,
            ),
            changes: vec![14047.159, 7040.227],
            least_typical: candidate(1, 1.0),
        };
        assert_eq!(
            fit_report(&report),
            "
       coeff       change     value    sigma

  1     IH      +14047.159 +14047.16 1215.285
  2     ID      +7040.227  +7040.23  337.326

Sky RMS = 477.23
Observation #1 is a very weak outlier candidate.

"
        );
    }

    #[test]
    fn fit_table_with_psd_and_a_fixed_term() {
        let report = FitReport {
            fit: outcome(
                vec![
                    term("IH", 299.2, Some(0.748)),
                    term("ID", -200.0, Some(0.614)),
                    term("HDSH2", 12.5, None),
                ],
                1.35,
                3.03,
            ),
            changes: vec![-0.0001, 0.0, 0.0],
            least_typical: candidate(12, 0.02),
        };
        assert_eq!(
            fit_report(&report),
            "
       coeff       change     value    sigma

  1     IH         -0.000   +299.20    0.748
  2     ID         +0.000   -200.00    0.614
  3     HDSH2      +0.000    +12.50

Sky RMS =   1.35
Popn SD =   3.03

Observation #12 is a weak outlier candidate.

"
        );
    }

    #[test]
    fn outlier_grades() {
        let line = |probability| outlier_line(&candidate(3, probability).unwrap());
        assert_eq!(
            line(0.2),
            "Observation #3 is a very weak outlier candidate.\n"
        );
        assert_eq!(
            line(0.005),
            "Observation #3 is a possible outlier candidate.\n"
        );
        assert_eq!(line(0.0), "Observation #3 is a strong outlier candidate.\n");
    }

    fn strength(name: &str, weak: bool) -> TermStrength {
        TermStrength {
            name: name.into(),
            strength: if weak { 1.0 } else { 10.0 },
            weak,
        }
    }

    // Probe step 6: two removals, then nothing weak is left.
    #[test]
    fn mvet_with_removals() {
        let report = MvetReport {
            rankings: vec![
                vec![
                    strength("IH", false),
                    strength("ID", false),
                    strength("MA", true),
                    strength("NP", true),
                ],
                vec![
                    strength("IH", false),
                    strength("ID", false),
                    strength("MA", true),
                ],
                vec![strength("IH", false), strength("ID", false)],
            ],
            removed: vec!["NP".into(), "MA".into()],
            fit: outcome(vec![], 1.0, 1.0),
        };
        assert_eq!(
            mvet_report(&report),
            "
Model terms, strongest first:

  IH
  ID
| MA
| NP

Model term NP is the weakest, and has been removed.

  IH
  ID
| MA

Model term MA is now the weakest, and has been removed.

  IH
  ID

No weak terms detected.

"
        );
    }

    #[test]
    fn mvet_without_removals_keeps_the_flags() {
        let report = MvetReport {
            rankings: vec![vec![strength("ID", false), strength("CH", true)]],
            removed: vec![],
            fit: outcome(vec![], 1.0, 1.0),
        };
        assert_eq!(
            mvet_report(&report),
            "\nModel terms, strongest first:\n\n  ID\n| CH\n\n"
        );
    }

    #[test]
    fn automodel_lists_log_mask_and_model() {
        let result = AutomodelResult {
            fit: outcome(vec![term("IH", -1.5, Some(0.25))], 2.0, 2.5),
            masked: vec![ObsId(7), ObsId(9)],
            log: vec!["start IH psd 3.000".into()],
        };
        assert_eq!(
            automodel(&result),
            "start IH psd 3.000
Masked observations: 7, 9

       coeff       change     value    sigma

  1     IH                    -1.50    0.250

Sky RMS =   2.00
Popn SD =   2.50

"
        );
    }
}
