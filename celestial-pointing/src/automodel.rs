// Automatic model building. The search starts from a basic model chosen by
// the number of observations, then repeats two steps until neither changes
// the model:
//
// - Add the best candidate group. A group qualifies when a full fit with it
//   lowers the PSD and one of its new terms reaches `significance` sigma.
// - Vet: remove, one at a time, terms below `significance` sigma or whose
//   removal does not raise the PSD.
//
// Candidates are TF, TX10, DAF and sine/cosine harmonic pairs
// H<r><S|C><H|D><n>, with results H, D, X, P and frequencies up to
// `max_harmonic`. With `cross`, single cross harmonics
// H<r><S|C>H<n><S|C>D<m> are offered too. A pair is judged by its joint
// significance, and vetting may later drop a weak member. Each group is
// offered at most once per search, so adding and vetting cannot cycle.

use crate::error::{Error, Result};
use crate::fit::{FitOptions, FitOutcome, ObservationsNeeded};
use crate::model::{model_from_names, ModelTerm};
use crate::observation::{ObsId, ReducedSet};
use crate::parallel::{map_in_order, thread_count};
use crate::progress::{Log, LogLines, Progress};
use crate::quality::leave_one_out_residuals;
use crate::vetting::{self, restart, vet, Vetting};

mod screen;

use screen::screened_groups;

// Index errors stay in the model and are fitted even when insignificant.
const ALWAYS_KEPT: [&str; 2] = ["IH", "ID"];
// Candidates confirmed by a full fit per round, best screen significance
// first.
const SCREEN_SHORTLIST: usize = 5;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AutomodelOptions {
    pub max_harmonic: u32,
    pub significance: f64,
    pub alpha: f64,
    pub cross: bool,
}

impl Default for AutomodelOptions {
    fn default() -> Self {
        Self {
            max_harmonic: 8,
            significance: 2.0,
            alpha: 0.01,
            cross: false,
        }
    }
}

// The chosen model and its fit, the ids of the masked observations in
// ascending order, and one log line per decision, in order. The log numbers
// observations among those kept on reading, as MASK does.
#[derive(Debug, Clone, PartialEq)]
pub struct AutomodelResult {
    pub fit: FitOutcome,
    pub masked: Vec<ObsId>,
    pub log: Vec<String>,
}

// The starting model for `count` observations: fewer terms for small runs.
pub(crate) fn basic_terms(count: usize) -> &'static [&'static str] {
    match count {
        0..=2 => &["IH", "ID"],
        3 => &["IH", "ID", "CH"],
        4 | 5 => &["IH", "ID", "CH", "ME", "MA"],
        _ => &["IH", "ID", "CH", "NP", "ME", "MA"],
    }
}

// The term groups the search may add, in the order the search breaks ties.
// Harmonics come as sine/cosine pairs at one frequency because the phase of
// a periodic error is unknown in advance.
pub(crate) fn candidate_groups(max_harmonic: u32, cross: bool) -> Vec<Vec<String>> {
    let mut groups: Vec<Vec<String>> = ["TF", "TX10", "DAF"]
        .iter()
        .map(|name| vec![name.to_string()])
        .collect();
    for result in ['H', 'D', 'X', 'P'] {
        for coord in ['H', 'D'] {
            for n in 1..=max_harmonic {
                let order = order(n);
                groups.push(vec![
                    format!("H{result}S{coord}{order}"),
                    format!("H{result}C{coord}{order}"),
                ]);
            }
        }
    }
    if cross {
        for result in ['H', 'D', 'X', 'P'] {
            for f in ['S', 'C'] {
                for g in ['S', 'C'] {
                    for n in 1..=max_harmonic {
                        for m in 1..=max_harmonic {
                            groups.push(vec![format!("H{result}{f}H{}{g}D{}", order(n), order(m))]);
                        }
                    }
                }
            }
        }
    }
    groups
}

// The frequency suffix of a harmonic name, omitted for the fundamental.
fn order(n: u32) -> String {
    if n == 1 {
        String::new()
    } else {
        n.to_string()
    }
}

// Builds a model for `reduced` by adding significant terms, vetting weak
// ones, and masking outliers. When neither adding nor vetting changes the
// model, the observation with the longest leave-one-out residual is masked
// if that residual exceeds `outlier_limit`, and the search continues with
// the groups not yet added. Each log line goes to `progress` as it is
// written. Fails when a fit fails, when an option is out of range, or with
// `Error::Cancelled` when `progress` asks to stop.
pub fn automodel(
    reduced: &ReducedSet,
    options: &AutomodelOptions,
    progress: &mut dyn Progress,
) -> Result<AutomodelResult> {
    check_options(options)?;
    let significance = options.significance;
    let mut current = reduced.clone();
    let mut masked = Vec::new();
    let mut log = Log::new(progress);
    log.check()?;
    let start = model_from_names(basic_terms(current.observations.len()));
    let mut result = fit_terms(&current, start)?;
    log.push_line(format!("start {} psd {:.3}", names(&result), result.psd))?;
    result = vet(&current, result, &vetting(&current, significance), &mut log)?;
    let mut offered = candidate_groups(options.max_harmonic, options.cross);
    loop {
        if let Some((trial, index)) = add_best(&current, &result, &offered, significance, &mut log)?
        {
            offered.remove(index);
            result = vet(&current, trial, &vetting(&current, significance), &mut log)?;
            continue;
        }
        log.check()?;
        let Some(outlier) = worst_outlier(&current, &result, options.alpha)? else {
            masked.sort_unstable();
            return Ok(AutomodelResult {
                fit: result,
                masked,
                log: log.into_lines(),
            });
        };
        let outlier = current.observations[outlier];
        masked.push(outlier.id);
        current = current.masked(&[outlier.id])?;
        result = fit_terms(&current, restart(result.model.terms()))?;
        log.push_line(format!(
            "mask obs {}; psd {:.3}",
            outlier.number, result.psd
        ))?;
    }
}

// Vetting as automodel does it: IH and ID are never dropped, and the basic
// terms for the observation count are fixed at zero when dropped.
fn vetting(reduced: &ReducedSet, significance: f64) -> Vetting<'static> {
    Vetting {
        significance,
        protected: &ALWAYS_KEPT,
        fix_at_zero: basic_terms(reduced.observations.len()),
        needed: ObservationsNeeded::MoreThanTerms,
        keep_unconverged: false,
    }
}

pub(crate) fn check_options(options: &AutomodelOptions) -> Result<()> {
    for (what, value) in [
        ("automodel significance", options.significance),
        ("automodel alpha", options.alpha),
    ] {
        if !value.is_finite() {
            return Err(Error::NotFinite {
                quantity: format!("{what} {value}"),
            });
        }
    }
    if options.significance < 0.0 {
        return Err(Error::AutomodelOption(format!(
            "significance {} is negative",
            options.significance
        )));
    }
    if !(options.alpha > 0.0 && options.alpha < 1.0) {
        return Err(Error::AutomodelOption(format!(
            "alpha {} is outside (0, 1)",
            options.alpha
        )));
    }
    Ok(())
}

// The fit with the best qualifying group added and that group's index in
// `groups`, or None when no group qualifies. Group members already in the
// model are not added again. The shortlist's trial fits run on threads, as
// many at a time as there are threads, and are judged in shortlist order.
// The log is asked whether to stop before each round of trial fits.
fn add_best(
    reduced: &ReducedSet,
    result: &FitOutcome,
    groups: &[Vec<String>],
    significance: f64,
    log: &mut Log<'_>,
) -> Result<Option<(FitOutcome, usize)>> {
    let shortlist: Vec<(Vec<String>, usize)> = screened_groups(reduced, result, groups)?
        .into_iter()
        .take(SCREEN_SHORTLIST)
        .take_while(|(score, _, _)| *score >= significance)
        .map(|(_, new_names, index)| (new_names, index))
        .collect();
    for chunk in shortlist.chunks(thread_count()) {
        log.check()?;
        let trials = map_in_order(chunk, |(new_names, _)| {
            let mut terms = restart(result.model.terms());
            terms.extend(model_from_names(new_names));
            fit_terms(reduced, terms)
        });
        for ((new_names, index), trial) in chunk.iter().zip(trials) {
            let trial = trial?;
            if let Some(line) = added_line(result, &trial, new_names.len(), significance)? {
                log.push_line(line)?;
                return Ok(Some((trial, *index)));
            }
        }
    }
    Ok(None)
}

// The log line for a trial that adds `added` terms, when it lowers the PSD
// and one of the added terms reaches `significance` sigma.
fn added_line(
    result: &FitOutcome,
    trial: &FitOutcome,
    added: usize,
    significance: f64,
) -> Result<Option<String>> {
    let fitted = trial.model.terms();
    let new = &fitted[fitted.len() - added..];
    let mut best = f64::NEG_INFINITY;
    for term in new {
        best = best.max(added_strength(term)?);
    }
    if trial.psd < result.psd && best >= significance {
        let added: Vec<String> = new.iter().map(added_description).collect();
        return Ok(Some(format!(
            "add {}; psd {:.3} -> {:.3}",
            added.join(", "),
            result.psd,
            trial.psd
        )));
    }
    Ok(None)
}

// The strength of a term the search just added, which floats.
fn added_strength(term: &ModelTerm) -> Result<f64> {
    term.strength().ok_or_else(|| Error::NotFinite {
        quantity: format!("significance of {} (no sigma)", term.name),
    })
}

fn added_description(term: &ModelTerm) -> String {
    format!(
        "{} {:+.2}+-{:.2}",
        term.name,
        term.value,
        term.sigma.unwrap_or(f64::NAN)
    )
}

// The 0-based index of the observation with the longest leave-one-out
// residual if it exceeds `outlier_limit`, else None. The first one wins ties.
fn worst_outlier(reduced: &ReducedSet, result: &FitOutcome, alpha: f64) -> Result<Option<usize>> {
    let count = reduced.observations.len();
    if count <= floating_count(result) {
        return Ok(None);
    }
    let residuals = leave_one_out_residuals(reduced, result, &FitOptions::default())?;
    let mut worst: Option<(usize, f64)> = None;
    for (index, r) in residuals.iter().enumerate() {
        let length = libm::hypot(r.x, r.d);
        if worst.is_none_or(|(_, longest)| length > longest) {
            worst = Some((index, length));
        }
    }
    let limit = outlier_limit(result.psd, count, alpha);
    Ok(worst.and_then(|(index, length)| (length > limit).then_some(index)))
}

// The leave-one-out residual length that, for Gaussian errors with per-axis
// sigma psd / sqrt(2), one of `count` observations exceeds by chance with
// probability `alpha`: each exceeds psd * sqrt(ln(count / alpha)) with
// probability alpha / count.
fn outlier_limit(psd: f64, count: usize, alpha: f64) -> f64 {
    psd * libm::sqrt(libm::log(count as f64 / alpha))
}

// Caps the model size so that each term has several observations behind it.
fn max_terms(count: usize) -> usize {
    basic_terms(count).len().max(count / 8)
}

fn floating_count(result: &FitOutcome) -> usize {
    result.model.terms().iter().filter(|t| !t.fixed).count()
}

// Fits `terms` with the default options.
fn fit_terms(reduced: &ReducedSet, terms: Vec<ModelTerm>) -> Result<FitOutcome> {
    vetting::fit_terms(reduced, terms, ObservationsNeeded::MoreThanTerms)
}

fn names(result: &FitOutcome) -> String {
    let names: Vec<&str> = result
        .model
        .terms()
        .iter()
        .map(|t| t.name.as_str())
        .collect();
    names.join(" ")
}

#[cfg(test)]
pub(crate) mod fixtures {
    // Observations 1-16 of paramount.dat.
    pub(crate) const PARAMOUNT_EXCERPT: &str = "Paramount ME II
:NODA
:EQUAT
+29 34 28 2024 7 3 33.79 1000.00 1057.00  0.50 0.5500 0.0065
13 43 43.2238 +61 39 33.984 13 43 33.3370 +61 29 49.011  17  4.435
14 05 12.1417 +64 14 40.149 14 04 55.2162 +64 05 56.817  17  5.515
12 54 52.1836 +55 50 03.384 12 54 54.2787 +55 40 58.232  17  6.612
12 56 43.5355 +38 11 46.229 12 57 02.3329 +38 02 41.432  17  9.417
19 15 26.0783 +53 21 31.814 07 17 37.2745 +126 26 35.672  17 11.445
19 44 11.0752 +45 08 42.305 07 46 09.5495 +134 39 10.762  17 12.525
18 37 45.3219 +38 47 54.679 06 39 41.4787 +140 59 07.629  17 13.588
18 39 24.1939 +38 56 53.104 06 41 20.4120 +140 49 27.916  17 15.020
19 01 41.2255 +40 42 01.555 07 03 38.1537 +139 04 31.781  17 15.381
18 52 07.0532 +44 22 03.113 06 54 07.9620 +135 24 35.242  17 15.703
19 20 42.9027 +45 57 59.190 07 22 43.7620 +133 48 49.491  17 16.083
19 33 34.5989 +41 02 57.648 07 35 29.5412 +138 44 33.322  17 16.412
19 36 50.0024 +36 09 59.798 07 38 40.2870 +143 37 02.981  17 16.745
19 16 02.0802 +33 57 54.324 07 17 52.2245 +145 49 00.935  17 17.098
18 51 11.4189 +31 24 48.154 06 53 01.3537 +148 21 52.674  17 17.458
18 41 32.3624 +26 38 19.987 06 43 19.3245 +153 08 03.006  17 17.792
";
}

#[cfg(test)]
mod tests {
    use super::fixtures::PARAMOUNT_EXCERPT;
    use celestial_core::constants::ARCSEC_TO_RAD;

    use super::*;
    use crate::astrometry::Refraction;
    use crate::observation::reduced_from_indat;
    use crate::progress::fixtures::Recorder;
    use crate::progress::NoProgress;

    fn reduced(text: &str) -> ReducedSet {
        let refraction = Refraction::new(52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD).unwrap();
        reduced_from_indat(text, refraction)
    }

    fn flags(result: &FitOutcome) -> Vec<(&str, bool, bool)> {
        result
            .model
            .terms()
            .iter()
            .map(|t| (t.name.as_str(), t.parallel, t.fixed))
            .collect()
    }

    #[test]
    fn basic_terms_grow_with_the_observation_count() {
        assert_eq!(basic_terms(0), ["IH", "ID"]);
        assert_eq!(basic_terms(2), ["IH", "ID"]);
        assert_eq!(basic_terms(3), ["IH", "ID", "CH"]);
        assert_eq!(basic_terms(4), ["IH", "ID", "CH", "ME", "MA"]);
        assert_eq!(basic_terms(5), ["IH", "ID", "CH", "ME", "MA"]);
        assert_eq!(basic_terms(6), ["IH", "ID", "CH", "NP", "ME", "MA"]);
        assert_eq!(basic_terms(148), ["IH", "ID", "CH", "NP", "ME", "MA"]);
    }

    #[test]
    fn max_terms_allows_one_term_per_eight_observations() {
        assert_eq!(max_terms(16), 6);
        assert_eq!(max_terms(55), 6);
        assert_eq!(max_terms(56), 7);
        assert_eq!(max_terms(148), 18);
        assert_eq!(max_terms(3), 3);
    }

    #[test]
    fn candidate_groups_pair_harmonics_and_add_cross_terms_on_request() {
        let groups = candidate_groups(8, false);
        assert_eq!(groups.len(), 3 + 4 * 2 * 8);
        assert_eq!(groups[0], ["TF"]);
        assert_eq!(groups[1], ["TX10"]);
        assert_eq!(groups[2], ["DAF"]);
        assert_eq!(groups[3], ["HHSH", "HHCH"]);
        assert_eq!(groups[4], ["HHSH2", "HHCH2"]);
        assert_eq!(groups[11], ["HHSD", "HHCD"]);
        assert_eq!(groups[66], ["HPSD8", "HPCD8"]);
        assert!(!groups.iter().any(|g| g == &["HDCH3CD8"]));

        let crossed = candidate_groups(8, true);
        assert_eq!(crossed.len(), groups.len() + 4 * 2 * 2 * 8 * 8);
        assert_eq!(crossed[..groups.len()], groups[..]);
        assert_eq!(crossed[67], ["HHSHSD"]);
        assert_eq!(crossed[68], ["HHSHSD2"]);
        assert_eq!(crossed[75], ["HHSH2SD"]);
        assert!(crossed.iter().any(|g| g == &["HDCH3CD8"]));
        assert_eq!(crossed[crossed.len() - 1], ["HPCH8CD8"]);

        let groups = candidate_groups(2, false);
        assert_eq!(groups.len(), 19);
        assert!(groups.iter().any(|g| g == &["HXSD2", "HXCD2"]));
        assert!(candidate_groups(2, true).iter().any(|g| g == &["HDCH2CD2"]));
    }

    #[test]
    fn candidate_names_parse_as_terms() {
        for name in candidate_groups(8, true).iter().flatten() {
            assert!(name.parse::<crate::terms::Term>().is_ok(), "{name}");
        }
    }

    // Without a hook the search is the same; the hook sees the final log's
    // lines as they are written, and a cancelled search fails.
    #[test]
    fn progress_sees_the_log_and_can_cancel() {
        let options = AutomodelOptions {
            max_harmonic: 1,
            ..AutomodelOptions::default()
        };
        let reduced = reduced(PARAMOUNT_EXCERPT);
        let quiet = automodel(&reduced, &options, &mut NoProgress).unwrap();
        let mut recorder = Recorder::default();
        let watched = automodel(&reduced, &options, &mut recorder).unwrap();
        assert_eq!(watched, quiet);
        assert_eq!(recorder.lines, quiet.log);
        for stop_after in 0..quiet.log.len() {
            let mut recorder = Recorder {
                stop_after: Some(stop_after),
                ..Recorder::default()
            };
            let error = automodel(&reduced, &options, &mut recorder).unwrap_err();
            assert!(matches!(error, Error::Cancelled), "{error:?}");
            assert_eq!(recorder.lines, quiet.log[..stop_after]);
        }
    }

    // A dropped basic term is fixed at zero in its place, after the
    // terms the search added; IH and ID are never vetted.
    #[test]
    fn vetting_fixes_dropped_basic_terms_at_zero_in_place() {
        let options = AutomodelOptions {
            max_harmonic: 1,
            ..AutomodelOptions::default()
        };
        let result = automodel(&reduced(PARAMOUNT_EXCERPT), &options, &mut NoProgress).unwrap();
        assert_eq!(
            result.log,
            [
                "start IH ID CH NP ME MA psd 32.931",
                "fix at zero NP (0.9 sigma); psd 32.184",
                "add DAF +522.96+-191.80; psd 32.184 -> 27.936",
                "fix at zero CH (0.9 sigma); psd 27.295",
            ]
        );
        assert!(result.masked.is_empty());
        assert_eq!(
            flags(&result.fit),
            [
                ("IH", false, false),
                ("ID", false, false),
                ("CH", false, true),
                ("NP", false, true),
                ("ME", false, false),
                ("MA", false, false),
                ("DAF", false, false),
            ]
        );
        assert_eq!(result.fit.model.terms()[2].value, 0.0);
        assert_eq!(result.fit.model.terms()[3].value, 0.0);
    }

    // Observation 7 of the excerpt with its mount declination moved 5
    // arcminutes, so that its leave-one-out residual of 289.8" exceeds the
    // limit of 238.1".
    #[test]
    fn masks_an_outlier_and_continues_the_search() {
        let text = PARAMOUNT_EXCERPT.replace("+140 59 07.629", "+140 54 07.629");
        let options = AutomodelOptions {
            max_harmonic: 1,
            ..AutomodelOptions::default()
        };
        let result = automodel(&reduced(&text), &options, &mut NoProgress).unwrap();
        assert_eq!(
            result.log,
            [
                "start IH ID CH NP ME MA psd 88.989",
                "fix at zero NP (0.4 sigma); psd 85.200",
                "fix at zero MA (1.6 sigma); psd 87.642",
                "mask obs 7; psd 37.703",
                "add HXSH +173.47+-91.65, HXCH +117.67+-46.32; psd 37.703 -> 32.927",
                "remove HXSH (1.9 sigma); psd 34.763",
            ]
        );
        assert_eq!(result.masked, [ObsId(7)]);
        assert_eq!(result.fit.residual_x.len(), 15);
        assert_eq!(
            flags(&result.fit),
            [
                ("IH", false, false),
                ("ID", false, false),
                ("CH", false, false),
                ("NP", false, true),
                ("ME", false, false),
                ("MA", false, true),
                ("HXCH", false, false),
            ]
        );
    }

    #[test]
    fn outlier_limit_matches_the_gaussian_tail() {
        assert_eq!(
            outlier_limit(49.03136917513563, 97, 0.01),
            148.55680498911966
        );
        assert_eq!(outlier_limit(27.551, 90, 0.01), 83.1336524332375);
        assert_eq!(outlier_limit(1.0, 148, 0.05), 2.8271796100209317);
        assert_eq!(outlier_limit(32.408, 98, 0.001), 109.86609670451269);
    }

    #[test]
    fn rejects_bad_options() {
        let reduced = reduced(PARAMOUNT_EXCERPT);
        for (significance, alpha) in [(f64::NAN, 0.01), (2.0, f64::INFINITY)] {
            let options = AutomodelOptions {
                significance,
                alpha,
                ..AutomodelOptions::default()
            };
            assert!(matches!(
                automodel(&reduced, &options, &mut NoProgress),
                Err(Error::NotFinite { .. })
            ));
        }
        for (significance, alpha) in [(-1.0, 0.01), (2.0, 0.0), (2.0, 1.0)] {
            let options = AutomodelOptions {
                significance,
                alpha,
                ..AutomodelOptions::default()
            };
            assert!(matches!(
                automodel(&reduced, &options, &mut NoProgress),
                Err(Error::AutomodelOption(_))
            ));
        }
    }

    #[test]
    fn added_terms_print_with_two_decimals() {
        let term = ModelTerm {
            name: "HDCH".into(),
            value: -0.001,
            fixed: false,
            parallel: false,
            sigma: Some(1.005),
        };
        assert_eq!(added_description(&term), "HDCH -0.00+-1.00");
    }
}
