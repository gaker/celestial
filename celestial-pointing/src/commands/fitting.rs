use celestial_core::constants::ARCSEC_TO_RAD;

use super::{arguments_error, no_arguments, Command, CommandOutput, FitReport};
use crate::astrometry::{Refraction, RefractionModelKind};
use crate::error::Result;
use crate::fit::{fit_with, FitOptions, ObservationsNeeded};
use crate::listing::slist;
use crate::quality::{jackknife_psd, least_typical, leave_one_out_residuals};
use crate::session::Session;
use crate::vetting::{fit_terms, rank_and_vet, Vetting};

pub(super) struct Refract;

impl Command for Refract {
    fn name(&self) -> &str {
        "REFRACT"
    }

    fn description(&self) -> &str {
        "REFRACT <A> <B>: set the refraction constants in arcseconds"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let [a, b] = args else {
            return Err(arguments_error(self.name(), "takes two arguments, A and B"));
        };
        let refraction = Refraction::new(
            self.arcsec(a)? * ARCSEC_TO_RAD,
            self.arcsec(b)? * ARCSEC_TO_RAD,
        )?;
        session.set_refraction(refraction);
        Ok(CommandOutput::None)
    }
}

impl Refract {
    fn arcsec(&self, text: &str) -> Result<f64> {
        text.parse::<f64>()
            .map_err(|_| arguments_error(self.name(), &format!("{text:?} is not a number")))
    }
}

pub(super) struct Refmodel;

impl Command for Refmodel {
    fn name(&self) -> &str {
        "REFMODEL"
    }

    fn description(&self) -> &str {
        "REFMODEL [CIDDOR | HS | CLOSED]: choose the model that computes refraction A and B from \
         the INDAT weather when REFRACT has not set them (default CIDDOR); with no argument, \
         report the model and the refraction in use"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        match args {
            [] => Ok(CommandOutput::Text(self.report(session))),
            [keyword] => {
                let model = RefractionModelKind::from_keyword(keyword).ok_or_else(|| {
                    arguments_error(
                        self.name(),
                        &format!("{keyword:?} is not CIDDOR, HS or CLOSED"),
                    )
                })?;
                session.set_refraction_model(model);
                Ok(CommandOutput::None)
            }
            _ => Err(arguments_error(
                self.name(),
                "takes at most one argument: CIDDOR, HS or CLOSED",
            )),
        }
    }
}

impl Refmodel {
    fn report(&self, session: &Session) -> String {
        let refraction = match session.refraction() {
            Ok(Some(refraction)) => format!(
                "refraction A {} B {} arcsec from {}",
                refraction.constants.a / ARCSEC_TO_RAD,
                refraction.constants.b / ARCSEC_TO_RAD,
                refraction.source
            ),
            Ok(None) => "no refraction constants: run REFRACT, or read an INDAT file whose run \
                         record gives a temperature and a pressure or height"
                .to_string(),
            Err(error) => format!("refraction from the INDAT weather failed: {error}"),
        };
        format!(
            "REFMODEL {}\n{refraction}",
            session.refraction_model().keyword()
        )
    }
}

pub(super) struct Fit;

impl Command for Fit {
    fn name(&self) -> &str {
        "FIT"
    }

    fn description(&self) -> &str {
        "FIT: fit the floating terms to the unmasked observations, which need two residuals per \
         floating term; report the least typical observation"
    }

    // The fitted coefficients and sigmas replace the model's terms.
    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        no_arguments(self.name(), args)?;
        let reduced = session.reduced()?;
        let options = FitOptions::default();
        let needed = ObservationsNeeded::TwoResidualsPerTerm;
        let result = fit_with(&reduced, session.model(), &options, needed)?;
        let changes = result
            .model
            .terms()
            .iter()
            .zip(session.terms())
            .map(|(fitted, start)| fitted.value - start.value)
            .collect();
        let least_typical = least_typical(&reduced, &result, &options)?;
        session.record_fit(result.clone());
        Ok(CommandOutput::Fit(FitReport {
            fit: result,
            changes,
            least_typical,
        }))
    }
}

pub(super) struct Mvet;

impl Command for Mvet {
    fn name(&self) -> &str {
        "MVET"
    }

    fn description(&self) -> &str {
        "MVET [<n>]: fit, rank the floating terms strongest first and flag the weak ones, then \
         remove the weakest, refit and rank again, up to <n> times (default 0); replaces the \
         coefficients"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let max_removals = match args {
            [] => 0,
            [text] => self.count(text)?,
            _ => return Err(arguments_error(self.name(), "takes at most one argument")),
        };
        let reduced = session.reduced()?;
        let vetting = Vetting::live_run();
        let start = fit_terms(&reduced, session.terms().to_vec(), vetting.needed)?;
        let report = rank_and_vet(&reduced, start, &vetting, max_removals)?;
        session.record_fit(report.fit.clone());
        Ok(CommandOutput::Mvet(report))
    }
}

impl Mvet {
    // A count below one means no removals.
    fn count(&self, text: &str) -> Result<usize> {
        let count = text.parse::<i64>().map_err(|_| {
            arguments_error(self.name(), &format!("{text:?} is not a whole number"))
        })?;
        Ok(usize::try_from(count).unwrap_or(0))
    }
}

pub(super) struct Slist;

impl Command for Slist {
    fn name(&self) -> &str {
        "SLIST"
    }

    fn description(&self) -> &str {
        "SLIST [<r>] [P]: residuals of every observation at the current coefficients, leaving out \
         those with radial error below r arcsec (default 0); masked observations count as zero \
         and are marked; P (paged output) is accepted and ignored"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let threshold = self.threshold(args)?;
        let reduced = session.observation_set()?.reduce()?;
        let listing = slist(&reduced, session.model(), session.mask(), threshold)?;
        Ok(CommandOutput::Slist(listing))
    }
}

impl Slist {
    // The report threshold of up to two arguments, one of which may be P.
    fn threshold(&self, args: &[&str]) -> Result<f64> {
        let numbers: Vec<&&str> = args
            .iter()
            .filter(|arg| !arg.eq_ignore_ascii_case("P"))
            .collect();
        if args.len() > 2 || args.len() - numbers.len() > 1 {
            return Err(arguments_error(
                self.name(),
                "takes a threshold and P, in either order",
            ));
        }
        match numbers.as_slice() {
            [] => Ok(0.0),
            [text] => match text.parse::<f64>() {
                Ok(value) if value.is_finite() && value >= 0.0 => Ok(value),
                _ => Err(arguments_error(
                    self.name(),
                    &format!("{text:?} is not a threshold of zero or more arcseconds"),
                )),
            },
            _ => Err(arguments_error(self.name(), "takes one threshold")),
        }
    }
}

pub(super) struct Loo;

impl Command for Loo {
    fn name(&self) -> &str {
        "LOO"
    }

    fn description(&self) -> &str {
        "LOO: leave-one-out residuals and the jackknife PSD of the last fit"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        no_arguments(self.name(), args)?;
        let result = session.require_fit()?;
        let options = FitOptions::default();
        let residuals = leave_one_out_residuals(&session.reduced()?, result, &options)?;
        let jackknife_psd = jackknife_psd(&residuals)?;
        Ok(CommandOutput::LeaveOneOut {
            residuals,
            jackknife_psd,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::super::fixtures::{loaded_session, run, temp_file, CGXL_EXCERPT};
    use super::*;
    use crate::automodel::fixtures::PARAMOUNT_EXCERPT;
    use crate::error::Error;
    use crate::model::Model;
    use crate::session::{RefractionSource, SessionRefraction};
    use crate::vetting::{vet, MvetReport};

    // The excerpt with its run record cut to `run_record`.
    fn session_with_run_record(run_record: &str) -> Session {
        let text = CGXL_EXCERPT.replace(
            "+39 00 26 2024 7 14 29.20 987.00 231.65  0.94 0.5500 0.0065",
            run_record,
        );
        let mut session = Session::default();
        let indat = temp_file("run-record.dat", &text);
        run(&mut session, &format!("INDAT {}", indat.display())).unwrap();
        session
    }

    // The loaded session with IH and ID floating and the other terms of
    // cgxl-outmod.dat fixed, and its refraction constants.
    fn ready_session() -> Session {
        let mut session = loaded_session();
        run(&mut session, "REFRACT 52.838 -0.0635").unwrap();
        run(&mut session, "USE NP CH ME MA").unwrap();
        let mut terms = session.terms().to_vec();
        for (term, value) in terms[2..]
            .iter_mut()
            .zip([-608.8643, -1385.1268, 471.3866, -3063.2919])
        {
            term.value = value;
        }
        session.model = Model::new(terms).unwrap();
        run(&mut session, "FIX NP CH ME MA").unwrap();
        session
    }

    #[test]
    fn refract_sets_constants_in_arcseconds() {
        let mut session = Session::default();
        run(&mut session, "refract 52.838 -0.0635").unwrap();
        let refraction = session.refraction().unwrap().unwrap();
        assert_eq!(
            [refraction.constants.a, refraction.constants.b],
            [52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD]
        );
        assert_eq!(refraction.source, RefractionSource::Refract);
    }

    #[test]
    fn refract_rejects_bad_arguments() {
        let mut session = Session::default();
        for line in ["REFRACT", "REFRACT 1", "REFRACT 1 2 3", "REFRACT a 2"] {
            assert!(
                run(&mut session, line).unwrap_err().is_arguments(),
                "{line}"
            );
        }
        for line in ["REFRACT NaN 0", "REFRACT 1 inf"] {
            let error = run(&mut session, line).unwrap_err();
            assert!(
                matches!(error, Error::NotFinite { .. }),
                "{line}: {error:?}"
            );
        }
        assert!(session.refraction().unwrap().is_none());
    }

    #[test]
    fn fit_stores_the_result_and_the_fitted_terms() {
        let mut session = ready_session();
        let CommandOutput::Fit(FitReport { fit: result, .. }) = run(&mut session, "FIT").unwrap()
        else {
            panic!("FIT returns a fit");
        };
        assert_eq!(session.last_fit(), Some(&result));
        assert_eq!(session.terms(), result.model.terms());
        assert_eq!(result.residual_x.len(), 5);
        assert!(result.model.terms()[0].sigma.is_some() && result.model.terms()[2].sigma.is_none());
        assert_eq!(result.model.terms()[2].value, -608.8643);
    }

    #[test]
    fn fit_respects_the_mask_and_mask_clears_the_fit() {
        let mut session = ready_session();
        run(&mut session, "FIT").unwrap();
        run(&mut session, "MASK 3").unwrap();
        assert!(session.last_fit().is_none());
        let CommandOutput::Fit(FitReport { fit: result, .. }) = run(&mut session, "FIT").unwrap()
        else {
            panic!("FIT returns a fit");
        };
        assert_eq!(result.residual_x.len(), 4);
    }

    #[test]
    fn fit_needs_observations_and_refraction() {
        let mut session = Session::default();
        run(&mut session, "USE IH").unwrap();
        let error = run(&mut session, "FIT").unwrap_err();
        assert!(matches!(error, Error::NoObservations), "{error:?}");
        let mut session = session_with_run_record("+39 00 26 2024 7 14");
        run(&mut session, "USE IH ID").unwrap();
        let error = run(&mut session, "FIT").unwrap_err();
        assert!(matches!(error, Error::NoRefraction), "{error:?}");
        assert!(run(&mut session, "FIT now").unwrap_err().is_arguments());
        run(&mut session, "REFRACT 52.838 -0.0635").unwrap();
        run(&mut session, "USE NP CH ME MA TF TX FO HCES HCEC").unwrap();
        let error = run(&mut session, "FIT").unwrap_err();
        assert!(matches!(
            error,
            Error::TooFewObservations {
                count: 5,
                floating: 11
            }
        ));
        assert!(session.last_fit().is_none());
    }

    // Five stars give ten residuals, enough for ten floating terms; the PSD
    // is then undefined and the least typical observation is the first.
    #[test]
    fn fit_needs_two_residuals_per_floating_term() {
        let mut session = ready_session();
        run(&mut session, "USE NP CH ME MA TF TX FO HCES").unwrap();
        let CommandOutput::Fit(report) = run(&mut session, "FIT").unwrap() else {
            panic!("FIT returns a fit");
        };
        assert_eq!(report.fit.model.terms().len(), 10);
        assert_eq!(report.fit.psd, f64::INFINITY);
        let candidate = report.least_typical.unwrap();
        assert_eq!(
            (candidate.number, candidate.statistic, candidate.probability),
            (1, 0.0, 1.0)
        );
    }

    // Two stars give IH, NP and CH two hour-angle residuals between them, so
    // the fit is rank deficient and the truncated SVD drops one direction.
    #[test]
    fn fit_truncates_a_rank_deficient_model() {
        let two_stars: String = CGXL_EXCERPT
            .lines()
            .take(6)
            .map(|l| format!("{l}\n"))
            .collect();
        let indat = temp_file("two-stars.dat", &two_stars);
        let mut session = Session::default();
        run(&mut session, &format!("INDAT {}", indat.display())).unwrap();
        run(&mut session, "USE IH ID NP CH").unwrap();
        let CommandOutput::Fit(report) = run(&mut session, "FIT").unwrap() else {
            panic!("FIT returns a fit");
        };
        assert_eq!(report.fit.model.terms().len(), 4);
        assert_eq!(report.fit.singular_values.len(), 4);
    }

    fn slist(session: &mut Session, line: &str) -> crate::listing::Slist {
        let CommandOutput::Slist(listing) = run(session, line).unwrap() else {
            panic!("{line} returns a listing");
        };
        listing
    }

    #[test]
    fn slist_lists_every_observation_and_marks_the_masked() {
        let mut session = ready_session();
        run(&mut session, "MASK 2").unwrap();
        let listing = slist(&mut session, "SLIST");
        let numbers: Vec<(usize, bool)> = listing
            .rows
            .iter()
            .map(|r| (r.residuals.number, r.masked))
            .collect();
        assert_eq!(
            numbers,
            [(1, false), (2, true), (3, false), (4, false), (5, false)]
        );
        assert_eq!(listing.threshold, 0.0);
        let rms = listing.rms.unwrap();
        assert_eq!(rms.count, 4);
        let active: Vec<f64> = listing
            .rows
            .iter()
            .filter(|r| !r.masked)
            .map(|r| r.residuals.dr)
            .collect();
        let mean_square = active.iter().map(|dr| dr * dr).sum::<f64>() / 4.0;
        assert_eq!(rms.dr, libm::sqrt(mean_square));
    }

    #[test]
    fn slist_threshold_leaves_out_small_and_masked_residuals() {
        let mut session = ready_session();
        run(&mut session, "MASK 2").unwrap();
        let all = slist(&mut session, "SLIST 0 P");
        let mut radial: Vec<f64> = all
            .rows
            .iter()
            .filter(|r| !r.masked)
            .map(|r| r.residuals.dr)
            .collect();
        radial.sort_by(f64::total_cmp);
        let threshold = radial[1];
        for line in [format!("SLIST {threshold}"), format!("slist p {threshold}")] {
            let listing = slist(&mut session, &line);
            assert_eq!(listing.rows.len(), 3, "{line}");
            assert!(listing
                .rows
                .iter()
                .all(|r| !r.masked && r.residuals.dr >= threshold));
            assert_eq!(listing.rms, all.rms);
        }
        assert_eq!(slist(&mut session, "SLIST P").rows.len(), 5);
    }

    #[test]
    fn slist_rejects_bad_arguments_and_needs_observations() {
        let mut session = ready_session();
        for line in [
            "SLIST -1",
            "SLIST x",
            "SLIST 1 2",
            "SLIST P P",
            "SLIST 1 P 2",
            "SLIST inf",
        ] {
            assert!(
                run(&mut session, line).unwrap_err().is_arguments(),
                "{line}"
            );
        }
        let error = run(&mut Session::default(), "SLIST").unwrap_err();
        assert!(matches!(error, Error::NoObservations), "{error:?}");
    }

    #[test]
    fn slist_without_active_observations_has_no_rms() {
        let mut session = ready_session();
        run(&mut session, "MASK 1 2 3 4 5").unwrap();
        let listing = slist(&mut session, "SLIST");
        assert_eq!(listing.rows.len(), 5);
        assert_eq!(listing.rms, None);
    }

    #[test]
    fn loo_reports_residuals_of_the_last_fit() {
        let mut session = ready_session();
        let error = run(&mut session, "LOO").unwrap_err();
        assert!(matches!(error, Error::NoFit), "{error:?}");
        run(&mut session, "FIT").unwrap();
        let CommandOutput::LeaveOneOut {
            residuals,
            jackknife_psd: psd,
        } = run(&mut session, "LOO").unwrap()
        else {
            panic!("LOO returns leave-one-out residuals");
        };
        assert_eq!(residuals.len(), 5);
        assert_eq!(psd, jackknife_psd(&residuals).unwrap());
        assert!(run(&mut session, "LOO 1").unwrap_err().is_arguments());
    }

    // The Paramount excerpt with the basic terms and TF, ready to fit.
    fn paramount_session() -> Session {
        let indat = temp_file("paramount-excerpt.dat", PARAMOUNT_EXCERPT);
        let mut session = Session::default();
        run(&mut session, &format!("INDAT {}", indat.display())).unwrap();
        run(&mut session, "REFRACT 52.838 -0.0635").unwrap();
        run(&mut session, "USE IH ID NP CH ME MA TF").unwrap();
        session
    }

    fn mvet(session: &mut Session, line: &str) -> MvetReport {
        match run(session, line).unwrap() {
            CommandOutput::Mvet(report) => report,
            other => panic!("MVET returns its report, got {other:?}"),
        }
    }

    // MVET 99 removes what vetting with the live run's settings removes, and
    // ranks before and after each removal.
    #[test]
    fn mvet_removes_what_vetting_removes() {
        let mut session = paramount_session();
        let reduced = session.reduced().unwrap();
        let vetting = Vetting::live_run();
        let start = fit_terms(&reduced, session.terms().to_vec(), vetting.needed).unwrap();
        let mut log = Vec::new();
        let vetted = vet(&reduced, start, &vetting, &mut log).unwrap();
        let report = mvet(&mut session, "MVET 99");
        let logged: Vec<&str> = log
            .iter()
            .filter_map(|line| line.split_whitespace().nth(1))
            .collect();
        assert!(!report.removed.is_empty());
        assert_eq!(report.removed, logged);
        assert_eq!(report.fit, vetted);
        assert_eq!(session.last_fit(), Some(&vetted));
        assert_eq!(session.terms(), vetted.model.terms());
        assert_eq!(report.rankings.len(), report.removed.len() + 1);
        assert_eq!(report.rankings[0].len(), 7);
        for (ranking, removed) in report.rankings.iter().zip(&report.removed) {
            let weakest = ranking.iter().rfind(|t| t.weak).unwrap();
            assert_eq!(&weakest.name, removed);
        }
        for ranking in &report.rankings {
            for pair in ranking.windows(2) {
                let (a, b) = (&pair[0], &pair[1]);
                assert!((!a.weak && b.weak) || (a.weak == b.weak && a.strength >= b.strength));
            }
        }
        assert!(report.rankings.last().unwrap().iter().all(|t| !t.weak));
    }

    #[test]
    fn mvet_removes_at_most_n_terms() {
        for (line, removals) in [("MVET", 0), ("mvet -3", 0), ("MVET 0", 0), ("MVET 1", 1)] {
            let mut session = paramount_session();
            let report = mvet(&mut session, line);
            assert_eq!(report.removed.len(), removals, "{line}");
            assert_eq!(report.rankings.len(), removals + 1, "{line}");
            assert_eq!(session.terms().len(), 7 - removals, "{line}");
            assert!(report.rankings[0].iter().any(|t| t.weak), "{line}");
        }
        let mut session = paramount_session();
        for line in ["MVET x", "MVET 1.5", "MVET 1 2"] {
            assert!(
                run(&mut session, line).unwrap_err().is_arguments(),
                "{line}"
            );
        }
        let error = run(&mut Session::default(), "MVET 1").unwrap_err();
        assert!(matches!(error, Error::NoObservations), "{error:?}");
    }

    #[test]
    fn fit_reports_changes_and_the_least_typical_observation() {
        let mut session = paramount_session();
        run(&mut session, "FIT").unwrap();
        let before: Vec<f64> = session.terms().iter().map(|t| t.value).collect();
        run(&mut session, "USE HDSH").unwrap();
        let CommandOutput::Fit(report) = run(&mut session, "FIT").unwrap() else {
            panic!("FIT returns a fit");
        };
        let expected: Vec<f64> = report
            .fit
            .model
            .terms()
            .iter()
            .zip(before.iter().chain([0.0].iter()))
            .map(|(term, start)| term.value - start)
            .collect();
        assert_eq!(report.changes, expected);
        let reduced = session.reduced().unwrap();
        let candidate = least_typical(&reduced, &report.fit, &FitOptions::default()).unwrap();
        assert_eq!(report.least_typical, candidate);
        assert!(candidate.is_some());
    }

    fn weather_refraction(session: &Session) -> SessionRefraction {
        session.refraction().unwrap().unwrap()
    }

    #[test]
    fn refmodel_sets_the_model() {
        let mut session = Session::default();
        assert_eq!(session.refraction_model(), RefractionModelKind::Ciddor);
        let cases = [
            ("REFMODEL hs", RefractionModelKind::HohenkerkSinclair),
            ("refmodel Closed", RefractionModelKind::ClosedForm),
            ("REFMODEL CIDDOR", RefractionModelKind::Ciddor),
        ];
        for (line, model) in cases {
            assert!(matches!(
                run(&mut session, line).unwrap(),
                CommandOutput::None
            ));
            assert_eq!(session.refraction_model(), model, "{line}");
        }
    }

    #[test]
    fn refmodel_rejects_bad_arguments() {
        let mut session = Session::default();
        run(&mut session, "REFMODEL HS").unwrap();
        for line in ["REFMODEL SLALIB", "REFMODEL HS CLOSED", "REFMODEL 1"] {
            assert!(
                run(&mut session, line).unwrap_err().is_arguments(),
                "{line}"
            );
        }
        assert_eq!(
            session.refraction_model(),
            RefractionModelKind::HohenkerkSinclair
        );
    }

    #[test]
    fn refmodel_without_argument_reports_model_and_source() {
        let report = |session: &mut Session| match run(session, "REFMODEL").unwrap() {
            CommandOutput::Text(text) => text,
            other => panic!("REFMODEL reports text, got {other:?}"),
        };
        let mut session = Session::default();
        assert!(report(&mut session).starts_with("REFMODEL CIDDOR\nno refraction constants"));
        let mut session = loaded_session();
        run(&mut session, "REFMODEL HS").unwrap();
        let text = report(&mut session);
        assert!(text.starts_with("REFMODEL HS\nrefraction A "), "{text}");
        assert!(
            text.ends_with(" arcsec from INDAT weather, HS model"),
            "{text}"
        );
        run(&mut session, "REFRACT 52.838 -0.0635").unwrap();
        assert_eq!(
            report(&mut session),
            "REFMODEL HS\nrefraction A 52.838 B -0.0635 arcsec from REFRACT"
        );
        let mut session =
            session_with_run_record("+39 00 26 2024 7 14 29.20 987.00 231.65 0.94 0.2");
        let text = report(&mut session);
        assert!(
            text.starts_with("REFMODEL CIDDOR\nrefraction from the INDAT weather failed: "),
            "{text}"
        );
    }

    #[test]
    fn weather_gives_refraction_without_refract() {
        let mut session = loaded_session();
        let refraction = weather_refraction(&session);
        assert_eq!(
            refraction.source,
            RefractionSource::Weather(RefractionModelKind::Ciddor)
        );
        let expected = Refraction::from_run(
            &session.run.as_ref().unwrap().weather,
            RefractionModelKind::Ciddor,
        )
        .unwrap()
        .unwrap();
        assert_eq!(refraction.constants, expected);
        run(&mut session, "USE IH ID").unwrap();
        run(&mut session, "FIT").unwrap();
        assert!(session.last_fit().is_some());
        run(&mut session, "REFMODEL HS").unwrap();
        assert!(session.last_fit().is_none());
        let refraction = weather_refraction(&session);
        assert_eq!(
            refraction.source,
            RefractionSource::Weather(RefractionModelKind::HohenkerkSinclair)
        );
        assert_ne!(refraction.constants, expected);
    }

    #[test]
    fn refract_beats_weather() {
        let mut session = loaded_session();
        run(&mut session, "REFRACT 52.838 -0.0635").unwrap();
        run(&mut session, "USE IH ID").unwrap();
        run(&mut session, "FIT").unwrap();
        run(&mut session, "REFMODEL CLOSED").unwrap();
        assert!(session.last_fit().is_some());
        let refraction = weather_refraction(&session);
        assert_eq!(refraction.source, RefractionSource::Refract);
        assert_eq!(
            refraction.constants,
            Refraction::new(52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD).unwrap()
        );
    }

    #[test]
    fn pressure_only_run_record_estimates_the_height() {
        let session = session_with_run_record("+39 00 26 2024 7 14 29.20 987.00");
        let record = &session.run.as_ref().unwrap().weather;
        assert_eq!(record.weather.height_m, None);
        let mut filled = record.clone();
        filled.weather.height_m = Some(233.69747656760603);
        assert_eq!(
            weather_refraction(&session).constants,
            Refraction::from_run(&filled, RefractionModelKind::Ciddor)
                .unwrap()
                .unwrap()
        );
    }

    #[test]
    fn unusable_weather_fails_the_fit() {
        let mut session =
            session_with_run_record("+39 00 26 2024 7 14 29.20 987.00 231.65 0.94 0.2");
        run(&mut session, "USE IH").unwrap();
        let error = run(&mut session, "FIT").unwrap_err();
        assert!(matches!(error, Error::Coords(_)), "{error:?}");
        run(&mut session, "REFMODEL HS").unwrap();
        run(&mut session, "FIT").unwrap();
    }
}
