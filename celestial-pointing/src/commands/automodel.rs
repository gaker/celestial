use super::{arguments_error, Command, CommandOutput};
use crate::automodel::{automodel, check_options, AutomodelOptions};
use crate::error::Result;
use crate::progress::{NoProgress, Progress};
use crate::session::Session;

const CROSS_FLAG: &str = "CROSS";

pub(super) struct Fauto;

impl Command for Fauto {
    fn name(&self) -> &str {
        "FAUTO"
    }

    fn description(&self) -> &str {
        "FAUTO [<max harmonic> [<significance>]] [CROSS]: build a model automatically from the \
         unmasked observations, offering harmonics up to <max harmonic> (default 8), adding terms \
         of at least <significance> sigma (default 2), and with CROSS also single cross harmonics \
         such as HDCH3CD8; replaces the model and adds the masked outliers to the mask"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        self.execute_with_progress(session, args, &mut NoProgress)
    }

    // The session changes only when the search finishes.
    fn execute_with_progress(
        &self,
        session: &mut Session,
        args: &[&str],
        progress: &mut dyn Progress,
    ) -> Result<CommandOutput> {
        let options = self.options(args)?;
        check_options(&options)?;
        let result = automodel(&session.reduced()?, &options, progress)?;
        session.record_automodel(&result);
        Ok(CommandOutput::Automodel(result))
    }
}

impl Fauto {
    fn options(&self, args: &[&str]) -> Result<AutomodelOptions> {
        let mut options = AutomodelOptions::default();
        let numbers = match args.split_last() {
            Some((last, rest)) if last.eq_ignore_ascii_case(CROSS_FLAG) => {
                options.cross = true;
                rest
            }
            _ => args,
        };
        match numbers {
            [] => {}
            [harmonic] => options.max_harmonic = self.max_harmonic(harmonic)?,
            [harmonic, significance] => {
                options.max_harmonic = self.max_harmonic(harmonic)?;
                options.significance = self.significance(significance)?;
            }
            _ => {
                return Err(arguments_error(
                    self.name(),
                    "takes at most a max harmonic, a significance and CROSS, in that order",
                ))
            }
        }
        Ok(options)
    }

    fn max_harmonic(&self, text: &str) -> Result<u32> {
        text.parse::<u32>().map_err(|_| {
            arguments_error(
                self.name(),
                &format!("max harmonic {text:?} is not a whole number"),
            )
        })
    }

    fn significance(&self, text: &str) -> Result<f64> {
        text.parse::<f64>().map_err(|_| {
            arguments_error(
                self.name(),
                &format!("significance {text:?} is not a number"),
            )
        })
    }
}

#[cfg(test)]
mod tests {
    use super::super::fixtures::{run, temp_file};
    use super::*;
    use crate::automodel::fixtures::PARAMOUNT_EXCERPT;
    use crate::error::Error;
    use crate::observation::ObsId;
    use crate::progress::fixtures::Recorder;

    #[test]
    fn options_default_and_parse_in_order() {
        assert_eq!(Fauto.options(&[]).unwrap(), AutomodelOptions::default());
        let options = Fauto.options(&["4"]).unwrap();
        assert_eq!((options.max_harmonic, options.significance), (4, 2.0));
        let options = Fauto.options(&["3", "2.5", "cross"]).unwrap();
        assert_eq!(
            options,
            AutomodelOptions {
                max_harmonic: 3,
                significance: 2.5,
                cross: true,
                ..AutomodelOptions::default()
            }
        );
        let options = Fauto.options(&["CROSS"]).unwrap();
        assert!(options.cross);
        assert_eq!(options.max_harmonic, 8);
    }

    #[test]
    fn rejects_bad_arguments() {
        let mut session = Session::default();
        for line in [
            "FAUTO x",
            "FAUTO -1",
            "FAUTO 2.5",
            "FAUTO 4 two",
            "FAUTO 4 2 3",
            "FAUTO CROSS 4",
            "FAUTO 4 CROSS 2",
            "FAUTO 4 -1",
        ] {
            let error = run(&mut session, line).unwrap_err();
            let expected = if line == "FAUTO 4 -1" {
                matches!(error, Error::AutomodelOption(_))
            } else {
                error.is_arguments()
            };
            assert!(expected, "{line}: {error:?}");
        }
        let error = run(&mut session, "FAUTO 4 NaN").unwrap_err();
        assert!(matches!(error, Error::NotFinite { .. }), "{error:?}");
        let error = run(&mut session, "FAUTO").unwrap_err();
        assert!(matches!(error, Error::NoObservations), "{error:?}");
    }

    // The excerpt with observation 7's mount declination moved 5 arcminutes,
    // and observation 2 masked beforehand. The search starts from the
    // unmasked observations and ignores the model in the session.
    #[test]
    fn fauto_replaces_the_model_and_extends_the_mask() {
        let text = PARAMOUNT_EXCERPT.replace("+140 59 07.629", "+140 54 07.629");
        let indat = temp_file("paramount-excerpt.dat", &text);
        let mut session = Session::default();
        run(&mut session, &format!("INDAT {}", indat.display())).unwrap();
        run(&mut session, "REFRACT 52.838 -0.0635").unwrap();
        run(&mut session, "USE TX").unwrap();
        run(&mut session, "MASK 2").unwrap();
        let CommandOutput::Automodel(result) = run(&mut session, "fauto 1").unwrap() else {
            panic!("FAUTO returns the automodel result");
        };
        // Observation 7 is the 6th of the set the search starts from, but
        // the log numbers count all observations kept on reading.
        assert_eq!(
            result.log,
            [
                "start IH ID CH NP ME MA psd 91.277",
                "fix at zero NP (0.5 sigma); psd 87.421",
                "fix at zero MA (1.7 sigma); psd 91.113",
                "add HDSH -527.01+-219.99, HDCH -70.41+-224.54; psd 91.113 -> 83.705",
                "fix at zero ME (0.1 sigma); psd 79.464",
                "remove HDCH (0.6 sigma); psd 76.623",
                "mask obs 7; psd 39.051",
                "add HDSD -45.71+-65.14, HDCD -95.84+-26.65; psd 39.051 -> 30.845",
                "remove HDSD (0.7 sigma); psd 29.588",
            ]
        );
        assert_eq!(result.masked, [ObsId(7)]);
        let mask: Vec<ObsId> = session.mask().iter().copied().collect();
        assert_eq!(mask, [ObsId(2), ObsId(7)]);
        assert_eq!(session.terms(), result.fit.model.terms());
        assert_eq!(session.last_fit(), Some(&result.fit));
        assert_eq!(result.fit.residual_x.len(), 14);
    }

    // The hook sees each log line as the search writes it, the same lines
    // as the final log. A search the hook stops returns Error::Cancelled
    // and leaves the model, the mask and the last fit as they were.
    #[test]
    fn fauto_reports_its_log_and_stops_when_cancelled() {
        let indat = temp_file("paramount-excerpt-hook.dat", PARAMOUNT_EXCERPT);
        let mut session = Session::default();
        run(&mut session, &format!("INDAT {}", indat.display())).unwrap();
        run(&mut session, "REFRACT 52.838 -0.0635").unwrap();
        run(&mut session, "USE IH ID TX").unwrap();
        run(&mut session, "MASK 2").unwrap();
        run(&mut session, "FIT").unwrap();
        let mut recorder = Recorder::default();
        let output = Fauto.execute_with_progress(&mut session.clone(), &["1"], &mut recorder);
        let Ok(CommandOutput::Automodel(result)) = output else {
            panic!("FAUTO returns the automodel result: {output:?}");
        };
        assert_eq!(recorder.lines, result.log);
        assert!(recorder.asked > recorder.lines.len());
        let before = session.clone();
        let mut recorder = Recorder {
            stop_after: Some(2),
            ..Recorder::default()
        };
        let error = Fauto
            .execute_with_progress(&mut session, &["1"], &mut recorder)
            .unwrap_err();
        assert!(matches!(error, Error::Cancelled), "{error:?}");
        assert_eq!(recorder.lines, result.log[..2]);
        assert_eq!(session.terms(), before.terms());
        assert_eq!(session.mask(), before.mask());
        assert_eq!(session.last_fit(), before.last_fit());
    }
}
