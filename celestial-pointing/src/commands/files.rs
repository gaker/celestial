use std::path::Path;

use celestial_core::constants::ARCSEC_TO_RAD;

use super::{arguments_error, single_argument, Arguments, Command, CommandOutput};
use crate::error::Result;
use crate::flist::write_flist;
use crate::indat::{parse_indat, read_indat_text};
use crate::listing::residual_listing;
use crate::model::Model;
use crate::outmod::{read_outmod, write_outmod, OutmodFile};
use crate::session::{Run, Session};

// The method code of the OUTMOD statistics record.
const OUTMOD_METHOD: &str = "T";

pub(super) struct Indat;

impl Command for Indat {
    fn name(&self) -> &str {
        "INDAT"
    }

    fn description(&self) -> &str {
        "INDAT <path>: read observations, clearing the mask and the last fit; after APPEND, add \
         them to the observations already read"
    }

    fn arguments(&self) -> Arguments {
        Arguments::Path
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let text = read_indat_text(Path::new(single_argument(self.name(), args)?))?;
        let mut run = Run::from_indat(parse_indat(&text)?)?;
        let appended = session.append_armed();
        if appended {
            run = session.appendable(run)?;
        }
        let rejected = run.rejected.iter().map(|obs| obs.id.0).collect();
        if appended {
            session.append_run(run)?;
        } else {
            session.load_run(run);
        }
        Ok(CommandOutput::Indat {
            lines: text.lines().map(str::to_string).collect(),
            rejected,
        })
    }
}

pub(super) struct Append;

impl Command for Append {
    fn name(&self) -> &str {
        "APPEND"
    }

    fn description(&self) -> &str {
        "APPEND [ON | OFF]: with ON (the default), the next INDAT adds its observations to those \
         already read, which must exist; OFF cancels the request"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let append = match args {
            [] => true,
            [flag] if flag.eq_ignore_ascii_case("ON") => true,
            [flag] if flag.eq_ignore_ascii_case("OFF") => false,
            _ => return Err(arguments_error(self.name(), "takes ON or OFF")),
        };
        session.set_append(append)?;
        Ok(CommandOutput::None)
    }
}

pub(super) struct Inmod;

impl Command for Inmod {
    fn name(&self) -> &str {
        "INMOD"
    }

    fn description(&self) -> &str {
        "INMOD <path>: replace the model with the terms of an OUTMOD file"
    }

    // Reads and checks the whole file before changing the session.
    fn arguments(&self) -> Arguments {
        Arguments::Path
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let outmod = read_outmod(Path::new(single_argument(self.name(), args)?))?;
        let model = Model::new(outmod.terms)?;
        session.replace_model(model);
        Ok(CommandOutput::None)
    }
}

pub(super) struct Outmod;

impl Command for Outmod {
    fn name(&self) -> &str {
        "OUTMOD"
    }

    fn description(&self) -> &str {
        "OUTMOD <path>: write the model and the last fit's statistics"
    }

    fn arguments(&self) -> Arguments {
        Arguments::Path
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let path = single_argument(self.name(), args)?;
        let fit = session.require_fit()?;
        let refraction = session.require_refraction()?;
        let outmod = OutmodFile {
            caption: session.require_run()?.caption.clone(),
            method: OUTMOD_METHOD.to_string(),
            count: fit.residual_x.len(),
            rms: fit.rms,
            refraction_a: refraction.a / ARCSEC_TO_RAD,
            refraction_b: refraction.b / ARCSEC_TO_RAD,
            terms: session.terms().to_vec(),
            sampled_psd: None,
        };
        write_outmod(Path::new(path), &outmod)?;
        Ok(CommandOutput::None)
    }
}

pub(super) struct Flist;

impl Command for Flist {
    fn name(&self) -> &str {
        "FLIST"
    }

    fn description(&self) -> &str {
        "FLIST <path>: write the residuals of the unmasked observations at the current \
         coefficients, one record per observation"
    }

    fn arguments(&self) -> Arguments {
        Arguments::Path
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let path = single_argument(self.name(), args)?;
        let rows = residual_listing(&session.reduced()?, session.model())?;
        write_flist(Path::new(path), &rows)?;
        Ok(CommandOutput::None)
    }
}

#[cfg(test)]
mod tests {
    use super::super::fixtures::{loaded_session, run, temp_file, temp_path, CGXL_EXCERPT};
    use super::*;
    use crate::astrometry::Refraction;
    use crate::error::Error;
    use crate::fit::fit_default;
    use crate::model::model_from_names;
    use crate::observation::ObsId;
    use crate::outmod::parse_outmod;

    #[test]
    fn indat_replaces_observations_and_clears_mask_and_fit() {
        let mut session = loaded_session();
        session.mask.insert(ObsId(2));
        session.last_fit = Some(fit_excerpt(&session));
        let path = temp_file("indat.dat", CGXL_EXCERPT);
        let output = run(&mut session, &format!("indat {}", path.display())).unwrap();
        assert!(matches!(
            output,
            CommandOutput::Indat { rejected, .. } if rejected.is_empty()
        ));
        assert_eq!(session.observations().unwrap().len(), 5);
        assert_eq!(session.caption(), Some("ASCOM Mount"));
        assert!(session.mask().is_empty());
        assert!(session.last_fit().is_none());
        assert_eq!(session.terms().len(), 2);
    }

    // Rows 36 and 37 of synthetic tx-low.dat: stars at 10 and 12 deg elevation.
    const LOW_STARS: &str = "synthetic pointing data
+39 00 26 2026 11 24 10.00 1.00 231.65 0.50 0.5500 0.0065
00 01 58.3866 +58 02 49.032 00 03 11.4803 +58 23 06.088  10 06.807
20 22 55.1624 +59 53 18.010 08 22 25.7500 +119 55 58.805  10 24.145
";

    #[test]
    fn indat_reports_stars_rejected_on_reading() {
        let mut session = Session::default();
        let path = temp_file("low.dat", LOW_STARS);
        let output = run(&mut session, &format!("INDAT {}", path.display())).unwrap();
        assert!(matches!(
            output,
            CommandOutput::Indat { rejected, .. } if rejected == [1]
        ));
        assert_eq!(session.observations().unwrap().len(), 1);
        assert!(run(&mut session, "MASK 1").is_ok());
        assert!(matches!(
            run(&mut session, "MASK 2"),
            Err(Error::MaskOutOfRange { count: 1, .. })
        ));
    }

    #[test]
    fn indat_returns_the_file_lines() {
        let mut session = Session::default();
        let path = temp_file("lines.dat", CGXL_EXCERPT);
        let output = run(&mut session, &format!("INDAT {}", path.display())).unwrap();
        let CommandOutput::Indat { lines, .. } = output else {
            panic!("INDAT reports what it read");
        };
        assert_eq!(lines, CGXL_EXCERPT.lines().collect::<Vec<_>>());
    }

    // The appended file's observations follow the loaded ones in ids and
    // numbers; its run record replaces the loaded one; the caption and the
    // mask stay. The request lasts for one INDAT.
    #[test]
    fn append_adds_the_next_indat_to_the_observations() {
        let mut session = loaded_session();
        run(&mut session, "MASK 2").unwrap();
        let path = temp_file("low.dat", LOW_STARS);
        run(&mut session, "APPEND").unwrap();
        assert!(session.append_armed());
        let output = run(&mut session, &format!("INDAT {}", path.display())).unwrap();
        assert!(
            matches!(
                output,
                CommandOutput::Indat { ref rejected, .. } if rejected == &[6]
            ),
            "{output:?}"
        );
        assert!(!session.append_armed());
        let ids: Vec<usize> = session
            .observations()
            .unwrap()
            .iter()
            .map(|obs| obs.id.0)
            .collect();
        assert_eq!(ids, [1, 2, 3, 4, 5, 7]);
        assert_eq!(session.caption(), Some("ASCOM Mount"));
        let mut fresh = Session::default();
        run(&mut fresh, &format!("INDAT {}", path.display())).unwrap();
        let weather = |session: &Session| session.run.as_ref().unwrap().weather.clone();
        assert_eq!(weather(&session), weather(&fresh));
        assert_eq!(
            session.mask().iter().copied().collect::<Vec<_>>(),
            [ObsId(2)]
        );
        run(&mut session, "MASK 6").unwrap();
        run(&mut session, &format!("INDAT {}", path.display())).unwrap();
        assert_eq!(session.observations().unwrap().len(), 1);
        assert!(session.mask().is_empty());
    }

    #[test]
    fn append_needs_observations_and_takes_on_or_off() {
        let mut session = Session::default();
        let error = run(&mut session, "APPEND ON").unwrap_err();
        assert!(matches!(error, Error::NoObservations), "{error:?}");
        run(&mut session, "APPEND OFF").unwrap();
        let mut session = loaded_session();
        run(&mut session, "append on").unwrap();
        assert!(session.append_armed());
        run(&mut session, "APPEND off").unwrap();
        assert!(!session.append_armed());
        for line in ["APPEND YES", "APPEND ON OFF"] {
            assert!(
                run(&mut session, line).unwrap_err().is_arguments(),
                "{line}"
            );
        }
    }

    #[test]
    fn indat_errors_leave_the_session_unchanged() {
        let mut session = loaded_session();
        let bad = temp_file("bad.dat", "caption\n+39 00 26\n21 43 18.4460 +72\n");
        let missing = temp_path("missing.dat");
        for (line, check) in [
            (
                "INDAT".to_string(),
                Error::is_arguments as fn(&Error) -> bool,
            ),
            ("INDAT a b".to_string(), Error::is_arguments),
            (format!("INDAT {}", missing.display()), Error::is_io),
            (format!("INDAT {}", bad.display()), Error::is_indat),
        ] {
            let error = run(&mut session, &line).unwrap_err();
            assert!(check(&error), "{line}: {error:?}");
            assert_eq!(session.observations().unwrap().len(), 5);
        }
    }

    #[test]
    fn inmod_replaces_terms_and_clears_the_fit() {
        let mut session = loaded_session();
        session.last_fit = Some(fit_excerpt(&session));
        let path = temp_file(
            "inmod.dat",
            "c\nT 1 2.0 3.0 4.0\n&=NP 5.0\n  FLOP 1.0\n  TF 2.0\n  TX 3.0\n  TX10 3.5\n  FO 4.0\n  HCES 5.0\n  HCEC 6.0\n  DNP 7.0\n  X2HC 8.0\nEND\n",
        );
        run(&mut session, &format!("INMOD {}", path.display())).unwrap();
        let names: Vec<&str> = session.terms().iter().map(|t| t.name.as_str()).collect();
        assert_eq!(
            names,
            ["NP", "FLOP", "TF", "TX", "TX10", "FO", "HCES", "HCEC", "DNP", "X2HC"]
        );
        let np = &session.terms()[0];
        assert_eq!(
            (np.name.as_str(), np.value, np.fixed, np.parallel),
            ("NP", 5.0, true, true)
        );
        assert!(session.last_fit().is_none());
    }

    // A bad record late in the file, or a term the model cannot evaluate,
    // leaves the model and the last fit as they were.
    #[test]
    fn inmod_is_transactional() {
        let mut session = loaded_session();
        session.last_fit = Some(fit_excerpt(&session));
        let model = session.model().clone();
        let last_fit = session.last_fit().cloned();
        assert!(model.terms().iter().any(|term| term.value != 0.0));
        let bad_record = temp_file("bad.dat", "c\nT 1 2.0 3.0 4.0\n  CH 1.0\n  ME x\nEND\n");
        let unsupported = temp_file(
            "unsupported.dat",
            "c\nT 1 2.0 3.0 4.0\n  CH 1.0\n  TX20 2.0\nEND\n",
        );
        let error = run(&mut session, &format!("INMOD {}", bad_record.display())).unwrap_err();
        assert!(matches!(error, Error::Outmod { .. }), "{error:?}");
        let error = run(&mut session, &format!("INMOD {}", unsupported.display())).unwrap_err();
        assert!(
            matches!(error, Error::UnsupportedTerm(ref name) if name == "TX20"),
            "{error:?}"
        );
        let error = run(&mut session, "INMOD").unwrap_err();
        assert!(error.is_arguments());
        assert_eq!(session.model(), &model);
        assert_eq!(session.last_fit(), last_fit.as_ref());
        assert!(last_fit.is_some());
    }

    #[test]
    fn outmod_writes_terms_and_fit_statistics() {
        let mut session = loaded_session();
        session.explicit_refraction = Some(excerpt_refraction());
        let fitted = fit_excerpt(&session);
        session.model = fitted.model.clone();
        session.last_fit = Some(fitted.clone());
        let path = temp_path("written.dat");
        run(&mut session, &format!("OUTMOD {}", path.display())).unwrap();
        let written = std::fs::read_to_string(&*path).unwrap();
        let outmod = parse_outmod(&written).unwrap();
        assert_eq!(outmod.caption, "ASCOM Mount");
        assert_eq!((outmod.method.as_str(), outmod.count), ("T", 5));
        assert_eq!(
            [outmod.refraction_a, outmod.refraction_b],
            [52.838, -0.0635]
        );
        assert_eq!(outmod.sampled_psd, None);
        let names: Vec<&str> = outmod.terms.iter().map(|t| t.name.as_str()).collect();
        assert_eq!(names, ["IH", "ID", "NP", "CH", "ME", "MA"]);
        assert!(written.starts_with("ASCOM Mount\nT    5 "));
    }

    #[test]
    fn outmod_needs_a_fit_and_one_path() {
        let mut session = loaded_session();
        session.explicit_refraction = Some(excerpt_refraction());
        let path = temp_path("never.dat");
        let error = run(&mut session, &format!("OUTMOD {}", path.display())).unwrap_err();
        assert!(matches!(error, Error::NoFit), "{error:?}");
        assert!(!path.exists());
        session.last_fit = Some(fit_excerpt(&session));
        assert!(run(&mut session, "OUTMOD").unwrap_err().is_arguments());
        let unwritable = "OUTMOD /nonexistent/dir/model.dat";
        assert!(run(&mut session, unwritable).unwrap_err().is_io());
    }

    // The written records are the unmasked observations' FLIST records at
    // the current coefficients; no fit is needed.
    #[test]
    fn flist_writes_the_unmasked_observations() {
        let mut session = loaded_session();
        session.explicit_refraction = Some(excerpt_refraction());
        run(&mut session, "MASK 3").unwrap();
        let path = temp_path("flist.txt");
        run(&mut session, &format!("FLIST {}", path.display())).unwrap();
        let written = std::fs::read_to_string(&*path).unwrap();
        let rows = residual_listing(&session.reduced().unwrap(), session.model()).unwrap();
        assert_eq!(written, crate::flist::format_flist(&rows).unwrap());
        let numbers: Vec<&str> = written
            .lines()
            .map(|l| l.get(..4).unwrap_or(l).trim())
            .collect();
        assert_eq!(numbers, ["1", "2", "4", "5", "END"]);
    }

    #[test]
    fn flist_needs_observations_and_one_writable_path() {
        let path = temp_path("never.txt");
        let error = run(
            &mut Session::default(),
            &format!("FLIST {}", path.display()),
        );
        assert!(matches!(error, Err(Error::NoObservations)), "{error:?}");
        assert!(!path.exists());
        let mut session = loaded_session();
        session.explicit_refraction = Some(excerpt_refraction());
        assert!(run(&mut session, "FLIST").unwrap_err().is_arguments());
        assert!(run(&mut session, "FLIST a b").unwrap_err().is_arguments());
        let unwritable = "FLIST /nonexistent/dir/flist.txt";
        assert!(run(&mut session, unwritable).unwrap_err().is_io());
    }

    fn excerpt_refraction() -> Refraction {
        Refraction::new(52.838 * ARCSEC_TO_RAD, -0.0635 * ARCSEC_TO_RAD).unwrap()
    }

    // Fits IH and ID with the other terms of cgxl-outmod.dat held fixed, so
    // the RMS fits the OUTMOD field.
    fn fit_excerpt(session: &Session) -> crate::fit::FitOutcome {
        let mut session = session.clone();
        session.explicit_refraction = Some(excerpt_refraction());
        session.mask.clear();
        let reduced = session.observation_set().unwrap().reduce().unwrap();
        let mut terms = model_from_names(&["IH", "ID", "NP", "CH", "ME", "MA"]);
        for (term, value) in terms[2..]
            .iter_mut()
            .zip([-608.8643, -1385.1268, 471.3866, -3063.2919])
        {
            term.value = value;
            term.fixed = true;
        }
        fit_default(&reduced, &terms).unwrap()
    }
}
