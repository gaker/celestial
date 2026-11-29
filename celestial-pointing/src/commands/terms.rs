use super::{some_arguments, Arguments, Command, CommandOutput};
use crate::error::Result;
use crate::model::Model;
use crate::session::Session;

pub(super) struct Use;

impl Command for Use {
    fn name(&self) -> &str {
        "USE"
    }

    fn description(&self) -> &str {
        "USE [<term>...]: add chained, floating terms at zero and set present terms floating, \
         keeping their values; with no terms, set every term floating"
    }

    fn arguments(&self) -> Arguments {
        Arguments::Terms
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let model = if args.is_empty() {
            let names = term_names(session);
            session.model().with_fixed(&names, false)?
        } else {
            session.model().with_added(args)?
        };
        session.replace_model(model);
        Ok(CommandOutput::None)
    }
}

pub(super) struct Lose;

impl Command for Lose {
    fn name(&self) -> &str {
        "LOSE"
    }

    fn description(&self) -> &str {
        "LOSE [<term>...]: remove terms from the model; with no terms, remove them all"
    }

    fn arguments(&self) -> Arguments {
        Arguments::Terms
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let model = if args.is_empty() {
            Model::default()
        } else {
            session.model().without(args)?
        };
        session.replace_model(model);
        Ok(CommandOutput::None)
    }
}

fn term_names(session: &Session) -> Vec<String> {
    session.terms().iter().map(|t| t.name.clone()).collect()
}

pub(super) struct Fix;

impl Command for Fix {
    fn name(&self) -> &str {
        "FIX"
    }

    fn description(&self) -> &str {
        "FIX <term>...: hold terms at their current values during fitting"
    }

    fn arguments(&self) -> Arguments {
        Arguments::Terms
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        some_arguments(self.name(), args)?;
        set_fixed(session, args, true)
    }
}

pub(super) struct Unfix;

impl Command for Unfix {
    fn name(&self) -> &str {
        "UNFIX"
    }

    fn description(&self) -> &str {
        "UNFIX <term>...: let terms float during fitting"
    }

    fn arguments(&self) -> Arguments {
        Arguments::Terms
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        some_arguments(self.name(), args)?;
        set_fixed(session, args, false)
    }
}

fn set_fixed(session: &mut Session, args: &[&str], fixed: bool) -> Result<CommandOutput> {
    let model = session.model().with_fixed(args, fixed)?;
    session.replace_model(model);
    Ok(CommandOutput::None)
}

#[cfg(test)]
mod tests {
    use super::super::fixtures::{loaded_session, run};
    use super::*;
    use crate::error::Error;
    use crate::fit::FitOutcome;

    fn names(session: &Session) -> Vec<&str> {
        session.terms().iter().map(|t| t.name.as_str()).collect()
    }

    fn with_fit(mut session: Session) -> Session {
        session.last_fit = Some(FitOutcome {
            model: Model::default(),
            residual_x: Vec::new(),
            residual_d: Vec::new(),
            rms: 0.0,
            psd: 0.0,
            iterations: 0,
            singular_values: Vec::new(),
        });
        session
    }

    #[test]
    fn use_appends_chained_floating_terms_at_zero() {
        let mut session = with_fit(loaded_session());
        run(
            &mut session,
            "USE np ch HDSH flop TF tx tx10 fo hces HCEC dnp X2HC",
        )
        .unwrap();
        assert_eq!(
            names(&session),
            [
                "IH", "ID", "NP", "CH", "HDSH", "FLOP", "TF", "TX", "TX10", "FO", "HCES", "HCEC",
                "DNP", "X2HC"
            ]
        );
        let ch = &session.terms()[3];
        assert_eq!(
            (ch.value, ch.fixed, ch.parallel, ch.sigma),
            (0.0, false, false, None)
        );
        assert!(session.last_fit().is_none());
    }

    #[test]
    fn use_of_a_present_term_is_a_no_op() {
        let mut session = with_fit(loaded_session());
        let before = session.terms().to_vec();
        run(&mut session, "USE IH id").unwrap();
        assert_eq!(session.terms(), before);
        assert!(session.last_fit().is_some());
        run(&mut session, "USE CH CH").unwrap();
        assert_eq!(names(&session), ["IH", "ID", "CH"]);
    }

    #[test]
    fn use_rejects_unknown_terms_without_adding_any() {
        let mut session = loaded_session();
        for line in ["USE CH XYZZY", "USE CH TX20", "USE FOO"] {
            let error = run(&mut session, line).unwrap_err();
            assert!(
                matches!(error, Error::UnsupportedTerm(_)),
                "{line}: {error:?}"
            );
        }
        assert_eq!(names(&session), ["IH", "ID"]);
    }

    #[test]
    fn use_sets_present_terms_floating() {
        let mut session = loaded_session();
        run(&mut session, "USE CH").unwrap();
        run(&mut session, "FIX IH ID CH").unwrap();
        run(&mut session, "USE id ME").unwrap();
        let fixed: Vec<bool> = session.terms().iter().map(|t| t.fixed).collect();
        assert_eq!(fixed, [true, false, true, false]);
        assert_eq!(session.terms()[1].value, -3443.4889);
        run(&mut session, "USE").unwrap();
        assert!(session.terms().iter().all(|t| !t.fixed));
        assert_eq!(names(&session), ["IH", "ID", "CH", "ME"]);
    }

    #[test]
    fn lose_removes_terms_and_rejects_absent_ones() {
        let mut session = loaded_session();
        run(&mut session, "USE NP CH").unwrap();
        let error = run(&mut session, "LOSE NP ME").unwrap_err();
        assert!(
            matches!(error, Error::TermNotInModel(ref name) if name == "ME"),
            "{error:?}"
        );
        assert_eq!(names(&session), ["IH", "ID", "NP", "CH"]);
        run(&mut session, "lose np ih").unwrap();
        assert_eq!(names(&session), ["ID", "CH"]);
        run(&mut session, "LOSE").unwrap();
        assert!(session.terms().is_empty());
    }

    #[test]
    fn fix_and_unfix_toggle_the_fixed_flag() {
        let mut session = with_fit(loaded_session());
        run(&mut session, "FIX ID").unwrap();
        assert!(session.terms()[1].fixed);
        assert_eq!(session.terms()[1].value, -3443.4889);
        assert!(session.last_fit().is_none());
        let mut session = with_fit(session);
        run(&mut session, "FIX ID").unwrap();
        assert!(session.last_fit().is_some());
        run(&mut session, "UNFIX id").unwrap();
        assert!(!session.terms()[1].fixed);
        let error = run(&mut session, "FIX CH").unwrap_err();
        assert!(matches!(error, Error::TermNotInModel(ref name) if name == "CH"));
        assert!(run(&mut session, "UNFIX").unwrap_err().is_arguments());
    }
}
