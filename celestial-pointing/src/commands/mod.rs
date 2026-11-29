mod automodel;
mod files;
mod fitting;
mod graphs;
mod mask;
mod terms;

use crate::automodel::AutomodelResult;
use crate::error::{Error, Result};
use crate::fit::FitOutcome;
use crate::graphs::distribution::DistributionGraph;
use crate::graphs::scatter::ScatterGraph;
use crate::graphs::ResidualGraph;
use crate::listing::Slist;
use crate::progress::Progress;
use crate::quality::{LeaveOneOut, OutlierCandidate};
use crate::session::Session;
use crate::vetting::MvetReport;

#[derive(Debug, Clone)]
pub enum CommandOutput {
    None,
    Text(String),
    // `lines` are the INDAT file's lines. `rejected` holds the ids of the
    // observations rejected on reading, which are the INDAT numbers unless
    // the file was appended to the observations already read.
    Indat {
        lines: Vec<String>,
        rejected: Vec<usize>,
    },
    Fit(FitReport),
    Mvet(MvetReport),
    Slist(Slist),
    LeaveOneOut {
        residuals: Vec<LeaveOneOut>,
        jackknife_psd: f64,
    },
    Automodel(AutomodelResult),
    ResidualGraph(ResidualGraph),
    Scatter(ScatterGraph),
    Distributions(DistributionGraph),
}

// A FIT result. `changes` holds, per term, the fitted value minus the value
// the fit started from, in arcseconds. `least_typical` is the observation
// least typical of the fit, None without observations.
#[derive(Debug, Clone, PartialEq)]
pub struct FitReport {
    pub fit: FitOutcome,
    pub changes: Vec<f64>,
    pub least_typical: Option<OutlierCandidate>,
}

// What a command's arguments name, so that a shell can complete them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Arguments {
    Terms,
    Path,
    Other,
}

pub trait Command {
    fn name(&self) -> &str;
    fn description(&self) -> &str;
    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput>;

    // Runs the command, reporting to `progress` when it runs a long search.
    // Commands without one run `execute` and report nothing.
    fn execute_with_progress(
        &self,
        session: &mut Session,
        args: &[&str],
        _progress: &mut dyn Progress,
    ) -> Result<CommandOutput> {
        self.execute(session, args)
    }

    fn arguments(&self) -> Arguments {
        Arguments::Other
    }
}

const COMMANDS: &[&dyn Command] = &[
    &files::Indat,
    &files::Append,
    &files::Inmod,
    &files::Outmod,
    &files::Flist,
    &terms::Use,
    &terms::Lose,
    &terms::Fix,
    &terms::Unfix,
    &mask::Mask,
    &mask::Unmask,
    &fitting::Refract,
    &fitting::Refmodel,
    &fitting::Fit,
    &fitting::Mvet,
    &fitting::Slist,
    &fitting::Loo,
    &automodel::Fauto,
    &graphs::G,
    &graphs::Gscat,
    &graphs::Gdist,
];

// The session commands, in the order HELP lists them.
pub fn commands() -> &'static [&'static dyn Command] {
    COMMANDS
}

// Runs the command `name`, in any case, with arguments already split. A
// command with a long search, such as FAUTO, reports to `progress`.
pub fn execute(
    session: &mut Session,
    name: &str,
    args: &[&str],
    progress: &mut dyn Progress,
) -> Result<CommandOutput> {
    let upper = name.to_uppercase();
    match COMMANDS.iter().find(|command| command.name() == upper) {
        Some(command) => command.execute_with_progress(session, args, progress),
        None => Err(Error::UnknownCommand(name.to_string())),
    }
}

fn arguments_error(command: &str, reason: &str) -> Error {
    Error::Arguments {
        command: command.to_string(),
        reason: reason.to_string(),
    }
}

fn single_argument<'a>(command: &str, args: &[&'a str]) -> Result<&'a str> {
    match args {
        [only] => Ok(only),
        _ => Err(arguments_error(command, "takes exactly one argument")),
    }
}

fn no_arguments(command: &str, args: &[&str]) -> Result<()> {
    if !args.is_empty() {
        return Err(arguments_error(command, "takes no arguments"));
    }
    Ok(())
}

fn some_arguments(command: &str, args: &[&str]) -> Result<()> {
    if args.is_empty() {
        return Err(arguments_error(command, "needs at least one argument"));
    }
    Ok(())
}

#[cfg(test)]
pub(super) mod fixtures {
    use std::ops::Deref;
    use std::path::{Path, PathBuf};
    use std::sync::atomic::{AtomicUsize, Ordering};

    use super::*;
    use crate::progress::NoProgress;

    // Observations 1-5 of cgx-l-data.dat.
    pub(crate) const CGXL_EXCERPT: &str = "ASCOM Mount
:NODA
:EQUAT
+39 00 26 2024 7 14 29.20 987.00 231.65  0.94 0.5500 0.0065
21 43 18.4460 +72 29 08.368 09 28 59.9527 +109 20 06.469  16 23.130
23 46 02.2988 +77 38 38.725 11 26 17.6308 +104 03 28.734  16 24.711
23 10 44.0556 +75 30 19.237 10 52 51.6674 +106 15 10.121  16 26.000
09 58 30.6194 +81 07 54.001 09 23 55.5985 +82 59 13.276  16 27.253
11 34 22.1631 +80 08 32.927 11 09 23.9204 +81 53 51.875  16 28.403
";

    // The first terms of outmods/cgxl-outmod.dat.
    pub(crate) const CGXL_OUTMOD: &str = "ASCOM Mount
T  148 237.2068   52.838  -0.0635
  IH      -18808.9061    27.00196
  ID      -3443.4889    38.03379
END
";

    // A path in the system temp directory, unique to this process and call.
    // Dropping it removes the file, also when a test panics.
    pub(crate) struct TempPath(PathBuf);

    impl Deref for TempPath {
        type Target = Path;

        fn deref(&self) -> &Path {
            &self.0
        }
    }

    impl Drop for TempPath {
        fn drop(&mut self) {
            match std::fs::remove_file(&self.0) {
                Ok(()) => {}
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                Err(e) => eprintln!("removing {}: {e}", self.0.display()),
            }
        }
    }

    pub(crate) fn temp_path(name: &str) -> TempPath {
        static COUNTER: AtomicUsize = AtomicUsize::new(0);
        let n = COUNTER.fetch_add(1, Ordering::Relaxed);
        TempPath(std::env::temp_dir().join(format!(
            "celestial-pointing-{}-{n}-{name}",
            std::process::id()
        )))
    }

    pub(crate) fn temp_file(name: &str, contents: &str) -> TempPath {
        let path = temp_path(name);
        std::fs::write(&*path, contents).unwrap();
        path
    }

    // Splits `line` at whitespace and runs the command its first word names.
    pub(crate) fn run(session: &mut Session, line: &str) -> Result<CommandOutput> {
        let mut words = line.split_whitespace();
        let Some(first) = words.next() else {
            return Ok(CommandOutput::None);
        };
        let args: Vec<&str> = words.collect();
        execute(session, first, &args, &mut NoProgress)
    }

    // A session with the excerpt and the two-term model loaded.
    pub(crate) fn loaded_session() -> Session {
        let mut session = Session::default();
        let indat = temp_file("excerpt.dat", CGXL_EXCERPT);
        let outmod = temp_file("outmod.dat", CGXL_OUTMOD);
        run(&mut session, &format!("INDAT {}", indat.display())).unwrap();
        run(&mut session, &format!("INMOD {}", outmod.display())).unwrap();
        session
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::progress::NoProgress;

    #[test]
    fn execute_rejects_unknown_command() {
        let mut session = Session::default();
        let result = execute(&mut session, "frobnicate", &["1", "2"], &mut NoProgress);
        assert!(matches!(result, Err(Error::UnknownCommand(name)) if name == "frobnicate"));
    }

    // A command declares the arguments its description shows, so a shell
    // completes what the command takes.
    #[test]
    fn arguments_match_the_descriptions() {
        for command in commands() {
            let description = command.description();
            let expected = if description.contains("<path>") {
                Arguments::Path
            } else if description.contains("<term>") {
                Arguments::Terms
            } else {
                Arguments::Other
            };
            assert_eq!(command.arguments(), expected, "{}", command.name());
        }
    }
}
