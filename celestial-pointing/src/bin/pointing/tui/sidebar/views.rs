// What the tabs show, computed from the session by the same commands a user
// would type. A view that cannot be computed holds the command's error.

use celestial_pointing::commands::CommandOutput;
use celestial_pointing::graphs::distribution::DistributionGraph;
use celestial_pointing::graphs::scatter::ScatterGraph;
use celestial_pointing::graphs::ResidualGraph;
use celestial_pointing::listing::Slist;
use celestial_pointing::model::ModelTerm;

use crate::shell::Shell;

const NO_OBSERVATIONS: &str = "No observations: run INDAT.";

#[derive(Debug, Clone)]
pub(crate) struct Views {
    pub(crate) scatter: Result<ScatterGraph, String>,
    pub(crate) residuals: Result<ResidualGraph, String>,
    pub(crate) distributions: Result<DistributionGraph, String>,
    pub(crate) slist: Result<Slist, String>,
    // The model's terms, with the sigmas of the last fit when there is one.
    pub(crate) terms: Vec<ModelTerm>,
    pub(crate) fitted: bool,
}

impl Default for Views {
    fn default() -> Self {
        Self {
            scatter: Err(NO_OBSERVATIONS.to_string()),
            residuals: Err(NO_OBSERVATIONS.to_string()),
            distributions: Err(NO_OBSERVATIONS.to_string()),
            slist: Err(NO_OBSERVATIONS.to_string()),
            terms: Vec::new(),
            fitted: false,
        }
    }
}

impl Views {
    pub(crate) fn compute(shell: &mut Shell, g_args: &[String], gscat_args: &[String]) -> Self {
        let g: Vec<&str> = g_args.iter().map(String::as_str).collect();
        let gscat: Vec<&str> = gscat_args.iter().map(String::as_str).collect();
        let session = shell.session();
        let fit = session.last_fit();
        let terms = fit.map_or_else(|| session.terms().to_vec(), |f| f.model.terms().to_vec());
        let fitted = fit.is_some();
        Self {
            scatter: view(shell, "GSCAT", &gscat, |o| match o {
                CommandOutput::Scatter(graph) => Some(graph),
                _ => None,
            }),
            residuals: view(shell, "G", &g, |o| match o {
                CommandOutput::ResidualGraph(graph) => Some(graph),
                _ => None,
            }),
            distributions: view(shell, "GDIST", &[], |o| match o {
                CommandOutput::Distributions(graph) => Some(graph),
                _ => None,
            }),
            slist: view(shell, "SLIST", &[], |o| match o {
                CommandOutput::Slist(listing) => Some(listing),
                _ => None,
            }),
            terms,
            fitted,
        }
    }
}

// The output of `name` that `pick` takes, or the error as a sentence.
fn view<T>(
    shell: &mut Shell,
    name: &str,
    args: &[&str],
    pick: impl Fn(CommandOutput) -> Option<T>,
) -> Result<T, String> {
    match shell.view(name, args) {
        Ok(output) => pick(output).ok_or_else(|| format!("{name} gave no data to show.")),
        Err(error) => Err(sentence(&error.to_string())),
    }
}

// `text` with a capital first letter and a full stop.
fn sentence(text: &str) -> String {
    let mut chars = text.chars();
    let first: String = chars
        .next()
        .map(|c| c.to_uppercase().collect())
        .unwrap_or_default();
    format!("{first}{}.", chars.as_str())
}
