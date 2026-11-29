// Console text for each command's output. Every function returns whole
// lines, each ending in a newline.

mod braille;
mod fit;
pub(crate) mod graphs;
pub(crate) mod histograms;
mod tables;

use celestial_pointing::commands::CommandOutput;
use celestial_pointing::error::Result;

// `line` is the command line, which titles a graph. Fails when a listed
// value cannot be printed.
pub(crate) fn render(output: &CommandOutput, line: &str) -> Result<String> {
    let text = match output {
        CommandOutput::None => String::new(),
        CommandOutput::Text(text) => format!("{text}\n"),
        CommandOutput::Indat { lines, rejected } => indat(lines, rejected),
        CommandOutput::Fit(report) => fit::fit_report(report),
        CommandOutput::Mvet(report) => fit::mvet_report(report),
        CommandOutput::Slist(listing) => tables::slist(listing)?,
        CommandOutput::LeaveOneOut {
            residuals,
            jackknife_psd,
        } => tables::leave_one_out(residuals, *jackknife_psd),
        CommandOutput::Automodel(result) => fit::automodel(result),
        CommandOutput::ResidualGraph(graph) => graphs::residual_graph(graph, line),
        CommandOutput::Scatter(graph) => graphs::scatter_graph(graph, line),
        CommandOutput::Distributions(graph) => histograms::distributions(graph, line),
    };
    Ok(text)
}

// The file's lines without trailing blanks, then the ids of the
// observations rejected on reading, if any.
fn indat(lines: &[String], rejected: &[usize]) -> String {
    let mut text: String = lines
        .iter()
        .map(|line| format!("{}\n", line.trim_end()))
        .collect();
    if !rejected.is_empty() {
        let ids: Vec<String> = rejected.iter().map(usize::to_string).collect();
        text.push_str(&format!(
            "Rejected on reading (10 deg horizon, zenith or pole): {}\n",
            ids.join(", ")
        ));
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indat_echoes_lines_and_rejections() {
        let output = CommandOutput::Indat {
            lines: vec!["caption  ".into(), ":NODA".into(), "END".into()],
            rejected: vec![],
        };
        assert_eq!(render(&output, "").unwrap(), "caption\n:NODA\nEND\n");
        let output = CommandOutput::Indat {
            lines: vec!["caption".into()],
            rejected: vec![4, 9],
        };
        assert_eq!(
            render(&output, "").unwrap(),
            "caption\nRejected on reading (10 deg horizon, zenith or pole): 4, 9\n"
        );
    }

    #[test]
    fn text_and_none() {
        assert_eq!(render(&CommandOutput::None, "").unwrap(), "");
        assert_eq!(
            render(&CommandOutput::Text("a\nb".into()), "").unwrap(),
            "a\nb\n"
        );
    }
}
