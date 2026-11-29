// GC: the last graph drawn, kept so that it can be written as an SVG file.

use std::{fmt, io};

use celestial_pointing::commands::CommandOutput;
use celestial_pointing::graphs::distribution::DistributionGraph;
use celestial_pointing::graphs::scatter::ScatterGraph;
use celestial_pointing::graphs::ResidualGraph;
use thiserror::Error;

use crate::svg::document;

// The file GC P and GC B write without a path, in the current directory.
pub(crate) const DEFAULT_GRAPH_FILE: &str = "pointing.svg";

#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Plot {
    Residuals(ResidualGraph),
    Scatter(ScatterGraph),
    Distributions(DistributionGraph),
}

// A graph and the command line that drew it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Drawn {
    pub(crate) title: String,
    pub(crate) plot: Plot,
}

impl Drawn {
    // The graph `output` holds, None when it holds no graph.
    pub(crate) fn from_output(output: &CommandOutput, title: &str) -> Option<Self> {
        let plot = match output {
            CommandOutput::ResidualGraph(graph) => Plot::Residuals(graph.clone()),
            CommandOutput::Scatter(graph) => Plot::Scatter(graph.clone()),
            CommandOutput::Distributions(graph) => Plot::Distributions(graph.clone()),
            _ => return None,
        };
        Some(Self {
            title: title.to_string(),
            plot,
        })
    }
}

// Colored pens, or every pen black.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Pens {
    Color,
    Black,
}

#[derive(Debug, Error)]
pub(crate) enum GraphError {
    #[error("GC takes C, P [<path>] or B [<path>]")]
    Usage,
    #[error("GC: no graph to write: draw one with G, GSCAT or GDIST")]
    NoGraph,
    #[error("writing graph file {path}: {source}")]
    File { path: String, source: io::Error },
    #[error("GC: formatting the SVG text failed")]
    Format(#[from] fmt::Error),
}

// Runs GC with `args`: forgets `last`, or writes it as an SVG file and
// returns the line that says so.
pub(crate) fn run_gc(
    last: &mut Option<Drawn>,
    args: &[String],
) -> Result<Option<String>, GraphError> {
    match graph_control(args)? {
        GraphControl::Clear => {
            *last = None;
            Ok(None)
        }
        GraphControl::Write { pens, path } => {
            let drawn = last.as_ref().ok_or(GraphError::NoGraph)?;
            let text = document(drawn, pens)?;
            std::fs::write(&path, text).map_err(|source| GraphError::File {
                path: path.clone(),
                source,
            })?;
            Ok(Some(format!("Graph written to {path}")))
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum GraphControl {
    Clear,
    Write { pens: Pens, path: String },
}

// GC's arguments: nothing or C clears; P or B, then an optional path,
// writes.
fn graph_control(args: &[String]) -> Result<GraphControl, GraphError> {
    let (function, path) = match args {
        [] => return Ok(GraphControl::Clear),
        [function] => (function, None),
        [function, path] => (function, Some(path)),
        _ => return Err(GraphError::Usage),
    };
    let pens = match function.to_uppercase().as_str() {
        "C" if path.is_none() => return Ok(GraphControl::Clear),
        "P" => Pens::Color,
        "B" => Pens::Black,
        _ => return Err(GraphError::Usage),
    };
    let path = path.map_or(DEFAULT_GRAPH_FILE, String::as_str).to_string();
    Ok(GraphControl::Write { pens, path })
}

// Small graphs with fixed data for the rendering tests.
#[cfg(test)]
pub(crate) mod fixtures {
    use celestial_pointing::graphs::distribution::{Distribution, DistributionGraph};
    use celestial_pointing::graphs::scatter::{ScatterGraph, ScatterKind};
    use celestial_pointing::graphs::{Component, Coordinate, GraphPoint, ResidualGraph};

    fn point(number: usize, x: f64, y: f64, beyond_pole: bool) -> GraphPoint {
        GraphPoint {
            number,
            x,
            y,
            beyond_pole,
        }
    }

    // Observation 3 is off the scale.
    pub(crate) fn residual_graph() -> ResidualGraph {
        ResidualGraph {
            component: Component::Declination,
            coordinate: Coordinate::HourAngle,
            scale: 10.0,
            x_range: (-12.0, 12.0),
            points: vec![
                point(1, -6.0, 5.0, false),
                point(2, 0.0, -10.0, true),
                point(3, 3.0, 12.0, false),
                point(4, 12.0, 0.0, false),
            ],
        }
    }

    // Observation 3 is outside the radius.
    pub(crate) fn scatter_graph() -> ScatterGraph {
        ScatterGraph {
            kind: ScatterKind::Equatorial,
            radius: 20.0,
            radial_rms: 9.5,
            points: vec![
                point(1, 10.0, 0.0, false),
                point(2, -5.0, 5.0, true),
                point(3, 30.0, 0.0, false),
            ],
        }
    }

    pub(crate) fn distribution_graph() -> DistributionGraph {
        let components = [
            Component::EastWest,
            Component::Declination,
            Component::LeftRight,
            Component::ZenithDistance,
            Component::Total,
        ];
        let distributions = components
            .into_iter()
            .map(|component| {
                let total = component == Component::Total;
                Distribution {
                    component,
                    values: vec![1.0, -2.0, 4.0],
                    mean: 1.0,
                    sd: 2.5,
                    low: if total { 0.0 } else { -5.0 },
                    high: 5.0,
                    counts: if total { vec![1, 2, 0] } else { vec![1, 1, 1] },
                }
            })
            .collect();
        DistributionGraph {
            range: 5.0,
            distributions,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(args: &[&str]) -> Option<GraphControl> {
        let args: Vec<String> = args.iter().map(|a| a.to_string()).collect();
        graph_control(&args).ok()
    }

    #[test]
    fn gc_clears_or_writes() {
        assert_eq!(parse(&[]), Some(GraphControl::Clear));
        assert_eq!(parse(&["c"]), Some(GraphControl::Clear));
        assert_eq!(
            parse(&["P"]),
            Some(GraphControl::Write {
                pens: Pens::Color,
                path: "pointing.svg".into()
            })
        );
        assert_eq!(
            parse(&["b", "out/g.svg"]),
            Some(GraphControl::Write {
                pens: Pens::Black,
                path: "out/g.svg".into()
            })
        );
        for bad in [&["X"][..], &["C", "f.svg"], &["P", "a", "b"]] {
            assert_eq!(parse(bad), None, "{bad:?}");
        }
    }

    #[test]
    fn only_graph_outputs_are_kept() {
        assert_eq!(Drawn::from_output(&CommandOutput::None, "FIT"), None);
    }
}
