use crate::error::Result;
use crate::graphs::distribution::distributions;
use crate::graphs::scatter::{scatter_graph, ScatterKind};
use crate::graphs::{residual_graph, Component, Coordinate};
use crate::session::Session;

use super::{arguments_error, no_arguments, Command, CommandOutput};

// ydata letters the manual lists that have no formula to plot.
const UNDEFINED_COMPONENTS: [(&str, &str); 2] = [
    ("P", "HA/Dec nonperpendicularity"),
    ("V", "Az/El nonperpendicularity"),
];

pub(super) struct G;

impl Command for G {
    fn name(&self) -> &str {
        "G"
    }

    fn description(&self) -> &str {
        "G <ydata> <xdata> [<scale>]: plot one residual component (H X D A S Z E R) against \
         one coordinate (H D A Z E Q N), up to <scale> arcsec"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let (component, coordinate, scale) = match args {
            [y, x] => (component(y)?, coordinate(x)?, None),
            [y, x, text_scale] => (component(y)?, coordinate(x)?, Some(scale(text_scale)?)),
            _ => return Err(arguments_error("G", "takes <ydata> <xdata> [<scale>]")),
        };
        session.require_fit()?;
        let graph = residual_graph(
            &session.reduced()?,
            session.model(),
            component,
            coordinate,
            scale,
        )?;
        Ok(CommandOutput::ResidualGraph(graph))
    }
}

fn component(code: &str) -> Result<Component> {
    if let Some((_, meaning)) = UNDEFINED_COMPONENTS
        .iter()
        .find(|(letter, _)| letter.eq_ignore_ascii_case(code))
    {
        let reason = format!(
            "ydata {} ({meaning}) is not supported: its formula is not defined",
            code.to_uppercase()
        );
        return Err(arguments_error("G", &reason));
    }
    Component::from_code(code).ok_or_else(|| {
        arguments_error(
            "G",
            &format!("unknown ydata {code}: use H, X, D, A, S, Z, E or R"),
        )
    })
}

fn coordinate(code: &str) -> Result<Coordinate> {
    Coordinate::from_code(code).ok_or_else(|| {
        arguments_error(
            "G",
            &format!("unknown xdata {code}: use H, D, A, Z, E, Q or N"),
        )
    })
}

// A number of arcseconds; `residual_graph` checks its range.
fn scale(text: &str) -> Result<f64> {
    text.parse::<f64>()
        .map_err(|_| arguments_error("G", &format!("scale {text} is not a number")))
}

pub(super) struct Gscat;

impl Command for Gscat {
    fn name(&self) -> &str {
        "GSCAT"
    }

    fn description(&self) -> &str {
        "GSCAT [E|A] [<radius>]: scatter diagram of the residuals, east-west and north-south \
         (E, the default) or left-right and up-down (A), radius 0.1 to 9999.9 arcsec"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        let (kind, radius) = scatter_arguments(args)?;
        session.require_fit()?;
        let graph = scatter_graph(&session.reduced()?, session.model(), kind, radius)?;
        Ok(CommandOutput::Scatter(graph))
    }
}

// The type and radius, either of which may be left out.
fn scatter_arguments(args: &[&str]) -> Result<(ScatterKind, Option<f64>)> {
    match args {
        [] => Ok((ScatterKind::Equatorial, None)),
        [only] if only.parse::<f64>().is_ok() => Ok((ScatterKind::Equatorial, Some(radius(only)?))),
        [only] => Ok((scatter_kind(only)?, None)),
        [kind, value] => Ok((scatter_kind(kind)?, Some(radius(value)?))),
        _ => Err(arguments_error("GSCAT", "takes [E|A] [<radius>]")),
    }
}

fn scatter_kind(code: &str) -> Result<ScatterKind> {
    ScatterKind::from_code(code)
        .ok_or_else(|| arguments_error("GSCAT", &format!("unknown type {code}: use E or A")))
}

// A number of arcseconds; `scatter_graph` checks its range.
fn radius(text: &str) -> Result<f64> {
    text.parse::<f64>()
        .map_err(|_| arguments_error("GSCAT", &format!("radius {text} is not a number")))
}

pub(super) struct Gdist;

impl Command for Gdist {
    fn name(&self) -> &str {
        "GDIST"
    }

    fn description(&self) -> &str {
        "GDIST: histograms of the east-west, north-south, left-right, up-down and total residuals"
    }

    fn execute(&self, session: &mut Session, args: &[&str]) -> Result<CommandOutput> {
        no_arguments(self.name(), args)?;
        session.require_fit()?;
        let graph = distributions(&session.reduced()?, session.model())?;
        Ok(CommandOutput::Distributions(graph))
    }
}

#[cfg(test)]
mod tests {
    use super::super::fixtures::{loaded_session, run};
    use super::*;
    use crate::error::Error;
    use crate::graphs::round_up_125;
    use crate::listing::residual_listing;

    // The excerpt fitted with IH and ID.
    fn fitted_session() -> Session {
        let mut session = loaded_session();
        run(&mut session, "FIT").unwrap();
        session
    }

    fn residual_graph_of(session: &mut Session, line: &str) -> crate::graphs::ResidualGraph {
        match run(session, line).unwrap() {
            CommandOutput::ResidualGraph(graph) => graph,
            other => panic!("{line}: {other:?}"),
        }
    }

    #[test]
    fn graphs_need_a_fit() {
        let mut session = loaded_session();
        for line in ["G D H", "GSCAT", "GDIST"] {
            let error = run(&mut session, line).unwrap_err();
            assert!(matches!(error, Error::NoFit), "{line}: {error:?}");
        }
    }

    #[test]
    fn g_plots_listing_residuals_of_the_unmasked_observations() {
        let mut session = fitted_session();
        run(&mut session, "MASK 2").unwrap();
        run(&mut session, "FIT").unwrap();
        let rows = residual_listing(&session.reduced().unwrap(), session.model()).unwrap();
        let graph = residual_graph_of(&mut session, "g s n");
        assert_eq!(graph.component, Component::LeftRight);
        assert_eq!(graph.coordinate, Coordinate::Number);
        let numbers: Vec<usize> = graph.points.iter().map(|p| p.number).collect();
        assert_eq!(numbers, [1, 3, 4, 5]);
        for (point, row) in graph.points.iter().zip(&rows) {
            assert_eq!([point.x, point.y], [row.number as f64, row.ds]);
        }
        let largest = rows.iter().map(|r| libm::fabs(r.ds)).fold(0.0, libm::fmax);
        assert_eq!(graph.scale, round_up_125(largest));
        assert_eq!(graph.x_range, (0.0, 6.0));
        assert_eq!(residual_graph_of(&mut session, "G D H 12.5").scale, 12.5);
    }

    #[test]
    fn g_rejects_bad_arguments() {
        let mut session = fitted_session();
        for line in [
            "G",
            "G D",
            "G D H 1 2",
            "G W H",
            "G D W",
            "G DD H",
            "G D H 0",
            "G D H -3",
            "G D H inf",
            "G D H x",
        ] {
            assert!(
                run(&mut session, line).unwrap_err().is_arguments(),
                "{line}"
            );
        }
        for line in ["G P H", "G v d"] {
            let error = run(&mut session, line).unwrap_err().to_string();
            assert!(
                error.contains("nonperpendicularity) is not supported"),
                "{error}"
            );
        }
    }

    #[test]
    fn gscat_takes_an_optional_type_and_radius() {
        let mut session = fitted_session();
        let scatter = |session: &mut Session, line: &str| match run(session, line).unwrap() {
            CommandOutput::Scatter(graph) => (graph.kind, graph.radius),
            other => panic!("{line}: {other:?}"),
        };
        let default = scatter(&mut session, "GSCAT").1;
        assert_eq!(
            scatter(&mut session, "gscat a"),
            (ScatterKind::Horizontal, default)
        );
        assert_eq!(
            scatter(&mut session, "GSCAT 0.1"),
            (ScatterKind::Equatorial, 0.1)
        );
        assert_eq!(
            scatter(&mut session, "GSCAT A 9999.9"),
            (ScatterKind::Horizontal, 9999.9)
        );
        for line in [
            "GSCAT X",
            "GSCAT 0.09",
            "GSCAT 10000",
            "GSCAT E nan",
            "GSCAT A 5 6",
            "GSCAT 5 A",
        ] {
            assert!(
                run(&mut session, line).unwrap_err().is_arguments(),
                "{line}"
            );
        }
    }

    #[test]
    fn gdist_takes_no_arguments() {
        let mut session = fitted_session();
        let CommandOutput::Distributions(graph) = run(&mut session, "GDIST").unwrap() else {
            panic!("GDIST returns distributions");
        };
        assert_eq!(graph.distributions.len(), 5);
        assert!(run(&mut session, "GDIST X").unwrap_err().is_arguments());
    }
}
