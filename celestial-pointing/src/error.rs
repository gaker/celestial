use thiserror::Error;

use crate::observation::ObsId;

pub type Result<T> = std::result::Result<T, Error>;

#[derive(Debug, Error)]
pub enum Error {
    #[error("unknown command: {0}")]
    UnknownCommand(String),

    #[error("{command}: {reason}")]
    Arguments { command: String, reason: String },

    #[error("no observations: run INDAT first")]
    NoObservations,

    #[error("no refraction constants: run REFRACT first")]
    NoRefraction,

    #[error("refraction from the weather needs {missing}, which the run record lacks")]
    MissingWeather { missing: String },

    #[error("no fit for the current observations and model: run FIT first")]
    NoFit,

    #[error("term {0} is not in the model")]
    TermNotInModel(String),

    #[error("{context}: {source}")]
    Io {
        context: String,
        source: std::io::Error,
    },

    #[error("invalid sexagesimal value {text:?}: {reason}")]
    Sexagesimal { text: String, reason: String },

    #[error("INDAT record {record}: {reason}")]
    Indat { record: usize, reason: String },

    #[error("OUTMOD file: {reason}")]
    Outmod { reason: String },

    #[error("unsupported pointing term: {0}")]
    UnsupportedTerm(String),

    #[error("observation numbers out of range 1..{count}: {numbers:?}")]
    MaskOutOfRange { numbers: Vec<usize>, count: usize },

    #[error("latitude {latitude_deg} deg: polar alignment needs the pole {limit_deg} to 90 deg above the horizon")]
    PolarAlignmentLatitude { latitude_deg: f64, limit_deg: f64 },
    #[error("observation {0} is already in the run")]
    DuplicateObservation(ObsId),
    #[error("observations {ids:?} are not in the set")]
    ObservationsNotInSet { ids: Vec<ObsId> },

    #[error("fit did not converge in {iterations} iterations")]
    NoConvergence { iterations: usize },

    #[error("site atmosphere: {reason}")]
    Atmosphere { reason: String },

    #[error("{quantity} is not finite")]
    NotFinite { quantity: String },

    #[error("mechanical declination {0} rad is outside [-3pi/2, 3pi/2]")]
    MechanicalDeclination(f64),

    #[error("geometry inverse did not converge in {iterations} iterations")]
    GeometryInverseNoConvergence { iterations: usize },

    #[error("vertical-shift increments to CH and ID did not converge in {iterations} iterations")]
    VerticalShiftNoConvergence { iterations: usize },

    #[error("{solver} Jacobian is singular at ({h}, {d}) rad")]
    SingularNewtonStep {
        solver: &'static str,
        h: f64,
        d: f64,
    },

    #[error("sky_to_mount did not converge in {iterations} iterations")]
    InverseNoConvergence { iterations: usize },

    #[error("sky_to_mount Jacobian is singular at mechanical ({h_mech}, {d_mech}) rad")]
    SingularInverse { h_mech: f64, d_mech: f64 },

    #[error("SVD did not converge in {sweeps} sweeps")]
    SvdNoConvergence { sweeps: usize },

    #[error("SVD input: {0}")]
    SvdShape(String),

    #[error("observation {number} alone determines the fit, so it has no leave-one-out residual")]
    SingularLeverage { number: usize },

    #[error("automodel option: {0}")]
    AutomodelOption(String),

    #[error("{count} observations cannot fit {floating} floating terms")]
    TooFewObservations { count: usize, floating: usize },

    #[error(transparent)]
    Core(#[from] celestial_core::errors::AstroError),

    #[error(transparent)]
    Coords(#[from] celestial_coords::errors::CoordError),

    #[error(transparent)]
    Time(#[from] celestial_time::TimeError),

    #[error("INDAT writer: {reason}")]
    IndatWrite { reason: String },

    #[error("the search was cancelled")]
    Cancelled,
}

#[cfg(test)]
impl Error {
    pub(crate) fn is_arguments(&self) -> bool {
        matches!(self, Error::Arguments { .. })
    }

    pub(crate) fn is_io(&self) -> bool {
        matches!(self, Error::Io { .. })
    }

    pub(crate) fn is_indat(&self) -> bool {
        matches!(self, Error::Indat { .. })
    }
}
