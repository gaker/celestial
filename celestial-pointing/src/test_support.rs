// Kernel quantities that the end-to-end tests compare with reference files
// and that the typed API does not return.

use std::path::Path;

use crate::error::Result;
use crate::evaluate::{increments, invert};
use crate::frames::{MountReading, ObservedPlace, PierSide};
use crate::geometry::BasicParam;
use crate::indat;
use crate::model::Model;
use crate::observation::Observation;
use crate::terms::Position;

// The angles of one INDAT record in radians, as parsed.
#[derive(Debug, Clone, PartialEq)]
pub struct IndatValues {
    pub seq: usize,
    pub star_ra: f64,
    pub star_dec: f64,
    pub tel_ra: f64,
    pub tel_dec: f64,
    pub sidereal_time: f64,
}

// An INDAT file's latitude in radians, the parsed values of its records, and
// every record as a typed observation, whether or not it is kept on reading.
#[derive(Debug, Clone, PartialEq)]
pub struct IndatContents {
    pub latitude: f64,
    pub records: Vec<IndatValues>,
    pub observations: Vec<Observation>,
}

pub fn read_indat(path: &Path) -> Result<IndatContents> {
    let data = indat::read_indat(path)?;
    let records = data
        .observations
        .iter()
        .map(|record| IndatValues {
            seq: record.seq,
            star_ra: record.star_ra,
            star_dec: record.star_dec,
            tel_ra: record.tel_ra,
            tel_dec: record.tel_dec,
            sidereal_time: record.sidereal_time,
        })
        .collect();
    Ok(IndatContents {
        latitude: data.run.latitude,
        records,
        observations: data.observations()?,
    })
}

// The zenith distance in radians of the mechanical position of a reading.
pub fn mechanical_zenith_distance(reading: MountReading, latitude: f64) -> Result<f64> {
    Ok(
        Position::from_mechanical(reading.h(), reading.d(), latitude)?
            .horizon()?
            .zd,
    )
}

// Each term's increment in radians at its chained position, with the name of
// the basic parameter it adjusts: IH, ID, FLOP, CH, NP, MA or ME.
pub fn term_increments(
    model: &Model,
    reading: MountReading,
    latitude: f64,
) -> Result<Vec<(&'static str, f64)>> {
    let p = Position::from_mechanical(reading.h(), reading.d(), latitude)?;
    let increments = increments(&p, latitude, model.parsed(), model.values())?;
    Ok(increments
        .into_iter()
        .map(|(param, increment)| (param_name(param), increment))
        .collect())
}

fn param_name(param: BasicParam) -> &'static str {
    match param {
        BasicParam::Ih => "IH",
        BasicParam::Id => "ID",
        BasicParam::Flop => "FLOP",
        BasicParam::Ch => "CH",
        BasicParam::Np => "NP",
        BasicParam::Ma => "MA",
        BasicParam::Me => "ME",
    }
}

// Model::sky_to_mount's reading and the number of Newton steps it took.
pub fn sky_to_mount_iterations(
    model: &Model,
    target: ObservedPlace,
    side: PierSide,
    latitude: f64,
) -> Result<(MountReading, usize)> {
    let solution = invert(target, side, latitude, model.parsed(), model.values())?;
    Ok((solution.reading, solution.iterations))
}
