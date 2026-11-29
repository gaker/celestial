//! Fits pointing models for equatorial telescope mounts and applies them.
//!
//! This crate is experimental. Its API and the `pointing` shell's command set
//! may change between releases, and it supports equatorial mounts only for now.

pub mod astrometry;
mod atmosphere;
pub mod automodel;
pub mod commands;
pub mod error;
mod evaluate;
pub mod fit;
mod flist;
pub mod frames;
mod geometry;
pub mod graphs;
mod indat;
mod indat_writer;
mod jacobian;
pub mod listing;
pub mod model;
pub mod observation;
pub mod outmod;
mod parallel;
pub mod pointer;
pub mod pointing_run;
pub mod polar_alignment;
pub mod progress;
pub mod quality;
pub mod run_params;
pub mod session;
pub mod sexagesimal;
mod site_frame;
mod svd;
pub mod term_names;
mod terms;
#[cfg(feature = "test-support")]
pub mod test_support;
pub mod vetting;
