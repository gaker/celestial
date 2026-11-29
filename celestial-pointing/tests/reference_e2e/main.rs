// End-to-end checks against reference values in tests/data/, which is local
// only. Every test is ignored; run them with `cargo test -- --ignored`.
mod astrometry;
mod atmosphere;
mod automodel;
mod commands;
mod common;
mod evaluate;
mod fit;
mod flist;
mod flist_cases;
mod geometry;
mod indat;
mod indat_writer;
mod listing;
mod outmod;
mod pointing_run;
mod polar_alignment;
mod quality;
mod reading;
