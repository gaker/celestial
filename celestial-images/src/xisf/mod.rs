// XISF, the Extensible Image Serialization Format, was created by Pleiades
// Astrophoto for PixInsight. The reader and writer follow the XISF 1.0
// specification: https://pixinsight.com/doc/docs/XISF-1.0-spec/XISF-1.0-spec.html
#[cfg(test)]
mod block_tests;
mod data_block;
pub mod errors;
pub mod header;
mod header_text;
mod image_element;
mod keyword_reader;
mod property_reader;
pub mod reader;
pub(crate) mod solution;
pub mod writer;
