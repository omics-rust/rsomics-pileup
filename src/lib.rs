//! Validated, coordinate-sorted pileup columns over owned BAM records.

mod cigar;
mod engine;
mod error;
mod overlap;

#[cfg(test)]
mod tests;

pub use cigar::PileupRead;
pub use engine::{Column, ColumnEntry, FlagFilter, PileupEngine, PileupOptions, RecordFilter};
pub use error::{PileupError, Result};
