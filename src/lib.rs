//! Validated, coordinate-sorted pileup columns over owned BAM records.

mod baq;
mod cigar;
mod engine;
mod error;
mod overlap;

#[cfg(test)]
mod tests;

pub use baq::{BaqOptions, BaqOutcome, BaqRealigner};
pub use cigar::PileupRead;
pub use engine::{
    Column, ColumnContext, ColumnEntry, FlagFilter, PileupEngine, PileupOptions, RecordFilter,
};
pub use error::{PileupError, Result};
