//! Coordinate-sorted BAM pileup engine — a Rust port of htslib's `bam_plp`
//! (htslib `sam.c`: `bam_plp_push` / `bam_plp64_next` / `resolve_cigar2` /
//! `overlap_push` / `tweak_overlap_quality`).
//!
//! Given a stream of coordinate-sorted records the engine yields one
//! [`Column`] per covered reference position, each carrying the reads
//! overlapping that position together with their CIGAR-resolved per-read state
//! (`qpos`, `is_del`, `is_refskip`, `indel`, `is_head`, `is_tail`). This is the
//! exact state `samtools mpileup` and `samtools consensus` consume to build a
//! pileup column, so both tools build on this one engine.
//!
//! Records are read via [`rsomics_bamio::raw::RawRecord`] — no decode of
//! seq/cigar/qual into noodles types. Each buffered read caches its decoded
//! CIGAR once so the per-position cigar walk is O(1) amortised, matching
//! htslib's pointer-indexed `resolve_cigar2`. The one mutation the engine
//! performs is overlapping-mate quality removal
//! ([`PileupEngine::feed`] → `tweak_overlap_quality`), written back into the
//! record's raw payload exactly as htslib does.
//!
//! Structurally mirrors htslib: a buffer of active reads with an emit cursor
//! (`tid`, `pos`) advancing one position at a time, per-read cigar walk state
//! carried across positions, and a name → buffered-read map so the second mate
//! of a proper pair tweaks the first's qualities on arrival.

mod cigar;
mod engine;
mod overlap;

#[cfg(test)]
mod tests;

pub use cigar::PileupRead;
pub use engine::{Column, PileupEngine, PileupOpts, run};
