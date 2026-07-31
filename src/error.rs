use thiserror::Error;

/// A rejected pileup stream or record.
#[derive(Debug, Error, PartialEq, Eq)]
pub enum PileupError {
    #[error(
        "pileup input is not coordinate-sorted: {current_tid}:{current_pos} follows {previous_tid}:{previous_pos}"
    )]
    Unsorted {
        previous_tid: i32,
        previous_pos: i64,
        current_tid: i32,
        current_pos: i64,
    },

    #[error("invalid BAM record {name:?}: {reason}")]
    InvalidRecord { name: String, reason: String },

    #[error("invalid BAQ data for BAM record {name:?}: {reason}")]
    InvalidBaq { name: String, reason: String },

    #[error("cannot push a record after finishing the pileup stream")]
    Finished,

    #[error("pileup engine is unusable after a previous input error")]
    Failed,
}

pub type Result<T> = std::result::Result<T, PileupError>;
