pub(crate) const MATCH: u8 = 0;
pub(crate) const INSERTION: u8 = 1;
pub(crate) const DELETION: u8 = 2;
pub(crate) const REFERENCE_SKIP: u8 = 3;
pub(crate) const SOFT_CLIP: u8 = 4;
pub(crate) const HARD_CLIP: u8 = 5;
pub(crate) const PADDING: u8 = 6;
pub(crate) const SEQUENCE_MATCH: u8 = 7;
pub(crate) const SEQUENCE_MISMATCH: u8 = 8;

pub(crate) fn is_match(kind: u8) -> bool {
    matches!(kind, MATCH | SEQUENCE_MATCH | SEQUENCE_MISMATCH)
}

pub(crate) fn consumes_reference(kind: u8) -> bool {
    matches!(
        kind,
        MATCH | DELETION | REFERENCE_SKIP | SEQUENCE_MATCH | SEQUENCE_MISMATCH
    )
}

pub(crate) fn consumes_query(kind: u8) -> bool {
    matches!(
        kind,
        MATCH | INSERTION | SOFT_CLIP | SEQUENCE_MATCH | SEQUENCE_MISMATCH
    )
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct CigarState {
    pub(crate) index: usize,
    pub(crate) reference_start: i64,
    pub(crate) query_start: i64,
    pub(crate) initialized: bool,
}

/// One record's CIGAR projection at a pileup position.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PileupRead {
    pub qpos: usize,
    pub cigar_index: usize,
    pub is_deletion: bool,
    pub is_reference_skip: bool,
    pub is_head: bool,
    pub is_tail: bool,
    pub indel: i64,
}

pub(crate) fn resolve(
    alignment_start: i64,
    alignment_end: i64,
    cigar: &[(u8, i64)],
    state: &mut CigarState,
    position: i64,
) -> PileupRead {
    if cigar.len() == 1 && is_match(cigar[0].0) {
        return PileupRead {
            qpos: usize::try_from(position - alignment_start).unwrap(),
            cigar_index: 0,
            is_deletion: false,
            is_reference_skip: false,
            is_head: position == alignment_start,
            is_tail: position == alignment_end - 1,
            indel: 0,
        };
    }

    if !state.initialized {
        state.reference_start = alignment_start;
        state.query_start = 0;
        state.index = cigar
            .iter()
            .position(|(kind, _)| consumes_reference(*kind))
            .unwrap();
        for &(kind, len) in &cigar[..state.index] {
            if matches!(kind, INSERTION | SOFT_CLIP) {
                state.query_start += len;
            }
        }
        state.initialized = true;
    } else {
        advance_state(cigar, state, position);
    }

    let (kind, len) = cigar[state.index];
    let mut indel = 0;
    if state.reference_start + len - 1 == position && state.index + 1 < cigar.len() {
        indel = following_indel(cigar, state.index, kind);
    }

    let (qpos, is_deletion, is_reference_skip) = if is_match(kind) {
        (
            usize::try_from(state.query_start + position - state.reference_start).unwrap(),
            false,
            false,
        )
    } else {
        (
            usize::try_from(state.query_start).unwrap(),
            true,
            kind == REFERENCE_SKIP,
        )
    };

    PileupRead {
        qpos,
        cigar_index: state.index,
        is_deletion,
        is_reference_skip,
        is_head: position == alignment_start,
        is_tail: position == alignment_end - 1,
        indel,
    }
}

fn advance_state(cigar: &[(u8, i64)], state: &mut CigarState, position: i64) {
    let (kind, len) = cigar[state.index];
    if position - state.reference_start < len {
        return;
    }

    if is_match(kind) {
        state.query_start += len;
    }
    state.reference_start += len;
    state.index += 1;

    while !consumes_reference(cigar[state.index].0) {
        let (kind, len) = cigar[state.index];
        if matches!(kind, INSERTION | SOFT_CLIP) {
            state.query_start += len;
        }
        state.index += 1;
    }
}

fn following_indel(cigar: &[(u8, i64)], index: usize, current_kind: u8) -> i64 {
    let (next_kind, next_len) = cigar[index + 1];
    if next_kind == DELETION && current_kind != DELETION {
        let mut length = next_len;
        for &(kind, len) in &cigar[index + 2..] {
            if kind != DELETION {
                break;
            }
            length += len;
        }
        -length
    } else if next_kind == INSERTION {
        insertion_length(&cigar[index + 1..])
    } else if next_kind == PADDING {
        let length = insertion_length(&cigar[index + 2..]);
        if length > 0 { length } else { 0 }
    } else {
        0
    }
}

fn insertion_length(cigar: &[(u8, i64)]) -> i64 {
    let mut length = 0;
    for &(kind, len) in cigar {
        if kind == INSERTION {
            length += len;
        } else if kind != PADDING {
            break;
        }
    }
    length
}

pub(crate) struct ReferenceCursor<'a> {
    cigar: &'a [(u8, i64)],
    index: usize,
    cigar_offset: i64,
    pub(crate) query_offset: i64,
    pub(crate) reference_offset: i64,
}

impl<'a> ReferenceCursor<'a> {
    pub(crate) fn at(cigar: &'a [(u8, i64)], target: i64) -> Option<Self> {
        if target < 0 {
            return None;
        }

        let mut remaining = target;
        let mut query_offset = 0;
        let mut reference_offset = 0;
        for (index, &(kind, len)) in cigar.iter().enumerate() {
            match kind {
                SOFT_CLIP | INSERTION => query_offset += len,
                HARD_CLIP | PADDING => {}
                MATCH | SEQUENCE_MATCH | SEQUENCE_MISMATCH => {
                    remaining -= len;
                    if remaining < 0 {
                        let cigar_offset = len + remaining;
                        return Some(Self {
                            cigar,
                            index,
                            cigar_offset,
                            query_offset: query_offset + cigar_offset,
                            reference_offset: reference_offset + cigar_offset,
                        });
                    }
                    query_offset += len;
                    reference_offset += len;
                }
                DELETION | REFERENCE_SKIP => {
                    remaining -= len;
                    if remaining < 0 {
                        remaining = 0;
                    }
                    reference_offset += len;
                }
                _ => unreachable!(),
            }
        }
        None
    }

    pub(crate) fn advance(&mut self) -> bool {
        while self.index < self.cigar.len() {
            let (kind, len) = self.cigar[self.index];
            match kind {
                MATCH | SEQUENCE_MATCH | SEQUENCE_MISMATCH => {
                    if self.cigar_offset >= len - 1 {
                        self.cigar_offset = -1;
                        self.index += 1;
                        continue;
                    }
                    self.query_offset += 1;
                    self.cigar_offset += 1;
                    self.reference_offset += 1;
                    return true;
                }
                DELETION | REFERENCE_SKIP => {
                    self.index += 1;
                    self.reference_offset += len;
                    self.cigar_offset = -1;
                }
                INSERTION | SOFT_CLIP => {
                    self.index += 1;
                    self.query_offset += len;
                    self.cigar_offset = -1;
                }
                HARD_CLIP | PADDING => {
                    self.index += 1;
                    self.cigar_offset = -1;
                }
                _ => unreachable!(),
            }
        }
        self.query_offset = -1;
        self.reference_offset = -1;
        false
    }

    pub(crate) fn previous_was_deletion(&self) -> bool {
        self.index > 0 && self.cigar[self.index - 1].0 == DELETION
    }
}
