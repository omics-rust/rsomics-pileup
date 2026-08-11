use crate::cigar::ReferenceCursor;
use crate::engine::Node;
use rsomics_bamio::raw::RawRecord;

pub(crate) fn adjust_overlap_qualities<S>(first: &mut Node<S>, second: &mut Node<S>) {
    let first_start = first.start;
    let second_start = second.start;
    let first_record = &mut first.record;
    let second_record = &mut second.record;
    let Some(mut first_cursor) = ReferenceCursor::at(&first.cigar, second_start - first_start)
    else {
        return;
    };
    let Some(mut second_cursor) = ReferenceCursor::at(&second.cigar, 0) else {
        return;
    };

    let keep_first = wang_hash(x31_hash(first_record.name())) & 1 != 0;
    let mut reference_position = second_start;

    loop {
        while first_cursor.reference_offset >= 0
            && first_cursor.reference_offset < reference_position - first_start
        {
            if !first_cursor.advance() {
                return;
            }
        }
        while second_cursor.reference_offset >= 0
            && second_cursor.reference_offset < reference_position - second_start
        {
            if !second_cursor.advance() {
                return;
            }
        }
        if first_cursor.reference_offset < 0 || second_cursor.reference_offset < 0 {
            return;
        }

        reference_position = reference_position
            .max(first_cursor.reference_offset + first_start)
            .max(second_cursor.reference_offset + second_start)
            + 1;

        if first_cursor.reference_offset + first_start
            != second_cursor.reference_offset + second_start
        {
            if first_cursor.reference_offset + first_start
                < second_cursor.reference_offset + second_start
                && second_cursor.previous_was_deletion()
            {
                loop {
                    scale_quality(first_record, first_cursor.query_offset, keep_first);
                    if !first_cursor.advance() {
                        return;
                    }
                    if first_cursor.reference_offset + first_start
                        >= second_cursor.reference_offset + second_start
                    {
                        break;
                    }
                }
            } else if first_cursor.previous_was_deletion() {
                loop {
                    scale_quality(second_record, second_cursor.query_offset, !keep_first);
                    if !second_cursor.advance() {
                        return;
                    }
                    if second_cursor.reference_offset + second_start
                        >= first_cursor.reference_offset + first_start
                    {
                        break;
                    }
                }
            } else {
                continue;
            }
        }

        let Ok(first_index) = usize::try_from(first_cursor.query_offset) else {
            return;
        };
        let Ok(second_index) = usize::try_from(second_cursor.query_offset) else {
            return;
        };
        if first_index >= first_record.sequence_len()
            || second_index >= second_record.sequence_len()
        {
            return;
        }

        let first_base = first_record.seq_nibble(first_index);
        let second_base = second_record.seq_nibble(second_index);
        let first_quality = first_record.quality_scores_mut()[first_index];
        let second_quality = second_record.quality_scores_mut()[second_index];

        if first_base == second_base {
            let quality = first_quality.saturating_add(second_quality).min(200);
            first_record.quality_scores_mut()[first_index] = if keep_first { quality } else { 0 };
            second_record.quality_scores_mut()[second_index] = if keep_first { 0 } else { quality };
        } else if first_quality > second_quality {
            first_record.quality_scores_mut()[first_index] = (f64::from(first_quality) * 0.8) as u8;
            second_record.quality_scores_mut()[second_index] = 0;
        } else if first_quality < second_quality {
            first_record.quality_scores_mut()[first_index] = 0;
            second_record.quality_scores_mut()[second_index] =
                (f64::from(second_quality) * 0.8) as u8;
        } else {
            first_record.quality_scores_mut()[first_index] = if keep_first {
                (f64::from(first_quality) * 0.8) as u8
            } else {
                0
            };
            second_record.quality_scores_mut()[second_index] = if keep_first {
                0
            } else {
                (f64::from(second_quality) * 0.8) as u8
            };
        }
    }
}

fn scale_quality(record: &mut RawRecord, query_offset: i64, keep: bool) {
    let Ok(index) = usize::try_from(query_offset) else {
        return;
    };
    let Some(&quality) = record.quality_scores_mut().get(index) else {
        return;
    };
    record.quality_scores_mut()[index] = if keep {
        (f64::from(quality) * 0.8) as u8
    } else {
        0
    };
}

fn x31_hash(bytes: &[u8]) -> u32 {
    let Some((&first, rest)) = bytes.split_first() else {
        return 0;
    };
    rest.iter().fold(u32::from(first), |hash, &byte| {
        hash.wrapping_mul(31).wrapping_add(u32::from(byte))
    })
}

fn wang_hash(mut value: u32) -> u32 {
    value = value.wrapping_add(!value.wrapping_shl(15));
    value ^= value >> 10;
    value = value.wrapping_add(value.wrapping_shl(3));
    value ^= value >> 6;
    value = value.wrapping_add(!value.wrapping_shl(11));
    value ^ (value >> 16)
}
