use crate::cigar::IrefCursor;
use crate::engine::Node;

/// htslib `__ac_X31_hash_string`: 32-bit string hash (`h = h*31 + c`, wrapping).
pub(crate) fn x31_hash_string(s: &[u8]) -> u32 {
    if s.is_empty() {
        return 0;
    }
    let mut h = u32::from(s[0]);
    if h != 0 {
        for &c in &s[1..] {
            h = h.wrapping_shl(5).wrapping_sub(h).wrapping_add(u32::from(c));
        }
    }
    h
}

/// htslib `__ac_Wang_hash`: 32-bit integer mixer (wrapping).
pub(crate) fn wang_hash(mut key: u32) -> u32 {
    key = key.wrapping_add(!key.wrapping_shl(15));
    key ^= key >> 10;
    key = key.wrapping_add(key.wrapping_shl(3));
    key ^= key >> 6;
    key = key.wrapping_add(!key.wrapping_shl(11));
    key ^= key >> 16;
    key
}

/// htslib `tweak_overlap_quality`: adjust qualities of overlapping bases for
/// mate reads `a` (left) and `b` (right). Matching bases give one mate the
/// summed quality (capped at 200) and zero the other; keeper chosen by name
/// hash. Mismatches zero the lower-quality base and scale the higher by 0.8.
/// Deletions in one mate catch the other up, scaling/zeroing as it goes.
pub(crate) fn tweak_overlap_quality(a: &mut Node, b: &mut Node) {
    let a_pos = a.beg;
    let b_pos = b.beg;
    let iref0 = b_pos;

    let Some(mut a_cur) = IrefCursor::set(&a.cigar, iref0 - a_pos) else {
        return;
    };
    let Some(mut b_cur) = IrefCursor::set(&b.cigar, iref0 - b_pos) else {
        return;
    };

    let hash_a = wang_hash(x31_hash_string(a.rec.name()));
    let (amul, bmul): (i32, i32) = if hash_a & 1 != 0 { (1, 0) } else { (0, 1) };

    let a_len = a.rec.sequence_len() as i64;
    let b_len = b.rec.sequence_len() as i64;
    let mut iref = iref0;

    loop {
        while a_cur.iref >= 0 && a_cur.iref < iref - a_pos {
            if !a_cur.next() {
                return;
            }
        }
        if a_cur.iref < 0 {
            return;
        }
        while b_cur.iref >= 0 && b_cur.iref < iref - b_pos {
            if !b_cur.next() {
                return;
            }
        }
        if b_cur.iref < 0 {
            return;
        }

        if iref < a_cur.iref + a_pos {
            iref = a_cur.iref + a_pos;
        }
        if iref < b_cur.iref + b_pos {
            iref = b_cur.iref + b_pos;
        }
        iref += 1;

        // Deletion catch-up (htslib): when mates land on different reference
        // positions because one had a deletion, walk the lagging mate forward,
        // scaling/zeroing as for a mismatch, until they realign.
        if a_cur.iref + a_pos != b_cur.iref + b_pos {
            if a_cur.iref + a_pos < b_cur.iref + b_pos && b_cur.prev_was_del() {
                loop {
                    let q = a.rec.quality_scores_mut()[a_cur.iseq as usize];
                    a.rec.quality_scores_mut()[a_cur.iseq as usize] =
                        if amul != 0 { (q as f64 * 0.8) as u8 } else { 0 };
                    if !a_cur.next() {
                        return;
                    }
                    if a_cur.iref + a_pos >= b_cur.iref + b_pos {
                        break;
                    }
                }
            } else if a_cur.prev_was_del() {
                loop {
                    let q = b.rec.quality_scores_mut()[b_cur.iseq as usize];
                    b.rec.quality_scores_mut()[b_cur.iseq as usize] =
                        if bmul != 0 { (q as f64 * 0.8) as u8 } else { 0 };
                    if !b_cur.next() {
                        return;
                    }
                    if b_cur.iref + b_pos >= a_cur.iref + a_pos {
                        break;
                    }
                }
            } else {
                continue;
            }
        }

        if a_cur.iseq > a_len || b_cur.iseq > b_len {
            return;
        }

        let a_base = a.rec.seq_nibble(a_cur.iseq as usize);
        let b_base = b.rec.seq_nibble(b_cur.iseq as usize);
        let a_q = i32::from(a.rec.quality_scores_mut()[a_cur.iseq as usize]);
        let b_q = i32::from(b.rec.quality_scores_mut()[b_cur.iseq as usize]);

        if a_base == b_base {
            let qual = (a_q + b_q).min(200);
            a.rec.quality_scores_mut()[a_cur.iseq as usize] = (amul * qual) as u8;
            b.rec.quality_scores_mut()[b_cur.iseq as usize] = (bmul * qual) as u8;
        } else if a_q > b_q {
            a.rec.quality_scores_mut()[a_cur.iseq as usize] = (0.8 * a_q as f64) as u8;
            b.rec.quality_scores_mut()[b_cur.iseq as usize] = 0;
        } else if a_q < b_q {
            b.rec.quality_scores_mut()[b_cur.iseq as usize] = (0.8 * b_q as f64) as u8;
            a.rec.quality_scores_mut()[a_cur.iseq as usize] = 0;
        } else {
            a.rec.quality_scores_mut()[a_cur.iseq as usize] =
                (amul as f64 * 0.8 * a_q as f64) as u8;
            b.rec.quality_scores_mut()[b_cur.iseq as usize] =
                (bmul as f64 * 0.8 * b_q as f64) as u8;
        }
    }
}
