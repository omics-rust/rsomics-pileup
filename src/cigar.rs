// SAM/BAM FLAG bits (SAMv1 §1.4).
pub(crate) const FLAG_PAIRED: u16 = 0x1;
pub(crate) const FLAG_PROPER_PAIR: u16 = 0x2;
pub(crate) const FLAG_UNMAPPED: u16 = 0x4;
pub(crate) const FLAG_MATE_UNMAPPED: u16 = 0x8;

// CIGAR op codes (BAM packed encoding, low nibble): M=0 I=1 D=2 N=3 S=4 H=5 P=6 ==7 X=8.
pub(crate) const CIGAR_MATCH: u8 = 0;
pub(crate) const CIGAR_INS: u8 = 1;
pub(crate) const CIGAR_DEL: u8 = 2;
pub(crate) const CIGAR_REF_SKIP: u8 = 3;
pub(crate) const CIGAR_SOFT_CLIP: u8 = 4;
pub(crate) const CIGAR_HARD_CLIP: u8 = 5;
pub(crate) const CIGAR_PAD: u8 = 6;
pub(crate) const CIGAR_EQUAL: u8 = 7;
pub(crate) const CIGAR_DIFF: u8 = 8;

pub(crate) fn is_match_op(op: u8) -> bool {
    matches!(op, CIGAR_MATCH | CIGAR_EQUAL | CIGAR_DIFF)
}

pub(crate) fn consumes_ref(op: u8) -> bool {
    matches!(
        op,
        CIGAR_MATCH | CIGAR_DEL | CIGAR_REF_SKIP | CIGAR_EQUAL | CIGAR_DIFF
    )
}

/// Per-read CIGAR walk state carried across emit positions (htslib `cstate_t`: `k`/`x`/`y`).
/// `k == -1` means the read has not been processed yet.
#[derive(Clone, Copy, Debug)]
pub(crate) struct CigarState {
    pub(crate) k: i64,
    pub(crate) x: i64,
    pub(crate) y: i64,
}

impl Default for CigarState {
    fn default() -> Self {
        Self { k: -1, x: 0, y: 0 }
    }
}

/// One read's resolved state at a given pileup position. At a match position
/// `seq_nibble(qpos)` / `quality_scores()[qpos]` give base/quality; at a
/// deletion `qpos` points at the last query base before the gap.
/// `indel > 0` is an insertion immediately after; `indel < 0` is a deletion of
/// `-indel` reference bases immediately after.
#[derive(Clone, Copy, Debug)]
pub struct PileupRead {
    /// Index of this read in the column's `records` slice.
    pub read_index: usize,
    pub qpos: usize,
    pub is_del: bool,
    pub is_refskip: bool,
    pub is_head: bool,
    pub is_tail: bool,
    pub indel: i64,
}

/// htslib `resolve_cigar2`: advance the read's cigar walk to `pos` and fill its
/// per-position state. `read_index` is the caller's slot in the column.
pub(crate) fn resolve_cigar2(
    beg: i64,
    end: i64,
    cigar: &[(u8, i64)],
    state: &mut CigarState,
    pos: i64,
    read_index: usize,
) -> PileupRead {
    let n_cigar = cigar.len();
    let s = state;

    if s.k == -1 {
        s.x = beg;
        s.y = 0;
        if n_cigar == 1 {
            if is_match_op(cigar[0].0) {
                s.k = 0;
            }
        } else {
            let mut k = 0;
            while k < n_cigar {
                let (op, l) = cigar[k];
                if matches!(
                    op,
                    CIGAR_MATCH | CIGAR_DEL | CIGAR_REF_SKIP | CIGAR_EQUAL | CIGAR_DIFF
                ) {
                    break;
                } else if matches!(op, CIGAR_INS | CIGAR_SOFT_CLIP) {
                    s.y += l;
                }
                k += 1;
            }
            s.k = k as i64;
        }
    } else {
        let k = s.k as usize;
        let (this_op, this_l) = cigar[k];
        if pos - s.x >= this_l {
            let (next_op, _) = cigar[k + 1];
            if matches!(
                next_op,
                CIGAR_MATCH | CIGAR_DEL | CIGAR_REF_SKIP | CIGAR_EQUAL | CIGAR_DIFF
            ) {
                if is_match_op(this_op) {
                    s.y += this_l;
                }
                s.x += this_l;
                s.k += 1;
            } else {
                if is_match_op(this_op) {
                    s.y += this_l;
                }
                s.x += this_l;
                let mut kk = k + 1;
                while kk < n_cigar {
                    let (op, l) = cigar[kk];
                    if matches!(
                        op,
                        CIGAR_MATCH | CIGAR_DEL | CIGAR_REF_SKIP | CIGAR_EQUAL | CIGAR_DIFF
                    ) {
                        break;
                    } else if matches!(op, CIGAR_INS | CIGAR_SOFT_CLIP) {
                        s.y += l;
                    }
                    kk += 1;
                }
                s.k = kk as i64;
            }
        }
    }

    let k = s.k as usize;
    let (op, l) = cigar[k];
    let mut is_del = false;
    let mut is_refskip = false;
    let mut indel: i64 = 0;
    let mut qpos: usize = 0;

    if s.x + l - 1 == pos && k + 1 < n_cigar {
        let (op2, l2) = cigar[k + 1];
        if op2 == CIGAR_DEL && op != CIGAR_DEL {
            indel = -l2;
            let mut kk = k + 2;
            while kk < n_cigar {
                let (o, ll) = cigar[kk];
                if o == CIGAR_DEL {
                    indel -= ll;
                } else {
                    break;
                }
                kk += 1;
            }
        } else if op2 == CIGAR_INS {
            indel = l2;
            let mut kk = k + 2;
            while kk < n_cigar {
                let (o, ll) = cigar[kk];
                if o == CIGAR_INS {
                    indel += ll;
                } else if o != CIGAR_PAD {
                    break;
                }
                kk += 1;
            }
        } else if op2 == CIGAR_PAD && k + 2 < n_cigar {
            let mut l3 = 0;
            let mut kk = k + 2;
            while kk < n_cigar {
                let (o, ll) = cigar[kk];
                if o == CIGAR_INS {
                    l3 += ll;
                } else if matches!(
                    o,
                    CIGAR_DEL | CIGAR_MATCH | CIGAR_REF_SKIP | CIGAR_EQUAL | CIGAR_DIFF
                ) {
                    break;
                }
                kk += 1;
            }
            if l3 > 0 {
                indel = l3;
            }
        }
    }

    if is_match_op(op) {
        qpos = (s.y + (pos - s.x)) as usize;
    } else if op == CIGAR_DEL || op == CIGAR_REF_SKIP {
        is_del = true;
        qpos = s.y as usize;
        is_refskip = op == CIGAR_REF_SKIP;
    }

    PileupRead {
        read_index,
        qpos,
        is_del,
        is_refskip,
        is_head: pos == beg,
        is_tail: pos == end - 1,
        indel,
    }
}

/// Standalone cigar walk cursor for the overlap-quality pass (htslib
/// `cigar`/`icig`/`iseq`/`iref` quartet).
pub(crate) struct IrefCursor<'a> {
    pub(crate) cigar: &'a [(u8, i64)],
    pub(crate) ck: usize,
    pub(crate) icig: i64,
    pub(crate) iseq: i64,
    pub(crate) iref: i64,
}

impl<'a> IrefCursor<'a> {
    /// htslib `cigar_iref2iseq_set`: position at the first M base at/after
    /// reference offset `target_iref`. Returns `None` if not covered.
    pub(crate) fn set(cigar: &'a [(u8, i64)], target_iref: i64) -> Option<Self> {
        let mut pos = target_iref;
        if pos < 0 {
            return None;
        }
        let mut ck = 0;
        let mut iseq = 0i64;
        let mut iref = 0i64;
        while ck < cigar.len() {
            let (op, ncig) = cigar[ck];
            match op {
                CIGAR_SOFT_CLIP => {
                    ck += 1;
                    iseq += ncig;
                }
                CIGAR_HARD_CLIP | CIGAR_PAD => {
                    ck += 1;
                }
                CIGAR_MATCH | CIGAR_EQUAL | CIGAR_DIFF => {
                    pos -= ncig;
                    if pos < 0 {
                        let icig = ncig + pos;
                        iseq += icig;
                        iref += icig;
                        return Some(Self {
                            cigar,
                            ck,
                            icig,
                            iseq,
                            iref,
                        });
                    }
                    ck += 1;
                    iseq += ncig;
                    iref += ncig;
                }
                CIGAR_INS => {
                    ck += 1;
                    iseq += ncig;
                }
                CIGAR_DEL | CIGAR_REF_SKIP => {
                    pos -= ncig;
                    if pos < 0 {
                        pos = 0;
                    }
                    ck += 1;
                    iref += ncig;
                }
                _ => return None,
            }
        }
        None
    }

    /// htslib `cigar_iref2iseq_next`: step to the next M base.
    /// Returns `false` at end of cigar (`iseq`/`iref` set to -1).
    pub(crate) fn next(&mut self) -> bool {
        while self.ck < self.cigar.len() {
            let (op, ncig) = self.cigar[self.ck];
            match op {
                CIGAR_MATCH | CIGAR_EQUAL | CIGAR_DIFF => {
                    if self.icig >= ncig - 1 {
                        self.icig = -1;
                        self.ck += 1;
                        continue;
                    }
                    self.iseq += 1;
                    self.icig += 1;
                    self.iref += 1;
                    return true;
                }
                CIGAR_DEL | CIGAR_REF_SKIP => {
                    self.ck += 1;
                    self.iref += ncig;
                    self.icig = -1;
                }
                CIGAR_INS => {
                    self.ck += 1;
                    self.iseq += ncig;
                    self.icig = -1;
                }
                CIGAR_SOFT_CLIP => {
                    self.ck += 1;
                    self.iseq += ncig;
                    self.icig = -1;
                }
                CIGAR_HARD_CLIP | CIGAR_PAD => {
                    self.ck += 1;
                    self.icig = -1;
                }
                _ => return false,
            }
        }
        self.iseq = -1;
        self.iref = -1;
        false
    }

    /// Whether the op the cursor just advanced past was a deletion (htslib peeks
    /// `cigar[-1]` for the del catch-up).
    pub(crate) fn prev_was_del(&self) -> bool {
        self.ck > 0 && self.cigar[self.ck - 1].0 == CIGAR_DEL
    }
}
