use std::collections::HashMap;

use rsomics_bamio::raw::RawRecord;

use crate::cigar::PileupRead;
use crate::cigar::{
    CigarState, FLAG_MATE_UNMAPPED, FLAG_PAIRED, FLAG_PROPER_PAIR, FLAG_UNMAPPED, consumes_ref,
    resolve_cigar2,
};
use crate::overlap::tweak_overlap_quality;

/// A buffered read in the engine's active set.
pub(crate) struct Node {
    pub(crate) rec: RawRecord,
    pub(crate) tid: i32,
    /// 0-based alignment start (htslib `lbnode_t::beg`).
    pub(crate) beg: i64,
    /// Exclusive reference end (htslib `lbnode_t::end`, `bam_endpos`).
    pub(crate) end: i64,
    /// Decoded CIGAR `(op, len)` cached once at feed time.
    pub(crate) cigar: Vec<(u8, i64)>,
    pub(crate) state: CigarState,
}

/// `bam_endpos`: 0-based exclusive reference end = pos + reference span, with a
/// 1-bp floor for an empty/clip-only CIGAR (htslib).
fn end_pos(beg: i64, cigar: &[(u8, i64)]) -> i64 {
    let span: i64 = cigar
        .iter()
        .filter(|(op, _)| consumes_ref(*op))
        .map(|(_, len)| len)
        .sum();
    beg + if span > 0 { span } else { 1 }
}

/// Engine options — the overlap toggle and flag filters. Base-quality and mapq
/// thresholds are applied by the consumer (they affect the encoded column, not
/// which positions exist), exactly as in `bam_plcmd.c` where `min_baseQ` gates
/// per-base inside the output loop.
#[derive(Clone, Debug)]
pub struct PileupOpts {
    /// Remove overlapping-mate base qualities (htslib `MPLP_SMART_OVERLAPS`,
    /// `samtools mpileup` default ON).
    pub smart_overlaps: bool,
    /// Skip PAIRED reads that are not PROPER_PAIR (htslib `MPLP_NO_ORPHAN`,
    /// `samtools mpileup` default ON).
    pub no_orphan: bool,
    /// Minimum MAPQ; reads below are skipped (htslib `min_mq`, default 0).
    pub min_mapq: u8,
    /// FLAG bits any of which exclude a read (htslib `rflag_filter`, default
    /// `UNMAP|SECONDARY|QCFAIL|DUP` = 0x704).
    pub rflag_filter: u16,
    /// FLAG bits all-absent → exclude (htslib `rflag_require`, default 0 = off).
    pub rflag_require: u16,
}

impl Default for PileupOpts {
    fn default() -> Self {
        Self {
            smart_overlaps: true,
            no_orphan: true,
            min_mapq: 0,
            rflag_filter: 0x704,
            rflag_require: 0,
        }
    }
}

/// A pileup column: every read overlapping reference position `pos` on `tid`,
/// with its resolved per-read state. `records[i]` is the record for
/// `reads[i].read_index` (i.e. `read_index == i`); records borrow the engine's
/// buffer, so no per-position copy is made (qualities already reflect any
/// overlap tweak). The two slices are index-aligned.
pub struct Column<'a> {
    pub tid: i32,
    pub pos: i64,
    pub records: Vec<&'a RawRecord>,
    pub reads: Vec<PileupRead>,
}

/// Streaming pileup over a coordinate-sorted record source.
///
/// `feed` pushes one record (applying read-level filters and overlap
/// bookkeeping); `next_column` drains ready columns. The canonical driver is
/// [`run`]: feed until the buffer's furthest start passes the emit cursor, drain
/// ready columns, repeat; at end of input `finish` then drain the tail.
pub struct PileupEngine {
    opts: PileupOpts,
    pub(crate) nodes: Vec<Node>,
    seeded: bool,
    /// Emit cursor (htslib `iter->tid` / `iter->pos`).
    tid: i32,
    pos: i64,
    /// Furthest (tid, pos) start of any fed read (htslib `max_tid`/`max_pos`).
    max_tid: i32,
    max_pos: i64,
    is_eof: bool,
    /// name → index in `nodes` of the still-awaited first mate of a pair.
    overlaps: HashMap<Vec<u8>, usize>,
    /// `nodes` indices of reads in the most recently produced column, aligned
    /// with the emitted `reads` so `record(i)` is O(1).
    column_idx: Vec<usize>,
}

impl PileupEngine {
    pub fn new(opts: PileupOpts) -> Self {
        Self {
            opts,
            nodes: Vec::new(),
            seeded: false,
            tid: 0,
            pos: 0,
            max_tid: 0,
            max_pos: 0,
            is_eof: false,
            overlaps: HashMap::new(),
            column_idx: Vec::new(),
        }
    }

    fn passes_filters(&self, rec: &RawRecord) -> bool {
        let flag = rec.flags();
        // bam_plp_push skips tid<0 / FUNMAP; mplp_func then applies flag
        // filters, mapq and orphan rule (bam_plcmd.c:413-458) in this order.
        if rec.reference_sequence_id() < 0 || flag & FLAG_UNMAPPED != 0 {
            return false;
        }
        if self.opts.rflag_require != 0 && flag & self.opts.rflag_require == 0 {
            return false;
        }
        if self.opts.rflag_filter != 0 && flag & self.opts.rflag_filter != 0 {
            return false;
        }
        if rec.mapping_quality() < self.opts.min_mapq {
            return false;
        }
        if self.opts.no_orphan && flag & FLAG_PAIRED != 0 && flag & FLAG_PROPER_PAIR == 0 {
            return false;
        }
        true
    }

    /// Push one record into the active set (htslib `bam_plp_push`). Filtered-out
    /// records still drop their overlap bookkeeping, matching htslib's
    /// `overlap_remove` on skip.
    pub fn feed(&mut self, rec: RawRecord) {
        if !self.passes_filters(&rec) {
            if self.opts.smart_overlaps {
                self.overlaps.remove(rec.name());
            }
            return;
        }
        let tid = rec.reference_sequence_id();
        let beg = i64::from(rec.alignment_start());
        let cigar: Vec<(u8, i64)> = rec.cigar_ops().map(|(o, l)| (o, i64::from(l))).collect();
        let end = end_pos(beg, &cigar);

        let idx = self.nodes.len();
        self.nodes.push(Node {
            rec,
            tid,
            beg,
            end,
            cigar,
            state: CigarState::default(),
        });

        self.max_tid = tid;
        self.max_pos = beg;
        if !self.seeded {
            self.tid = tid;
            self.pos = beg;
            self.seeded = true;
        }

        if self.opts.smart_overlaps {
            self.overlap_push(idx);
        }
    }

    /// htslib `overlap_push`: when the second mate of a proper pair arrives,
    /// tweak the first mate's overlapping-base qualities.
    fn overlap_push(&mut self, idx: usize) {
        let node = &self.nodes[idx];
        let flag = node.rec.flags();
        if flag & FLAG_MATE_UNMAPPED != 0 || flag & FLAG_PROPER_PAIR == 0 {
            return;
        }
        let mtid = node.rec.mate_reference_sequence_id();
        let isize = i64::from(node.rec.template_length());
        let l_qseq = node.rec.sequence_len() as i64;
        let mpos = i64::from(node.rec.mate_alignment_start());
        if (mtid >= 0 && node.tid != mtid) || (isize.abs() >= 2 * l_qseq && mpos >= node.end) {
            return;
        }
        let name = node.rec.name().to_vec();
        match self.overlaps.get(&name).copied() {
            None => {
                let beg = node.beg;
                if mpos >= beg || (flag & FLAG_PAIRED != 0 && mpos == -1) {
                    self.overlaps.insert(name, idx);
                }
            }
            Some(first_idx) => {
                self.overlaps.remove(&name);
                self.tweak_overlap(first_idx, idx);
            }
        }
    }

    /// Apply [`tweak_overlap_quality`] to the two mate nodes. Splits the slice so
    /// both can be borrowed mutably at once.
    fn tweak_overlap(&mut self, a_idx: usize, b_idx: usize) {
        let (lo, hi) = (a_idx.min(b_idx), a_idx.max(b_idx));
        let (left, right) = self.nodes.split_at_mut(hi);
        let (a, b) = if a_idx < b_idx {
            (&mut left[lo], &mut right[0])
        } else {
            (&mut right[0], &mut left[lo])
        };
        tweak_overlap_quality(a, b);
    }

    /// Signal that no more records will be fed (htslib `bam_plp_push(NULL)`).
    pub fn finish(&mut self) {
        self.is_eof = true;
    }

    /// Resolve the next ready column into `reads` (cleared first) and return its
    /// `(tid, pos)`, or `None` when the buffer cannot yet advance (more input
    /// needed) or is exhausted at EOF. Mirrors htslib `bam_plp64_next`: prune
    /// ended reads, collect those covering the cursor, resolve each one's cigar,
    /// advance the cursor.
    fn step(&mut self, reads: &mut Vec<PileupRead>) -> Option<(i32, i64)> {
        loop {
            if self.is_eof && self.nodes.is_empty() {
                return None;
            }
            let can_emit = self.is_eof
                || self.max_tid > self.tid
                || (self.max_tid == self.tid && self.max_pos > self.pos);
            if !can_emit {
                return None;
            }

            let cur_tid = self.tid;
            let cur_pos = self.pos;
            let pruned_any = self
                .nodes
                .iter()
                .any(|node| node.tid < cur_tid || (node.tid == cur_tid && node.end <= cur_pos));
            if pruned_any {
                self.prune(cur_tid, cur_pos);
            }

            reads.clear();
            self.column_idx.clear();
            // Cursor's covering reads are resolved in buffer order; `nodes` indices
            // recorded in `column_idx` so `record(i)` is O(1) and `advance_cursor`
            // (which never reorders nodes) keeps them valid.
            let mut covering = 0usize;
            for (slot, node) in self.nodes.iter_mut().enumerate() {
                if node.tid == cur_tid && node.beg <= cur_pos {
                    let resolved = resolve_cigar2(
                        node.beg,
                        node.end,
                        &node.cigar,
                        &mut node.state,
                        cur_pos,
                        covering,
                    );
                    reads.push(resolved);
                    self.column_idx.push(slot);
                    covering += 1;
                }
            }

            let have_reads = !reads.is_empty();
            self.advance_cursor();

            if have_reads {
                return Some((cur_tid, cur_pos));
            }
            if self.is_eof && self.nodes.is_empty() {
                return None;
            }
        }
    }

    /// Borrow the record of the `i`-th read in the most recently stepped column.
    fn record(&self, i: usize) -> &RawRecord {
        &self.nodes[self.column_idx[i]].rec
    }

    /// Drop reads ending at or before `(tid, pos)`, keeping `overlaps` indices
    /// consistent with the compacted arena.
    fn prune(&mut self, tid: i32, pos: i64) {
        let mut new_index: Vec<Option<usize>> = Vec::with_capacity(self.nodes.len());
        let mut write = 0;
        for node in &self.nodes {
            let ended = node.tid < tid || (node.tid == tid && node.end <= pos);
            new_index.push((!ended).then(|| {
                let ni = write;
                write += 1;
                ni
            }));
        }
        // Compact kept nodes to the front in their original order.
        let mut keep_iter = new_index.iter();
        self.nodes.retain(|_| keep_iter.next().unwrap().is_some());

        if self.opts.smart_overlaps && !self.overlaps.is_empty() {
            self.overlaps
                .retain(|_, idx| match new_index.get(*idx).copied().flatten() {
                    Some(ni) => {
                        *idx = ni;
                        true
                    }
                    None => false,
                });
        }
    }

    /// Recompute the head (lowest-coordinate live read) and step the emit cursor
    /// (htslib `bam_plp64_next` tail).
    fn advance_cursor(&mut self) {
        let head = self
            .nodes
            .iter()
            .min_by(|a, b| (a.tid, a.beg).cmp(&(b.tid, b.beg)));
        match head {
            Some(h) => {
                if self.tid < h.tid {
                    self.tid = h.tid;
                    self.pos = h.beg;
                } else if self.pos < h.beg {
                    self.pos = h.beg;
                } else {
                    self.pos += 1;
                }
            }
            None => self.pos += 1,
        }
    }

    /// Drain every column whose position is now safe to emit, calling `emit` for
    /// each. Reuses an internal `reads` buffer across columns. A column borrows
    /// the engine's record buffer for the duration of the `emit` call.
    pub(crate) fn drain<F, E>(&mut self, reads: &mut Vec<PileupRead>, emit: &mut F) -> Result<(), E>
    where
        F: FnMut(&Column) -> Result<(), E>,
    {
        while let Some((tid, pos)) = self.step(reads) {
            let records: Vec<&RawRecord> = (0..reads.len()).map(|i| self.record(i)).collect();
            let col = Column {
                tid,
                pos,
                records,
                reads: std::mem::take(reads),
            };
            emit(&col)?;
            *reads = col.reads;
        }
        Ok(())
    }
}

/// Drive the engine over a record source to completion, calling `emit` for each
/// pileup column in coordinate order. `next_record` returns `Ok(None)` at end of
/// input. The canonical consumer loop; mpileup and consensus differ only in
/// `emit`.
pub fn run<F, E>(
    engine: &mut PileupEngine,
    mut next_record: impl FnMut() -> Result<Option<RawRecord>, E>,
    mut emit: F,
) -> Result<(), E>
where
    F: FnMut(&Column) -> Result<(), E>,
{
    let mut reads: Vec<PileupRead> = Vec::new();
    while let Some(rec) = next_record()? {
        engine.feed(rec);
        engine.drain(&mut reads, &mut emit)?;
    }
    engine.finish();
    engine.drain(&mut reads, &mut emit)?;
    Ok(())
}
