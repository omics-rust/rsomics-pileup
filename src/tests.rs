use rsomics_bamio::raw::RawRecord;

use crate::cigar::{CIGAR_DEL, CIGAR_INS, CIGAR_MATCH, FLAG_PAIRED};
use crate::engine::{Column, PileupEngine, PileupOpts};
use crate::run;

/// Build a minimal single-block raw BAM record on contig 0 at `pos` (0-based)
/// with the given flags, cigar ops `(op,len)` and ASCII bases (qualities all
/// 40, mate fields unset). Round-trips through `read_record` so the field
/// offsets are exercised the same way the production path constructs records.
fn make_record(pos: i32, flags: u16, cigar: &[(u8, u32)], bases: &[u8]) -> RawRecord {
    let name = b"r\0";
    let mut payload = Vec::new();
    payload.extend_from_slice(&0i32.to_le_bytes()); // refID = 0
    payload.extend_from_slice(&pos.to_le_bytes());
    payload.push(name.len() as u8); // l_read_name
    payload.push(60); // mapq
    payload.extend_from_slice(&0u16.to_le_bytes()); // bin
    payload.extend_from_slice(&(cigar.len() as u16).to_le_bytes()); // n_cigar
    payload.extend_from_slice(&flags.to_le_bytes());
    payload.extend_from_slice(&(bases.len() as u32).to_le_bytes()); // l_seq
    payload.extend_from_slice(&(-1i32).to_le_bytes()); // next_refID
    payload.extend_from_slice(&(-1i32).to_le_bytes()); // next_pos
    payload.extend_from_slice(&0i32.to_le_bytes()); // tlen
    payload.extend_from_slice(name);
    for &(op, len) in cigar {
        payload.extend_from_slice(&((len << 4) | u32::from(op)).to_le_bytes());
    }
    let nt16 = |b: u8| match b {
        b'A' => 1u8,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        _ => 15,
    };
    for pair in bases.chunks(2) {
        let hi = nt16(pair[0]);
        let lo = if pair.len() == 2 { nt16(pair[1]) } else { 0 };
        payload.push((hi << 4) | lo);
    }
    payload.extend(std::iter::repeat_n(40u8, bases.len()));

    let mut framed = Vec::new();
    framed.extend_from_slice(&(payload.len() as u32).to_le_bytes());
    framed.extend_from_slice(&payload);
    let mut rec = RawRecord::default();
    let mut cur = std::io::Cursor::new(framed);
    rsomics_bamio::raw::read_record(&mut cur, &mut rec).unwrap();
    rec
}

/// `(qpos, is_del, indel)` for each read in a column.
type ReadSummary = (usize, bool, i64);
/// `(position, reads)` for each emitted column.
type ColumnSummary = (i64, Vec<ReadSummary>);

fn collect_columns(recs: Vec<RawRecord>, opts: PileupOpts) -> Vec<ColumnSummary> {
    let mut engine = PileupEngine::new(opts);
    let mut it = recs.into_iter();
    let mut out = Vec::new();
    run::<_, ()>(
        &mut engine,
        || Ok(it.next()),
        |col: &Column| {
            let reads = col
                .reads
                .iter()
                .map(|r| (r.qpos, r.is_del, r.indel))
                .collect();
            out.push((col.pos, reads));
            Ok(())
        },
    )
    .unwrap();
    out
}

#[test]
fn single_match_read_covers_each_position() {
    let rec = make_record(4, 0, &[(CIGAR_MATCH, 5)], b"ACGTA");
    let cols = collect_columns(vec![rec], PileupOpts::default());
    let positions: Vec<i64> = cols.iter().map(|(p, _)| *p).collect();
    assert_eq!(positions, vec![4, 5, 6, 7, 8]);
    for (i, (_, reads)) in cols.iter().enumerate() {
        assert_eq!(reads.len(), 1);
        assert_eq!(reads[0], (i, false, 0));
    }
}

#[test]
fn deletion_marks_is_del_and_indel() {
    // 2M2D2M at pos 0: pos 1 (last match before del) carries indel=-2; pos
    // 2,3 are is_del; pos 4 resumes matching at query base 2.
    let rec = make_record(
        0,
        0,
        &[(CIGAR_MATCH, 2), (CIGAR_DEL, 2), (CIGAR_MATCH, 2)],
        b"ACGT",
    );
    let cols = collect_columns(vec![rec], PileupOpts::default());
    let by_pos: std::collections::HashMap<i64, (usize, bool, i64)> =
        cols.iter().map(|(p, r)| (*p, r[0])).collect();
    assert_eq!(by_pos[&1].2, -2, "base before deletion carries indel=-2");
    assert!(by_pos[&2].1, "first deleted position is_del");
    assert!(by_pos[&3].1, "second deleted position is_del");
    assert!(!by_pos[&4].1, "post-deletion match is not a deletion");
    assert_eq!(
        by_pos[&4].0, 2,
        "post-deletion qpos resumes at query base 2"
    );
}

#[test]
fn insertion_marks_indel_on_preceding_base() {
    // 2M2I2M at pos 0: pos 1 (last match before insert) carries indel=+2; the
    // 2I consumes no reference, so positions are 0,1,2,3.
    let rec = make_record(
        0,
        0,
        &[(CIGAR_MATCH, 2), (CIGAR_INS, 2), (CIGAR_MATCH, 2)],
        b"ACGTAC",
    );
    let cols = collect_columns(vec![rec], PileupOpts::default());
    let by_pos: std::collections::HashMap<i64, (usize, bool, i64)> =
        cols.iter().map(|(p, r)| (*p, r[0])).collect();
    assert_eq!(by_pos[&1].2, 2, "base before insertion carries indel=+2");
    let positions: Vec<i64> = cols.iter().map(|(p, _)| *p).collect();
    assert_eq!(positions, vec![0, 1, 2, 3]);
}

#[test]
fn orphan_filter_drops_improper_pair() {
    let rec = make_record(0, FLAG_PAIRED, &[(CIGAR_MATCH, 3)], b"ACG");
    let cols = collect_columns(vec![rec], PileupOpts::default());
    assert!(cols.is_empty(), "orphan should be filtered out");

    let rec2 = make_record(0, FLAG_PAIRED, &[(CIGAR_MATCH, 3)], b"ACG");
    let keep = PileupOpts {
        no_orphan: false,
        ..PileupOpts::default()
    };
    let cols2 = collect_columns(vec![rec2], keep);
    assert_eq!(cols2.len(), 3, "with no_orphan off the read is kept");
}
