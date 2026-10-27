use rsomics_bamio::raw::{FLAG_DUPLICATE, RawRecord};

use crate::cigar::{DELETION, HARD_CLIP, INSERTION, MATCH, PADDING, REFERENCE_SKIP, SOFT_CLIP};
use crate::{BaqOptions, FlagFilter, PileupEngine, PileupError, PileupOptions, RecordFilter};

const PROPER_PAIR: u16 = 0x3;

struct RecordSpec<'a> {
    name: &'a [u8],
    reference_id: i32,
    position: i32,
    flags: u16,
    cigar: &'a [(u8, u32)],
    bases: &'a [u8],
    qualities: &'a [u8],
    mate_reference_id: i32,
    mate_position: i32,
    template_length: i32,
}

fn record(spec: RecordSpec<'_>) -> RawRecord {
    let mut payload = Vec::new();
    payload.extend_from_slice(&spec.reference_id.to_le_bytes());
    payload.extend_from_slice(&spec.position.to_le_bytes());
    payload.push(u8::try_from(spec.name.len() + 1).unwrap());
    payload.push(60);
    payload.extend_from_slice(&0u16.to_le_bytes());
    payload.extend_from_slice(&(spec.cigar.len() as u16).to_le_bytes());
    payload.extend_from_slice(&spec.flags.to_le_bytes());
    payload.extend_from_slice(&(spec.bases.len() as u32).to_le_bytes());
    payload.extend_from_slice(&spec.mate_reference_id.to_le_bytes());
    payload.extend_from_slice(&spec.mate_position.to_le_bytes());
    payload.extend_from_slice(&spec.template_length.to_le_bytes());
    payload.extend_from_slice(spec.name);
    payload.push(0);
    for &(kind, len) in spec.cigar {
        payload.extend_from_slice(&((len << 4) | u32::from(kind)).to_le_bytes());
    }
    for pair in spec.bases.chunks(2) {
        let high = base_code(pair[0]);
        let low = pair.get(1).copied().map_or(0, base_code);
        payload.push(high << 4 | low);
    }
    payload.extend_from_slice(spec.qualities);
    RawRecord::try_from(payload).unwrap()
}

fn simple(position: i32, cigar: &[(u8, u32)], bases: &[u8]) -> RawRecord {
    raw_record(position, cigar, bases, &vec![40; bases.len()])
}

pub(crate) fn raw_record(
    position: i32,
    cigar: &[(u8, u32)],
    bases: &[u8],
    qualities: &[u8],
) -> RawRecord {
    record(RecordSpec {
        name: b"read",
        reference_id: 0,
        position,
        flags: 0,
        cigar,
        bases,
        qualities,
        mate_reference_id: -1,
        mate_position: -1,
        template_length: 0,
    })
}

fn base_code(base: u8) -> u8 {
    match base {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        _ => 15,
    }
}

type Projection = (usize, bool, bool, i64);
type ColumnSummary = (i64, Vec<Projection>);

fn collect(
    records: impl IntoIterator<Item = RawRecord>,
    options: PileupOptions,
) -> Result<Vec<ColumnSummary>, PileupError> {
    let mut engine = PileupEngine::new([100], options);
    let mut columns = Vec::new();
    for record in records {
        engine.push(record)?;
        engine
            .drain(|column| {
                columns.push((
                    column.position(),
                    column
                        .entries()
                        .map(|entry| {
                            let projection = entry.projection();
                            (
                                projection.qpos,
                                projection.is_deletion,
                                projection.is_reference_skip,
                                projection.indel,
                            )
                        })
                        .collect(),
                ));
                Ok::<_, ()>(())
            })
            .unwrap();
    }
    engine.finish()?;
    engine
        .drain(|column| {
            columns.push((
                column.position(),
                column
                    .entries()
                    .map(|entry| {
                        let projection = entry.projection();
                        (
                            projection.qpos,
                            projection.is_deletion,
                            projection.is_reference_skip,
                            projection.indel,
                        )
                    })
                    .collect(),
            ));
            Ok::<_, ()>(())
        })
        .unwrap();
    Ok(columns)
}

#[test]
fn match_read_covers_its_reference_span() {
    let columns = collect(
        [simple(4, &[(MATCH, 5)], b"ACGTA")],
        PileupOptions::default(),
    )
    .unwrap();
    assert_eq!(
        columns
            .iter()
            .map(|(position, _)| *position)
            .collect::<Vec<_>>(),
        [4, 5, 6, 7, 8]
    );
    for (qpos, (_, entries)) in columns.iter().enumerate() {
        assert_eq!(entries, &[(qpos, false, false, 0)]);
    }
}

#[test]
fn insertions_deletions_skips_and_padding_are_projected() {
    let records = [
        simple(0, &[(MATCH, 2), (DELETION, 2), (MATCH, 2)], b"ACGT"),
        simple(
            10,
            &[(MATCH, 2), (PADDING, 1), (INSERTION, 2), (MATCH, 2)],
            b"ACGTAC",
        ),
        simple(20, &[(MATCH, 1), (REFERENCE_SKIP, 2), (MATCH, 1)], b"AC"),
    ];
    let columns = collect(records, PileupOptions::default()).unwrap();

    assert_eq!(columns.iter().find(|(p, _)| *p == 1).unwrap().1[0].3, -2);
    assert!(columns.iter().find(|(p, _)| *p == 2).unwrap().1[0].1);
    assert_eq!(columns.iter().find(|(p, _)| *p == 11).unwrap().1[0].3, 2);
    assert!(columns.iter().find(|(p, _)| *p == 21).unwrap().1[0].2);
    assert!(columns.iter().find(|(p, _)| *p == 22).unwrap().1[0].2);
}

#[test]
fn zero_reference_span_emits_no_column() {
    let columns = collect(
        [simple(4, &[(SOFT_CLIP, 3), (HARD_CLIP, 2)], b"ACG")],
        PileupOptions::default(),
    )
    .unwrap();
    assert!(columns.is_empty());
}

#[test]
fn full_baq_prepares_each_record_once_before_column_access() {
    let reference = b"CGTCTACTACG";
    let record = raw_record(0, &[(MATCH, 11)], b"CGTCTCCTACG", &[40; 11]);
    let mut engine = PileupEngine::new([reference.len() as u64], PileupOptions::default());
    engine.push(record).unwrap();
    engine.finish().unwrap();
    let mut fetches = 0;
    let mut qualities = Vec::new();

    engine
        .drain_with(|context| {
            context.apply_full_baq(
                500,
                BaqOptions {
                    adjust_qualities: true,
                    extended: true,
                    redo: false,
                },
                |_, range, buffer| {
                    fetches += 1;
                    buffer.extend_from_slice(&reference[range]);
                    Ok::<_, PileupError>(())
                },
            )?;
            let column = context.column();
            let entry = column.entries().next().unwrap();
            qualities.push(entry.record().quality_scores()[entry.projection().qpos]);
            Ok::<_, PileupError>(())
        })
        .unwrap();

    assert_eq!(fetches, 1);
    assert_eq!(qualities, [36, 40, 40, 40, 40, 40, 40, 40, 40, 40, 36]);
}

#[test]
fn prepared_column_remains_pending_after_callback_error() {
    let reference = b"CGTCTACTACG";
    let record = raw_record(0, &[(MATCH, 11)], b"CGTCTCCTACG", &[40; 11]);
    let mut engine = PileupEngine::new([reference.len() as u64], PileupOptions::default());
    engine.push(record).unwrap();
    engine.finish().unwrap();
    let mut fetches = 0;
    let options = BaqOptions {
        adjust_qualities: true,
        extended: true,
        redo: false,
    };

    let error = engine
        .drain_with(|context| {
            context.apply_full_baq(500, options, |_, range, buffer| {
                fetches += 1;
                buffer.extend_from_slice(&reference[range]);
                Ok::<_, PileupError>(())
            })?;
            Err(PileupError::Finished)
        })
        .unwrap_err();
    assert_eq!(error, PileupError::Finished);

    let mut positions = Vec::new();
    engine
        .drain_with(|context| {
            context.apply_full_baq(500, options, |_, range, buffer| {
                fetches += 1;
                buffer.extend_from_slice(&reference[range]);
                Ok::<_, PileupError>(())
            })?;
            positions.push(context.column().position());
            Ok::<_, PileupError>(())
        })
        .unwrap();

    assert_eq!(fetches, 1);
    assert_eq!(positions, (0..11).collect::<Vec<_>>());
}

#[test]
fn partial_baq_waits_for_an_indel_trigger() {
    let reference = b"CGTCTACTACG";
    let record = raw_record(0, &[(MATCH, 11)], b"CGTCTCCTACG", &[40; 11]);
    let mut engine = PileupEngine::new([reference.len() as u64], PileupOptions::default());
    engine.push(record).unwrap();
    engine.finish().unwrap();
    let mut fetches = 0;

    engine
        .drain_with(|context| {
            context.apply_partial_baq(500, BaqOptions::default(), |_, range, buffer| {
                fetches += 1;
                buffer.extend_from_slice(&reference[range]);
                Ok::<_, PileupError>(())
            })
        })
        .unwrap();

    assert_eq!(fetches, 0);
}

#[test]
fn partial_baq_skips_a_lone_indel_read() {
    let reference = b"CGTCTACTACG";
    let record = raw_record(
        0,
        &[(MATCH, 5), (INSERTION, 1), (MATCH, 6)],
        b"CGTCTCACTACG",
        &[40; 12],
    );
    let mut engine = PileupEngine::new([reference.len() as u64], PileupOptions::default());
    engine.push(record).unwrap();
    engine.finish().unwrap();
    let mut fetches = 0;

    engine
        .drain_with(|context| {
            context.apply_partial_baq(500, BaqOptions::default(), |_, range, buffer| {
                fetches += 1;
                buffer.extend_from_slice(&reference[range]);
                Ok::<_, PileupError>(())
            })
        })
        .unwrap();

    assert_eq!(fetches, 0);
}

#[test]
fn partial_baq_realigns_supported_indel_evidence_once() {
    let reference = b"CGTCTACTACG";
    let make_record = || {
        raw_record(
            0,
            &[(MATCH, 5), (INSERTION, 1), (MATCH, 6)],
            b"CGTCTCACTACG",
            &[40; 12],
        )
    };
    let mut engine = PileupEngine::new([reference.len() as u64], PileupOptions::default());
    engine.push(make_record()).unwrap();
    engine.push(make_record()).unwrap();
    engine.finish().unwrap();
    let mut fetches = 0;

    engine
        .drain_with(|context| {
            context.apply_partial_baq(500, BaqOptions::default(), |_, range, buffer| {
                fetches += 1;
                buffer.extend_from_slice(&reference[range]);
                Ok::<_, PileupError>(())
            })
        })
        .unwrap();

    assert_eq!(fetches, 2);
}

#[test]
fn every_mapped_record_is_checked_for_coordinate_order() {
    let options = PileupOptions {
        filter: RecordFilter {
            flags: FlagFilter {
                skip_any_set: FLAG_DUPLICATE,
                ..FlagFilter::default()
            },
            ..RecordFilter::default()
        },
        ..PileupOptions::default()
    };
    let mut engine = PileupEngine::new([100], options);
    engine.push(simple(10, &[(MATCH, 1)], b"A")).unwrap();
    let mut filtered = simple(5, &[(MATCH, 1)], b"A");
    filtered.set_flag_bits(FLAG_DUPLICATE);
    assert!(matches!(
        engine.push(filtered),
        Err(PileupError::Unsorted {
            previous_pos: 10,
            current_pos: 5,
            ..
        })
    ));
    assert_eq!(engine.finish(), Err(PileupError::Failed));
}

#[test]
fn reference_order_is_checked() {
    let mut engine = PileupEngine::new([100, 100], PileupOptions::default());
    let mut later = simple(1, &[(MATCH, 1)], b"A");
    later.set_reference_sequence_id(1);
    engine.push(later).unwrap();
    assert!(matches!(
        engine.push(simple(2, &[(MATCH, 1)], b"A")),
        Err(PileupError::Unsorted {
            previous_tid: 1,
            current_tid: 0,
            ..
        })
    ));
}

#[test]
fn malformed_projection_fails_before_emission() {
    let cases = [
        simple(0, &[(MATCH, 2)], b"A"),
        simple(0, &[(MATCH, 0)], b""),
        simple(99, &[(MATCH, 2)], b"AA"),
        simple(0, &[(9, 1)], b""),
    ];
    for record in cases {
        let mut engine = PileupEngine::new([100], PileupOptions::default());
        assert!(matches!(
            engine.push(record),
            Err(PileupError::InvalidRecord { .. })
        ));
    }
}

#[test]
fn mapped_records_require_valid_header_coordinates() {
    let mut missing_reference = simple(0, &[(MATCH, 1)], b"A");
    missing_reference.set_reference_sequence_id(1);
    let mut missing_position = simple(0, &[(MATCH, 1)], b"A");
    missing_position.set_alignment_start(-1);

    for record in [missing_reference, missing_position] {
        let mut engine = PileupEngine::new([100], PileupOptions::default());
        assert!(matches!(
            engine.push(record),
            Err(PileupError::InvalidRecord { .. })
        ));
    }
}

#[test]
fn flag_filters_have_distinct_any_and_all_semantics() {
    let flags = 0x3;
    let filters = [
        (
            FlagFilter {
                skip_all_set: 0x3,
                ..FlagFilter::default()
            },
            true,
        ),
        (
            FlagFilter {
                skip_all_set: 0x5,
                ..FlagFilter::default()
            },
            false,
        ),
        (
            FlagFilter {
                skip_any_set: 0x4,
                ..FlagFilter::default()
            },
            false,
        ),
        (
            FlagFilter {
                skip_all_unset: 0x4,
                ..FlagFilter::default()
            },
            true,
        ),
        (
            FlagFilter {
                skip_any_unset: 0x3,
                ..FlagFilter::default()
            },
            false,
        ),
        (
            FlagFilter {
                skip_any_unset: 0x7,
                ..FlagFilter::default()
            },
            true,
        ),
    ];

    for (filter, rejected) in filters {
        let record = record(RecordSpec {
            name: b"filter",
            reference_id: 0,
            position: 0,
            flags,
            cigar: &[(MATCH, 1)],
            bases: b"A",
            qualities: &[40],
            mate_reference_id: -1,
            mate_position: -1,
            template_length: 0,
        });
        let columns = collect(
            [record],
            PileupOptions {
                filter: RecordFilter {
                    flags: filter,
                    include_anomalous_pairs: true,
                    minimum_mapping_quality: 0,
                },
                adjust_overlaps: false,
                maximum_depth_per_source: None,
            },
        )
        .unwrap();
        assert_eq!(columns.is_empty(), rejected);
    }
}

#[test]
fn overlapping_mates_keep_one_combined_quality() {
    let first = record(RecordSpec {
        name: b"pair",
        reference_id: 0,
        position: 0,
        flags: PROPER_PAIR,
        cigar: &[(MATCH, 5)],
        bases: b"AAAAA",
        qualities: &[40; 5],
        mate_reference_id: 0,
        mate_position: 2,
        template_length: 7,
    });
    let second = record(RecordSpec {
        name: b"pair",
        reference_id: 0,
        position: 2,
        flags: PROPER_PAIR,
        cigar: &[(MATCH, 5)],
        bases: b"AAAAA",
        qualities: &[40; 5],
        mate_reference_id: 0,
        mate_position: 0,
        template_length: -7,
    });
    let mut engine = PileupEngine::new(
        [100],
        PileupOptions {
            adjust_overlaps: true,
            ..PileupOptions::default()
        },
    );
    engine.push(first).unwrap();
    engine.push(second).unwrap();
    engine.finish().unwrap();

    let mut overlap_qualities = Vec::new();
    engine
        .drain(|column| {
            if (2..=4).contains(&column.position()) {
                overlap_qualities.push(
                    column
                        .entries()
                        .map(|entry| entry.record().quality_scores()[entry.projection().qpos])
                        .collect::<Vec<_>>(),
                );
            }
            Ok::<_, ()>(())
        })
        .unwrap();
    assert_eq!(overlap_qualities.len(), 3);
    for qualities in overlap_qualities {
        assert_eq!(
            qualities.iter().filter(|&&quality| quality == 80).count(),
            1
        );
        assert_eq!(qualities.iter().filter(|&&quality| quality == 0).count(), 1);
    }
}

#[test]
fn filtered_same_name_alignment_preserves_pending_mate_overlap() {
    for filtered_flags in [97, 0x4] {
        let mut engine = PileupEngine::new(
            [100],
            PileupOptions {
                filter: RecordFilter {
                    include_anomalous_pairs: false,
                    ..RecordFilter::default()
                },
                adjust_overlaps: true,
                ..PileupOptions::default()
            },
        );
        let mut overlap_qualities = Vec::new();
        let mut emit = |column: &crate::Column<'_>| {
            if (10..36).contains(&column.position()) {
                overlap_qualities.push(
                    column
                        .entries()
                        .map(|entry| entry.record().quality_scores()[entry.projection().qpos])
                        .filter(|&quality| quality >= 13)
                        .collect::<Vec<_>>(),
                );
            }
            Ok::<_, ()>(())
        };
        for (position, flags, mate_position, template_length) in [
            (0, 99, 10, 46),
            (5, filtered_flags, 10, 41),
            (10, 147, 0, -46),
        ] {
            engine
                .push(record(RecordSpec {
                    name: b"pair",
                    reference_id: 0,
                    position,
                    flags,
                    cigar: &[(MATCH, 36)],
                    bases: &[b'A'; 36],
                    qualities: &[8; 36],
                    mate_reference_id: 0,
                    mate_position,
                    template_length,
                }))
                .unwrap();
            engine.drain(&mut emit).unwrap();
        }
        engine.finish().unwrap();
        engine.drain(emit).unwrap();

        assert_eq!(overlap_qualities, vec![vec![16]; 26]);
    }
}

#[test]
fn expired_same_name_alignment_expires_the_pending_overlap() {
    let mut engine = PileupEngine::new(
        [100],
        PileupOptions {
            adjust_overlaps: true,
            ..PileupOptions::default()
        },
    );
    let mut depth = None;
    let mut emit = |column: &crate::Column<'_>| {
        if column.position() == 50 {
            depth = Some(
                column
                    .entries()
                    .filter(|entry| entry.record().quality_scores()[entry.projection().qpos] >= 13)
                    .count(),
            );
        }
        Ok::<_, ()>(())
    };
    for (position, flags, mate_position) in [
        (0, 147, 5),
        (5, 99, 0),
        (20, 147, 25),
        (25, 99, 20),
        (40, 147, 45),
        (45, 99, 40),
    ] {
        engine
            .push(record(RecordSpec {
                name: b"repeated",
                reference_id: 0,
                position,
                flags,
                cigar: &[(MATCH, 36)],
                bases: &[b'A'; 36],
                qualities: &[40; 36],
                mate_reference_id: 0,
                mate_position,
                template_length: 0,
            }))
            .unwrap();
        engine.drain(&mut emit).unwrap();
    }
    engine.finish().unwrap();
    engine.drain(emit).unwrap();
    assert_eq!(depth, Some(3));
}

#[test]
fn filtered_alignment_does_not_advance_pending_mate_expiry() {
    let mut engine = PileupEngine::new(
        [100],
        PileupOptions {
            filter: RecordFilter {
                include_anomalous_pairs: false,
                ..RecordFilter::default()
            },
            adjust_overlaps: true,
            ..PileupOptions::default()
        },
    );
    let mut depth = None;
    let mut emit = |column: &crate::Column<'_>| {
        if column.position() == 50 {
            depth = Some(
                column
                    .entries()
                    .filter(|entry| entry.record().quality_scores()[entry.projection().qpos] >= 13)
                    .count(),
            );
        }
        Ok::<_, ()>(())
    };
    for (position, flags, mate_position) in [
        (0, 147, 5),
        (5, 99, 0),
        (20, 147, 45),
        (40, 97, 20),
        (45, 99, 20),
    ] {
        engine
            .push(record(RecordSpec {
                name: b"repeated",
                reference_id: 0,
                position,
                flags,
                cigar: &[(MATCH, 36)],
                bases: &[b'A'; 36],
                qualities: &[40; 36],
                mate_reference_id: 0,
                mate_position,
                template_length: 0,
            }))
            .unwrap();
        engine.drain(&mut emit).unwrap();
    }
    engine.finish().unwrap();
    engine.drain(emit).unwrap();
    assert_eq!(depth, Some(1));
}

#[test]
fn source_identity_prevents_cross_input_mate_pairing() {
    let first = record(RecordSpec {
        name: b"pair",
        reference_id: 0,
        position: 0,
        flags: PROPER_PAIR,
        cigar: &[(MATCH, 5)],
        bases: b"AAAAA",
        qualities: &[40; 5],
        mate_reference_id: 0,
        mate_position: 2,
        template_length: 7,
    });
    let second = record(RecordSpec {
        name: b"pair",
        reference_id: 0,
        position: 2,
        flags: PROPER_PAIR,
        cigar: &[(MATCH, 5)],
        bases: b"AAAAA",
        qualities: &[40; 5],
        mate_reference_id: 0,
        mate_position: 0,
        template_length: -7,
    });
    let mut engine = PileupEngine::new(
        [100],
        PileupOptions {
            adjust_overlaps: true,
            ..PileupOptions::default()
        },
    );
    engine.push_with_source(7, first).unwrap();
    engine.push_with_source(8, second).unwrap();
    engine.finish().unwrap();

    let mut source_qualities = None;
    engine
        .drain(|column| {
            if column.position() == 2 {
                source_qualities = Some(
                    column
                        .entries()
                        .map(|entry| {
                            (
                                entry.source_id(),
                                entry.record().quality_scores()[entry.projection().qpos],
                            )
                        })
                        .collect::<Vec<_>>(),
                );
            }
            Ok::<_, ()>(())
        })
        .unwrap();
    assert_eq!(source_qualities.unwrap(), [(7, 40), (8, 40)]);
}

#[test]
fn depth_limit_is_applied_per_input_source() {
    let mut engine = PileupEngine::new(
        [100],
        PileupOptions {
            maximum_depth_per_source: Some(2),
            ..PileupOptions::default()
        },
    );
    for source_id in [7, 7, 7, 8] {
        engine
            .push_with_source(source_id, simple(0, &[(MATCH, 2)], b"AA"))
            .unwrap();
    }
    engine.finish().unwrap();

    let mut sources = None;
    engine
        .drain(|column| {
            if column.position() == 0 {
                sources = Some(
                    column
                        .entries()
                        .map(|entry| entry.source_id())
                        .collect::<Vec<_>>(),
                );
            }
            Ok::<_, ()>(())
        })
        .unwrap();
    assert_eq!(sources.unwrap(), [7, 7, 8]);
}

#[test]
fn long_cigar_uses_the_cg_array() {
    let mut record = simple(7, &[(SOFT_CLIP, 1), (REFERENCE_SKIP, 1)], b"A");
    let count = usize::from(u16::MAX) + 1;
    let mut value = Vec::with_capacity(5 + count * 4);
    value.push(b'I');
    value.extend_from_slice(&(count as u32).to_le_bytes());
    for _ in 0..count - 1 {
        value.extend_from_slice(&((1u32 << 4) | u32::from(HARD_CLIP)).to_le_bytes());
    }
    value.extend_from_slice(&((1u32 << 4) | u32::from(MATCH)).to_le_bytes());
    record.append_aux(*b"CG", b'B', &value).unwrap();

    let columns = collect([record], PileupOptions::default()).unwrap();
    assert_eq!(columns, [(7, vec![(0, false, false, 0)])]);
}

#[test]
fn finished_engine_rejects_more_records() {
    let mut engine = PileupEngine::new([100], PileupOptions::default());
    engine.finish().unwrap();
    assert_eq!(
        engine.push(simple(0, &[(MATCH, 1)], b"A")),
        Err(PileupError::Finished)
    );
}

#[test]
fn consumer_error_leaves_the_column_pending() {
    let mut engine = PileupEngine::new([100], PileupOptions::default());
    engine.push(simple(0, &[(MATCH, 2)], b"AA")).unwrap();
    engine.finish().unwrap();

    assert_eq!(engine.drain(|_| Err("rejected")), Err("rejected"));
    let mut positions = Vec::new();
    engine
        .drain(|column| {
            positions.push(column.position());
            Ok::<_, ()>(())
        })
        .unwrap();
    assert_eq!(positions, [0, 1]);
}

#[test]
fn record_state_follows_its_columns_and_is_pruned_with_the_record() {
    struct State {
        value: usize,
        drops: std::rc::Rc<std::cell::Cell<usize>>,
    }

    impl Drop for State {
        fn drop(&mut self) {
            self.drops.set(self.drops.get() + 1);
        }
    }

    let drops = std::rc::Rc::new(std::cell::Cell::new(0));
    let mut engine = PileupEngine::<State>::with_record_state([100], PileupOptions::default());
    engine
        .push_with_state(
            simple(0, &[(MATCH, 2)], b"AA"),
            State {
                value: 7,
                drops: drops.clone(),
            },
        )
        .unwrap();
    engine
        .push_with_state(
            simple(1, &[(MATCH, 2)], b"CC"),
            State {
                value: 11,
                drops: drops.clone(),
            },
        )
        .unwrap();
    engine.finish().unwrap();

    let mut states = Vec::new();
    engine
        .drain(|column| {
            states.push((
                column.position(),
                column
                    .entries()
                    .map(|entry| entry.state().value)
                    .collect::<Vec<_>>(),
            ));
            Ok::<_, ()>(())
        })
        .unwrap();

    assert_eq!(states, [(0, vec![7]), (1, vec![7, 11]), (2, vec![11])]);
    assert_eq!(drops.get(), 2);
}
