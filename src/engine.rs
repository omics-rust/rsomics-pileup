use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};
use std::ops::Range;

use rsomics_bamio::raw::RawRecord;

use crate::baq::{BaqOptions, BaqRealigner};
use crate::cigar::{
    CigarState, DELETION, HARD_CLIP, INSERTION, PileupRead, REFERENCE_SKIP, SOFT_CLIP,
    consumes_query, consumes_reference, resolve,
};
use crate::error::{PileupError, Result};
use crate::overlap::adjust_overlap_qualities;

const FLAG_PAIRED: u16 = 0x1;
const FLAG_PROPER_PAIR: u16 = 0x2;
const FLAG_UNMAPPED: u16 = 0x4;
const FLAG_MATE_UNMAPPED: u16 = 0x8;

/// Generic FLAG predicates applied after stream validation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FlagFilter {
    pub skip_all_set: u16,
    pub skip_any_set: u16,
    pub skip_all_unset: u16,
    pub skip_any_unset: u16,
}

impl FlagFilter {
    fn rejects(self, flags: u16) -> bool {
        (self.skip_all_set != 0 && flags & self.skip_all_set == self.skip_all_set)
            || (self.skip_any_set != 0 && flags & self.skip_any_set != 0)
            || (self.skip_all_unset != 0 && flags & self.skip_all_unset == 0)
            || (self.skip_any_unset != 0 && flags & self.skip_any_unset != self.skip_any_unset)
    }
}

/// Record-level selection shared by pileup consumers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RecordFilter {
    pub flags: FlagFilter,
    pub minimum_mapping_quality: u8,
    pub include_anomalous_pairs: bool,
}

impl Default for RecordFilter {
    fn default() -> Self {
        Self {
            flags: FlagFilter::default(),
            minimum_mapping_quality: 0,
            include_anomalous_pairs: true,
        }
    }
}

impl RecordFilter {
    fn rejects(self, record: &RawRecord) -> bool {
        let flags = record.flags();
        self.flags.rejects(flags)
            || record.mapping_quality() < self.minimum_mapping_quality
            || (!self.include_anomalous_pairs
                && flags & FLAG_PAIRED != 0
                && flags & FLAG_PROPER_PAIR == 0)
    }
}

/// Pileup behavior that is independent of a product's output policy.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PileupOptions {
    pub filter: RecordFilter,
    pub adjust_overlaps: bool,
    pub maximum_depth_per_source: Option<usize>,
}

pub(crate) struct Node<S> {
    pub(crate) record: RawRecord,
    record_state: S,
    pub(crate) source_id: u32,
    pub(crate) reference_id: i32,
    pub(crate) start: i64,
    pub(crate) end: i64,
    pub(crate) cigar: Vec<(u8, i64)>,
    pub(crate) projection_state: CigarState,
    has_indel: bool,
    has_soft_clip: bool,
    baq_done: bool,
}

struct ValidatedRecord {
    reference_id: i32,
    start: i64,
    end: i64,
    cigar: Vec<(u8, i64)>,
}

struct SourceDepth {
    reference_id: i32,
    ends: BinaryHeap<Reverse<i64>>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EngineState {
    Active,
    Finished,
    Failed,
}

/// A record and its projection in one pileup column.
pub struct ColumnEntry<'a, S = ()> {
    node: &'a Node<S>,
    projection: &'a PileupRead,
}

impl<S> Clone for ColumnEntry<'_, S> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<S> Copy for ColumnEntry<'_, S> {}

impl<'a, S> ColumnEntry<'a, S> {
    pub fn record(&self) -> &'a RawRecord {
        &self.node.record
    }

    pub fn source_id(&self) -> u32 {
        self.node.source_id
    }

    /// Consumer state retained with this record for its active lifetime.
    pub fn state(&self) -> &'a S {
        &self.node.record_state
    }

    pub fn projection(&self) -> &'a PileupRead {
        self.projection
    }

    /// The decoded BAM CIGAR, including a `CG:B,I` long CIGAR when present.
    pub fn cigar(&self) -> impl ExactSizeIterator<Item = (u8, u32)> + 'a {
        self.node
            .cigar
            .iter()
            .map(|&(kind, length)| (kind, u32::try_from(length).unwrap()))
    }
}

/// A borrowed pileup column.
pub struct Column<'a, S = ()> {
    reference_id: i32,
    position: i64,
    nodes: &'a [Node<S>],
    node_indices: &'a [usize],
    projections: &'a [PileupRead],
}

impl<S> Column<'_, S> {
    pub fn reference_id(&self) -> i32 {
        self.reference_id
    }

    pub fn position(&self) -> i64 {
        self.position
    }

    pub fn len(&self) -> usize {
        self.projections.len()
    }

    pub fn is_empty(&self) -> bool {
        self.projections.is_empty()
    }

    pub fn entries(&self) -> impl ExactSizeIterator<Item = ColumnEntry<'_, S>> {
        self.node_indices
            .iter()
            .copied()
            .zip(self.projections)
            .map(|(index, projection)| ColumnEntry {
                node: &self.nodes[index],
                projection,
            })
    }
}

pub struct ColumnContext<'a, S = ()> {
    reference_lengths: &'a [u64],
    reference_id: i32,
    position: i64,
    nodes: &'a mut [Node<S>],
    node_indices: &'a [usize],
    projections: &'a [PileupRead],
    baq: &'a mut BaqRealigner,
    baq_reference: &'a mut Vec<u8>,
}

impl<S> ColumnContext<'_, S> {
    /// Borrow the current column after any requested record preparation.
    pub fn column(&self) -> Column<'_, S> {
        Column {
            reference_id: self.reference_id,
            position: self.position,
            nodes: self.nodes,
            node_indices: self.node_indices,
            projections: self.projections,
        }
    }

    /// Apply BAQ once to each active record, fetching only the required
    /// reference slices.
    pub fn apply_full_baq<E>(
        &mut self,
        maximum_read_len: usize,
        options: BaqOptions,
        fetch_reference: impl FnMut(i32, Range<usize>, &mut Vec<u8>) -> std::result::Result<(), E>,
    ) -> std::result::Result<(), E>
    where
        E: From<PileupError>,
    {
        self.apply_baq(BaqMode::Full, maximum_read_len, options, fetch_reference)
    }

    /// Apply BAQ once to selected active records when the current column
    /// satisfies the bcftools partial-realignment trigger.
    pub fn apply_partial_baq<E>(
        &mut self,
        maximum_read_len: usize,
        options: BaqOptions,
        fetch_reference: impl FnMut(i32, Range<usize>, &mut Vec<u8>) -> std::result::Result<(), E>,
    ) -> std::result::Result<(), E>
    where
        E: From<PileupError>,
    {
        self.apply_baq(BaqMode::Partial, maximum_read_len, options, fetch_reference)
    }

    fn apply_baq<E>(
        &mut self,
        mode: BaqMode,
        maximum_read_len: usize,
        options: BaqOptions,
        mut fetch_reference: impl FnMut(i32, Range<usize>, &mut Vec<u8>) -> std::result::Result<(), E>,
    ) -> std::result::Result<(), E>
    where
        E: From<PileupError>,
    {
        let partial = (mode == BaqMode::Partial)
            .then(|| PartialBaqStats::new(self.nodes, self.node_indices, self.projections));
        if partial.as_ref().is_some_and(|stats| !stats.triggers()) {
            return Ok(());
        }

        for &index in self.node_indices {
            let node = &mut self.nodes[index];
            if node.baq_done {
                continue;
            }
            if node.record.sequence_len() > maximum_read_len
                || partial.as_ref().is_some_and(|stats| stats.skips(node))
            {
                node.baq_done = true;
                continue;
            }
            let reference_index =
                usize::try_from(node.reference_id).expect("validated reference ID");
            let reference_length = self.reference_lengths[reference_index];
            let reference_len = usize::try_from(reference_length)
                .map_err(|_| E::from(reference_too_long_for_baq(&node.record, reference_length)))?;
            match BaqRealigner::reference_range(&node.record, reference_len).map_err(E::from)? {
                Some(range) => {
                    self.baq_reference.clear();
                    fetch_reference(node.reference_id, range.clone(), self.baq_reference)?;
                    if self.baq_reference.len() != range.len() {
                        return Err(E::from(invalid_baq_reference(
                            &node.record,
                            range.len(),
                            self.baq_reference.len(),
                        )));
                    }
                    self.baq
                        .realign_with_reference_slice(
                            &mut node.record,
                            range.start,
                            self.baq_reference,
                            reference_len,
                            options,
                        )
                        .map_err(E::from)?;
                }
                None => {
                    self.baq
                        .realign_with_reference_slice(
                            &mut node.record,
                            0,
                            &[],
                            reference_len,
                            options,
                        )
                        .map_err(E::from)?;
                }
            }
            node.baq_done = true;
        }
        Ok(())
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum BaqMode {
    Full,
    Partial,
}

struct PartialBaqStats {
    depth: usize,
    indel_records: usize,
    soft_clipped_records: usize,
    minimum_indel: i64,
    maximum_indel: i64,
}

impl PartialBaqStats {
    fn new<S>(nodes: &[Node<S>], node_indices: &[usize], projections: &[PileupRead]) -> Self {
        let mut stats = Self {
            depth: projections.len(),
            indel_records: 0,
            soft_clipped_records: 0,
            minimum_indel: i64::MAX,
            maximum_indel: i64::MIN,
        };
        for (&index, projection) in node_indices.iter().zip(projections) {
            let node = &nodes[index];
            stats.indel_records += usize::from(projection.indel != 0 || node.has_indel);
            stats.soft_clipped_records += usize::from(node.has_soft_clip);
            stats.minimum_indel = stats.minimum_indel.min(projection.indel);
            stats.maximum_indel = stats.maximum_indel.max(projection.indel);
        }
        stats
    }

    fn triggers(&self) -> bool {
        self.indel_records != 0
            && !(below_fraction(self.soft_clipped_records, self.depth, 1, 5)
                && self.maximum_indel == self.minimum_indel
                && (below_fraction(self.indel_records, self.depth, 1, 10)
                    || self.indel_records == 1))
    }

    fn skips<S>(&self, node: &Node<S>) -> bool {
        if self.depth > 15 && node.cigar.len() > 1 {
            let long_read = node.record.sequence_len() > 500;
            let (left_matches, match_ops) = terminal_match_length(&node.cigar, long_read, false);
            if match_ops != node.cigar.len() {
                let (right_matches, _) = terminal_match_length(&node.cigar, long_read, true);
                let distance =
                    40 + 10 * usize::from(self.depth < 40) + 10 * usize::from(self.depth < 20);
                if left_matches >= distance * 4 && right_matches >= distance * 4 {
                    return true;
                }
                let sparse_clips = if self.depth > 20 {
                    below_fraction(self.soft_clipped_records, self.depth, 1, 5)
                } else {
                    below_fraction(self.soft_clipped_records, self.depth, 3, 20)
                };
                if left_matches >= distance && right_matches >= distance && sparse_clips {
                    return true;
                }
            }
        }

        let query_len = node.record.sequence_len();
        if query_len <= 500 {
            return false;
        }
        let reference_len = node
            .cigar
            .iter()
            .filter(|&&(kind, _)| consumes_reference(kind))
            .map(|&(_, len)| usize::try_from(len).unwrap())
            .sum::<usize>();
        reference_len.abs_diff(query_len) as u128 * query_len as u128 >= 500_000
    }
}

fn below_fraction(value: usize, total: usize, numerator: usize, denominator: usize) -> bool {
    (value as u128 * denominator as u128) < total as u128 * numerator as u128
}

fn terminal_match_length(cigar: &[(u8, i64)], long_read: bool, reverse: bool) -> (usize, usize) {
    let mut length = 0;
    let mut count = 0;
    let mut visit = |&(kind, len): &(u8, i64)| {
        if long_read && matches!(kind, HARD_CLIP | SOFT_CLIP) {
            return true;
        }
        if !crate::cigar::is_match(kind) {
            return false;
        }
        length += usize::try_from(len).unwrap();
        count += 1;
        true
    };
    if reverse {
        for item in cigar.iter().rev() {
            if !visit(item) {
                break;
            }
        }
    } else {
        for item in cigar {
            if !visit(item) {
                break;
            }
        }
    }
    (length, count)
}

/// A fallible pileup engine over a validated coordinate-sorted BAM stream.
///
/// `S` is optional consumer state stored once per accepted record and borrowed
/// through each [`ColumnEntry`] produced for that record.
pub struct PileupEngine<S = ()> {
    reference_lengths: Vec<u64>,
    options: PileupOptions,
    nodes: Vec<Node<S>>,
    minimum_end: Option<(i32, i64)>,
    state: EngineState,
    cursor: Option<(i32, i64)>,
    last_seen: Option<(i32, i64)>,
    emission_watermark: Option<(i32, i64)>,
    overlaps: HashMap<u32, HashMap<Vec<u8>, usize>>,
    source_depths: HashMap<u32, SourceDepth>,
    column_indices: Vec<usize>,
    column_projections: Vec<PileupRead>,
    baq: BaqRealigner,
    baq_reference: Vec<u8>,
}

impl PileupEngine<()> {
    /// Create an engine without consumer record state.
    pub fn new(reference_lengths: impl IntoIterator<Item = u64>, options: PileupOptions) -> Self {
        Self::with_record_state(reference_lengths, options)
    }

    /// Validate and push one record.
    pub fn push(&mut self, record: RawRecord) -> Result<()> {
        self.push_with_state(record, ())
    }

    /// Push one record while retaining its input-stream identity.
    pub fn push_with_source(&mut self, source_id: u32, record: RawRecord) -> Result<()> {
        self.push_with_source_and_state(source_id, record, ())
    }
}

impl<S> PileupEngine<S> {
    /// Create an engine that retains state of type `S` with each record.
    pub fn with_record_state(
        reference_lengths: impl IntoIterator<Item = u64>,
        options: PileupOptions,
    ) -> Self {
        Self {
            reference_lengths: reference_lengths.into_iter().collect(),
            options,
            nodes: Vec::new(),
            minimum_end: None,
            state: EngineState::Active,
            cursor: None,
            last_seen: None,
            emission_watermark: None,
            overlaps: HashMap::new(),
            source_depths: HashMap::new(),
            column_indices: Vec::new(),
            column_projections: Vec::new(),
            baq: BaqRealigner::default(),
            baq_reference: Vec::new(),
        }
    }

    /// Validate and push one record with its consumer state.
    pub fn push_with_state(&mut self, record: RawRecord, state: S) -> Result<()> {
        self.push_with_source_and_state(0, record, state)
    }

    /// Push one record with its input identity and consumer state.
    pub fn push_with_source_and_state(
        &mut self,
        source_id: u32,
        record: RawRecord,
        state: S,
    ) -> Result<()> {
        match self.state {
            EngineState::Finished => return Err(PileupError::Finished),
            EngineState::Failed => return Err(PileupError::Failed),
            EngineState::Active => {}
        }

        let projection = match self.validate_record(&record) {
            Ok(projection) => projection,
            Err(error) => return self.fail(error),
        };
        let Some(ValidatedRecord {
            reference_id,
            start,
            end,
            cigar,
        }) = projection
        else {
            self.remove_overlap(source_id, &record);
            return Ok(());
        };

        if let Some((previous_tid, previous_pos)) = self.last_seen
            && (reference_id, start) < (previous_tid, previous_pos)
        {
            return self.fail(PileupError::Unsorted {
                previous_tid,
                previous_pos,
                current_tid: reference_id,
                current_pos: start,
            });
        }
        self.last_seen = Some((reference_id, start));

        if end == start {
            self.remove_overlap(source_id, &record);
            return Ok(());
        }
        if self.options.filter.rejects(&record) {
            return Ok(());
        }
        if self.at_source_depth_limit(source_id, reference_id, start, end) {
            self.remove_overlap(source_id, &record);
            return Ok(());
        }
        self.emission_watermark = Some((reference_id, start));

        if self.nodes.is_empty() {
            self.cursor = Some((reference_id, start));
        }

        let index = self.nodes.len();
        let has_indel = cigar
            .iter()
            .any(|&(kind, _)| matches!(kind, INSERTION | DELETION | REFERENCE_SKIP));
        let has_soft_clip = cigar.iter().any(|&(kind, _)| kind == SOFT_CLIP);
        self.nodes.push(Node {
            record,
            record_state: state,
            source_id,
            reference_id,
            start,
            end,
            cigar,
            projection_state: CigarState::default(),
            has_indel,
            has_soft_clip,
            baq_done: false,
        });
        self.minimum_end = Some(self.minimum_end.map_or((reference_id, end), |minimum| {
            minimum.min((reference_id, end))
        }));
        if self.options.adjust_overlaps {
            self.push_overlap(index);
        }
        Ok(())
    }

    /// Signal end of input. Repeating this call is harmless.
    pub fn finish(&mut self) -> Result<()> {
        match self.state {
            EngineState::Active => {
                self.state = EngineState::Finished;
                self.overlaps.clear();
                self.source_depths.clear();
                Ok(())
            }
            EngineState::Finished => Ok(()),
            EngineState::Failed => Err(PileupError::Failed),
        }
    }

    /// Emit every column made safe by the admitted-record watermark.
    ///
    /// A callback error leaves the rejected column pending for a later retry.
    pub fn drain<E>(
        &mut self,
        mut emit: impl FnMut(&Column<'_, S>) -> std::result::Result<(), E>,
    ) -> std::result::Result<(), E> {
        self.drain_with(|context| emit(&context.column()))
    }

    /// Emit safe columns through a context that can prepare active records
    /// before exposing them as a read-only column.
    pub fn drain_with<E>(
        &mut self,
        mut emit: impl FnMut(&mut ColumnContext<'_, S>) -> std::result::Result<(), E>,
    ) -> std::result::Result<(), E> {
        while let Some((reference_id, position)) = self.step() {
            let mut context = ColumnContext {
                reference_lengths: &self.reference_lengths,
                reference_id,
                position,
                nodes: &mut self.nodes,
                node_indices: &self.column_indices,
                projections: &self.column_projections,
                baq: &mut self.baq,
                baq_reference: &mut self.baq_reference,
            };
            emit(&mut context)?;
            self.advance_cursor();
        }
        Ok(())
    }

    fn fail<T>(&mut self, error: PileupError) -> Result<T> {
        self.state = EngineState::Failed;
        Err(error)
    }

    fn validate_record(&self, record: &RawRecord) -> Result<Option<ValidatedRecord>> {
        let flags = record.flags();
        let reference_id = record.reference_sequence_id();
        if flags & FLAG_UNMAPPED != 0 {
            return Ok(None);
        }
        if reference_id < 0 {
            return Err(invalid(record, "a mapped record has no reference"));
        }

        let reference_index = usize::try_from(reference_id).unwrap();
        let Some(&reference_length) = self.reference_lengths.get(reference_index) else {
            return Err(invalid(
                record,
                format!("reference ID {reference_id} is absent from the header"),
            ));
        };

        let start = i64::from(record.alignment_start());
        if start < 0 {
            return Err(invalid(record, "a mapped record has no alignment start"));
        }
        if u64::try_from(start).unwrap() >= reference_length {
            return Err(invalid(
                record,
                format!("alignment start {start} is outside reference length {reference_length}"),
            ));
        }

        let cigar = decoded_cigar(record)?;
        if cigar.is_empty() {
            return Ok(Some(ValidatedRecord {
                reference_id,
                start,
                end: start,
                cigar,
            }));
        }

        let query_span = cigar.iter().try_fold(0u64, |sum, &(kind, len)| {
            if consumes_query(kind) {
                sum.checked_add(u64::try_from(len).unwrap())
            } else {
                Some(sum)
            }
        });
        let Some(query_span) = query_span else {
            return Err(invalid(record, "CIGAR query span overflows"));
        };
        if query_span != record.sequence_len() as u64 {
            return Err(invalid(
                record,
                format!(
                    "CIGAR query span {query_span} differs from sequence length {}",
                    record.sequence_len()
                ),
            ));
        }

        let reference_span = cigar.iter().try_fold(0i64, |sum, &(kind, len)| {
            if consumes_reference(kind) {
                sum.checked_add(len)
            } else {
                Some(sum)
            }
        });
        let Some(reference_span) = reference_span else {
            return Err(invalid(record, "CIGAR reference span overflows"));
        };
        let Some(end) = start.checked_add(reference_span) else {
            return Err(invalid(record, "alignment end overflows"));
        };
        if u64::try_from(end).unwrap() > reference_length {
            return Err(invalid(
                record,
                format!("alignment end {end} exceeds reference length {reference_length}"),
            ));
        }

        Ok(Some(ValidatedRecord {
            reference_id,
            start,
            end,
            cigar,
        }))
    }

    fn step(&mut self) -> Option<(i32, i64)> {
        if self.state == EngineState::Failed {
            return None;
        }
        loop {
            let (reference_id, position) = self.cursor?;
            if self.state == EngineState::Finished && self.nodes.is_empty() {
                return None;
            }
            let can_emit = self.state == EngineState::Finished
                || self
                    .emission_watermark
                    .is_some_and(|watermark| watermark > (reference_id, position));
            if !can_emit {
                return None;
            }

            self.prune(reference_id, position);
            if self.nodes.is_empty() {
                self.cursor = None;
                return None;
            }

            self.column_indices.clear();
            self.column_projections.clear();
            for (index, node) in self.nodes.iter_mut().enumerate() {
                if node.reference_id == reference_id && node.start <= position {
                    self.column_indices.push(index);
                    self.column_projections.push(resolve(
                        node.start,
                        node.end,
                        &node.cigar,
                        &mut node.projection_state,
                        position,
                    ));
                }
            }

            if !self.column_projections.is_empty() {
                return Some((reference_id, position));
            }
            self.advance_cursor();
        }
    }

    fn prune(&mut self, reference_id: i32, position: i64) {
        if self
            .minimum_end
            .is_none_or(|minimum| minimum > (reference_id, position))
        {
            return;
        }

        if self.overlaps.is_empty() {
            self.nodes.retain(|node| {
                node.reference_id > reference_id
                    || (node.reference_id == reference_id && node.end > position)
            });
            self.refresh_minimum_end();
            return;
        }

        let mut remap = Vec::with_capacity(self.nodes.len());
        let mut next = 0;
        for node in &self.nodes {
            let ended = node.reference_id < reference_id
                || (node.reference_id == reference_id && node.end <= position);
            if ended
                && node.record.flags() & FLAG_PROPER_PAIR != 0
                && let Some(entries) = self.overlaps.get_mut(&node.source_id)
            {
                // HTSlib expires by name even when a newer node owns the pending entry.
                entries.remove(node.record.name());
            }
            remap.push((!ended).then(|| {
                let index = next;
                next += 1;
                index
            }));
        }

        let mut keep = remap.iter();
        self.nodes.retain(|_| keep.next().unwrap().is_some());
        self.overlaps.retain(|_, entries| {
            entries.retain(|_, index| match remap.get(*index).copied().flatten() {
                Some(new_index) => {
                    *index = new_index;
                    true
                }
                None => false,
            });
            !entries.is_empty()
        });
        self.refresh_minimum_end();
    }

    fn refresh_minimum_end(&mut self) {
        self.minimum_end = self
            .nodes
            .iter()
            .map(|node| (node.reference_id, node.end))
            .min();
    }

    fn advance_cursor(&mut self) {
        let Some(&(mut reference_id, mut position)) = self.cursor.as_ref() else {
            return;
        };
        let Some(head) = self.nodes.first() else {
            self.cursor = None;
            return;
        };

        if reference_id < head.reference_id {
            reference_id = head.reference_id;
            position = head.start;
        } else if position < head.start {
            position = head.start;
        } else {
            position += 1;
        }
        self.cursor = Some((reference_id, position));
    }

    fn remove_overlap(&mut self, source_id: u32, record: &RawRecord) {
        if self.options.adjust_overlaps
            && record.flags() & FLAG_UNMAPPED == 0
            && record.flags() & FLAG_PROPER_PAIR != 0
            && let Some(entries) = self.overlaps.get_mut(&source_id)
        {
            entries.remove(record.name());
            if entries.is_empty() {
                self.overlaps.remove(&source_id);
            }
        }
    }

    fn at_source_depth_limit(
        &mut self,
        source_id: u32,
        reference_id: i32,
        start: i64,
        end: i64,
    ) -> bool {
        let Some(maximum) = self.options.maximum_depth_per_source else {
            return false;
        };
        let depth = self
            .source_depths
            .entry(source_id)
            .or_insert_with(|| SourceDepth {
                reference_id,
                ends: BinaryHeap::new(),
            });
        if depth.reference_id != reference_id {
            depth.reference_id = reference_id;
            depth.ends.clear();
        }
        while depth.ends.peek().is_some_and(|Reverse(end)| *end <= start) {
            depth.ends.pop();
        }
        if depth.ends.len() >= maximum {
            true
        } else {
            depth.ends.push(Reverse(end));
            false
        }
    }

    fn push_overlap(&mut self, index: usize) {
        let node = &self.nodes[index];
        let flags = node.record.flags();
        if flags & FLAG_MATE_UNMAPPED != 0 || flags & FLAG_PROPER_PAIR == 0 {
            return;
        }

        let mate_reference_id = node.record.mate_reference_sequence_id();
        let template_length = i64::from(node.record.template_length());
        let sequence_length = node.record.sequence_len() as i64;
        let mate_start = i64::from(node.record.mate_alignment_start());
        if (mate_reference_id >= 0 && node.reference_id != mate_reference_id)
            || (template_length.abs() >= 2 * sequence_length && mate_start >= node.end)
        {
            return;
        }

        let source_id = node.source_id;
        let name = node.record.name().to_vec();
        let entries = self.overlaps.entry(source_id).or_default();
        if let Some(first_index) = entries.remove(name.as_slice()) {
            self.adjust_overlap(first_index, index);
        } else if mate_start >= node.start || (flags & FLAG_PAIRED != 0 && mate_start == -1) {
            entries.insert(name, index);
        }
    }

    fn adjust_overlap(&mut self, first_index: usize, second_index: usize) {
        let (low, high) = (first_index.min(second_index), first_index.max(second_index));
        let (left, right) = self.nodes.split_at_mut(high);
        let (first, second) = if first_index < second_index {
            (&mut left[low], &mut right[0])
        } else {
            (&mut right[0], &mut left[low])
        };
        adjust_overlap_qualities(first, second);
    }
}

pub(crate) fn decoded_cigar(record: &RawRecord) -> Result<Vec<(u8, i64)>> {
    let cigar = record
        .decoded_cigar()
        .map_err(|error| invalid(record, error.to_string()))?;
    Ok(cigar
        .into_iter()
        .map(|(kind, length)| (kind, i64::from(length)))
        .collect())
}

fn invalid(record: &RawRecord, reason: impl Into<String>) -> PileupError {
    PileupError::InvalidRecord {
        name: String::from_utf8_lossy(record.name()).into_owned(),
        reason: reason.into(),
    }
}

fn invalid_baq_reference(record: &RawRecord, expected: usize, actual: usize) -> PileupError {
    PileupError::InvalidBaq {
        name: String::from_utf8_lossy(record.name()).into_owned(),
        reason: format!("BAQ reference fetch returned {actual} bases instead of {expected}"),
    }
}

fn reference_too_long_for_baq(record: &RawRecord, length: u64) -> PileupError {
    PileupError::InvalidBaq {
        name: String::from_utf8_lossy(record.name()).into_owned(),
        reason: format!("reference length {length} exceeds the platform address space"),
    }
}
