use std::ops::Range;

use rsomics_bamio::raw::RawRecord;

use crate::engine::decoded_cigar;
use crate::error::{PileupError, Result};

mod hmm;

use hmm::GlocalAligner;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BaqOptions {
    pub adjust_qualities: bool,
    pub extended: bool,
    pub redo: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BaqOutcome {
    Applied,
    Stored,
    Unchanged,
    NotApplicable,
}

#[derive(Default)]
pub struct BaqRealigner {
    aligner: GlocalAligner,
    query: Vec<u8>,
    reference: Vec<u8>,
    adjustments: Vec<u8>,
    left: Vec<u8>,
    right: Vec<u8>,
}

impl BaqRealigner {
    pub fn reference_range(
        record: &RawRecord,
        reference_len: usize,
    ) -> Result<Option<Range<usize>>> {
        if record.flags() & 0x04 != 0
            || record.sequence_len() == 0
            || record.quality_scores().is_empty()
        {
            return Ok(None);
        }
        let cigar = decoded_cigar(record)?;
        Ok(alignment_window(record, &cigar, reference_len)?.map(|window| window.start..window.end))
    }

    pub fn realign(
        &mut self,
        record: &mut RawRecord,
        reference: &[u8],
        options: BaqOptions,
    ) -> Result<BaqOutcome> {
        self.realign_with_reference_slice(record, 0, reference, reference.len(), options)
    }

    pub fn realign_with_reference_slice(
        &mut self,
        record: &mut RawRecord,
        reference_start: usize,
        reference: &[u8],
        reference_len: usize,
        options: BaqOptions,
    ) -> Result<BaqOutcome> {
        if record.flags() & 0x04 != 0
            || record.sequence_len() == 0
            || record.quality_scores().is_empty()
        {
            return Ok(BaqOutcome::NotApplicable);
        }

        if let Some(outcome) = existing_adjustment(record, options)? {
            return Ok(outcome);
        }

        let cigar = decoded_cigar(record)?;
        let Some(window) = alignment_window(record, &cigar, reference_len)? else {
            return Ok(BaqOutcome::NotApplicable);
        };
        let reference_end = reference_start
            .checked_add(reference.len())
            .ok_or_else(|| invalid_baq(record, "BAQ reference slice range overflows"))?;
        if window.start < reference_start || window.end > reference_end {
            return Err(invalid_baq(
                record,
                "BAQ reference slice does not cover the alignment window",
            ));
        }
        let local_start = window.start - reference_start;
        let local_end = window.end - reference_start;
        self.query.clear();
        self.query
            .extend((0..record.sequence_len()).map(|i| decode_base(record.seq_nibble(i))));
        self.reference.clear();
        self.reference.extend(
            reference[local_start..local_end]
                .iter()
                .copied()
                .map(decode_reference_base),
        );

        let qualities = record.quality_scores().to_vec();
        let gap_open = if record.sequence_len() > 1000 {
            1e-7
        } else {
            0.001
        };
        self.aligner
            .align(
                &self.reference,
                &self.query,
                &qualities,
                gap_open,
                0.1,
                window.bandwidth,
            )
            .map_err(|_| invalid_baq(record, "probabilistic alignment failed"))?;
        self.build_adjustments(record, &cigar, window.start, &qualities, options.extended);
        apply_new_adjustment(
            record,
            &qualities,
            &self.adjustments,
            options.adjust_qualities,
        )
    }

    fn build_adjustments(
        &mut self,
        record: &RawRecord,
        cigar: &[(u8, i64)],
        reference_start: usize,
        qualities: &[u8],
        extended: bool,
    ) {
        self.adjustments.clear();
        self.adjustments.extend_from_slice(qualities);
        if extended {
            self.build_extended_adjustments(record, cigar, reference_start, qualities);
        } else {
            self.build_standard_adjustments(record, cigar, reference_start, qualities);
        }
        for (adjustment, &quality) in self.adjustments.iter_mut().zip(qualities) {
            *adjustment = quality.saturating_sub(*adjustment);
        }
    }

    fn build_standard_adjustments(
        &mut self,
        record: &RawRecord,
        cigar: &[(u8, i64)],
        reference_start: usize,
        qualities: &[u8],
    ) {
        let states = self.aligner.states();
        let posterior_qualities = self.aligner.posterior_qualities();
        let mut x = i64::from(record.alignment_start());
        let mut y = 0usize;
        for &(kind, length) in cigar {
            let length = length as usize;
            match kind {
                0 | 7 | 8 => {
                    let end = (y + length).min(qualities.len());
                    for (i, &quality) in qualities.iter().enumerate().take(end).skip(y) {
                        let expected = x - reference_start as i64 + (i - y) as i64;
                        self.adjustments[i] =
                            if states[i] & 3 != 0 || i64::from(states[i] >> 2) != expected {
                                0
                            } else {
                                quality.min(posterior_qualities[i])
                            };
                    }
                    x += length as i64;
                    y = end;
                }
                1 | 4 => y = (y + length).min(qualities.len()),
                2 => x += length as i64,
                _ => {}
            }
        }
    }

    fn build_extended_adjustments(
        &mut self,
        record: &RawRecord,
        cigar: &[(u8, i64)],
        reference_start: usize,
        qualities: &[u8],
    ) {
        let states = self.aligner.states();
        let posterior_qualities = self.aligner.posterior_qualities();
        self.left.resize(qualities.len(), 0);
        self.right.resize(qualities.len(), 0);
        let mut x = i64::from(record.alignment_start());
        let mut y = 0usize;
        let mut index = 0usize;
        while index < cigar.len() {
            let (kind, mut length) = cigar[index];
            if matches!(kind, 0 | 7 | 8) {
                while index + 1 < cigar.len() && matches!(cigar[index + 1].0, 0 | 7 | 8) {
                    index += 1;
                    length += cigar[index].1;
                }
            }
            let length = length as usize;
            match kind {
                0 | 7 | 8 => {
                    let end = (y + length).min(qualities.len());
                    for i in y..end {
                        let expected = x - reference_start as i64 + (i - y) as i64;
                        self.adjustments[i] =
                            if states[i] & 3 != 0 || i64::from(states[i] >> 2) != expected {
                                0
                            } else {
                                posterior_qualities[i]
                            };
                    }
                    if y < end {
                        self.left[y] = self.adjustments[y];
                        for i in y + 1..end {
                            self.left[i] = self.adjustments[i].max(self.left[i - 1]);
                        }
                        self.right[end - 1] = self.adjustments[end - 1];
                        for i in (y..end - 1).rev() {
                            self.right[i] = self.adjustments[i].max(self.right[i + 1]);
                        }
                        for i in y..end {
                            self.adjustments[i] = self.left[i].min(self.right[i]);
                        }
                    }
                    x += length as i64;
                    y = end;
                }
                1 | 4 => y = (y + length).min(qualities.len()),
                2 => x += length as i64,
                _ => {}
            }
            index += 1;
        }
    }
}

struct AlignmentWindow {
    start: usize,
    end: usize,
    bandwidth: usize,
}

fn alignment_window(
    record: &RawRecord,
    cigar: &[(u8, i64)],
    reference_len: usize,
) -> Result<Option<AlignmentWindow>> {
    let mut x = i64::from(record.alignment_start());
    if x < 0 || x as usize >= reference_len {
        return Err(invalid_baq(
            record,
            "alignment start is outside the reference",
        ));
    }
    let mut y = 0i64;
    let mut query_begin = None;
    let mut query_end = 0i64;
    let mut reference_begin = None;
    let mut reference_end = 0i64;
    for &(kind, length) in cigar {
        match kind {
            0 | 7 | 8 => {
                query_begin.get_or_insert(y);
                reference_begin.get_or_insert(x);
                y += length;
                x += length;
                query_end = y;
                reference_end = x;
            }
            1 | 4 => y += length,
            2 => x += length,
            3 => return Ok(None),
            _ => {}
        }
    }
    let (Some(query_begin), Some(reference_begin)) = (query_begin, reference_begin) else {
        return Ok(None);
    };

    let difference = (reference_end - reference_begin).abs_diff(query_end - query_begin) as usize;
    let bandwidth = if difference > 7 { difference + 3 } else { 7 };
    let mut start = reference_begin - query_begin - (bandwidth / 2) as i64;
    start = start.max(0);
    let mut end = reference_end + record.sequence_len() as i64 - query_end + (bandwidth / 2) as i64;
    let excess = end - start - record.sequence_len() as i64 - bandwidth as i64;
    if excess > 0 {
        start += excess / 2;
        let remaining = end - start - record.sequence_len() as i64 - bandwidth as i64;
        end -= remaining / 2;
    }
    let start = usize::try_from(start)
        .map_err(|_| invalid_baq(record, "BAQ reference window start overflows"))?;
    let end = usize::try_from(end)
        .map_err(|_| invalid_baq(record, "BAQ reference window end overflows"))?
        .min(reference_len);
    if start >= end {
        return Err(invalid_baq(record, "BAQ reference window is empty"));
    }
    Ok(Some(AlignmentWindow {
        start,
        end,
        bandwidth,
    }))
}

fn existing_adjustment(record: &mut RawRecord, options: BaqOptions) -> Result<Option<BaqOutcome>> {
    let mut bq = baq_tag(record, *b"BQ")?;
    let mut zq = baq_tag(record, *b"ZQ")?;
    if bq.is_some() && options.redo {
        record.remove_aux(*b"BQ");
        bq = None;
    }
    if bq.is_some() && zq.is_some() {
        record.remove_aux(*b"ZQ");
        zq = None;
    }
    match (options.adjust_qualities, bq, zq) {
        (true, Some(adjustments), None) => {
            apply_tag_adjustment(record, &adjustments, true)?;
            record.remove_aux(*b"BQ");
            set_baq_tag(record, *b"ZQ", &adjustments)?;
            Ok(Some(BaqOutcome::Applied))
        }
        (false, None, Some(adjustments)) => {
            apply_tag_adjustment(record, &adjustments, false)?;
            record.remove_aux(*b"ZQ");
            set_baq_tag(record, *b"BQ", &adjustments)?;
            Ok(Some(BaqOutcome::Stored))
        }
        (true, None, Some(_)) | (false, Some(_), None) => Ok(Some(BaqOutcome::Unchanged)),
        (false, None, None) | (true, None, None) => Ok(None),
        (_, Some(_), Some(_)) => unreachable!(),
    }
}

fn baq_tag(record: &RawRecord, tag: [u8; 2]) -> Result<Option<Vec<u8>>> {
    let Some(value) = record.aux_value(tag) else {
        return Ok(None);
    };
    if record.aux_type(tag) != Some(b'Z')
        || value.len() != record.sequence_len() + 1
        || value.last() != Some(&0)
    {
        return Err(invalid_baq(
            record,
            format!(
                "{}{} tag is not a read-length string",
                tag[0] as char, tag[1] as char
            ),
        ));
    }
    Ok(Some(value[..record.sequence_len()].to_vec()))
}

fn apply_tag_adjustment(record: &mut RawRecord, adjustments: &[u8], apply: bool) -> Result<()> {
    let name = String::from_utf8_lossy(record.name()).into_owned();
    for (quality, &encoded) in record.quality_scores_mut().iter_mut().zip(adjustments) {
        let Some(delta) = encoded.checked_sub(64) else {
            return Err(PileupError::InvalidBaq {
                name,
                reason: "BQ/ZQ adjustment is below the offset".into(),
            });
        };
        *quality = if apply {
            quality.saturating_sub(delta)
        } else {
            quality
                .checked_add(delta)
                .ok_or_else(|| PileupError::InvalidBaq {
                    name: name.clone(),
                    reason: "BQ/ZQ adjustment overflows the quality score".into(),
                })?
        };
    }
    Ok(())
}

fn apply_new_adjustment(
    record: &mut RawRecord,
    qualities: &[u8],
    adjustments: &[u8],
    apply: bool,
) -> Result<BaqOutcome> {
    let mut encoded = Vec::with_capacity(adjustments.len() + 1);
    for &adjustment in adjustments {
        encoded.push(
            adjustment
                .checked_add(64)
                .ok_or_else(|| invalid_baq(record, "BAQ adjustment exceeds the tag encoding"))?,
        );
    }
    encoded.push(0);
    if apply {
        for ((quality, &original), &adjustment) in record
            .quality_scores_mut()
            .iter_mut()
            .zip(qualities)
            .zip(adjustments)
        {
            *quality = original - adjustment;
        }
        record
            .set_aux(*b"ZQ", b'Z', &encoded)
            .map_err(|error| invalid_baq(record, error.to_string()))?;
        Ok(BaqOutcome::Applied)
    } else {
        record
            .set_aux(*b"BQ", b'Z', &encoded)
            .map_err(|error| invalid_baq(record, error.to_string()))?;
        Ok(BaqOutcome::Stored)
    }
}

fn set_baq_tag(record: &mut RawRecord, tag: [u8; 2], adjustments: &[u8]) -> Result<()> {
    let mut value = adjustments.to_vec();
    value.push(0);
    record
        .set_aux(tag, b'Z', &value)
        .map_err(|error| invalid_baq(record, error.to_string()))
}

fn decode_base(base: u8) -> u8 {
    match base {
        1 => 0,
        2 => 1,
        4 => 2,
        8 => 3,
        _ => 4,
    }
}

fn decode_reference_base(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

fn invalid_baq(record: &RawRecord, reason: impl Into<String>) -> PileupError {
    PileupError::InvalidBaq {
        name: String::from_utf8_lossy(record.name()).into_owned(),
        reason: reason.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::raw_record;

    const REFERENCE: &[u8] = b"CGTCTACTACG";
    const QUERY: &[u8] = b"CGTCTCCTACG";
    const EXPECTED_TAG: &[u8] = b"D@@@@@@@@@D";
    const REALN02_REFERENCE: &[u8] =
        b"AAGCTTCTCACCCTGTTCCTGCATAGATAATTGCATGACAATTGCCTTGTCCCTGCTGAATGTGCTCTGGGGTCTCTGGGGTCTCACCCACGACCAACTCCCTGGGCCTGGCACCAGGGAGCTTAACAAACATCTGTCCA";
    const REALN02_QUERY: &[u8] =
        b"AGAGGTCCCCAACTTCTTTGCAAAGCTTCTCACCCTGTTCCTGCATAGATAATTGCATGACAATTGCCTTGTCCCTGCTGAATGTGCTCTGGGGTCTCTGGGGTCTCA";
    const REALN02_QUALITY: &[u8] =
        b"@AEDGBHIIIIIFJGIKHGHIJJJEJKHJKJKGKLLIFHKLLCJJIDEFFHKHEHHJIIIDJEEEJEIKGJIHCGKHFKFE9BBDIAJAHF4?DE@I:DD48(86D=>";
    const REALN02_TAG: &[u8] =
        br"@@@@@@@@@@@@@@@@@@@@@@iidijgijijfjkkhegjkkbiihcdeegjgdggihhhcidddidhjfihgbfjgejedXaach`i`geS^cd_hYccSWGWUc\]";

    #[test]
    fn extended_baq_matches_htslib_1_24_realn03() {
        for cigar in [&[(0, 11)][..], &[(7, 5), (8, 1), (7, 5)][..]] {
            let mut record = raw_record(0, cigar, QUERY, &[40; 11]);
            let outcome = BaqRealigner::default()
                .realign(
                    &mut record,
                    REFERENCE,
                    BaqOptions {
                        extended: true,
                        ..BaqOptions::default()
                    },
                )
                .unwrap();

            assert_eq!(outcome, BaqOutcome::Stored);
            assert_eq!(record.quality_scores(), [40; 11]);
            assert_eq!(record.aux_type(*b"BQ"), Some(b'Z'));
            assert_eq!(&record.aux_value(*b"BQ").unwrap()[..11], EXPECTED_TAG);
        }
    }

    #[test]
    fn gapped_baq_matches_htslib_1_24_realn02() {
        let qualities = REALN02_QUALITY
            .iter()
            .map(|quality| quality - 33)
            .collect::<Vec<_>>();
        for extended in [false, true] {
            let mut record = raw_record(0, &[(4, 22), (0, 86)], REALN02_QUERY, &qualities);
            assert_eq!(
                BaqRealigner::default()
                    .realign(
                        &mut record,
                        REALN02_REFERENCE,
                        BaqOptions {
                            extended,
                            ..BaqOptions::default()
                        },
                    )
                    .unwrap(),
                BaqOutcome::Stored
            );
            assert_eq!(&record.aux_value(*b"BQ").unwrap()[..108], REALN02_TAG);
        }
    }

    #[test]
    fn applies_new_and_existing_adjustments_without_changing_the_result() {
        let options = BaqOptions {
            adjust_qualities: true,
            extended: true,
            ..BaqOptions::default()
        };
        let mut direct = raw_record(0, &[(0, 11)], QUERY, &[40; 11]);
        assert_eq!(
            BaqRealigner::default()
                .realign(&mut direct, REFERENCE, options)
                .unwrap(),
            BaqOutcome::Applied
        );
        assert_eq!(
            direct.quality_scores(),
            [36, 40, 40, 40, 40, 40, 40, 40, 40, 40, 36]
        );
        assert_eq!(&direct.aux_value(*b"ZQ").unwrap()[..11], EXPECTED_TAG);

        let mut stored = raw_record(0, &[(0, 11)], QUERY, &[40; 11]);
        BaqRealigner::default()
            .realign(
                &mut stored,
                REFERENCE,
                BaqOptions {
                    extended: true,
                    ..BaqOptions::default()
                },
            )
            .unwrap();
        assert_eq!(
            BaqRealigner::default()
                .realign(&mut stored, REFERENCE, options)
                .unwrap(),
            BaqOutcome::Applied
        );
        assert_eq!(stored, direct);
        assert_eq!(
            BaqRealigner::default()
                .realign(
                    &mut stored,
                    REFERENCE,
                    BaqOptions {
                        extended: true,
                        ..BaqOptions::default()
                    },
                )
                .unwrap(),
            BaqOutcome::Stored
        );
        assert_eq!(stored.quality_scores(), [40; 11]);
        assert_eq!(&stored.aux_value(*b"BQ").unwrap()[..11], EXPECTED_TAG);
    }

    #[test]
    fn skips_records_that_cannot_be_realigned_and_rejects_invalid_tags() {
        let mut skipped = raw_record(0, &[(0, 1), (3, 5)], b"C", &[40]);
        assert_eq!(
            BaqRealigner::default()
                .realign(&mut skipped, REFERENCE, BaqOptions::default())
                .unwrap(),
            BaqOutcome::NotApplicable
        );

        let mut invalid = raw_record(0, &[(0, 1)], b"C", &[40]);
        invalid.set_aux(*b"BQ", b'Z', b"@@\0").unwrap();
        assert!(matches!(
            BaqRealigner::default().realign(&mut invalid, REFERENCE, BaqOptions::default()),
            Err(PileupError::InvalidBaq { .. })
        ));
    }
}
