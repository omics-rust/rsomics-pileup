use std::io::Write as _;
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

use rsomics_bamio::raw::{RawRecord, read_record};
use rsomics_pileup::{ColumnEntry, FlagFilter, PileupEngine, PileupOptions, RecordFilter};

const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

#[test]
fn columns_match_samtools_1_24() {
    if samtools_version().as_deref() != Some("samtools 1.24") {
        eprintln!("samtools 1.24 is not available");
        return;
    }

    let scratch = scratch_dir();
    std::fs::create_dir_all(&scratch).unwrap();
    let bam = scratch.join("projection.bam");
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/projection.sam");

    let converted = Command::new("samtools")
        .args(["view", "-b", "-o"])
        .arg(&bam)
        .arg(&fixture)
        .output()
        .unwrap();
    assert!(
        converted.status.success(),
        "{}",
        String::from_utf8_lossy(&converted.stderr)
    );

    let without_overlaps = Command::new("samtools")
        .args([
            "mpileup", "-B", "-Q", "0", "-d", "0", "-x", "-A", "--ff", "0",
        ])
        .arg(&bam)
        .output()
        .unwrap();
    assert!(
        without_overlaps.status.success(),
        "{}",
        String::from_utf8_lossy(&without_overlaps.stderr)
    );

    let actual = project_bam(&bam, false, RecordFilter::default());
    assert_eq!(
        String::from_utf8(actual).unwrap(),
        String::from_utf8(without_overlaps.stdout).unwrap()
    );

    let with_overlaps = Command::new("samtools")
        .args(["mpileup", "-B", "-Q", "0", "-d", "0", "-A", "--ff", "0"])
        .arg(&bam)
        .output()
        .unwrap();
    assert!(
        with_overlaps.status.success(),
        "{}",
        String::from_utf8_lossy(&with_overlaps.stderr)
    );
    let actual = project_bam(&bam, true, RecordFilter::default());
    assert_eq!(
        String::from_utf8(actual).unwrap(),
        String::from_utf8(with_overlaps.stdout).unwrap()
    );
    let filtered_overlaps = Command::new("samtools")
        .args(["mpileup", "-B", "-Q", "0", "-d", "0", "--ff", "0x704"])
        .arg(&bam)
        .output()
        .unwrap();
    assert!(
        filtered_overlaps.status.success(),
        "{}",
        String::from_utf8_lossy(&filtered_overlaps.stderr)
    );
    let actual = project_bam(
        &bam,
        true,
        RecordFilter {
            flags: FlagFilter {
                skip_any_set: 0x704,
                ..FlagFilter::default()
            },
            include_anomalous_pairs: false,
            ..RecordFilter::default()
        },
    );
    assert_eq!(
        String::from_utf8(actual).unwrap(),
        String::from_utf8(filtered_overlaps.stdout).unwrap()
    );
    std::fs::remove_dir_all(scratch).unwrap();
}

fn project_bam(path: &Path, adjust_overlaps: bool, filter: RecordFilter) -> Vec<u8> {
    let mut reader = rsomics_bamio::open_with_workers(path, NonZeroUsize::MIN).unwrap();
    let header = reader.read_header().unwrap();
    let reference_names = header
        .reference_sequences()
        .keys()
        .map(ToString::to_string)
        .collect::<Vec<_>>();
    let reference_lengths = header
        .reference_sequences()
        .values()
        .map(|entry| usize::from(entry.length()) as u64)
        .collect::<Vec<_>>();
    let mut engine = PileupEngine::new(
        reference_lengths,
        PileupOptions {
            filter,
            adjust_overlaps,
            ..PileupOptions::default()
        },
    );
    let mut output = Vec::new();
    let mut record = RawRecord::default();

    loop {
        let size = read_record(reader.get_mut(), &mut record).unwrap();
        if size == 0 {
            break;
        }
        engine.push(record.clone()).unwrap();
        drain(&mut engine, &reference_names, &mut output);
    }
    engine.finish().unwrap();
    drain(&mut engine, &reference_names, &mut output);
    output
}

fn drain(engine: &mut PileupEngine, reference_names: &[String], output: &mut Vec<u8>) {
    engine
        .drain(|column| {
            let mut bases = Vec::new();
            let mut qualities = Vec::new();
            for entry in column.entries() {
                let record = entry.record();
                let projection = entry.projection();
                let reverse = record.flags() & 0x10 != 0;
                if projection.is_head {
                    bases.push(b'^');
                    bases.push(record.mapping_quality().saturating_add(33).min(126));
                }
                if projection.is_deletion {
                    bases.push(if projection.is_reference_skip {
                        if reverse { b'<' } else { b'>' }
                    } else {
                        b'*'
                    });
                } else {
                    let base = BASES[usize::from(record.seq_nibble(projection.qpos))];
                    bases.push(if reverse {
                        base.to_ascii_lowercase()
                    } else {
                        base
                    });
                }
                append_indel(&mut bases, entry, reverse);
                if projection.is_tail {
                    bases.push(b'$');
                }
                let quality = record
                    .quality_scores()
                    .get(projection.qpos)
                    .copied()
                    .unwrap_or(0);
                qualities.push(quality.saturating_add(33).min(126));
            }

            let name = &reference_names[column.reference_id() as usize];
            writeln!(
                output,
                "{name}\t{}\tN\t{}\t{}\t{}",
                column.position() + 1,
                column.len(),
                String::from_utf8_lossy(&bases),
                String::from_utf8_lossy(&qualities)
            )
            .unwrap();
            Ok::<_, ()>(())
        })
        .unwrap();
}

fn append_indel(output: &mut Vec<u8>, entry: ColumnEntry<'_>, reverse: bool) {
    let record = entry.record();
    let projection = entry.projection();
    if projection.indel > 0 {
        let cigar = entry.cigar().collect::<Vec<_>>();
        let following = &cigar[projection.cigar_index + 1..];
        let padded_length = following
            .iter()
            .take_while(|(kind, _)| matches!(kind, 1 | 6))
            .map(|(_, length)| *length as usize)
            .sum::<usize>();
        write!(output, "+{padded_length}").unwrap();

        let mut query_index = projection.qpos + 1;
        for &(kind, length) in following {
            match kind {
                1 => {
                    for _ in 0..length {
                        let base = BASES[usize::from(record.seq_nibble(query_index))];
                        output.push(if reverse {
                            base.to_ascii_lowercase()
                        } else {
                            base
                        });
                        query_index += 1;
                    }
                }
                6 => output.extend(std::iter::repeat_n(b'*', length as usize)),
                _ => break,
            }
        }
    } else if projection.indel < 0 {
        write!(output, "{}", projection.indel).unwrap();
        output.extend(std::iter::repeat_n(
            if reverse { b'n' } else { b'N' },
            (-projection.indel) as usize,
        ));
    }
}

fn samtools_version() -> Option<String> {
    let output = Command::new("samtools").arg("--version").output().ok()?;
    output.status.success().then(|| {
        String::from_utf8_lossy(&output.stdout)
            .lines()
            .next()
            .unwrap_or("")
            .to_owned()
    })
}

fn scratch_dir() -> PathBuf {
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    std::env::temp_dir().join(format!("rsomics-pileup-{}-{nonce}", std::process::id()))
}
