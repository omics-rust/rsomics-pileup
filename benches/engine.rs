use std::error::Error;
use std::hint::black_box;

use rsomics_bamio::raw::RawRecord;
use rsomics_pileup::{BaqOptions, PileupEngine, PileupError, PileupOptions};

const READ_LENGTH: usize = 150;
const REGION_LENGTH: usize = 100_000;

fn main() -> Result<(), Box<dyn Error>> {
    let mut arguments = std::env::args().skip(1).filter(|value| value != "--bench");
    let depth = arguments
        .next()
        .map(|value| value.parse())
        .transpose()?
        .unwrap_or(250usize);
    let partial_baq = arguments.next().as_deref() == Some("partial");
    let read_count = REGION_LENGTH
        .checked_mul(depth)
        .unwrap()
        .div_ceil(READ_LENGTH);
    let template = template_record()?;
    let mut engine = PileupEngine::new(
        [u64::try_from(REGION_LENGTH + READ_LENGTH).unwrap()],
        PileupOptions::default(),
    );
    let mut columns = 0usize;
    let mut entries = 0usize;

    for index in 0..read_count {
        let mut record = template.clone();
        let start = index
            .checked_mul(REGION_LENGTH)
            .unwrap()
            .checked_div(read_count)
            .unwrap();
        record.set_alignment_start(i32::try_from(start).unwrap());
        engine.push(record)?;
        drain(&mut engine, partial_baq, &mut columns, &mut entries)?;
    }
    engine.finish()?;
    drain(&mut engine, partial_baq, &mut columns, &mut entries)?;

    black_box((columns, entries));
    println!(
        "depth={depth}\treads={read_count}\tcolumns={columns}\tentries={entries}\tpartial_baq={partial_baq}"
    );
    Ok(())
}

fn drain(
    engine: &mut PileupEngine,
    partial_baq: bool,
    columns: &mut usize,
    entries: &mut usize,
) -> Result<(), PileupError> {
    if partial_baq {
        engine.drain_with(|context| {
            context.apply_partial_baq(500, BaqOptions::default(), |_, _, _| {
                Err(PileupError::Failed)
            })?;
            let column = context.column();
            *columns += 1;
            *entries += column.len();
            Ok(())
        })
    } else {
        engine.drain(|column| {
            *columns += 1;
            *entries += column.len();
            Ok(())
        })
    }
}

fn template_record() -> Result<RawRecord, Box<dyn Error>> {
    let name = b"bench";
    let mut payload =
        Vec::with_capacity(32 + name.len() + 1 + 4 + READ_LENGTH.div_ceil(2) + READ_LENGTH);
    payload.extend_from_slice(&0i32.to_le_bytes());
    payload.extend_from_slice(&0i32.to_le_bytes());
    payload.push(u8::try_from(name.len() + 1)?);
    payload.push(60);
    payload.extend_from_slice(&0u16.to_le_bytes());
    payload.extend_from_slice(&1u16.to_le_bytes());
    payload.extend_from_slice(&0u16.to_le_bytes());
    payload.extend_from_slice(&u32::try_from(READ_LENGTH)?.to_le_bytes());
    payload.extend_from_slice(&(-1i32).to_le_bytes());
    payload.extend_from_slice(&(-1i32).to_le_bytes());
    payload.extend_from_slice(&0i32.to_le_bytes());
    payload.extend_from_slice(name);
    payload.push(0);
    payload.extend_from_slice(&(u32::try_from(READ_LENGTH)? << 4).to_le_bytes());
    payload.extend(std::iter::repeat_n(0x11, READ_LENGTH.div_ceil(2)));
    payload.extend(std::iter::repeat_n(40, READ_LENGTH));
    Ok(RawRecord::try_from(payload)?)
}
