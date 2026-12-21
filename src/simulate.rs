use crate::model::{dna, offlist, random_sequence, reverse_complement, Layout, ReadPlan, Sequence};
use crate::profile::{Case, Error};
use anyhow::{ensure, Context, Result};
use rand_chacha::ChaCha8Rng;
use serde::Serialize;
use std::collections::BTreeMap;

pub type Molecules = BTreeMap<String, Vec<u8>>;

#[derive(Clone, Debug, Serialize)]
pub struct Edit {
    pub modality: String,
    pub start: usize,
    pub stop: usize,
    pub removed: String,
    pub inserted: String,
}

#[derive(Clone, Debug, Serialize)]
pub struct SourceInterval {
    pub start: usize,
    pub stop: usize,
    pub source: String,
}

#[derive(Clone, Debug, Serialize)]
pub struct Observation {
    pub read: String,
    pub baseline: String,
    pub sequence: String,
    pub changed: bool,
    pub geometry: ReadPlan,
    pub same_window_reverse_complement: bool,
    pub sources: Vec<SourceInterval>,
}

#[derive(Debug, Serialize)]
pub struct Outcome {
    pub edit: Option<Edit>,
    pub reads: Vec<Observation>,
    pub donor_molecules: Option<BTreeMap<String, String>>,
}

pub fn strings(molecules: &Molecules) -> BTreeMap<String, String> {
    molecules
        .iter()
        .map(|(m, s)| {
            (
                m.clone(),
                String::from_utf8(s.clone()).expect("canonical DNA"),
            )
        })
        .collect()
}

pub fn perfect(layout: &Layout, molecules: &Molecules) -> Result<Outcome> {
    render(
        layout,
        molecules,
        &layout.reads,
        &BTreeMap::new(),
        None,
        None,
    )
}

pub(crate) fn render(
    layout: &Layout,
    baseline: &Molecules,
    reads: &[ReadPlan],
    overrides: &BTreeMap<String, (Vec<u8>, Vec<SourceInterval>)>,
    edit: Option<Edit>,
    donor_molecules: Option<BTreeMap<String, String>>,
) -> Result<Outcome> {
    let mut molecules = baseline.clone();
    if let Some(edit) = &edit {
        molecules
            .get_mut(&edit.modality)
            .context("missing molecule")?
            .splice(edit.start..edit.stop, edit.inserted.bytes());
    }
    let observations = reads
        .iter()
        .map(|read| {
            let original = layout.read(&read.id)?.project(&baseline[&read.modality])?;
            let (sequence, sources) = match overrides.get(&read.id) {
                Some(value) => value.clone(),
                None => (
                    read.project(&molecules[&read.modality])?,
                    vec![SourceInterval {
                        start: 0,
                        stop: read.length,
                        source: "recipient".into(),
                    }],
                ),
            };
            let changed = sequence != original;
            Ok(Observation {
                read: read.id.clone(),
                baseline: String::from_utf8(original)?,
                sequence: String::from_utf8(sequence)?,
                changed,
                geometry: read.clone(),
                same_window_reverse_complement: sources
                    .iter()
                    .any(|s| s.source == "recipient-same-window-reverse-complement"),
                sources,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(Outcome {
        edit,
        reads: observations,
        donor_molecules,
    })
}

pub fn apply(
    layout: &Layout,
    baseline: &Molecules,
    donor: &Molecules,
    case: &Case,
    rng: &mut ChaCha8Rng,
) -> Result<Outcome> {
    let read = layout.read(&case.read)?;
    let source = &baseline[&read.modality];
    let mut reads = layout.reads.clone();
    let mut overrides = BTreeMap::new();
    let mut donor_record = None;
    let mut splice: Option<(usize, usize, Vec<u8>)> = None;
    let target = |id: &str| layout.observed_segment(read, id);
    match &case.error {
        Error::Substitution { region, offset } => {
            let segment = target(region)?;
            ensure!(
                *offset < segment.stop - segment.start,
                "substitution offset outside region"
            );
            let position = segment.start + offset;
            let replacement = match source[position] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
            splice = Some((position, position + 1, vec![replacement]));
        }
        Error::IncorrectBarcode { region } => {
            let segment = target(region)?;
            let Sequence::Onlist(entries) = &segment.sequence else {
                anyhow::bail!("incorrect-barcode requires an onlist region")
            };
            splice = Some((segment.start, segment.stop, offlist(entries)?));
        }
        Error::Insertion {
            region,
            offset,
            base,
        } => {
            let segment = target(region)?;
            ensure!(
                *offset < segment.stop - segment.start,
                "insertion offset outside region"
            );
            let inserted = dna(base)?;
            ensure!(
                inserted.len() == 1,
                "insertion requires one base; use multi-base-insertion for longer sequences"
            );
            splice = Some((segment.start + offset, segment.start + offset, inserted));
        }
        Error::Deletion { region, offset } => {
            let segment = target(region)?;
            ensure!(
                *offset < segment.stop - segment.start,
                "deletion offset outside region"
            );
            splice = Some((segment.start + offset, segment.start + offset + 1, vec![]));
        }
        Error::MultiBaseInsertion { before, sequence } => {
            let segment = target(before)?;
            let inserted = dna(sequence)?;
            ensure!(
                inserted.len() >= 2 && inserted.len() <= 1_000_000,
                "multi-base insertion length must be 2..=1,000,000"
            );
            splice = Some((segment.start, segment.start, inserted));
        }
        Error::MultiBaseDeletion { region } => {
            let segment = target(region)?;
            ensure!(
                segment.stop - segment.start >= 2,
                "multi-base deletion requires a region of at least two bases"
            );
            splice = Some((segment.start, segment.stop, vec![]));
        }
        Error::RegionSwap { first, second } => {
            let first = target(first)?;
            let second = target(second)?;
            ensure!(
                first.stop == second.start,
                "regions must be adjacent and given in molecule order"
            );
            let inserted = [
                &source[second.start..second.stop],
                &source[first.start..first.stop],
            ]
            .concat();
            splice = Some((first.start, second.stop, inserted));
        }
        Error::RegionReverseComplement { region } => {
            let segment = target(region)?;
            splice = Some((
                segment.start,
                segment.stop,
                reverse_complement(&source[segment.start..segment.stop]),
            ));
        }
        Error::RegionDuplication { region } => {
            let segment = target(region)?;
            splice = Some((
                segment.stop,
                segment.stop,
                source[segment.start..segment.stop].to_vec(),
            ));
        }
        Error::ReadReverseComplement => {
            let sequence = reverse_complement(&read.project(source)?);
            overrides.insert(
                read.id.clone(),
                (
                    sequence,
                    vec![SourceInterval {
                        start: 0,
                        stop: read.length,
                        source: "recipient-same-window-reverse-complement".into(),
                    }],
                ),
            );
        }
        Error::StartShift { bases } => {
            ensure!(
                *bases != 0 && bases.unsigned_abs() <= 1_000_000,
                "start shift must be nonzero and at most 1,000,000 bases"
            );
            let shifted = reads.iter_mut().find(|r| r.id == read.id).unwrap();
            shifted.start_shift = *bases;
        }
        Error::Truncation { length } => {
            ensure!(
                *length > 0 && *length < read.length,
                "truncation length must be positive and shorter than the declared read"
            );
            reads.iter_mut().find(|r| r.id == read.id).unwrap().length = *length;
        }
        Error::Chimera { junction } => {
            ensure!(
                *junction > 0 && *junction < read.length,
                "chimera junction must be inside the read"
            );
            let first = read.project(source)?;
            let second = read.project(&donor[&read.modality])?;
            overrides.insert(
                read.id.clone(),
                (
                    [&first[..*junction], &second[*junction..]].concat(),
                    vec![
                        SourceInterval {
                            start: 0,
                            stop: *junction,
                            source: "recipient".into(),
                        },
                        SourceInterval {
                            start: *junction,
                            stop: read.length,
                            source: "donor".into(),
                        },
                    ],
                ),
            );
            donor_record = Some(strings(donor));
        }
        Error::ForeignRead => {
            overrides.insert(
                read.id.clone(),
                (
                    random_sequence(read.length, rng),
                    vec![SourceInterval {
                        start: 0,
                        stop: read.length,
                        source: "synthetic-uniform-foreign".into(),
                    }],
                ),
            );
        }
        Error::AlternatePrimer { primer } => {
            ensure!(
                *primer != read.primer,
                "alternate primer must differ from the original primer"
            );
            let segment = layout.segment(read, primer)?;
            ensure!(
                segment.primer || layout.is_read_primer(&read.modality, primer),
                "alternate target is not a declared primer"
            );
            ensure!(
                matches!(segment.sequence, Sequence::Fixed(_)),
                "alternate primer must have a concrete fixed sequence"
            );
            let changed = reads.iter_mut().find(|r| r.id == read.id).unwrap();
            changed.primer = primer.clone();
            changed.primer_start = segment.start;
            changed.primer_stop = segment.stop;
        }
    }
    let edit = if let Some((start, stop, inserted)) = splice {
        let delta = inserted.len() as i64 - (stop - start) as i64;
        for plan in reads.iter_mut().filter(|r| r.modality == read.modality) {
            if stop <= plan.primer_start {
                plan.primer_start = add_signed(plan.primer_start, delta)?;
                plan.primer_stop = add_signed(plan.primer_stop, delta)?;
            } else {
                ensure!(
                    start >= plan.primer_stop,
                    "edit overlaps primer {} used by read {}",
                    plan.primer,
                    plan.id
                );
            }
        }
        Some(Edit {
            modality: read.modality.clone(),
            start,
            stop,
            removed: String::from_utf8(source[start..stop].to_vec())?,
            inserted: String::from_utf8(inserted)?,
        })
    } else {
        None
    };
    render(layout, baseline, &reads, &overrides, edit, donor_record)
}

fn add_signed(value: usize, delta: i64) -> Result<usize> {
    let result = value as i128 + delta as i128;
    ensure!(
        result >= 0 && result <= usize::MAX as i128,
        "operation extends before available molecule"
    );
    Ok(result as usize)
}
