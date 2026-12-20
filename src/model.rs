use anyhow::{bail, ensure, Context, Result};
use rand::Rng;
use rand_chacha::ChaCha8Rng;
use seqspec::{assay::Assay, region::Region};
use serde::Serialize;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

#[derive(Clone, Debug)]
pub enum Sequence {
    Fixed(Vec<u8>),
    Random(usize),
    Onlist(Vec<Vec<u8>>),
}

#[derive(Clone, Debug)]
pub struct Segment {
    pub id: String,
    pub start: usize,
    pub stop: usize,
    pub primer: bool,
    pub sequence: Sequence,
}

#[derive(Clone, Debug, Serialize, PartialEq)]
pub struct ReadPlan {
    pub id: String,
    pub modality: String,
    pub primer: String,
    pub primer_start: usize,
    pub primer_stop: usize,
    pub negative: bool,
    pub length: usize,
    #[serde(skip_serializing_if = "is_zero")]
    pub offset: usize,
    pub start_shift: i64,
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

#[derive(Clone, Debug, Serialize)]
pub struct Resource {
    pub region: String,
    pub path: PathBuf,
    pub sha256: String,
}

/// Optional choices shared by every tuple and error scenario in a run.
#[derive(Clone, Debug, Default)]
pub struct LayoutOptions {
    pub region_lengths: BTreeMap<String, usize>,
    pub read_lengths: BTreeMap<String, usize>,
    pub onlists: BTreeMap<String, PathBuf>,
    pub onlist_dir: Option<PathBuf>,
}

#[derive(Clone, Debug)]
pub struct Layout {
    pub assay: Assay,
    pub segments: BTreeMap<String, Vec<Segment>>,
    pub reads: Vec<ReadPlan>,
    pub resources: Vec<Resource>,
    pub flank_length: usize,
}

pub fn dna(sequence: &str) -> Result<Vec<u8>> {
    ensure!(!sequence.is_empty(), "sequence must not be empty");
    ensure!(
        sequence.bytes().all(|b| b"ACGT".contains(&b)),
        "expected uppercase A/C/G/T: {sequence}"
    );
    Ok(sequence.as_bytes().to_vec())
}

pub fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => unreachable!("compiled sequences are canonical DNA"),
        })
        .collect()
}

pub fn random_sequence(length: usize, rng: &mut ChaCha8Rng) -> Vec<u8> {
    (0..length)
        .map(|_| b"ACGT"[rng.random_range(0..4)])
        .collect()
}

impl ReadPlan {
    pub fn window(&self) -> Result<(usize, usize)> {
        let start = if self.negative {
            self.primer_start as i128
                - self.length as i128
                - self.offset as i128
                - self.start_shift as i128
        } else {
            self.primer_stop as i128 + self.offset as i128 + self.start_shift as i128
        };
        ensure!(
            start >= 0 && start + self.length as i128 <= usize::MAX as i128,
            "read extends before the available molecule or overflows coordinates"
        );
        Ok((start as usize, start as usize + self.length))
    }

    pub fn project(&self, molecule: &[u8]) -> Result<Vec<u8>> {
        let (start, stop) = self.window()?;
        let sequence = molecule.get(start..stop).context(
            "read extends beyond available molecule; supply explicit --flank-length if appropriate",
        )?;
        Ok(if self.negative {
            reverse_complement(sequence)
        } else {
            sequence.to_vec()
        })
    }
}

impl Layout {
    pub fn load(
        path: &Path,
        flank_length: usize,
        overrides: &BTreeMap<String, PathBuf>,
    ) -> Result<Self> {
        Self::load_with_options(
            path,
            flank_length,
            LayoutOptions {
                onlists: overrides.clone(),
                ..Default::default()
            },
        )
    }

    pub fn load_with_options(
        path: &Path,
        flank_length: usize,
        mut options: LayoutOptions,
    ) -> Result<Self> {
        ensure!(
            flank_length <= 1_000_000,
            "flank length exceeds 1,000,000 bases"
        );
        let assay = seqspec::utils::load_spec_path(path).context("cannot parse seqspec")?;
        let errors: Vec<_> = seqspec::seqspec_check::seqspec_check_structural(&assay)
            .into_iter()
            .filter(|e| e.severity == "error")
            .map(|e| e.error_message)
            .collect();
        ensure!(errors.is_empty(), "invalid seqspec:\n{}", errors.join("\n"));
        ensure!(!assay.sequence_spec.is_empty(), "seqspec has no reads");
        if let Some(dir) = &options.onlist_dir {
            ensure!(
                dir.is_dir(),
                "--onlist-dir is not a directory: {}",
                dir.display()
            );
        }
        let mut layout = Self {
            assay,
            segments: BTreeMap::new(),
            reads: vec![],
            resources: vec![],
            flank_length,
        };
        let base = path.parent().unwrap_or(Path::new("."));
        for root in &layout.assay.library_spec {
            let mut cursor = flank_length;
            let mut segments = Vec::new();
            flatten(
                root,
                base,
                &mut options,
                &mut cursor,
                &mut segments,
                &mut layout.resources,
            )?;
            ensure!(cursor <= 10_000_000, "molecule exceeds 10,000,000 bases");
            ensure!(
                layout
                    .segments
                    .insert(root.region_id.clone(), segments)
                    .is_none(),
                "duplicate modality"
            );
        }
        if let Some(id) = options.onlists.keys().next() {
            bail!("unused onlist override: {id}");
        }
        if let Some(id) = options.region_lengths.keys().next() {
            bail!("--region-length requires a leaf region: {id}");
        }
        for read in &layout.assay.sequence_spec {
            let segments = layout
                .segments
                .get(&read.modality)
                .context("missing modality")?;
            let (primer_start, primer_stop) = primer_span(&layout.assay, read, segments)?;
            ensure!(
                matches!(read.strand.as_str(), "pos" | "neg"),
                "invalid read strand"
            );
            // Synthetic flanks are available to edits, not part of the nominal design.
            let end = segments.last().context("empty modality")?.stop;
            let negative = read.strand == "neg";
            let available = if negative {
                primer_start - flank_length
            } else {
                end - primer_stop
            };
            let offset = usize::try_from(read.offset).context("invalid read offset")?;
            let available = available.checked_sub(offset).with_context(|| {
                format!(
                    "read {}: offset {offset} exceeds available sequence ({available})",
                    read.read_id
                )
            })?;
            let range = length_range(&read.read_id, read.min_len, read.max_len)?;
            let length = options
                .read_lengths
                .remove(&read.read_id)
                .unwrap_or_else(|| available.min(*range.end()));
            ensure!(
                range.contains(&length),
                "read {}: length {length} is outside {range:?} ({available} bases available)",
                read.read_id
            );
            ensure!(length <= 1_000_000, "read too long: {}", read.read_id);
            ensure!(
                length <= available,
                "read {} extends beyond the molecule: {length} requested, {available} available",
                read.read_id
            );
            let plan = ReadPlan {
                id: read.read_id.clone(),
                modality: read.modality.clone(),
                primer: read.primer_id.clone(),
                primer_start,
                primer_stop,
                negative,
                length,
                offset,
                start_shift: 0,
            };
            layout.reads.push(plan);
        }
        if let Some(id) = options.read_lengths.keys().next() {
            bail!("unknown --read-length ID: {id}");
        }
        Ok(layout)
    }

    pub fn realize(&self, rng: &mut ChaCha8Rng) -> BTreeMap<String, Vec<u8>> {
        self.segments
            .iter()
            .map(|(modality, segments)| {
                let mut molecule = random_sequence(self.flank_length, rng);
                for segment in segments {
                    match &segment.sequence {
                        Sequence::Fixed(s) => molecule.extend(s),
                        Sequence::Random(n) => molecule.extend(random_sequence(*n, rng)),
                        Sequence::Onlist(entries) => {
                            molecule.extend(&entries[rng.random_range(0..entries.len())])
                        }
                    }
                }
                molecule.extend(random_sequence(self.flank_length, rng));
                (modality.clone(), molecule)
            })
            .collect()
    }

    pub fn read(&self, id: &str) -> Result<&ReadPlan> {
        self.reads
            .iter()
            .find(|r| r.id == id)
            .with_context(|| format!("unknown read: {id}"))
    }

    pub(crate) fn is_read_primer(&self, modality: &str, id: &str) -> bool {
        self.reads
            .iter()
            .any(|read| read.modality == modality && read.primer == id)
    }

    pub fn segment(&self, read: &ReadPlan, id: &str) -> Result<&Segment> {
        self.segments[&read.modality]
            .iter()
            .find(|s| s.id == id)
            .with_context(|| format!("unknown leaf region {id} in {}", read.modality))
    }

    pub fn observed_segment(&self, read: &ReadPlan, id: &str) -> Result<&Segment> {
        let segment = self.segment(read, id)?;
        let (start, stop) = read.window()?;
        ensure!(
            segment.start >= start && segment.stop <= stop,
            "region {id} is not fully covered by {}",
            read.id
        );
        Ok(segment)
    }
}

// Segments have resolved lengths and include the synthetic left flank. A
// joined primer occupies the entire contiguous run of its fixed leaves.
fn primer_span(
    assay: &Assay,
    read: &seqspec::read::Read,
    segments: &[Segment],
) -> Result<(usize, usize)> {
    let library = assay
        .library_spec
        .iter()
        .find(|r| r.region_id == read.modality)
        .context("missing modality")?;
    let primer = library
        .get_region_by_id(&read.primer_id)
        .pop()
        .context("missing read primer")?;
    let leaves = primer.get_leaves();
    let first = leaves.first().context("empty primer")?;
    let start = segments
        .iter()
        .position(|s| s.id == first.region_id)
        .context("missing primer segment")?;
    let span = segments
        .get(start..start + leaves.len())
        .context("incomplete primer")?;
    ensure!(
        span.iter()
            .zip(&leaves)
            .all(|(segment, leaf)| segment.id == leaf.region_id
                && matches!(segment.sequence, Sequence::Fixed(_))),
        "read primer must have a concrete fixed sequence"
    );
    Ok((span[0].start, span[span.len() - 1].stop))
}

fn length_range(id: &str, min: i64, max: i64) -> Result<std::ops::RangeInclusive<usize>> {
    ensure!(
        min >= 0 && max >= min && max > 0,
        "{id}: invalid length range {min}..={max}; a positive length is required"
    );
    Ok(usize::try_from(min.max(1))?..=usize::try_from(max)?)
}

fn flatten(
    region: &Region,
    base: &Path,
    options: &mut LayoutOptions,
    cursor: &mut usize,
    segments: &mut Vec<Segment>,
    resources: &mut Vec<Resource>,
) -> Result<()> {
    let id = &region.region_id;
    let range = length_range(id, region.min_len, region.max_len)?;
    if !region.regions.is_empty() {
        let start = *cursor;
        for child in &region.regions {
            flatten(child, base, options, cursor, segments, resources)?;
        }
        ensure!(
            range.contains(&(*cursor - start)),
            "joined region {id} is outside {range:?}"
        );
        return Ok(());
    }

    let requested = options.region_lengths.remove(id);
    if let Some(n) = requested {
        ensure!(
            range.contains(&n),
            "region {id}: length {n} is outside {range:?}"
        );
    }
    let sequence = match region.sequence_type.as_str() {
        "fixed" => {
            let bases = dna(&region.sequence).with_context(|| format!("fixed region {id}"))?;
            ensure!(
                requested.is_none_or(|n| n == bases.len()),
                "fixed region {id} has length {}",
                bases.len()
            );
            Sequence::Fixed(bases)
        }
        "random" => Sequence::Random(requested.unwrap_or(*range.end())),
        "onlist" => {
            let (resource, entries) = crate::onlist::load(
                region,
                base,
                options.onlists.remove(id),
                options.onlist_dir.as_deref(),
                requested,
            )
            .with_context(|| format!("onlist region {id}"))?;
            resources.push(resource);
            Sequence::Onlist(entries)
        }
        kind => bail!("unsupported leaf sequence type {kind} in {id}"),
    };
    let length = match &sequence {
        Sequence::Fixed(bases) => bases.len(),
        Sequence::Random(n) => *n,
        Sequence::Onlist(entries) => entries[0].len(),
    };
    ensure!(
        range.contains(&length),
        "region {id}: length {length} is outside {range:?}"
    );
    ensure!(length <= 10_000_000, "region too long: {id}");
    let start = *cursor;
    *cursor = cursor
        .checked_add(length)
        .context("molecule length overflow")?;
    let terms = region.region_type.terms();
    let primer = terms.contains("RGN:technical:primer") || terms.contains("primer");
    segments.push(Segment {
        id: region.region_id.clone(),
        start,
        stop: *cursor,
        primer,
        sequence,
    });
    Ok(())
}

pub fn offlist(entries: &[Vec<u8>]) -> Result<Vec<u8>> {
    let mut candidate = vec![b'A'; entries[0].len()];
    loop {
        if entries.binary_search(&candidate).is_err() {
            return Ok(candidate);
        }
        let mut carry = true;
        for base in candidate.iter_mut().rev() {
            if *base == b'T' {
                *base = b'A';
            } else {
                *base = match *base {
                    b'A' => b'C',
                    b'C' => b'G',
                    _ => b'T',
                };
                carry = false;
                break;
            }
        }
        ensure!(
            !carry,
            "onlist contains every possible sequence; no incorrect barcode exists"
        );
    }
}
