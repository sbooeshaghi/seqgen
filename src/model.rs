use anyhow::{bail, ensure, Context, Result};
use flate2::read::MultiGzDecoder;
use rand::Rng;
use rand_chacha::ChaCha8Rng;
use seqspec::{assay::Assay, region::Region};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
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
    pub start_shift: i64,
}

#[derive(Clone, Debug, Serialize)]
pub struct Resource {
    pub region: String,
    pub path: PathBuf,
    pub sha256: String,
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
            self.primer_start as i128 - self.length as i128 - self.start_shift as i128
        } else {
            self.primer_stop as i128 + self.start_shift as i128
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
        ensure!(
            flank_length <= 1_000_000,
            "flank length exceeds 1,000,000 bases"
        );
        let assay = Assay::from_bytes(&std::fs::read(path)?).context("cannot parse seqspec")?;
        let errors: Vec<_> = seqspec::seqspec_check::seqspec_check_structural(&assay)
            .into_iter()
            .filter(|e| e.severity == "error")
            .map(|e| e.error_message)
            .collect();
        ensure!(errors.is_empty(), "invalid seqspec:\n{}", errors.join("\n"));
        ensure!(!assay.sequence_spec.is_empty(), "seqspec has no reads");
        let mut layout = Self {
            assay,
            segments: BTreeMap::new(),
            reads: vec![],
            resources: vec![],
            flank_length,
        };
        let base = path.parent().unwrap_or(Path::new("."));
        let mut used = BTreeSet::new();
        for root in &layout.assay.library_spec {
            let mut cursor = flank_length;
            let mut segments = Vec::new();
            flatten(
                root,
                base,
                overrides,
                &mut used,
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
        for key in overrides.keys() {
            ensure!(used.contains(key), "unused onlist override: {key}");
        }
        for read in &layout.assay.sequence_spec {
            ensure!(
                read.min_len > 0 && read.min_len == read.max_len,
                "read {}: v0.1 requires a positive fixed length",
                read.read_id
            );
            ensure!(read.min_len <= 1_000_000, "read too long: {}", read.read_id);
            let segments = layout
                .segments
                .get(&read.modality)
                .context("missing modality")?;
            let primer = segments
                .iter()
                .find(|s| s.id == read.primer_id)
                .context("read primer must be a leaf region")?;
            ensure!(
                matches!(primer.sequence, Sequence::Fixed(_)),
                "read primer must have a concrete fixed sequence"
            );
            ensure!(
                matches!(read.strand.as_str(), "pos" | "neg"),
                "invalid read strand"
            );
            let plan = ReadPlan {
                id: read.read_id.clone(),
                modality: read.modality.clone(),
                primer: read.primer_id.clone(),
                primer_start: primer.start,
                primer_stop: primer.stop,
                negative: read.strand == "neg",
                length: read.min_len as usize,
                start_shift: 0,
            };
            let (_, stop) = plan
                .window()
                .with_context(|| format!("read {}", read.read_id))?;
            ensure!(
                stop <= segments.last().context("empty modality")?.stop + flank_length,
                "read {} extends beyond the molecule",
                read.read_id
            );
            layout.reads.push(plan);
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

fn flatten(
    region: &Region,
    base: &Path,
    overrides: &BTreeMap<String, PathBuf>,
    used: &mut BTreeSet<String>,
    cursor: &mut usize,
    segments: &mut Vec<Segment>,
    resources: &mut Vec<Resource>,
) -> Result<()> {
    ensure!(
        region.min_len > 0 && region.min_len == region.max_len,
        "region {}: v0.1 requires positive fixed lengths",
        region.region_id
    );
    ensure!(
        region.max_len <= 10_000_000,
        "region too long: {}",
        region.region_id
    );
    if !region.regions.is_empty() {
        for child in &region.regions {
            flatten(child, base, overrides, used, cursor, segments, resources)?;
        }
        return Ok(());
    }
    let length = region.min_len as usize;
    let sequence = match region.sequence_type.as_str() {
        "fixed" => Sequence::Fixed(
            dna(&region.sequence).with_context(|| format!("fixed region {}", region.region_id))?,
        ),
        "random" => Sequence::Random(length),
        "onlist" => {
            let list = region
                .onlist
                .as_ref()
                .context("onlist region has no resource")?;
            let path = if let Some(path) = overrides.get(&region.region_id) {
                used.insert(region.region_id.clone());
                path.clone()
            } else {
                ensure!(
                    list.urltype == "local",
                    "onlist {} is not local; supply --onlist {}=PATH",
                    region.region_id,
                    region.region_id
                );
                base.join(if list.url.is_empty() {
                    &list.filename
                } else {
                    &list.url
                })
            };
            ensure!(
                std::fs::metadata(&path)?.len() <= 256 * 1024 * 1024,
                "onlist file exceeds 256 MiB"
            );
            let bytes =
                std::fs::read(&path).with_context(|| format!("onlist {}", path.display()))?;
            if !list.md5.is_empty() {
                ensure!(
                    format!("{:x}", md5::compute(&bytes)).eq_ignore_ascii_case(&list.md5),
                    "onlist MD5 mismatch: {}",
                    path.display()
                );
            }
            resources.push(Resource {
                region: region.region_id.clone(),
                path: path.canonicalize()?,
                sha256: crate::digest(&bytes),
            });
            let mut decoded = Vec::new();
            if bytes.starts_with(&[0x1f, 0x8b]) {
                MultiGzDecoder::new(bytes.as_slice())
                    .take(256 * 1024 * 1024 + 1)
                    .read_to_end(&mut decoded)?;
                ensure!(
                    decoded.len() <= 256 * 1024 * 1024,
                    "decompressed onlist exceeds 256 MiB"
                );
            } else {
                decoded = bytes;
            }
            let mut entries = BTreeSet::new();
            for line in std::str::from_utf8(&decoded)?
                .lines()
                .filter(|s| !s.trim().is_empty())
            {
                let entry = dna(line.trim()).context(
                    "onlist must contain one A/C/G/T sequence per line, without a header",
                )?;
                ensure!(
                    entry.len() == length,
                    "onlist entry length disagrees with region {}",
                    region.region_id
                );
                entries.insert(entry);
            }
            ensure!(!entries.is_empty(), "empty onlist");
            Sequence::Onlist(entries.into_iter().collect())
        }
        kind => bail!(
            "unsupported leaf sequence type {kind} in {}",
            region.region_id
        ),
    };
    let start = *cursor;
    *cursor = cursor
        .checked_add(length)
        .context("molecule length overflow")?;
    let primer = region
        .region_type
        .values()
        .iter()
        .any(|s| s.contains("primer"));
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
