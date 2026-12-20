use crate::model::{Layout, Sequence};
use anyhow::{ensure, Result};
use serde::{Deserialize, Serialize};

fn default_fraction() -> f64 {
    0.1
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Case {
    pub read: String,
    #[serde(default = "default_fraction")]
    pub fraction: f64,
    pub error: Error,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Profile {
    pub errors: Vec<Case>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "kebab-case", deny_unknown_fields)]
pub enum Error {
    Substitution {
        region: String,
        offset: usize,
    },
    IncorrectBarcode {
        region: String,
    },
    Insertion {
        region: String,
        offset: usize,
        base: String,
    },
    Deletion {
        region: String,
        offset: usize,
    },
    MultiBaseInsertion {
        before: String,
        sequence: String,
    },
    MultiBaseDeletion {
        region: String,
    },
    RegionSwap {
        first: String,
        second: String,
    },
    RegionReverseComplement {
        region: String,
    },
    RegionDuplication {
        region: String,
    },
    ReadReverseComplement,
    StartShift {
        bases: i64,
    },
    Truncation {
        length: usize,
    },
    Chimera {
        junction: usize,
    },
    ForeignRead,
    AlternatePrimer {
        primer: String,
    },
}

pub const KINDS: [&str; 15] = [
    "substitution",
    "incorrect-barcode",
    "insertion",
    "deletion",
    "multi-base-insertion",
    "multi-base-deletion",
    "region-swap",
    "region-reverse-complement",
    "region-duplication",
    "read-reverse-complement",
    "start-shift",
    "truncation",
    "chimera",
    "foreign-read",
    "alternate-primer",
];
pub const IDS: [&str; 15] = [
    "sequence_substitution",
    "sequence_replacement",
    "sequence_insertion",
    "sequence_deletion",
    "region_insertion",
    "region_deletion",
    "region_permutation",
    "region_orientation_flip",
    "region_duplication",
    "orientation_reversal",
    "projection_start_shift",
    "read_truncation",
    "chimera",
    "foreign_source_read",
    "projection_anchor_selection",
];

impl Error {
    pub fn index(&self) -> usize {
        match self {
            Self::Substitution { .. } => 0,
            Self::IncorrectBarcode { .. } => 1,
            Self::Insertion { .. } => 2,
            Self::Deletion { .. } => 3,
            Self::MultiBaseInsertion { .. } => 4,
            Self::MultiBaseDeletion { .. } => 5,
            Self::RegionSwap { .. } => 6,
            Self::RegionReverseComplement { .. } => 7,
            Self::RegionDuplication { .. } => 8,
            Self::ReadReverseComplement => 9,
            Self::StartShift { .. } => 10,
            Self::Truncation { .. } => 11,
            Self::Chimera { .. } => 12,
            Self::ForeignRead => 13,
            Self::AlternatePrimer { .. } => 14,
        }
    }
    pub fn kind(&self) -> &'static str {
        KINDS[self.index()]
    }
    pub fn operator_id(&self) -> String {
        format!("ERR:operator:{}", IDS[self.index()])
    }
}

#[derive(Debug, Serialize)]
pub struct Skipped {
    pub kind: String,
    pub reason: String,
}

pub fn validate_case(layout: &Layout, case: &Case) -> Result<()> {
    ensure!(
        case.fraction.is_finite() && case.fraction > 0.0 && case.fraction <= 1.0,
        "fraction must be in (0, 1]"
    );
    let mut rng = crate::rng(0, "validation", 0);
    let molecules = layout.realize(&mut rng);
    let donor = layout.realize(&mut rng);
    crate::simulate::apply(layout, &molecules, &donor, case, &mut rng)?;
    Ok(())
}

/// One valid, deterministic target per family; applicability is not detectability.
pub fn known_errors(layout: &Layout, fraction: f64) -> (Vec<Case>, Vec<Skipped>) {
    let mut found: Vec<Option<Case>> = vec![None; KINDS.len()];
    let mut reasons = vec!["no suitable target in the declared reads".to_owned(); KINDS.len()];
    for read in &layout.reads {
        let Ok((start, stop)) = read.window() else {
            continue;
        };
        let covered: Vec<_> = layout.segments[&read.modality]
            .iter()
            .filter(|s| s.start >= start && s.stop <= stop)
            .collect();
        let mut candidates = vec![
            Error::ReadReverseComplement,
            Error::StartShift { bases: 1 },
            Error::Truncation {
                length: read.length.saturating_sub(1),
            },
            Error::Chimera {
                junction: read.length / 2,
            },
            Error::ForeignRead,
        ];
        for segment in &covered {
            let id = &segment.id;
            if matches!(segment.sequence, Sequence::Fixed(_)) {
                candidates.push(Error::Substitution {
                    region: id.clone(),
                    offset: 0,
                });
            }
            if matches!(segment.sequence, Sequence::Onlist(_)) {
                candidates.push(Error::IncorrectBarcode { region: id.clone() });
            }
            candidates.extend([
                Error::Insertion {
                    region: id.clone(),
                    offset: 0,
                    base: "A".into(),
                },
                Error::Deletion {
                    region: id.clone(),
                    offset: 0,
                },
                Error::MultiBaseInsertion {
                    before: id.clone(),
                    sequence: "ACGTACGT".into(),
                },
                Error::MultiBaseDeletion { region: id.clone() },
                Error::RegionReverseComplement { region: id.clone() },
                Error::RegionDuplication { region: id.clone() },
            ]);
        }
        for pair in covered.windows(2) {
            candidates.push(Error::RegionSwap {
                first: pair[0].id.clone(),
                second: pair[1].id.clone(),
            });
        }
        for primer in &layout.segments[&read.modality] {
            if primer.id != read.primer && layout.is_read_primer(&read.modality, &primer.id) {
                candidates.push(Error::AlternatePrimer {
                    primer: primer.id.clone(),
                });
            }
        }
        for error in candidates {
            let index = error.index();
            if found[index].is_some() {
                continue;
            }
            let case = Case {
                read: read.id.clone(),
                fraction,
                error,
            };
            match validate_case(layout, &case) {
                Ok(()) => found[index] = Some(case),
                Err(error) => reasons[index] = error.to_string(),
            }
        }
    }
    let skipped = KINDS
        .iter()
        .enumerate()
        .filter(|(i, _)| found[*i].is_none())
        .map(|(i, kind)| Skipped {
            kind: (*kind).into(),
            reason: reasons[i].clone(),
        })
        .collect();
    (found.into_iter().flatten().collect(), skipped)
}
