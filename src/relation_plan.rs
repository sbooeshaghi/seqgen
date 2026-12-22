// SeqMake relations v0.2. Coordinates are one-based retained read cycles.
// The digest binds a projection, independent of FASTQ paths and formatting.
use seqspec::assay::Assay;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Plan {
    pub spec_sha256: String,
    pub plan_sha256: String,
    pub checks: Vec<Check>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub(crate) enum Check {
    Equal {
        basis: Basis,
        reads: [String; 2],
        cycles: Vec<[usize; 2]>,
        complement: bool,
    },
    Junction {
        operation: String,
        step: String,
        read: String,
        // Last cycle on the earlier side, in FASTQ order.
        after: usize,
        // Adjacent fixed sequence in FASTQ orientation. Empty means unknown.
        before_bases: String,
        after_bases: String,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum Basis {
    SamePosition,
    SameSymbol,
}

pub(crate) fn spec_digest(spec: &Assay) -> String {
    fn normalize(regions: &mut [seqspec::region::Region]) {
        for region in regions {
            if let Some(list) = &mut region.onlist {
                if !list.md5.is_empty() {
                    list.url.clear();
                    list.urltype.clear();
                }
            }
            normalize(&mut region.regions);
        }
    }
    let mut spec = spec.clone();
    for read in &mut spec.sequence_spec {
        read.files.clear();
    }
    normalize(&mut spec.library_spec);
    hash(&spec)
}

fn hash(value: &impl Serialize) -> String {
    let mut json = serde_json::to_value(value).expect("serializable relation data");
    json.sort_all_objects();
    let bytes = serde_json::to_vec(&json).expect("valid JSON");
    use sha2::{Digest, Sha256};
    format!("{:x}", Sha256::digest(&bytes))
}

impl Plan {
    pub(crate) fn digest(&self, name: &str, trace: &str, state: &str, config: &str) -> String {
        hash(&(
            "0.2.0",
            name,
            trace,
            state,
            config,
            &self.spec_sha256,
            &self.checks,
        ))
    }
}
use anyhow::{ensure, Context, Result};
use std::{collections::BTreeMap, path::Path};

#[derive(Deserialize)]
struct Relations {
    schema_version: String,
    trace_sha256: String,
    configurations: BTreeMap<String, Configuration>,
    // v0.2 also permits plan-only inputs. Other configurations can use
    // symbolic coordinates, so decode only the selected product's copies.
    #[serde(default)]
    relations: Vec<serde_json::Value>,
}
#[derive(Deserialize)]
struct Configuration {
    config_sha256: String,
    state_sha256: String,
    plan: Plan,
}

#[derive(Debug, Deserialize, Serialize)]
pub(crate) struct SameSymbol {
    pub left: Occurrence,
    pub right: Occurrence,
}

#[derive(Debug, Deserialize, Serialize)]
pub(crate) struct Occurrence {
    pub material: Material,
    pub observations: Vec<Observation>,
}

#[derive(Debug, Deserialize, Serialize)]
pub(crate) struct Material {
    pub source: String,
    pub strand_start: usize,
    pub source_start: usize,
    pub width: usize,
}

#[derive(Debug, Deserialize, Serialize)]
pub(crate) struct Observation {
    pub read: String,
    pub cycles: [usize; 2],
    pub offsets: [usize; 2],
    pub reverse: bool,
}

#[derive(Debug, Serialize)]
pub(crate) struct Bound {
    pub config: String,
    pub trace_sha256: String,
    pub plan: Plan,
    // The plan digest covers the projected checks, not the molecular spans.
    // Retain the latter in the hashed inputs.json as well.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub same_symbols: Vec<SameSymbol>,
}

pub(crate) fn load(path: &Path, config: Option<&str>, spec: &Assay) -> Result<Bound> {
    let doc: Relations =
        serde_json::from_reader(std::io::BufReader::new(std::fs::File::open(path)?))
            .context("invalid SeqMake relations JSON")?;
    ensure!(
        doc.schema_version == "0.2.0",
        "unsupported SeqMake relations schema"
    );
    let name = match config {
        Some(s) => s.to_owned(),
        None if doc.configurations.len() == 1 => doc.configurations.keys().next().unwrap().clone(),
        None => anyhow::bail!("select one relations configuration with --config"),
    };
    let c = doc
        .configurations
        .into_iter()
        .find(|(k, _)| k == &name)
        .context("unknown relations configuration")?
        .1;
    let plan = c.plan;
    ensure!(
        spec_digest(spec) == plan.spec_sha256,
        "relations configuration does not match this SeqSpec"
    );
    ensure!(
        plan.plan_sha256
            == plan.digest(&name, &doc.trace_sha256, &c.state_sha256, &c.config_sha256),
        "invalid relations plan digest"
    );
    let limit = |id: &str| -> Result<usize> {
        let r = spec
            .sequence_spec
            .iter()
            .find(|r| r.read_id == id)
            .context("unknown read in relations")?;
        Ok(r.max_len.try_into()?)
    };
    for check in &plan.checks {
        match check {
            Check::Equal { reads, cycles, .. } => {
                let (a, b) = (limit(&reads[0])?, limit(&reads[1])?);
                ensure!(
                    !cycles.is_empty()
                        && cycles
                            .iter()
                            .all(|[x, y]| (1..=a).contains(x) && (1..=b).contains(y)),
                    "invalid equality coordinates"
                );
            }
            Check::Junction {
                read,
                after,
                before_bases,
                after_bases,
                ..
            } => {
                let n = limit(read)?;
                ensure!(
                    *after > 0
                        && *after < n
                        && before_bases.len() <= *after
                        && after_bases.len() <= n - *after
                        && [before_bases, after_bases]
                            .iter()
                            .all(|s| s.len() <= 8 && s.bytes().all(|b| b"ACGT".contains(&b))),
                    "invalid junction window"
                );
            }
        }
    }
    let mut same_symbols = Vec::new();
    for relation in doc.relations {
        if relation["kind"] != "same_symbol" || relation["scope"] != "within_product" {
            continue;
        }
        let left = &relation["left"]["config"];
        let right = &relation["right"]["config"];
        if left != &name && right != &name {
            continue;
        }
        ensure!(left == right, "same_symbol spans different configurations");
        same_symbols.push(
            serde_json::from_value(relation)
                .context("same_symbol requires concrete source offsets and strand coordinates")?,
        );
    }
    Ok(Bound {
        config: name,
        trace_sha256: doc.trace_sha256,
        plan,
        same_symbols,
    })
}
