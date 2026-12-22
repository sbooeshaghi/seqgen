//! Realize a repeated symbol once, then perturb a projected residue either
//! on the final molecule or in a single read. Neither edit asserts a cause.
mod symbols;

use crate::model::{Layout, ReadPlan, Sequence};
use crate::relation_plan::{self, Basis, Bound, Check};
use crate::simulate::{self, Edit, Molecules, Outcome, SourceInterval};
use anyhow::{ensure, Context, Result};
use serde::Serialize;
use std::collections::BTreeMap;

// Modality, source base, copied base, complement.
type Link = (String, usize, usize, bool);

#[derive(Serialize)]
pub(crate) struct Target {
    read: String,
    cycle: usize,
    pub checks: Vec<usize>,
    position: usize,
}

#[derive(Serialize)]
pub(crate) struct Simulation {
    bound: Bound,
    pub target: Option<Target>,
    #[serde(skip)]
    links: Vec<Link>,
}

fn position(read: &ReadPlan, cycle: usize) -> Result<usize> {
    let (a, b) = read.window()?;
    ensure!(
        (1..=read.length).contains(&cycle),
        "cycle {cycle} outside realized {}",
        read.id
    );
    Ok(if read.negative {
        b - cycle
    } else {
        a + cycle - 1
    })
}

fn flip(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        _ => b'C',
    }
}

impl Simulation {
    pub(crate) fn prepare(args: &crate::GenerateArgs, layout: &Layout) -> Result<Option<Self>> {
        let Some(path) = &args.relations else {
            return Ok(None);
        };
        ensure!(
            args.region_length.is_empty() && args.read_length.is_empty(),
            "relations require the named geometry without length overrides"
        );
        let bound = relation_plan::load(path, args.config.as_deref(), &layout.assay)?;
        let mut links = vec![];
        for c in &bound.plan.checks {
            match c {
                Check::Equal {
                    basis,
                    reads,
                    cycles,
                    complement,
                } => {
                    let a = layout.read(&reads[0])?;
                    let b = layout.read(&reads[1])?;
                    ensure!(
                        a.modality == b.modality,
                        "cross-library equivalence cannot be simulated as paired reads"
                    );
                    let reverse = complement ^ a.negative ^ b.negative;
                    for &[x, y] in cycles {
                        let (i, j) = (position(a, x)?, position(b, y)?);
                        match basis {
                            Basis::SamePosition => ensure!(
                                i == j && !reverse,
                                "same-position constraint disagrees with realized geometry"
                            ),
                            Basis::SameSymbol => links.push((a.modality.clone(), i, j, reverse)),
                        }
                    }
                }
                Check::Junction {
                    read,
                    after,
                    after_bases,
                    ..
                } => {
                    position(layout.read(read)?, after + after_bases.len().max(1))?;
                }
            }
        }
        let links = symbols::expand(layout, &bound.same_symbols, links)?;
        let target = if let Some(site) = &args.fault_at {
            let (id, index) = site
                .rsplit_once(':')
                .context("--fault-at expects READ:CYCLE")?;
            let cycle: usize = index.parse()?;
            let position = position(layout.read(id)?, cycle)?;
            let checks: Vec<_> = bound
                .plan
                .checks
                .iter()
                .enumerate()
                .filter_map(|(i, c)| {
                    let hit = match c {
                        Check::Equal { reads, cycles, .. } => {
                            (0..2).any(|s| reads[s] == id && cycles.iter().any(|p| p[s] == cycle))
                        }
                        Check::Junction { read, after, .. } => {
                            read == id && (*after == cycle || *after + 1 == cycle)
                        }
                    };
                    hit.then_some(i + 1)
                })
                .collect();
            ensure!(
                !checks.is_empty(),
                "target must be a junction residue or a cycle in a projected equality"
            );
            Some(Target {
                read: id.to_owned(),
                cycle,
                checks,
                position,
            })
        } else {
            None
        };
        Ok(Some(Self {
            bound,
            target,
            links,
        }))
    }

    pub(crate) fn bind(&self, layout: &Layout, molecules: &mut Molecules) -> Result<()> {
        for (modality, i, j, reverse) in &self.links {
            let m = molecules.get_mut(modality).unwrap();
            m[*j] = if *reverse { flip(m[*i]) } else { m[*i] };
        }
        for (modality, i, j, reverse) in &self.links {
            let m = &molecules[modality];
            ensure!(
                m[*j] == if *reverse { flip(m[*i]) } else { m[*i] },
                "conflicting repeated symbols"
            );
        }
        for (modality, segments) in &layout.segments {
            for s in segments {
                if !self
                    .links
                    .iter()
                    .any(|(m, _, j, _)| m == modality && (s.start..s.stop).contains(j))
                {
                    continue;
                }
                let seq = &molecules[modality][s.start..s.stop];
                match &s.sequence {
                    Sequence::Fixed(v) => ensure!(v == seq, "symbol would change a fixed segment"),
                    Sequence::Onlist(v) => ensure!(
                        v.iter().any(|x| x == seq),
                        "symbol violates onlist for {}",
                        s.id
                    ),
                    Sequence::Random(_) => (),
                }
            }
        }
        Ok(())
    }

    pub(crate) fn truth(&self, layer: &str) -> serde_json::Value {
        serde_json::json!({"layer":layer,"target":self.target,"plan_sha256":self.bound.plan.plan_sha256,"trace_sha256":self.bound.trace_sha256})
    }

    pub(crate) fn apply(
        &self,
        layout: &Layout,
        molecules: &Molecules,
        layer: &str,
    ) -> Result<Outcome> {
        let target = self.target.as_ref().context("missing target")?;
        let r = layout.read(&target.read)?;
        let m = &molecules[&r.modality];
        let pos = target.position;
        let old = m[pos];
        let new = match old {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let mut overrides = BTreeMap::new();
        let mut edit = None;
        if layer == "molecule" {
            edit = Some(Edit {
                modality: r.modality.clone(),
                start: pos,
                stop: pos + 1,
                removed: (old as char).to_string(),
                inserted: (new as char).to_string(),
            });
        } else {
            let mut calls = r.project(m)?;
            calls[target.cycle - 1] = if r.negative { flip(new) } else { new };
            overrides.insert(
                r.id.clone(),
                (
                    calls,
                    vec![SourceInterval {
                        source: "recipient".into(),
                        start: 0,
                        stop: r.length,
                    }],
                ),
            );
        }
        simulate::render(layout, molecules, &layout.reads, &overrides, edit, None)
    }
}
