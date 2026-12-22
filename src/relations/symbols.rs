//! Expand explicit within-product copies, not shared onlist references.
use super::{position, Link};
use crate::model::{reverse_complement, Layout, Segment, Sequence};
use crate::relation_plan::{Material, Occurrence, SameSymbol};
use anyhow::{ensure, Context, Result};
use std::collections::BTreeSet;

// An observation maps source coordinates to the selected strand. The exported
// library may be a window of that strand; synthetic flanks are outside it.
fn orientation(
    side: &Occurrence,
    layout: &Layout,
    modality: &str,
    window: &mut Option<usize>,
) -> Result<Option<bool>> {
    let m = &side.material;
    let mut direction = None;
    for obs in &side.observations {
        let read = layout.read(&obs.read)?;
        let reverse = obs.reverse ^ read.negative;
        ensure!(
            read.modality == modality && *direction.get_or_insert(reverse) == reverse,
            "inconsistent observations for {}",
            m.source
        );
        for (cycle, offset) in obs.cycles.into_iter().zip(obs.offsets) {
            let i = base(m, offset, reverse)?;
            let in_library = position(read, cycle)?
                .checked_sub(layout.flank_length)
                .context("symbol outside library")?;
            let start = i
                .checked_sub(in_library)
                .context("invalid symbol strand coordinate")?;
            ensure!(
                *window.get_or_insert(start) == start,
                "inconsistent symbol coordinates"
            );
        }
    }
    Ok(direction)
}

fn base(m: &Material, offset: usize, reverse: bool) -> Result<usize> {
    let i = offset
        .checked_sub(m.source_start)
        .filter(|&i| i < m.width)
        .context("symbol offset outside material")?;
    m.strand_start
        .checked_add(if reverse { m.width - 1 - i } else { i })
        .context("symbol coordinate overflow")
}

// v0.2 does not give the direction of a completely unobserved occurrence.
// Only two complete, uniquely oriented word sets can resolve it without reads.
fn hidden_orientation(segments: &[Segment], x: usize, y: usize, width: usize) -> Result<bool> {
    let words = |start| {
        segments
            .iter()
            .find_map(|s| match &s.sequence {
                Sequence::Onlist(v) if s.start == start && s.stop - s.start == width => Some(v),
                _ => None,
            })
            .context("cannot resolve hidden symbol orientation without a complete onlist")
    };
    let (a, b) = (words(x)?, words(y)?);
    // Onlist loading sorts and deduplicates the selected length.
    let same = a == b;
    let rc = a.len() == b.len()
        && a.iter()
            .all(|w| b.binary_search(&reverse_complement(w)).is_ok());
    ensure!(same || rc, "incompatible onlists for repeated symbol");
    ensure!(same != rc, "ambiguous hidden symbol orientation");
    Ok(rc)
}

pub(super) fn expand(
    layout: &Layout,
    symbols: &[SameSymbol],
    projected: Vec<Link>,
) -> Result<Vec<Link>> {
    if symbols.is_empty() {
        return Ok(projected);
    }
    // One SeqMake product describes one selected strand.
    ensure!(
        layout.segments.len() == 1,
        "molecular relations require a single library"
    );
    let (modality, segments) = layout.segments.first_key_value().unwrap();
    let end = segments.last().context("empty library")?.stop;
    let mut window = None;
    let mut directions = Vec::new();
    for pair in symbols {
        let a = orientation(&pair.left, layout, modality, &mut window)?;
        let b = orientation(&pair.right, layout, modality, &mut window)?;
        directions.push(a.zip(b));
    }
    let start = window.unwrap_or(0);
    let to_library = |pos: usize| {
        pos.checked_sub(start)
            .and_then(|i| i.checked_add(layout.flank_length))
            .filter(|&i| i < end)
            .context("symbol outside exported library")
    };
    let mut links = BTreeSet::new();
    for (pair, direction) in symbols.iter().zip(directions) {
        let (a, b) = (&pair.left.material, &pair.right.material);
        ensure!(
            !a.source.is_empty() && a.source == b.source,
            "different sources in same_symbol"
        );
        let stop = |m: &Material| {
            m.source_start
                .checked_add(m.width)
                .context("symbol width overflow")
        };
        let lo = a.source_start.max(b.source_start);
        let hi = stop(a)?.min(stop(b)?);
        ensure!(lo < hi, "same_symbol requires shared source offsets");
        let (x, y) = (to_library(a.strand_start)?, to_library(b.strand_start)?);
        ensure!(
            a.width <= end - x && b.width <= end - y,
            "symbol extends outside exported library"
        );
        ensure!(
            x + a.width <= y || y + b.width <= x,
            "overlapping symbol occurrences"
        );
        let (ra, rb) = if let Some(v) = direction {
            v
        } else {
            ensure!(
                a.width == b.width && a.source_start == b.source_start,
                "cannot orient a hidden fragment of a repeated symbol"
            );
            (false, hidden_orientation(segments, x, y, a.width)?)
        };
        for offset in lo..hi {
            let from = to_library(base(a, offset, ra)?)?;
            let to = to_library(base(b, offset, rb)?)?;
            links.insert((modality.clone(), from, to, ra ^ rb));
        }
    }
    // The molecular spans may extend, but must not change, the checked projection.
    let reads = layout
        .reads
        .iter()
        .map(|r| r.window())
        .collect::<Result<Vec<_>>>()?;
    let covered = |pos: usize| {
        reads
            .iter()
            .any(|&(start, stop)| (start..stop).contains(&pos))
    };
    let projected: BTreeSet<_> = projected.into_iter().collect();
    let visible = links
        .iter()
        .filter(|(_, a, b, _)| covered(*a) && covered(*b));
    ensure!(
        visible.eq(projected.iter()),
        "molecular symbols conflict with projected checks"
    );
    Ok(links.into_iter().collect())
}
