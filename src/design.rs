//! Bind local resources without modifying the input or narrowing the original design.
use crate::model::{Layout, Sequence};
use crate::{artifact, file_md5, Artifact};
use anyhow::{Context, Result};
use seqspec::{assay::Assay, region::Region};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

fn visit_leaves(
    regions: &mut [Region],
    visit: &mut impl FnMut(&mut Region) -> Result<()>,
) -> Result<()> {
    for region in regions {
        if region.regions.is_empty() {
            visit(region)?;
        } else {
            visit_leaves(&mut region.regions, visit)?;
        }
    }
    Ok(())
}

pub(super) fn prepare(
    layout: &Layout,
    out: &Path,
    artifacts: &mut Vec<Artifact>,
) -> Result<Vec<(&'static str, Assay)>> {
    let mut nominal = layout.assay.clone();
    visit_leaves(&mut nominal.library_spec, &mut |region| {
        if let Some(list) = &mut region.onlist {
            if let Some(resource) = layout
                .resources
                .iter()
                .find(|r| r.region == region.region_id)
            {
                list.url = resource.path.to_string_lossy().into();
                list.urltype = "local".into();
            }
        }
        Ok(())
    })?;
    let variable = nominal.library_spec.iter().any(|r| r.min_len != r.max_len)
        || nominal.sequence_spec.iter().any(|r| r.min_len != r.max_len);
    if !variable {
        return Ok(vec![("seqspec.yaml", nominal)]);
    }

    let mut resolved = nominal.clone();
    for (read, plan) in resolved.sequence_spec.iter_mut().zip(&layout.reads) {
        read.min_len = plan.length as i64;
        read.max_len = read.min_len;
    }
    let mut list_index = 0;
    for root in &mut resolved.library_spec {
        let segments = &layout.segments[&root.region_id];
        visit_leaves(std::slice::from_mut(root), &mut |region| {
            if region.min_len == region.max_len {
                return Ok(());
            }
            let segment = segments
                .iter()
                .find(|s| s.id == region.region_id)
                .context("missing resolved segment")?;
            region.min_len = (segment.stop - segment.start) as i64;
            region.max_len = region.min_len;
            if let Sequence::Onlist(entries) = &segment.sequence {
                // A mixed-width source cannot serve as an exact, single-width list.
                // Share the selected entries across scenarios and retain the source hash separately.
                list_index += 1;
                let name = format!("resolved-onlist-{list_index:03}.txt");
                let path = out.join(&name);
                let mut writer = BufWriter::new(File::create_new(&path)?);
                for entry in entries {
                    writer.write_all(entry)?;
                    writer.write_all(b"\n")?;
                }
                writer.flush()?;
                let list = region.onlist.as_mut().context("missing resolved onlist")?;
                list.url = format!("../{name}");
                list.filename = name;
                list.filetype = "txt".into();
                list.filesize = path.metadata()?.len().try_into()?;
                list.md5 = file_md5(&path)?;
                artifacts.push(artifact(out, &path)?);
            }
            Ok(())
        })?;
        root.update_attr();
    }
    Ok(vec![
        ("seqspec.yaml", nominal),
        ("resolved.seqspec.yaml", resolved),
    ])
}
