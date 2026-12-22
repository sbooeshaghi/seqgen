use crate::model::Resource;
use anyhow::{bail, ensure, Context, Result};
use seqspec::{onlist::Onlist, onlist_io, region::Region};
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

fn resolve(
    list: &Onlist,
    base: &Path,
    override_path: Option<PathBuf>,
    dir: Option<&Path>,
) -> Result<PathBuf> {
    if let Some(path) = override_path {
        return Ok(path);
    }
    let locator = if list.url.is_empty() {
        &list.filename
    } else {
        &list.url
    };
    if list.urltype == "local" && !locator.is_empty() {
        let path = onlist_io::with_gzip_fallback(&base.join(locator));
        // An existing local file must pass validation, even if another copy exists.
        if path.try_exists()? {
            return Ok(path);
        }
    }
    if let Some(dir) = dir {
        let name = if list.filename.is_empty() {
            locator
        } else {
            &list.filename
        };
        let filename = Path::new(name)
            .file_name()
            .context("missing onlist filename")?;
        return Ok(onlist_io::with_gzip_fallback(&dir.join(filename)));
    }
    bail!(
        "onlist '{}' unavailable locally; supply --onlist-dir DIR or --onlist REGION=PATH",
        list.filename
    )
}

pub(crate) fn load(
    region: &Region,
    base: &Path,
    override_path: Option<PathBuf>,
    dir: Option<&Path>,
    requested: Option<usize>,
) -> Result<(Resource, Vec<Vec<u8>>)> {
    let list = region
        .onlist
        .as_ref()
        .context("onlist region has no resource")?;
    let path = resolve(list, base, override_path, dir)?;
    let loaded =
        onlist_io::load(&path, region).with_context(|| format!("onlist {}", path.display()))?;
    let resource = Resource {
        region: region.region_id.clone(),
        path: path.canonicalize()?,
        sha256: crate::digest(&loaded.bytes),
    };
    // Sampling uses a sorted set so repeated rows do not affect the seed.
    let length = requested
        .or_else(|| loaded.entries.iter().map(String::len).max())
        .context("empty onlist")?;
    let entries: Vec<_> = loaded
        .entries
        .into_iter()
        .filter(|e| e.len() == length)
        .map(String::into_bytes)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    ensure!(!entries.is_empty(), "no onlist entries of length {length}");
    Ok((resource, entries))
}
