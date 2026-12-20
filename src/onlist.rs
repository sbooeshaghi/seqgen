use crate::model::{dna, Resource};
use anyhow::{bail, ensure, Context, Result};
use flate2::read::MultiGzDecoder;
use seqspec::{onlist::Onlist, region::Region};
use std::collections::BTreeSet;
use std::io::Read;
use std::path::{Path, PathBuf};

const MAX_BYTES: u64 = 256 * 1024 * 1024;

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
        let path = base.join(locator);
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
        return Ok(dir.join(filename));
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
    let file =
        std::fs::File::open(&path).with_context(|| format!("cannot open {}", path.display()))?;
    ensure!(file.metadata()?.is_file(), "not a file: {}", path.display());
    let mut bytes = Vec::new();
    file.take(MAX_BYTES + 1).read_to_end(&mut bytes)?;
    ensure!(
        bytes.len() as u64 <= MAX_BYTES,
        "onlist file exceeds 256 MiB"
    );
    if !list.md5.is_empty() {
        ensure!(
            format!("{:x}", md5::compute(&bytes)).eq_ignore_ascii_case(&list.md5),
            "onlist MD5 mismatch: {}",
            path.display()
        );
    }
    let resource = Resource {
        region: region.region_id.clone(),
        path: path.canonicalize()?,
        sha256: crate::digest(&bytes),
    };
    if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut decoded = Vec::new();
        MultiGzDecoder::new(bytes.as_slice())
            .take(MAX_BYTES + 1)
            .read_to_end(&mut decoded)?;
        ensure!(
            decoded.len() as u64 <= MAX_BYTES,
            "decompressed onlist exceeds 256 MiB"
        );
        bytes = decoded;
    }
    let mut entries = BTreeSet::new();
    let mut longest = 0;
    for line in std::str::from_utf8(&bytes)?
        .lines()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let entry = dna(line)
            .context("onlist must contain one A/C/G/T sequence per line, without a header")?;
        // Check the full resource before sampling only the chosen length.
        ensure!(
            (region.min_len..=region.max_len).contains(&(entry.len() as i64)),
            "onlist entry length {} is outside {}..={}",
            entry.len(),
            region.min_len,
            region.max_len
        );
        longest = longest.max(entry.len());
        if requested.is_none_or(|n| n == entry.len()) {
            entries.insert(entry);
        }
    }
    ensure!(longest > 0, "empty onlist");
    let length = requested.unwrap_or(longest);
    let entries: Vec<_> = entries.into_iter().filter(|e| e.len() == length).collect();
    ensure!(!entries.is_empty(), "no onlist entries of length {length}");
    Ok((resource, entries))
}
