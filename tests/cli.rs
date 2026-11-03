use serde_json::Value;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn fixture() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/assay.json")
}
fn cli(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_seqgen"))
        .args(args)
        .output()
        .unwrap()
}
fn generate(out: &Path, profile: &str, extra: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_seqgen"));
    command.args([
        "generate",
        fixture().to_str().unwrap(),
        "--profile",
        profile,
        "--records",
        "12",
        "--out",
        out.to_str().unwrap(),
    ]);
    command.args(extra).output().unwrap()
}
fn success(output: Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}
fn read_json(path: &Path) -> Value {
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}
fn fastq(path: &Path) -> Vec<(String, String, String)> {
    let text = fs::read_to_string(path).unwrap();
    let lines: Vec<_> = text.lines().collect();
    assert_eq!(lines.len() % 4, 0);
    lines
        .chunks(4)
        .map(|r| {
            assert_eq!(r[2], "+");
            assert_eq!(r[1].len(), r[3].len());
            assert!(r[3].bytes().all(|b| b == b'I'));
            (r[0].into(), r[1].into(), r[3].into())
        })
        .collect()
}

#[test]
fn cli_lists_fifteen_typed_errors() {
    let output = cli(&["errors"]);
    assert!(output.status.success());
    let errors: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(errors.as_array().unwrap().len(), 15);
    assert_eq!(errors[14]["type"], "alternate-primer");
    success(cli(&["--help"]));
}

#[test]
fn gzip_streams_are_lossless_deterministic_and_hashed_after_finish() {
    use std::io::Read;
    let temp = tempfile::tempdir().unwrap();
    let plain = temp.path().join("plain");
    let zipped = temp.path().join("zipped");
    let repeat = temp.path().join("repeat");
    success(generate(&plain, "known-errors", &[]));
    success(generate(&zipped, "known-errors", &["--gzip"]));
    success(generate(&repeat, "known-errors", &["--gzip"]));
    let manifest = read_json(&zipped.join("manifest.json"));
    for scenario in manifest["scenarios"].as_array().unwrap() {
        for artifact in scenario["artifacts"].as_array().unwrap() {
            let path = artifact["path"].as_str().unwrap();
            let bytes = fs::read(zipped.join(path)).unwrap();
            assert_eq!(seqgen::digest(&bytes), artifact["sha256"]);
            if let Some(original) = path.strip_suffix(".gz") {
                let mut decoded = Vec::new();
                flate2::read::MultiGzDecoder::new(bytes.as_slice())
                    .read_to_end(&mut decoded)
                    .unwrap();
                assert_eq!(decoded, fs::read(plain.join(original)).unwrap());
                assert_eq!(bytes, fs::read(repeat.join(path)).unwrap());
            }
        }
    }
}

#[test]
fn known_errors_generate_valid_fastq_truth_and_verified_manifests() {
    let temp = tempfile::tempdir().unwrap();
    let out = temp.path().join("run");
    success(generate(&out, "known-errors", &["--fraction", "1"]));
    let manifest = read_json(&out.join("manifest.json"));
    assert_eq!(manifest["status"], "complete");
    assert_eq!(manifest["scenarios"].as_array().unwrap().len(), 16);
    assert_eq!(manifest["skipped"], serde_json::json!([]));
    let mut artifacts = manifest["artifacts"].as_array().unwrap().clone();
    for (index, scenario) in manifest["scenarios"].as_array().unwrap().iter().enumerate() {
        artifacts.extend(scenario["artifacts"].as_array().unwrap().clone());
        assert_eq!(
            scenario["selected_tuples"].as_u64().unwrap(),
            if index == 0 { 0 } else { 12 }
        );
        let dir = out.join(scenario["name"].as_str().unwrap());
        let mut inputs = std::collections::BTreeMap::new();
        for (id, file) in scenario["fastq_files"].as_object().unwrap() {
            let records = fastq(&dir.join(file.as_str().unwrap()));
            assert_eq!(records.len(), 12);
            inputs.insert(id.clone(), records);
        }
        let truth = fs::read_to_string(dir.join("truth.jsonl")).unwrap();
        assert_eq!(truth.lines().count(), 12);
        let mut changed = std::collections::BTreeMap::<String, u64>::new();
        for (ordinal, line) in truth.lines().enumerate() {
            let record: Value = serde_json::from_str(line).unwrap();
            assert_eq!(record["tuple"], ordinal);
            for read in record["outcome"]["reads"].as_array().unwrap() {
                let id = read["read"].as_str().unwrap();
                assert_eq!(inputs[id][ordinal].0, format!("@seqgen:{ordinal}"));
                assert_eq!(inputs[id][ordinal].1, read["sequence"].as_str().unwrap());
                assert_eq!(
                    read["changed"].as_bool().unwrap(),
                    read["sequence"] != read["baseline"]
                );
                *changed.entry(id.into()).or_default() +=
                    u64::from(read["changed"].as_bool().unwrap());
            }
        }
        for (id, count) in changed {
            assert_eq!(scenario["changed_reads"][id], count);
        }
        let spec = seqspec::assay::Assay::from_bytes(&fs::read(dir.join("seqspec.yaml")).unwrap())
            .unwrap();
        let original = seqspec::assay::Assay::from_bytes(&fs::read(fixture()).unwrap()).unwrap();
        assert_eq!(
            spec.sequence_spec[0].primer_id,
            original.sequence_spec[0].primer_id
        );
        assert_eq!(
            spec.sequence_spec[0].min_len,
            original.sequence_spec[0].min_len
        );
        for read in spec.sequence_spec {
            assert!(dir.join(&read.files[0].url).is_file());
            assert_eq!(
                read.files[0].md5,
                format!(
                    "{:x}",
                    md5::compute(fs::read(dir.join(&read.files[0].url)).unwrap())
                )
            );
        }
    }
    for artifact in artifacts {
        let data = fs::read(out.join(artifact["path"].as_str().unwrap())).unwrap();
        assert_eq!(seqgen::digest(&data), artifact["sha256"].as_str().unwrap());
        assert_eq!(data.len() as u64, artifact["bytes"].as_u64().unwrap());
    }
}

#[test]
fn repeated_runs_are_identical_and_profile_does_not_change_baseline() {
    let temp = tempfile::tempdir().unwrap();
    let first = temp.path().join("first");
    let second = temp.path().join("second");
    let perfect = temp.path().join("perfect");
    success(generate(&first, "known-errors", &[]));
    success(generate(&second, "known-errors", &[]));
    success(generate(&perfect, "perfect", &[]));
    assert_eq!(
        fs::read(first.join("manifest.json")).unwrap(),
        fs::read(second.join("manifest.json")).unwrap()
    );
    for name in ["read-001.fastq", "read-002.fastq", "truth.jsonl"] {
        assert_eq!(
            fs::read(first.join("perfect").join(name)).unwrap(),
            fs::read(perfect.join("perfect").join(name)).unwrap()
        );
    }
}

#[test]
fn custom_profile_and_output_protection() {
    let temp = tempfile::tempdir().unwrap();
    let out = temp.path().join("out");
    let profile = fixture().with_file_name("errors.yaml");
    success(generate(&out, profile.to_str().unwrap(), &[]));
    let before = fs::read(out.join("manifest.json")).unwrap();
    assert_eq!(
        read_json(&out.join("manifest.json"))["scenarios"]
            .as_array()
            .unwrap()
            .len(),
        4
    );
    assert!(!generate(&out, "perfect", &[]).status.success());
    assert_eq!(fs::read(out.join("manifest.json")).unwrap(), before);
    let bad = temp.path().join("bad.yaml");
    fs::write(
        &bad,
        "errors: [{read: missing, error: {type: foreign-read}}]\n",
    )
    .unwrap();
    let invalid = temp.path().join("invalid");
    assert!(!generate(&invalid, bad.to_str().unwrap(), &[])
        .status
        .success());
    assert!(!invalid.exists());
    assert!(!generate(&invalid, "known-errors", &["--fraction", "NaN"])
        .status
        .success());
    assert!(!generate(&invalid, "perfect", &["--quality", "94"])
        .status
        .success());
}

#[test]
fn gzip_onlists_and_declared_checksums_are_checked() {
    use std::io::Write;
    let temp = tempfile::tempdir().unwrap();
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    encoder.write_all(b"AAAA\nCCGT\nTGCA\n").unwrap();
    let bytes = encoder.finish().unwrap();
    fs::write(temp.path().join("barcodes.txt.gz"), &bytes).unwrap();
    let mut spec = seqspec::assay::Assay::from_bytes(&fs::read(fixture()).unwrap()).unwrap();
    for child in &mut spec.library_spec[0].regions {
        if let Some(list) = &mut child.onlist {
            list.url = "barcodes.txt.gz".into();
            list.md5 = format!("{:x}", md5::compute(&bytes));
        }
    }
    let path = temp.path().join("assay.yaml");
    fs::write(&path, spec.to_bytes().unwrap()).unwrap();
    assert!(seqgen::model::Layout::load(&path, 0, &Default::default()).is_ok());
    fs::write(temp.path().join("barcodes.txt.gz"), b"AAAA\n").unwrap();
    assert!(seqgen::model::Layout::load(&path, 0, &Default::default()).is_err());
}
