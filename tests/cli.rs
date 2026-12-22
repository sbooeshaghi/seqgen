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
    generate_from(&fixture(), out, profile, extra)
}
fn generate_from(spec: &Path, out: &Path, profile: &str, extra: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_seqgen"));
    command.args([
        "generate",
        spec.to_str().unwrap(),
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
fn legacy_metadata_preserves_the_input_and_seeded_reads() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("legacy.yaml");
    let mut spec = read_json(&fixture());
    spec["sequence_protocol"] = "Illumina".into();
    spec["library_kit"] = "Example kit".into();
    for read in spec["sequence_spec"].as_array_mut().unwrap() {
        read.as_object_mut().unwrap().remove("files");
    }
    let source = format!("!Assay\n{}", serde_yaml::to_string(&spec).unwrap());
    fs::write(&path, &source).unwrap();
    fs::copy(
        fixture().with_file_name("barcodes.txt"),
        temp.path().join("barcodes.txt"),
    )
    .unwrap();

    let legacy = temp.path().join("legacy");
    let reference = temp.path().join("reference");
    success(generate_from(&path, &legacy, "perfect", &[]));
    success(generate(&reference, "perfect", &[]));
    assert_eq!(fs::read_to_string(&path).unwrap(), source);
    assert_eq!(
        fs::read_to_string(legacy.join("input.seqspec.yaml")).unwrap(),
        source
    );
    for file in ["read-001.fastq", "read-002.fastq", "truth.jsonl"] {
        let file = Path::new("perfect").join(file);
        assert_eq!(
            fs::read(legacy.join(&file)).unwrap(),
            fs::read(reference.join(&file)).unwrap()
        );
    }
    let emitted =
        seqspec::assay::Assay::from_bytes(&fs::read(legacy.join("perfect/seqspec.yaml")).unwrap())
            .unwrap();
    assert_eq!(emitted.sequence_protocol.unwrap()[0].name, "Illumina");
    assert_eq!(emitted.library_kit.unwrap()[0].kit_id, "Example kit");
}

#[test]
fn compatibility_loading_does_not_bypass_structural_checks() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("invalid.json");
    let mut spec = read_json(&fixture());
    spec["sequence_protocol"] = "Illumina".into();
    spec["sequence_spec"][0]["primer_id"] = "missing_primer".into();
    fs::write(&path, spec.to_string()).unwrap();
    let out = temp.path().join("out");
    let result = generate_from(&path, &out, "perfect", &[]);
    assert!(!result.status.success());
    let message = String::from_utf8_lossy(&result.stderr);
    assert!(
        message.contains("invalid seqspec") && message.contains("missing_primer"),
        "{message}"
    );
    assert!(!out.exists());
}

#[test]
fn table_column_matches_seeded_plain_list_and_rejects_ambiguous_references() {
    let tmp = tempfile::tempdir().unwrap();
    let baseline = tmp.path().join("plain");
    success(generate(&baseline, "perfect", &[]));
    let mut spec = read_json(&fixture());
    let input = tmp.path().join("assay.json");
    let mut run = |table: &[u8], out: &Path| {
        fs::write(tmp.path().join("table.tsv"), table).unwrap();
        for region in spec["library_spec"][0]["regions"].as_array_mut().unwrap() {
            if let Some(list) = region["onlist"].as_object_mut() {
                list.insert("url".into(), "table.tsv".into());
                list.insert("md5".into(), format!("{:x}", md5::compute(table)).into());
            }
        }
        fs::write(&input, spec.to_string()).unwrap();
        generate_from(&input, out, "perfect", &[])
    };
    let table = b"id\tbarcode\n1\ttgca\n2\tAAAA\n3\tCCGT\n4\tAAAA\n";
    let out = tmp.path().join("table");
    success(run(table, &out));
    assert_eq!(
        read_json(&out.join("inputs.json"))["onlists"][0]["sha256"],
        seqgen::digest(table)
    );
    for file in ["read-001.fastq", "read-002.fastq"] {
        assert_eq!(
            fs::read(out.join("perfect").join(file)).unwrap(),
            fs::read(baseline.join("perfect").join(file)).unwrap()
        );
    }
    let invalid = tmp.path().join("ambiguous");
    let result = run(b"ACGT\tAGCA\n", &invalid);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("multiple candidate sequence columns"));
    assert!(!invalid.exists());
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

fn variable_fixture(dir: &Path) -> PathBuf {
    let mut spec = read_json(&fixture());
    let root = &mut spec["library_spec"][0];
    root["regions"][2]["min_len"] = 2.into();
    root["regions"][2]["max_len"] = 6.into();
    root["min_len"] = 78.into();
    root["max_len"] = 82.into();
    for read in spec["sequence_spec"].as_array_mut().unwrap() {
        read["min_len"] = 22.into();
        read["max_len"] = 26.into();
    }
    let path = dir.join("ranged.json");
    fs::write(&path, spec.to_string()).unwrap();
    fs::copy(
        fixture().with_file_name("barcodes.txt"),
        dir.join("barcodes.txt"),
    )
    .unwrap();
    path
}

#[test]
fn variable_lengths_project_the_same_molecule_on_both_strands() {
    let temp = tempfile::tempdir().unwrap();
    let spec = variable_fixture(temp.path());
    let before = fs::read(&spec).unwrap();
    for (n, options) in [
        (6, vec![]),
        (
            2,
            vec![
                "--region-length",
                "umi=2",
                "--read-length",
                "R1=22",
                "--read-length",
                "R2=22",
            ],
        ),
    ] {
        let out = temp.path().join(format!("len{n}"));
        success(generate_from(&spec, &out, "known-errors", &options));
        let inputs = read_json(&out.join("inputs.json"));
        assert_eq!(inputs["lengths"]["regions"]["umi"], n);
        let dir = out.join("perfect");
        let nominal = seqspec::utils::load_spec_path(&dir.join("seqspec.yaml")).unwrap();
        assert_eq!(nominal.sequence_spec[0].min_len, 22);
        assert_eq!(nominal.sequence_spec[0].max_len, 26);
        let resolved = seqspec::utils::load_spec_path(&dir.join("resolved.seqspec.yaml")).unwrap();
        assert!(resolved
            .sequence_spec
            .iter()
            .all(|r| r.min_len == (20 + n) as i64 && r.max_len == r.min_len));
        let root = &resolved.library_spec[0];
        assert_eq!(root.min_len, (76 + n) as i64);
        assert_eq!(root.max_len, root.min_len);
        assert_eq!(root.regions[2].sequence, "X".repeat(n));
        assert_eq!(root.sequence.len(), 76 + n);
        let forward = fastq(&dir.join("read-001.fastq"));
        let reverse = fastq(&dir.join("read-002.fastq"));
        for ((id, r1, _), (mate_id, r2, _)) in forward.iter().zip(&reverse) {
            assert_eq!(id, mate_id);
            assert_eq!(r1.len(), 20 + n);
            assert_eq!(&r1[n..n + 6], "GATTAC");
            assert_eq!(
                seqgen::model::reverse_complement(r1.as_bytes()),
                r2.as_bytes()
            );
        }
        let manifest = read_json(&out.join("manifest.json"));
        for scenario in manifest["scenarios"].as_array().unwrap() {
            let file = scenario["artifacts"]
                .as_array()
                .unwrap()
                .iter()
                .find(|f| {
                    f["path"]
                        .as_str()
                        .unwrap()
                        .ends_with("/resolved.seqspec.yaml")
                })
                .unwrap();
            let bytes = fs::read(out.join(file["path"].as_str().unwrap())).unwrap();
            assert_eq!(seqgen::digest(&bytes), file["sha256"]);
        }
        assert_eq!(before, fs::read(out.join("input.seqspec.yaml")).unwrap());
    }
    assert_eq!(before, fs::read(spec).unwrap());
}

#[test]
fn default_reads_fit_the_chosen_molecule_and_explicit_overruns_fail() {
    let temp = tempfile::tempdir().unwrap();
    let path = variable_fixture(temp.path());
    let mut spec = read_json(&path);
    spec["sequence_spec"][0]["max_len"] = 66.into();
    spec["sequence_spec"][1]["max_len"] = 42.into();
    fs::write(&path, spec.to_string()).unwrap();

    let out = temp.path().join("short");
    let mut args = vec!["--region-length", "umi=2", "--flank-length", "8"];
    success(generate_from(&path, &out, "perfect", &args));
    let inputs = read_json(&out.join("inputs.json"));
    assert_eq!(inputs["reads"][0]["length"], 62);
    assert_eq!(inputs["reads"][1]["length"], 38);

    args.extend(["--read-length", "R2=39"]);
    let invalid = temp.path().join("invalid");
    let result = generate_from(&path, &invalid, "perfect", &args);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("38 available"));
    assert!(!invalid.exists());
}

#[test]
fn invalid_length_choices_fail_before_writing() {
    let temp = tempfile::tempdir().unwrap();
    let spec = variable_fixture(temp.path());
    let out = temp.path().join("invalid");
    for args in [
        vec!["--read-length", "R1=0"],
        vec!["--read-length", "R2=27"],
        vec!["--region-length", "umi=1"],
        vec!["--region-length", "dna=80"],
        vec!["--region-length", "umi=3", "--region-length", "umi=4"],
        vec!["--read-length", "missing=23"],
        vec!["--region-length", "umi=not_a_length"],
        vec!["--region-length", "P1=3"],
    ] {
        let result = generate_from(&spec, &out, "perfect", &args);
        assert!(!result.status.success(), "{args:?}");
        assert!(!out.exists());
    }
}

#[test]
fn mixed_onlist_uses_only_the_selected_width_and_keeps_the_original_list() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path();
    let lists = path.join("lists");
    fs::create_dir(&lists).unwrap();
    let mixed = b"AC\nTTTT\nAG\nAC\n";
    fs::write(lists.join("mixed.txt"), mixed).unwrap();
    fs::copy(
        fixture().with_file_name("barcodes.txt"),
        lists.join("barcodes.txt"),
    )
    .unwrap();
    let mut spec = read_json(&fixture());
    let root = &mut spec["library_spec"][0];
    root["min_len"] = 78.into();
    let bc = &mut root["regions"][4];
    bc["min_len"] = 2.into();
    bc["onlist"]["filename"] = "mixed.txt".into();
    bc["onlist"]["url"] = "https://example.invalid/mixed.txt".into();
    bc["onlist"]["urltype"] = "https".into();
    bc["onlist"]["md5"] = format!("{:x}", md5::compute(mixed)).into();
    let input = path.join("assay.json");
    fs::write(&input, spec.to_string()).unwrap();
    for (length, expected) in [(4, "TTTT\n"), (2, "AC\nAG\n")] {
        let mut opts = vec!["--onlist-dir", lists.to_str().unwrap()];
        if length == 2 {
            opts.extend(["--region-length", "BC1=2"]);
        }
        let out = path.join(format!("width{length}"));
        success(generate_from(&input, &out, "perfect", &opts));
        let resolved = out.join("perfect/resolved.seqspec.yaml");
        let layout = seqgen::model::Layout::load(&resolved, 0, &Default::default()).unwrap();
        let list = &layout.resources[0];
        assert_eq!(fs::read_to_string(&list.path).unwrap(), expected);
        assert_eq!(
            read_json(&out.join("inputs.json"))["onlists"][0]["sha256"],
            seqgen::digest(mixed)
        );
        for (_, seq, _) in fastq(&out.join("perfect/read-001.fastq")) {
            assert!(expected.lines().any(|entry| entry == &seq[10..10 + length]));
        }
    }
    let out = path.join("bad");
    let missing = generate_from(
        &input,
        &out,
        "perfect",
        &[
            "--onlist-dir",
            lists.to_str().unwrap(),
            "--region-length",
            "BC1=3",
        ],
    );
    assert!(!missing.status.success());
    assert!(String::from_utf8_lossy(&missing.stderr).contains("no onlist entries of length 3"));
    assert_eq!(mixed, fs::read(lists.join("mixed.txt")).unwrap().as_slice());
    assert!(!out.exists());

    // An invalid row must not disappear when another width is requested.
    let invalid = b"AC\nTTTTT\n";
    fs::write(lists.join("mixed.txt"), invalid).unwrap();
    spec["library_spec"][0]["regions"][4]["onlist"]["md5"] =
        format!("{:x}", md5::compute(invalid)).into();
    fs::write(&input, spec.to_string()).unwrap();
    let result = generate_from(
        &input,
        &out,
        "perfect",
        &[
            "--onlist-dir",
            lists.to_str().unwrap(),
            "--region-length",
            "BC1=2",
        ],
    );
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("entry length 5"));
    assert!(!out.exists());
}

#[test]
fn missing_local_lists_use_the_directory_but_bad_checksums_never_fall_back() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let path = dir.join("assay.json");
    let mut spec = read_json(&fixture());
    let list = fixture().with_file_name("barcodes.txt");
    let digest = format!("{:x}", md5::compute(fs::read(&list).unwrap()));
    for i in [4, 6] {
        spec["library_spec"][0]["regions"][i]["onlist"]["md5"] = digest.clone().into();
    }
    fs::write(&path, spec.to_string()).unwrap();
    let opts = ["--onlist-dir", list.parent().unwrap().to_str().unwrap()];
    success(generate_from(
        &path,
        &dir.join("fallback"),
        "perfect",
        &opts,
    ));
    let bad = dir.join("barcodes.txt");
    fs::write(&bad, "AAAA\n").unwrap();
    let out = dir.join("invalid");
    let rejected = generate_from(&path, &out, "perfect", &opts);
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("MD5 mismatch"));
    assert!(!out.exists());
    let first = format!("BC1={}", list.display());
    let second = format!("BC2={}", list.display());
    success(generate_from(
        &path,
        &dir.join("explicit"),
        "perfect",
        &["--onlist", &first, "--onlist", &second],
    ));
    let wrong = format!("BC1={}", bad.display());
    let rejected = generate_from(
        &path,
        &out,
        "perfect",
        &["--onlist", &wrong, "--onlist", &second],
    );
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("MD5 mismatch"));
    let rejected = generate(&out, "perfect", &["--onlist", &wrong, "--onlist", &wrong]);
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("duplicate --onlist"));
}
