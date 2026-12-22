#[path = "../src/relation_plan.rs"]
mod wire;
use serde_json::{json, Value};
use std::{fs, path::Path, process::Command};
use wire::{Basis, Check, Plan};

fn bind(spec: &Path, path: &Path, checks: Vec<Check>) {
    let assay = seqspec::utils::load_spec_path(spec).unwrap();
    let mut plan = Plan {
        spec_sha256: wire::spec_digest(&assay),
        plan_sha256: String::new(),
        checks,
    };
    let (t, s, c) = ("a".repeat(64), "b".repeat(64), "c".repeat(64));
    plan.plan_sha256 = plan.digest("test", &t, &s, &c);
    let report = json!({"schema_version":"0.2.0","trace_sha256":t,"configurations":{"test":{"state_sha256":s,"config_sha256":c,"plan":plan}}});
    fs::write(path, report.to_string()).unwrap();
    assert_eq!(wire::load(path, None, &assay).unwrap().plan, plan);
}
#[test]
fn paired_edits_share_the_baseline_but_only_the_molecule_changes_both_mates() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("relations.json");
    let spec = Path::new("tests/fixtures/assay.json");
    bind(
        spec,
        &path,
        vec![Check::Equal {
            basis: Basis::SamePosition,
            reads: ["R1".into(), "R2".into()],
            cycles: vec![[1, 24]],
            complement: true,
        }],
    );
    let dest = temp.path().join("out");
    let run = |site: &str| {
        Command::new(env!("CARGO_BIN_EXE_seqgen"))
            .arg("generate")
            .arg(spec)
            .arg("--relations")
            .arg(&path)
            .args(["-n", "30", "--fault-at", site, "--fraction", "0.5", "--out"])
            .arg(&dest)
            .output()
            .unwrap()
    };
    assert!(!run("R1:2").status.success());
    assert!(!dest.exists());
    let out = run("R1:1");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let rows = |layer: &str| {
        fs::read_to_string(dest.join(layer).join("truth.jsonl"))
            .unwrap()
            .lines()
            .map(|s| serde_json::from_str::<Value>(s).unwrap())
            .collect::<Vec<_>>()
    };
    let mut n = 0;
    for (a, b) in rows("molecule").iter().zip(rows("read")) {
        assert_eq!(a["molecules"], b["molecules"]);
        assert_eq!(a["selected"], b["selected"]);
        if a["selected"] == true {
            n += 1;
            assert_eq!(a["relation_fault"]["target"]["checks"], json!([1]));
            assert_eq!(
                a["outcome"]["reads"][0]["sequence"],
                b["outcome"]["reads"][0]["sequence"]
            );
            assert_eq!(a["outcome"]["reads"][1]["changed"], true);
            assert_eq!(b["outcome"]["reads"][1]["changed"], false);
        }
    }
    assert!(n > 0 && n < 30);
}

// BC1 and BC2 share a list but are independent. A third barcode immediately
// before the 16-base tail is a reverse copy of BC1, seen only by a longer R2.
fn barcode_fixture(dir: &Path, visible: usize) -> (std::path::PathBuf, std::path::PathBuf) {
    let mut spec: Value = serde_json::from_str(include_str!("fixtures/assay.json")).unwrap();
    let root = &mut spec["library_spec"][0];
    root["sequence"] = json!(root["sequence"]
        .as_str()
        .unwrap()
        .replace("CGTAXXXXXXXXXXXXXXXXXXXX", "CGTANNNNXXXXXXXXXXXXXXXX"));
    let regions = root["regions"].as_array_mut().unwrap();
    let mut copy = regions[4].clone();
    copy["region_id"] = json!("BC3");
    copy["onlist"]["file_id"] = json!("copy");
    copy["onlist"]["filename"] = json!("copy.txt");
    copy["onlist"]["url"] = json!("copy.txt");
    regions[8]["sequence"] = json!("XXXXXXXXXXXXXXXX");
    regions[8]["min_len"] = json!(16);
    regions[8]["max_len"] = json!(16);
    regions.insert(8, copy);
    let r2 = &mut spec["sequence_spec"][1];
    r2["primer_id"] = json!("P2");
    r2["min_len"] = json!(16 + visible);
    r2["max_len"] = json!(16 + visible);
    fs::write(
        dir.join("barcodes.txt"),
        include_str!("fixtures/barcodes.txt"),
    )
    .unwrap();
    fs::write(dir.join("copy.txt"), "TTTT\nACGG\nTGCA\n").unwrap();
    let file = dir.join("spec.json");
    let path = dir.join("relations.json");
    fs::write(&file, spec.to_string()).unwrap();
    let mut checks = vec![];
    let mut observations = vec![];
    if visible > 0 {
        checks.push(Check::Equal {
            basis: Basis::SameSymbol,
            reads: ["R1".into(), "R2".into()],
            cycles: (0..visible).map(|i| [11 + i, 17 + i]).collect(),
            complement: false,
        });
        observations.push(
            json!({"read":"R2","cycles":[17,16+visible],"offsets":[0,visible-1],"reverse":false}),
        );
    }
    bind(&file, &path, checks);
    let mut doc: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    let side = |at, obs: Value| json!({"config":"test","material":{"source":"BC1","region":"BC1","strand_start":at,"source_start":0,"width":4},"observations":obs});
    doc["relations"] = json!([{
        "kind":"same_symbol","scope":"within_product",
        "left":side(26,json!([{"read":"R1","cycles":[11,14],"offsets":[0,3],"reverse":false}])),
        "right":side(44,json!(observations))
    }]);
    fs::write(&path, doc.to_string()).unwrap();
    (file, path)
}

fn generate(spec: &Path, plan: Option<&Path>, out: &Path) -> std::process::Output {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_seqgen"));
    cmd.arg("generate")
        .arg(spec)
        .args(["-n", "32", "--flank-length", "3", "--out"])
        .arg(out);
    if let Some(path) = plan {
        cmd.arg("--relations").arg(path);
    }
    cmd.output().unwrap()
}

#[test]
fn hidden_and_partly_read_barcodes_share_a_whole_draw_only_when_declared() {
    for visible in [0, 2, 4] {
        let tmp = tempfile::tempdir().unwrap();
        let (spec, path) = barcode_fixture(tmp.path(), visible);
        let run = |name: &str, plan: Option<&Path>| {
            let dest = tmp.path().join(name);
            let result = generate(&spec, plan, &dest);
            assert!(
                result.status.success(),
                "{}",
                String::from_utf8_lossy(&result.stderr)
            );
            fs::read_to_string(dest.join("perfect/truth.jsonl"))
                .unwrap()
                .lines()
                .map(|line| {
                    let row: Value = serde_json::from_str(line).unwrap();
                    row["molecules"]["dna"]
                        .as_str()
                        .unwrap()
                        .as_bytes()
                        .to_vec()
                })
                .collect::<Vec<_>>()
        };
        let off = run("off", None);
        let on = run("on", Some(&path));
        assert_ne!(off, on);
        assert!(on.iter().any(|m| m[29..33] != m[39..43]));
        for (raw, linked) in off.iter().zip(&on) {
            assert_eq!(
                linked[47..51],
                seqgen::model::reverse_complement(&linked[29..33])
            );
            assert_eq!(raw[..47], linked[..47]);
            assert_eq!(raw[51..], linked[51..]);
        }
    }
}

#[test]
fn ambiguous_hidden_copy_orientation_fails_before_writing() {
    let tmp = tempfile::tempdir().unwrap();
    let (spec, path) = barcode_fixture(tmp.path(), 0);
    for list in ["barcodes.txt", "copy.txt"] {
        fs::write(tmp.path().join(list), "AAAA\nTTTT\n").unwrap();
    }
    let dest = tmp.path().join("out");
    let result = generate(&spec, Some(&path), &dest);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("orientation"));
    assert!(!dest.exists());
}

#[test]
fn identical_onlists_only_bind_explicit_copies_in_the_selected_product() {
    let tmp = tempfile::tempdir().unwrap();
    let (spec, path) = barcode_fixture(tmp.path(), 0);
    fs::write(
        tmp.path().join("copy.txt"),
        include_str!("fixtures/barcodes.txt"),
    )
    .unwrap();
    let mut doc: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    let relations = doc["relations"].as_array_mut().unwrap();
    let mut other = relations[0].clone();
    other["left"]["config"] = json!("elsewhere");
    other["right"]["config"] = json!("elsewhere");
    other["right"]["material"]["strand_start"] = json!(36);
    relations.push(other);
    let mut ancestry = relations[0].clone();
    ancestry["kind"] = json!("tag_ancestry");
    ancestry["scope"] = json!("across_products");
    ancestry["same_symbol"] = json!(true);
    ancestry["right"]["material"]["strand_start"] = json!(36);
    relations.push(ancestry);
    fs::write(&path, doc.to_string()).unwrap();
    let dest = tmp.path().join("out");
    let result = generate(&spec, Some(&path), &dest);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let mut different = 0;
    for line in fs::read_to_string(dest.join("perfect/truth.jsonl"))
        .unwrap()
        .lines()
    {
        let row: Value = serde_json::from_str(line).unwrap();
        let m = row["molecules"]["dna"].as_str().unwrap();
        assert_eq!(&m[29..33], &m[47..51]);
        different += usize::from(m[29..33] != m[39..43]);
    }
    assert!(different > 0);
}

#[test]
fn reject_inconsistent_material_before_writing() {
    let tmp = tempfile::tempdir().unwrap();
    let (spec, path) = barcode_fixture(tmp.path(), 0);
    let input: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    let dest = tmp.path().join("out");
    for (field, value, why) in [
        ("source", json!("other"), "different sources"),
        (
            "strand_start",
            json!(usize::MAX),
            "outside exported library",
        ),
        ("source_start", json!(4), "shared source offsets"),
        // BC2 is visible. A molecular rule must not add a new visible equality.
        ("strand_start", json!(36), "conflict with projected checks"),
    ] {
        let mut doc = input.clone();
        doc["relations"][0]["right"]["material"][field] = value;
        fs::write(&path, doc.to_string()).unwrap();
        let result = generate(&spec, Some(&path), &dest);
        let msg = String::from_utf8_lossy(&result.stderr);
        assert!(!result.status.success() && msg.contains(why), "{msg}");
        assert!(!dest.exists());
    }
}
