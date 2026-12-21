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
