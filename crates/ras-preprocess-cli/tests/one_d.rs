//! `all` and `xs-htab --out` on 1D-only HEC-RAS 7.0.2 geometries (workstream D1).
//!
//! Bald Eagle (1D-only, no structures) is in scope: `all --out` writes the 1D table bundle in
//! `1d/` and records it under `one_d`. Beaver Creek has a permanent ineffective-flow block and a
//! bridge; with the bridge allowed for validation, `all` writes its 1D bundle, as it does for West
//! Fork with its bridges and culverts allowed. A geometry with any refused item (Junction
//! Hydraulics without its text geometry) is refused whole before anything is written. Fixtures: `RAS_PREPROCESS_XS_FIXTURES` (default
//! a local work folder).

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;
use std::process::Command;

use serde_json::Value;

fn bin() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"));
    c.env_remove("RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS");
    c
}

fn fixture(case: &str, name: &str) -> Option<PathBuf> {
    let root = std::env::var_os("RAS_PREPROCESS_XS_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    let path = root.join(case).join(name);
    if !path.is_file() {
        fixture_policy::missing(format_args!("1D fixture {}", path.display()));
        return None;
    }
    Some(path)
}

fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ras-preprocess-1d-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn all_writes_the_1d_bundle_of_a_1d_only_702_geometry() {
    let Some(path) = fixture("eagle", "BaldEagle.g01.hdf") else {
        return;
    };
    let dir = temp_dir("eagle");
    let out = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(dir.join("b"))
        .args(["--power-body", "l9"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!(v["refused"].is_null(), "{v}");
    assert_eq!(v["one_d"]["sections"], 178);
    assert_eq!(v["one_d"]["bundle"], "1d");
    let m: Value =
        serde_json::from_slice(&std::fs::read(dir.join("b").join("manifest.json")).unwrap())
            .unwrap();
    assert_eq!(m["one_d"], v["one_d"]);
    assert_eq!(m["datasets"], serde_json::json!([]));
    let one_d: Value = serde_json::from_slice(
        &std::fs::read(dir.join("b").join("1d").join("manifest.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(one_d["kind"], "ras-preprocess 1D cross-section tables");
    assert_eq!(one_d["datasets"].as_array().unwrap().len(), 25);
    assert_eq!(one_d["slice_width"], 23);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn permanent_blocks_are_written_when_the_bridge_is_allowed() {
    let Some(path) = fixture("bridge", "beaver.g01.hdf") else {
        return;
    };
    let dir = temp_dir("bridge");
    let out = bin()
        .args(["--allow-unqualified-component", "bridges"])
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(dir.join("b"))
        .args(["--power-body", "l9"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!(v["refused"].is_null(), "{v}");
    assert_eq!(v["one_d"]["sections"], 57);
    let one_d: Value = serde_json::from_slice(
        &std::fs::read(dir.join("b").join("1d").join("manifest.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(one_d["datasets"].as_array().unwrap().len(), 25);
    assert_eq!(one_d["slice_width"], 23);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn west_fork_is_written_when_its_structures_are_allowed() {
    // Every West Fork item is computed, including reach cell 172.
    let Some(path) = fixture("westfork", "WF_WestForkCalcasieu.g01.hdf") else {
        return;
    };
    let dir = temp_dir("westfork");
    let out = bin()
        .args(["--allow-unqualified-component", "bridges,culverts"])
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(dir.join("b"))
        .args(["--power-body", "l9"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!(v["refused"].is_null(), "{v}");
    assert_eq!(v["one_d"]["sections"], 1808);
    let one_d: Value = serde_json::from_slice(
        &std::fs::read(dir.join("b").join("1d").join("manifest.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(one_d["datasets"].as_array().unwrap().len(), 27);
    assert_eq!(one_d["slice_width"], 29);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_refused_item_refuses_the_whole_1d_geometry() {
    // Junction Hydraulics without its plain-text geometry: the junction
    // endpoint order is unknown, so the whole 1D geometry is refused.
    let Some(source) = fixture("junction", "JunctionHydraulics.g01.hdf") else {
        return;
    };
    let dir = temp_dir("junction-no-text");
    let path = dir.join("JunctionHydraulics.g01.hdf");
    std::fs::copy(&source, &path).unwrap();
    let report = dir.join("r.json");
    let out = bin()
        .args(["--allow-unqualified-component", "bridges,culverts"])
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(dir.join("b"))
        .arg("--report")
        .arg(&report)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(3), "{stderr}");
    assert!(!dir.join("b").exists(), "a bundle was written");
    let v: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(v["refused"]["reason"], "1d-tables-refused");
    assert_eq!(v["refused"]["items"].as_array().unwrap().len(), 1, "{v}");
    assert!(stderr.contains("nothing was written"), "{stderr}");
    let from_file: Value =
        serde_json::from_str(&std::fs::read_to_string(&report).unwrap()).unwrap();
    assert_eq!(from_file, v);
    // xs-htab --out refuses too and writes nothing.
    let out = bin()
        .arg("xs-htab")
        .arg(&path)
        .arg("--out")
        .arg(dir.join("x"))
        .args(["--power-body", "l9"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(3));
    assert!(!dir.join("x").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn structures_keep_a_1d_geometry_refused() {
    let Some(path) = fixture("junction", "JunctionHydraulics.g01.hdf") else {
        return;
    };
    let dir = temp_dir("junction");
    let out = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(dir.join("b"))
        .output()
        .unwrap();
    assert_eq!(
        out.status.code(),
        Some(3),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v: Value = serde_json::from_slice(&out.stdout).unwrap();
    let ids: Vec<&str> = v["refused"]["components"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| c["id"].as_str().unwrap())
        .collect();
    assert_eq!(ids, ["bridges", "culverts"]);
    assert!(!dir.join("b").exists());
    let _ = std::fs::remove_dir_all(&dir);
}
