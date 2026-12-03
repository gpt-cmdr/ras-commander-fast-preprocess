//! The default follows local-disk HEC-RAS. D-4 has an opt-in Composite LC mask correction.
//! D-5 has an opt-in approximation of the network-share MFN drop. See docs/native-defects.md.
//!
//! Fixtures are under the semicolon-separated `RAS_PREPROCESS_STAGE2_FIXTURES` roots.
//! `both-local-701` and `both-local-702` apply the overrides with 21 calibration rows.
//! The archived `both` is the share reference. `mfn` has matching counts, so the share
//! approximation cannot act. `clc` uses Composite LC and `base` has neither option.
//! `clcmfn_g01_one_mask` reads the workstream J oracle `be-g01-clcmfn/src/BaldEagleDamBrk.g01.oracle.hdf`
//! under `FAST_PREPROCESS_ORACLE_ROOT` (`test-support/oracle_root.rs`).

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;
use std::process::Command;

use serde_json::{Value, json};

#[path = "../../../test-support/oracle_root.rs"]
mod oracle_root;

const D4: &str = "hecras-composite-mask-stale";
const D5: &str = "hecras-network-share-face-mann-drop";
const D5_NOTICE: &str = "hecras-network-share-mfn-overrides";
const D5_FLAG: &str = "--hecras-network-share-mfn-drop";
const NOTICE: &str = "hecras-composite-mask-worker-dependent";

fn fixture(variant: &str) -> Option<PathBuf> {
    let roots = std::env::var("RAS_PREPROCESS_STAGE2_FIXTURES")
        .unwrap_or_else(|_| r"<fixture root: set the environment variable>".into());
    let found = roots
        .split(';')
        .map(|r| {
            PathBuf::from(r)
                .join(format!("be701-{variant}"))
                .join("run1")
                .join("BaldEagleDamBrk.g09.hdf")
        })
        .find(|p| p.is_file());
    if found.is_none() {
        fixture_policy::missing(format_args!("be701-{variant} not found under {roots}"));
    }
    found
}

/// `all --compare` with `extra`; the report and stderr (or the failure's stderr).
fn run(path: &std::path::Path, extra: &[&str]) -> Result<(Value, String), String> {
    let out = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
        .arg("all")
        .arg(path)
        .args(["--compare", "--threads", "8"])
        .args(extra)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    if !out.status.success() {
        return Err(stderr);
    }
    Ok((serde_json::from_slice(&out.stdout).unwrap(), stderr))
}

fn cell_n_bitwise(v: &Value) -> (u64, u64) {
    let a = &v["areas"][0];
    (
        a["parity"]["stage2_cell_n"]["bitwise"].as_u64().unwrap(),
        a["cells"].as_u64().unwrap(),
    )
}

fn stage3_bitwise(v: &Value) -> (u64, u64) {
    let a = &v["areas"][0];
    (
        a["parity"]["stage3"]["faces_bitwise"].as_u64().unwrap(),
        a["faces"].as_u64().unwrap(),
    )
}

fn ids(v: &Value, key: &str) -> Vec<String> {
    v[key]
        .as_array()
        .unwrap()
        .iter()
        .map(|n| n["id"].as_str().unwrap().to_string())
        .collect()
}

/// The default copies HEC-RAS (bitwise) and, with Composite LC, gives the worker-count notice.
#[test]
fn native_default_is_bitwise_with_notice() {
    for (variant, notice) in [
        ("clc", true),
        ("both-local-701", true),
        ("both-local-702", true),
        ("mfn", false),
        ("base", false),
    ] {
        let Some(p) = fixture(variant) else { continue };
        let (v, stderr) = run(&p, &[]).unwrap();
        let (b, n) = cell_n_bitwise(&v);
        assert_eq!(b, n, "{variant} cell n");
        let (b, n) = stage3_bitwise(&v);
        assert_eq!(b, n, "{variant} face tables");
        assert_eq!(v["corrections"], json!([]), "{variant}");
        assert_eq!(v["mode"], "native");
        assert_eq!(v["hecras_workers"], 1);
        if notice {
            let expected = if variant.starts_with("both-local") {
                vec![NOTICE, D5_NOTICE]
            } else {
                vec![NOTICE]
            };
            assert_eq!(ids(&v, "notices"), expected, "{variant}");
            let n = &v["notices"][0];
            assert_eq!(n["areas"], json!(["BaldEagleCr"]));
            assert_eq!(n["hecras_workers"], 1);
            let m = n["message"].as_str().unwrap();
            assert!(
                m.contains("1 worker thread") && m.contains("--correct-composite-mask"),
                "{m}"
            );
            assert_eq!(
                stderr
                    .lines()
                    .filter(|l| l.contains("notice:") && l.contains("Composite LC"))
                    .count(),
                1,
                "{stderr}"
            );
        } else {
            assert_eq!(v["notices"], json!([]), "{variant}");
        }
    }
}

/// D-4: the correction changes 2,184 cells' n on `clc` (the former corrected mode's departure)
/// and is recorded; no notice then.
#[test]
fn composite_mask_correction() {
    let Some(p) = fixture("clc") else { return };
    let (v, stderr) = run(&p, &["--correct-composite-mask"]).unwrap();
    let (b, n) = cell_n_bitwise(&v);
    assert_eq!(n - b, 2184);
    assert_eq!(
        v["corrections"],
        json!([{"id": D4, "name": "Composite LC cell mask", "areas": ["BaldEagleCr"]}])
    );
    assert_eq!(v["notices"], json!([]));
    assert_eq!(
        stderr.lines().filter(|l| l.contains(D4)).count(),
        1,
        "{stderr}"
    );
}

/// D-5: the share approximation changes face tables on `both` and nothing on `mfn`.
#[test]
fn network_share_mfn_drop() {
    if let Some(p) = fixture("both") {
        let (default, _) = run(&p, &[]).unwrap();
        let (b, n) = stage3_bitwise(&default);
        assert!(b < n, "the share changed face tables");
        assert_eq!(default["corrections"], json!([]));
        let (v, _) = run(&p, &[D5_FLAG]).unwrap();
        let (b, n) = stage3_bitwise(&v);
        assert_eq!(b, n, "the opt-in matches the archived share");
        assert_eq!(
            cell_n_bitwise(&v).0,
            cell_n_bitwise(&v).1,
            "cell n is not affected by D-5"
        );
        assert_eq!(ids(&v, "corrections"), vec![D5]);
        assert_eq!(v["corrections"][0]["areas"], json!(["BaldEagleCr"]));
        // D-4 stays native, so its notice still fires.
        assert_eq!(ids(&v, "notices"), vec![NOTICE, D5_NOTICE]);
    }
    if let Some(p) = fixture("mfn") {
        let (v, stderr) = run(&p, &[D5_FLAG]).unwrap();
        assert_eq!(v["corrections"], json!([]));
        assert!(stderr.contains("changed nothing"), "{stderr}");
        assert_eq!(stage3_bitwise(&v).0, stage3_bitwise(&v).1);
    }
}

/// `--hecras-workers`: 2 and 4 give the 1-worker result on `clc` (native measured identical);
/// 8 differs from the 1-worker native in cell 10,000 only, where native at 8 workers starts a
/// fresh mask (D-4, workstream R2); out-of-range counts are refused.
#[test]
fn hecras_workers() {
    if let Some(p) = fixture("clc") {
        for w in ["2", "4"] {
            let (v, _) = run(&p, &["--hecras-workers", w]).unwrap();
            assert_eq!(cell_n_bitwise(&v).0, cell_n_bitwise(&v).1, "workers {w}");
            assert_eq!(v["notices"][0]["hecras_workers"], w.parse::<u64>().unwrap());
            assert_eq!(v["notices"][0]["hecras_processors"], 8);
            assert!(
                v["notices"][0]["message"]
                    .as_str()
                    .unwrap()
                    .contains(&format!("{w} worker threads"))
            );
        }
        let (v, _) = run(&p, &["--hecras-workers", "8"]).unwrap();
        assert_eq!(cell_n_bitwise(&v).1 - cell_n_bitwise(&v).0, 1);
        assert_eq!(
            v["areas"][0]["parity"]["stage2_cell_n"]["first_differing"],
            json!([10000])
        );
        for bad in [["--hecras-workers", "0"], ["--hecras-processors", "0"]] {
            let e = run(&p, &bad).unwrap_err();
            assert!(e.contains(bad[0]) && e.contains("must be 1 to"), "{e}");
        }
        // The correction does not depend on the worker count.
        let (v, _) = run(&p, &["--hecras-workers", "8", "--correct-composite-mask"]).unwrap();
        assert_eq!(ids(&v, "corrections"), vec![D4]);
    }
    if let Some(p) = fixture("base") {
        run(&p, &["--hecras-workers", "8"]).unwrap();
    }
}

/// D-4 above 4 workers: native HEC-RAS 7.0.2 on `clc` at RAS Mapper worker limits 4, 5, 6, 7,
/// 8, 12 and 16 (8-processor host) is reproduced bitwise, cell n and every family dataset, by
/// the.NET `Parallel.For` schedule (`RAS_PREPROCESS_D4_FIXTURES`, default
/// a local work folder).
#[test]
fn hecras_workers_match_native_7_0_2() {
    let root = PathBuf::from(
        std::env::var("RAS_PREPROCESS_D4_FIXTURES")
            .unwrap_or_else(|_| r"<fixture root: set the environment variable>".into()),
    );
    if !root.is_dir() {
        fixture_policy::missing(format_args!(
            "D-4 worker fixture not found at {}",
            root.display()
        ));
        return;
    }
    for w in ["4", "5", "6", "7", "8", "12", "16"] {
        let p = root.join(format!("BaldEagleDamBrk.g09.w{w}.hdf"));
        let (v, _) = run(&p, &["--hecras-workers", w]).unwrap();
        let (b, n) = cell_n_bitwise(&v);
        assert_eq!(b, n, "workers {w}: cell n");
        let fam = &v["areas"][0]["parity"]["stage2_families"];
        let mut checked = 0;
        for (family, params) in fam.as_object().unwrap() {
            for (name, r) in params.as_object().unwrap() {
                if let (Some(b), Some(n)) = (r["bitwise"].as_u64(), r["values"].as_u64()) {
                    assert_eq!(b, n, "workers {w}: {family}/{name}");
                    checked += 1;
                }
            }
        }
        assert!(checked >= 4, "workers {w}: {checked} family datasets");
        if w == "16" {
            // The 1-worker rule differs from this native run (the comparison discriminates).
            let (v1, _) = run(&p, &[]).unwrap();
            assert_eq!(cell_n_bitwise(&v1).1 - cell_n_bitwise(&v1).0, 72);
        }
    }
}

/// The hidden `--mode corrected` alias equals the D-4 flag with `--units root`, and is hidden.
#[test]
fn mode_alias() {
    if let Some(p) = fixture("both-local-701") {
        let (a, _) = run(&p, &["--mode", "corrected"]).unwrap();
        let (b, stderr) = run(
            &p,
            &[
                "--correct-composite-mask",
                "--correct-face-mann-overrides",
                "--units",
                "root",
            ],
        )
        .unwrap();
        assert!(stderr.contains("--correct-face-mann-overrides is obsolete"));
        for k in ["corrections", "units", "mode"] {
            assert_eq!(a[k], b[k], "{k}");
        }
        assert_eq!(ids(&a, "corrections"), vec![D4]);
        assert_eq!(a["units"], "root");
        assert_eq!(cell_n_bitwise(&a), cell_n_bitwise(&b));
        assert_eq!(stage3_bitwise(&a), stage3_bitwise(&b));
        let (n, _) = run(&p, &["--mode", "native"]).unwrap();
        assert_eq!(n["corrections"], json!([]));
        assert_eq!(n["units"], "us");
        assert_eq!(stage3_bitwise(&n).0, stage3_bitwise(&n).1);
    }
    let help = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
        .args(["all", "--help"])
        .output()
        .unwrap();
    let help = String::from_utf8_lossy(&help.stdout);
    assert!(!help.contains("--mode"), "{help}");
    assert!(!help.contains("--correct-face-mann-overrides"), "{help}");
    for f in [
        "--correct-composite-mask",
        D5_FLAG,
        "--hecras-workers",
        "--hecras-processors",
        "--correct-rotated-ellipse-crossings",
        "--correct-green-ampt-optional",
    ] {
        assert!(help.contains(f), "{f}");
    }
}

/// `all --out`: the manifest records `corrections`; `scripts/hdf_writeback.py` turns its ids into
/// the `ras-commander Corrections` attribute (checked by the workstream W test for Stage 1).
#[test]
fn manifest_records_stage2_corrections() {
    let Some(clc) = fixture("clc") else { return };
    let Some(both) = fixture("both") else { return };
    let tmp = std::env::temp_dir().join(format!("ras-preprocess-stage2-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    for (index, (p, extra, want, notices)) in [
        (&clc, &[][..], json!([]), vec![NOTICE]),
        (&clc, &["--correct-composite-mask"][..], json!([D4]), vec![]),
        (&both, &[D5_FLAG][..], json!([D5]), vec![NOTICE, D5_NOTICE]),
    ]
    .into_iter()
    .enumerate()
    {
        let bundle = tmp.join(format!("b{index}"));
        let out = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
            .arg("all")
            .arg(p)
            .args(["--threads", "8", "--out"])
            .arg(&bundle)
            .args(extra)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let m: Value =
            serde_json::from_str(&std::fs::read_to_string(bundle.join("manifest.json")).unwrap())
                .unwrap();
        let got: Vec<Value> = m["corrections"]
            .as_array()
            .unwrap()
            .iter()
            .map(|c| c["id"].clone())
            .collect();
        assert_eq!(Value::Array(got), want);
        assert_eq!(ids(&m, "notices"), notices);
    }
    let _ = std::fs::remove_dir_all(&tmp);
}

/// D-4 partition (2026-11-29): on Bald Eagle g01 with Composite LC (87,039 real cells), native at
/// worker limits 1, 2, 4 and 8 equals one mask carried through every cell; the former 4,000-cell
/// partition differed at cells 68,000 and 68,001. `evidence/d4-partition/partition-rule-701.json`.
#[test]
fn clcmfn_g01_one_mask() {
    let Some(p) = oracle_root::oracle(r"be-g01-clcmfn\src\BaldEagleDamBrk.g01.oracle.hdf") else {
        return;
    };
    for w in ["1", "4"] {
        // g01 has a storage area joined to the 2D area (validation of the 2D tables only).
        let (v, _) = run(
            &p,
            &[
                "--sort",
                "introsort",
                "--hecras-workers",
                w,
                "--allow-unqualified-component",
                "storage-areas,sa-connections",
            ],
        )
        .unwrap();
        assert_eq!(cell_n_bitwise(&v).0, cell_n_bitwise(&v).1, "workers {w}");
        assert_eq!(ids(&v, "notices"), vec![NOTICE]);
    }
}

/// D-2: a Green-Ampt layer without `Residual Soil Water Content` and `Pore Size Distribution
/// Index` fails by default, as native does; `--correct-green-ampt-optional` writes -9999 for them
/// and records the correction (`RAS_PREPROCESS_D2_FIXTURE`, default
/// a local work folder).
#[test]
fn green_ampt_optional_correction() {
    let p = PathBuf::from(
        std::env::var("RAS_PREPROCESS_D2_FIXTURE")
            .unwrap_or_else(|_| r"<fixture root: set the environment variable>".into()),
    );
    if !p.is_file() {
        fixture_policy::missing(format_args!("D-2 fixture not found at {}", p.display()));
        return;
    }
    let e = run(&p, &[]).unwrap_err();
    assert!(
        e.contains("Residual Soil Water Content has no value")
            && e.contains("--correct-green-ampt-optional"),
        "{e}"
    );
    let (v, stderr) = run(&p, &["--correct-green-ampt-optional"]).unwrap();
    assert_eq!(
        ids(&v, "corrections"),
        vec!["hecras-green-ampt-optional-mandatory"]
    );
    assert!(
        stderr.contains("hecras-green-ampt-optional-mandatory"),
        "{stderr}"
    );
    let inf = &v["areas"][0]["parity"]["stage2_families"]["Infiltration"];
    for k in [
        "Wetting Front Suction",
        "Saturated Hydraulic Conductivity",
        "Initial Soil Water Content",
        "Saturated Soil Water Content",
    ] {
        assert_eq!(inf[k]["bitwise"], inf[k]["values"], "{k}");
    }
    // An SCS layer: the correction changes nothing, and the output is native.
    if let Some(base) = fixture("base") {
        let (v, _) = run(&base, &["--correct-green-ampt-optional"]).unwrap();
        assert_eq!(v["corrections"], json!([]));
        assert_eq!(cell_n_bitwise(&v).0, cell_n_bitwise(&v).1);
    }
}

/// D-8: Bald Eagle g09 with a 120 ft land cover (256-pixel GeoTIFF tiles) and
/// Composite LC. Native drops the last tile column or row of a cell query reaching less than
/// 94.4 ft into it, and averages those pixels as NoData. The default copies it: cell n and every
/// family dataset bitwise with native 7.0.1 (before R2: 60 cells of n, 65 curve numbers, 57
/// abstraction ratios, 16 percent impervious). `--correct-tiff-tile-drop` reads every tile
/// (`RAS_PREPROCESS_D8_FIXTURE`, default
/// a local work folder).
#[test]
fn tiff_tile_drop_matches_native() {
    let p = PathBuf::from(
        std::env::var("RAS_PREPROCESS_D8_FIXTURE")
            .unwrap_or_else(|_| r"<fixture root: set the environment variable>".into()),
    );
    if !p.is_file() {
        fixture_policy::missing(format_args!("D-8 fixture not found at {}", p.display()));
        return;
    }
    let (v, _) = run(&p, &[]).unwrap();
    let (b, n) = cell_n_bitwise(&v);
    assert_eq!(b, n, "default: cell n");
    assert_eq!(v["corrections"], json!([]));
    assert!(
        v["areas"][0]["tin_and_tiff_rules"]["tiff_tile_drop_pixels"]
            .as_u64()
            .unwrap()
            > 0
    );
    let fam = &v["areas"][0]["parity"]["stage2_families"];
    let mut checked = 0;
    for (family, params) in fam.as_object().unwrap() {
        for (name, r) in params.as_object().unwrap() {
            if let (Some(b), Some(n)) = (r["bitwise"].as_u64(), r["values"].as_u64()) {
                assert_eq!(b, n, "default: {family}/{name}");
                checked += 1;
            }
        }
    }
    assert!(checked >= 3, "{checked} family datasets");
    let (c, stderr) = run(&p, &["--correct-tiff-tile-drop"]).unwrap();
    assert_eq!(
        c["corrections"],
        json!([{"id": "hecras-tiff-tile-drop", "name": "Composite LC GeoTIFF tile drop", "areas": ["BaldEagleCr"]}])
    );
    assert!(stderr.contains("hecras-tiff-tile-drop"), "{stderr}");
    let (b, n) = cell_n_bitwise(&c);
    assert_eq!(
        n - b,
        60,
        "corrected: the 60 cells native's tile drop changes"
    );
}
