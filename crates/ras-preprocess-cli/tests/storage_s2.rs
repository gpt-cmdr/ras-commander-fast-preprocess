//! Storage areas, lateral structures, SA/SA connections and the compiled solver connectivity
//! against native HEC-RAS 7.0.2 (workstream S2).
//!
//! Each fixture is the first of two native geometry-preprocessing runs whose geometry HDFs
//! are byte-identical (`scripts/storage_s2/freeze_fixtures.py`). `xs-htab --compare` must
//! report every connectivity dataset and attribute and `Polygon Area` bitwise; `all --out`
//! writes the qualified geometries and refuses those with unqualified products before
//! anything is written. Fixtures: `RAS_PREPROCESS_S2_FIXTURES` (default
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
    let root = std::env::var_os("RAS_PREPROCESS_S2_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    let path = root.join(case).join(name);
    if !path.is_file() {
        fixture_policy::missing(format_args!("S2 fixture {}", path.display()));
        return None;
    }
    Some(path)
}

fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ras-preprocess-s2-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// (case, geometry, nodes, internal boundaries, solver rows, every dataset bitwise)
const CASES: &[(&str, &str, u64, u64, u64, bool)] = &[
    ("inline", "Inline_3Gates.g01.hdf", 36, 1, 70, true),
    ("latweir", "LatMultXS.g01.hdf", 59, 1, 115, true),
    ("latreach", "3Reach_with_Lat.g01.hdf", 24, 4, 40, true),
    ("latgates", "TwoGateGrps.g01.hdf", 59, 1, 115, true),
    ("latculv", "Beav_Lateral.g01.hdf", 59, 1, 115, true),
    ("saconn", "Beaver_LS_SAConn.g01.hdf", 18, 2, 30, true),
    ("diamond", "Diamond.g01.hdf", 87, 6, 158, true),
    ("dam-g03", "BaldEagleDamBrk.g03.hdf", 133, 19, 221, true),
    ("canal", "Canal.g01.hdf", 779, 4, 1550, false),
    ("overflow-g01", "Overflow.g01.hdf", 12, 1, 22, true),
    ("overflow-g02", "Overflow.g02.hdf", 12, 1, 22, true),
    ("leveebreach", "LeveeBreach.g01.hdf", 59, 1, 115, true),
    ("saleak", "BeaverSALeak.g01.hdf", 62, 3, 116, true),
    // 8 areas (clockwise polygons), 11 SA/SA weir connections and one pump.
    ("orleans", "OrleansEx.g04.hdf", 371, 28, 678, true),
    // 27 areas (one unreferenced, no row), 20 connections, 28 laterals.
    ("mannings", "Manning'snCalibra.g01.hdf", 471, 50, 814, false),
    // A lateral with no tailwater; rectangular end-walled sections.
    ("hager-g02", "HagerLatWeir.g02.hdf", 22, 1, 42, true),
    ("ruletimeofday", "RuleTimeofDay.g01.hdf", 36, 1, 70, true),
    // Two dummy pools joined by a gated SA/SA connection, beside a gated inline weir.
    (
        "ruleandtimeseries",
        "RuleAndTimeSeries.g01.hdf",
        39,
        2,
        72,
        true,
    ),
    ("rulepoolandlat", "RulePoolAndLat.g01.hdf", 37, 2, 70, true),
];

#[test]
fn connectivity_and_polygon_area_are_bitwise_on_every_fixture() {
    for &(case, name, nodes, boundaries, rows, all_bitwise) in CASES {
        let Some(path) = fixture(case, name) else {
            continue;
        };
        let out = bin()
            .arg("xs-htab")
            .arg(&path)
            .arg("--compare")
            .args(["--power-body", "l9"])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{case}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let v: Value = serde_json::from_slice(&out.stdout).unwrap();
        let c = &v["connectivity"];
        assert_eq!(c["status"], "bitwise", "{case}: {c}");
        if nodes > 0 {
            assert_eq!(c["nodes"], nodes, "{case}");
            assert_eq!(c["internal_boundaries"], boundaries, "{case}");
            assert_eq!(c["solver_rows"], rows, "{case}");
        }
        let datasets = v["datasets"].as_object().unwrap();
        for (path, record) in datasets {
            let connectivity = path.starts_with("Geometry/GeomPreprocess/")
                && !path.starts_with("Geometry/GeomPreprocess/XSEC Properties")
                || path.ends_with("Polygon Area");
            if connectivity || all_bitwise {
                assert_eq!(record["status"], "bitwise", "{case}: {path}: {record}");
            }
        }
        assert!(
            datasets.keys().any(|k| k.ends_with("Skyline/ICSP")),
            "{case}"
        );
    }
}

/// Qualified geometries are written whole. Unsupported connections and bridges
/// are refused before anything is written.
#[test]
fn all_writes_qualified_storage_geometries_and_refuses_the_rest() {
    for (case, name, written) in [
        ("latweir", "LatMultXS.g01.hdf", true),
        ("latgates", "TwoGateGrps.g01.hdf", true),
        ("latculv", "Beav_Lateral.g01.hdf", true),
        ("leveebreach", "LeveeBreach.g01.hdf", true),
        ("saleak", "BeaverSALeak.g01.hdf", false),
        ("orleans", "OrleansEx.g04.hdf", true),
        ("mannings", "Manning'snCalibra.g01.hdf", true),
        // The end-wall refusal was lifted with D1 round 5: Hager g02 is bitwise and written.
        ("hager-g02", "HagerLatWeir.g02.hdf", true),
        ("ruleandtimeseries", "RuleAndTimeSeries.g01.hdf", true),
        ("rulepoolandlat", "RulePoolAndLat.g01.hdf", true),
        ("ruletimeofday", "RuleTimeofDay.g01.hdf", true),
        ("overflow-g01", "Overflow.g01.hdf", true),
        ("overflow-g02", "Overflow.g02.hdf", true),
        ("canal", "Canal.g01.hdf", false),
        ("inline", "Inline_3Gates.g01.hdf", true),
        // Broad-crested weir-only SA/SA connections are qualified and bitwise.
        ("saconn", "Beaver_LS_SAConn.g01.hdf", true),
        ("dam-g03", "BaldEagleDamBrk.g03.hdf", false),
        ("diamond", "Diamond.g01.hdf", false),
    ] {
        let Some(path) = fixture(case, name) else {
            continue;
        };
        let dir = temp_dir(case);
        let out = bin()
            .arg("all")
            .arg(&path)
            .arg("--out")
            .arg(dir.join("b"))
            .args(["--power-body", "l9"])
            .output()
            .unwrap();
        if written {
            assert!(
                out.status.success(),
                "{case}: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            if case == "saconn" {
                let cmp = bin()
                    .arg("xs-htab")
                    .arg(&path)
                    .arg("--compare")
                    .args(["--power-body", "l9"])
                    .output()
                    .unwrap();
                assert!(
                    cmp.status.success(),
                    "{case} compare: {}",
                    String::from_utf8_lossy(&cmp.stderr)
                );
                let report: Value = serde_json::from_slice(&cmp.stdout).unwrap();
                assert_eq!(
                    report["connectivity"]["status"], "bitwise",
                    "{case}: {}",
                    report["connectivity"]
                );
                let ds = report["datasets"].as_object().unwrap();
                assert!(!ds.is_empty(), "{case}: empty compare datasets");
                for (ds_path, rec) in ds {
                    assert_eq!(rec["status"], "bitwise", "{case}: {ds_path}: {rec}");
                }
            }
            let one_d: Value = serde_json::from_slice(
                &std::fs::read(dir.join("b").join("1d").join("manifest.json")).unwrap(),
            )
            .unwrap();
            let conn = &one_d["connectivity"];
            let has_storage = matches!(
                case,
                "latweir"
                    | "latgates"
                    | "latculv"
                    | "leveebreach"
                    | "orleans"
                    | "mannings"
                    | "ruleandtimeseries"
                    | "saconn"
            );
            let inline_count = if case == "mannings" {
                2
            } else {
                u64::from(
                    matches!(case, "inline" | "orleans")
                        || case.starts_with("overflow-")
                        || case.starts_with("rule"),
                )
            };
            assert_eq!(one_d["inline_count"], inline_count, "{case}");
            let xsec_info = one_d["datasets"]
                .as_array()
                .unwrap()
                .iter()
                .find(|d| d["dataset"] == "Geometry/Cross Sections/Property Tables/XSEC Info")
                .unwrap();
            assert_eq!(
                xsec_info["shape"][0],
                one_d["section_count"].as_u64().unwrap() + inline_count,
                "{case}"
            );
            let polygon_area = conn["datasets"]
                .as_array()
                .unwrap()
                .iter()
                .any(|d| d["dataset"] == "Geometry/Storage Areas/Polygon Area");
            assert_eq!(polygon_area, has_storage, "{case}");
            let groups = if has_storage { 6 } else { 5 };
            assert_eq!(conn["groups"].as_array().unwrap().len(), groups, "{case}");
        } else {
            assert_eq!(
                out.status.code(),
                Some(3),
                "{case}: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            assert!(!dir.join("b").exists(), "{case}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
