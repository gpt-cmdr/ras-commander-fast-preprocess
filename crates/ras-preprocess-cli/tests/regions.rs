//! `Geometry/Land Cover (Manning's n)` (workstream R2): Muncie g04 roughness regions against
//! native HEC-RAS 7.0.2 (`RAS_PREPROCESS_REGIONS_FIXTURE`, default
//! a local work folder).
//!
//! All eight datasets are bitwise, `Internal Cells` included: its order is the mesh cell spatial
//! index query.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;
use std::process::Command;

use serde_json::Value;

fn fixture() -> Option<PathBuf> {
    let p = PathBuf::from(
        std::env::var("RAS_PREPROCESS_REGIONS_FIXTURE")
            .unwrap_or_else(|_| r"<fixture root: set the environment variable>".into()),
    );
    if !p.is_file() {
        fixture_policy::missing(format_args!(
            "Muncie g04 7.0.2 regions fixture not found at {}",
            p.display()
        ));
        return None;
    }
    Some(p)
}

#[test]
fn muncie_g04_regions_match_native_7_0_2() {
    let Some(p) = fixture() else { return };
    let out = std::env::temp_dir().join(format!("ras-preprocess-regions-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&out);
    let o = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
        .arg("all")
        .arg(&p)
        .args([
            "--compare",
            "--threads",
            "4",
            "--allow-unqualified-component",
            "all",
            "--out",
        ])
        .arg(&out)
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let v: Value = serde_json::from_slice(&o.stdout).unwrap();
    let r = &v["land_cover_regions"];
    assert_eq!(r["source"], "plain-text");
    assert_eq!(r["regions"][0]["name"], "Flat Area");
    assert_eq!(r["regions"][0]["2d_area"], "2D Interior Area");
    assert_eq!(
        (
            r["internal_cells"].as_u64(),
            r["internal_faces"].as_u64(),
            r["external_faces"].as_u64()
        ),
        (Some(1918), Some(3762), Some(193))
    );
    for d in [
        "Attributes",
        "Calibration Table",
        "External Faces",
        "Internal Cells",
        "Internal Faces",
        "Polygon Info",
        "Polygon Parts",
        "Polygon Points",
    ] {
        assert_eq!(r["parity"][d]["bitwise"], true, "{d}: {}", r["parity"][d]);
    }
    assert_eq!(r["parity"]["Internal Cells"]["same_set"], true);
    assert_eq!(r["parity"]["Internal Cells"]["same_bins_in_order"], true);
    let m: Value =
        serde_json::from_slice(&std::fs::read(out.join("manifest.json")).unwrap()).unwrap();
    let g = m["geometry_datasets"].as_array().unwrap();
    assert_eq!(g.len(), 8);
    for e in g {
        let f = out.join(e["file"].as_str().unwrap());
        assert!(f.is_file(), "{}", f.display());
    }
    let _ = std::fs::remove_dir_all(&out);
}
