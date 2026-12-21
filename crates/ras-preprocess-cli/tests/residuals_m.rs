//! Workstream M: the unmodified-path and merge residuals of the real modified-terrain models,
//! against their native HEC-RAS 7.0.1 Mapper oracles.
//!
//! Oracles: under `FAST_PREPROCESS_ORACLE_ROOT` (default a local work folder;
//! the older `RAS_PREPROCESS_RESIDUALS_ROOT` is still read when it is unset),
//! the workstream L oracles `ble-ug3/src/UG3.g01.L.oracle.hdf` and
//! `usgs-safb/src/SAFB_RAS2D.g01.L.oracle.hdf` (case names as in
//! `test-support/fixture_policy.rs::stored_path`; their sha256 are kept with the internal
//! evidence). The tests skip when an oracle is absent.
//! - Upper Guadalupe 3, Stage 1: every face and face point bitwise (faces 567582: tile order;
//!   618300: a repeated channel point does not settle the merge state).
//! - Scott AFB, all stages: every dataset bitwise (face 26934: the G.2 re-injection test; cell
//!   7808: the stitch-edge hash constant (K(7) here, K(9) since workstream Q); faces 22181 and 41710: ground-line crossing
//!   stations as length × t2 + cumulative, workstream N).

use std::path::PathBuf;
use std::process::Command;

#[path = "../../../test-support/oracle_root.rs"]
mod oracle_root;
use oracle_root::oracle;

fn run(args: &[&str], path: &PathBuf) -> serde_json::Value {
    let out = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
        .arg(args[0])
        .arg(path)
        .args(&args[1..])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

#[test]
fn upper_guadalupe_stage1_is_bitwise() {
    let Some(path) = oracle(r"ble-ug3\src\UG3.g01.L.oracle.hdf") else {
        return;
    };
    let v = run(&["stage1", "--compare", "--threads", "8"], &path);
    let a = &v["areas"][0];
    let p = &a["parity"];
    assert_eq!(p["bitwise_faces_all"], p["faces"], "{p}");
    assert_eq!(
        p["facepoints_elevation_bitwise"], p["facepoints_elevation_total"],
        "{p}"
    );
}

#[test]
fn scott_afb_is_bitwise() {
    let Some(path) = oracle(r"usgs-safb\src\SAFB_RAS2D.g01.L.oracle.hdf") else {
        return;
    };
    let v = run(&["all", "--compare", "--threads", "8"], &path);
    for a in v["areas"].as_array().unwrap() {
        let p = &a["parity"];
        let (faces, cells) = (a["faces"].as_u64().unwrap(), a["cells"].as_u64().unwrap());
        let s1 = &p["stage1"];
        assert_eq!(s1["bitwise_faces_all"].as_u64(), Some(faces), "{s1}");
        assert_eq!(
            s1["facepoints_elevation_bitwise"],
            s1["facepoints_elevation_total"]
        );
        assert_eq!(p["stage2_cell_n"]["bitwise"].as_u64(), Some(cells));
        assert_eq!(
            p["stage4"]["volume_all"]["bitwise_cells"].as_u64(),
            Some(cells),
            "{}",
            p["stage4"]
        );
        assert_eq!(
            p["stage4"]["minimum_elevation_all"]["bitwise"].as_u64(),
            Some(cells)
        );
        assert_eq!(p["stage4"]["surface_area"]["bitwise"].as_u64(), Some(cells));
    }
}
