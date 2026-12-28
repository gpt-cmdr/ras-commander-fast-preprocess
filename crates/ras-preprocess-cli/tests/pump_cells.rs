//! Pump cell bundles from a Windows 7.0.2 geometry without a pipe network.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::{path::PathBuf, process::Command};

use serde_json::Value;

#[test]
fn pump_cells_only_rebuilds_two_mesh_ends_and_refuses_missing_line() {
    let Some(root) = std::env::var_os("RAS_PREPROCESS_2D_PUMP_FIXTURES") else {
        fixture_policy::missing(format_args!("set RAS_PREPROCESS_2D_PUMP_FIXTURES"));
        return;
    };
    let root = PathBuf::from(root);
    let native = root.join("route.hdf");
    let no_route = root.join("no-route.hdf");
    let mixed = root.join("mixed.hdf");
    for file in [&native, &no_route, &mixed] {
        if !file.is_file() {
            fixture_policy::missing(format_args!("{} not found", file.display()));
            return;
        }
    }

    let temporary = tempfile::tempdir().unwrap();
    let bundle = temporary.path().join("pump-cells");
    let cli = env!("CARGO_BIN_EXE_ras-preprocess");
    let completed = Command::new(cli)
        .arg("pipes")
        .arg(&native)
        .arg("--pump-cells-only")
        .arg("--out")
        .arg(&bundle)
        .output()
        .unwrap();
    assert!(
        completed.status.success(),
        "{}",
        String::from_utf8_lossy(&completed.stderr)
    );
    let report: Value = serde_json::from_slice(&completed.stdout).unwrap();
    for name in ["Inlet Cells", "Outlet Cells"] {
        assert_eq!(report["pump_cells"][name]["bitwise"], true);
        assert_eq!(
            report["pump_cells"][name]["native_shape"],
            serde_json::json!([1])
        );
    }
    let manifest: Value =
        serde_json::from_slice(&std::fs::read(bundle.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(manifest["pump_cells_only"], true);
    assert_eq!(manifest["pump_cells"].as_array().unwrap().len(), 2);

    let mixed_bundle = temporary.path().join("mixed-pump-cells");
    let mixed_output = Command::new(cli)
        .arg("pipes")
        .arg(&mixed)
        .arg("--pump-cells-only")
        .arg("--out")
        .arg(&mixed_bundle)
        .output()
        .unwrap();
    assert!(
        mixed_output.status.success(),
        "{}",
        String::from_utf8_lossy(&mixed_output.stderr)
    );
    let mixed_report: Value = serde_json::from_slice(&mixed_output.stdout).unwrap();
    assert_eq!(mixed_report["pump_cells"]["Outlet Cells"]["bitwise"], true);
    assert_eq!(
        mixed_report["pump_cells"]["Inlet Cells"]["generated"],
        false
    );
    assert_eq!(mixed_report["pump_cells"]["Inlet Cells"]["bitwise"], true);

    let unexpected = temporary.path().join("unsupported");
    let refused = Command::new(cli)
        .arg("pipes")
        .arg(&no_route)
        .arg("--pump-cells-only")
        .arg("--out")
        .arg(&unexpected)
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(String::from_utf8_lossy(&refused.stderr).contains("no stored centerline"));
    assert!(!unexpected.exists());
}
