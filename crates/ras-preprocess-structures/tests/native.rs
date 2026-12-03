//! Parity with native HEC-RAS 7.0.2 on the workstream S1 fixtures.
//!
//! `RAS_PREPROCESS_STRUCT_FIXTURES` sets the root (default
//! a local work folder, built by
//! `scripts/structures_2d/build_fixtures.py`). Each case folder holds one native geometry HDF.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

use hdf5_reader::Hdf5File;
use serde_json::Value;

const DEFAULT_ROOT: &str = r"<fixture root: set the environment variable>";

fn fixture(case: &str, geometry: &str) -> Option<PathBuf> {
    let root = std::env::var_os("RAS_PREPROCESS_STRUCT_FIXTURES")
        .filter(|s| !s.is_empty())
        .map_or_else(|| PathBuf::from(DEFAULT_ROOT), PathBuf::from);
    let path = root.join(case).join(format!("native.{geometry}.hdf"));
    if !path.is_file() {
        fixture_policy::missing(format_args!("{} not found", path.display()));
        return None;
    }
    Some(path)
}

fn report(case: &str, geometry: &str) -> Option<Value> {
    let path = fixture(case, geometry)?;
    let file = Hdf5File::open(&path).unwrap();
    let outcome = ras_commander_fast_preprocess_structures::run(&file, &file)
        .unwrap()
        .expect("structures");
    Some(outcome.report)
}

fn weir(report: &Value) -> &Vec<Value> {
    report["default_weir_connectivity"]["structures"]
        .as_array()
        .unwrap()
}

/// Every Bald Eagle SA/2D connection side: face points and stations bitwise, and the whole
/// `Default Weir Connectivity` dataset bitwise. Same-area sides use the fraction path, two-area
/// sides (the p01/p04 SA -> 2D Dam, the p18 two-mesh Dam) the perimeter walk and absolute path.
#[test]
fn weir_maps_match_native_on_every_connection() {
    let mut profile_rows = 0;
    for (case, geometry, connections, rows) in [
        ("bald-p01", "g01", 4, 1460),
        ("bald-p03", "g09", 1, 56),
        ("bald-p04", "g13", 4, 732),
        ("bald-p05", "g03", 11, 734),
        ("bald-p18", "g11", 1, 25),
    ] {
        let Some(report) = report(case, geometry) else {
            continue;
        };
        let structures = weir(&report);
        assert_eq!(structures.len(), connections, "{case}");
        for row in structures {
            assert_eq!(row["refused"], Value::Null, "{case}: {row}");
            assert_eq!(row["stations_refused"], Value::Null, "{case}: {row}");
            assert_eq!(row["facepoints_identical"], true, "{case}: {row}");
            assert_eq!(row["stations_bitwise"], true, "{case}: {row}");
            let two_area = matches!(row["name"].as_str(), Some("Dam"));
            assert_eq!(
                row["path"],
                if two_area { "two-area" } else { "same-area" },
                "{row}"
            );
        }
        let dataset = &report["default_weir_connectivity"]["dataset"];
        assert_eq!(dataset["bitwise"], true, "{case}: {dataset}");
        assert_eq!(dataset["rust_rows"], rows, "{case}");
        // Rows of structures with a centerline weir profile.
        profile_rows += rows;
        if case == "bald-p05" {
            profile_rows -= 2 * (6 + 7 + 15 + 17 + 11);
        }
    }
    if profile_rows > 0 {
        assert_eq!(
            profile_rows + 264,
            3159,
            "with the four Muncie lateral 2D sides"
        );
    }
}

/// Laterals: the 2D side (perimeter walk, absolute path) is bitwise on Muncie 13214 and 7300 in
/// both plans, including 13214's start face point 5339 at -66.23; the river side is refused, so
/// the dataset is not written.
#[test]
fn lateral_structures_reproduce_the_2d_side_and_refuse_the_river_side() {
    for (case, geometry) in [("muncie-p03", "g02"), ("muncie-p04", "g04")] {
        let Some(report) = report(case, geometry) else {
            continue;
        };
        let rows = weir(&report);
        assert_eq!(rows.len(), 2, "{case}");
        for row in rows {
            assert!(
                row["refused"].as_str().unwrap().contains("river side"),
                "{row}"
            );
            assert_eq!(
                row["diagnostic_2d_facepoints_identical"], true,
                "{case}: {row}"
            );
            assert_eq!(row["diagnostic_2d_stations_bitwise"], true, "{case}: {row}");
        }
        assert_eq!(
            report["default_weir_connectivity"]["dataset"]["status"],
            "not_reproduced"
        );
    }
}

/// The seven p05 2D bridges: all six 2DBR tables bitwise, per bridge and as datasets.
#[test]
fn bridge_tables_match_native_on_p05() {
    let Some(report) = report("bald-p05", "g03") else {
        return;
    };
    let bridges = &report["two_d_bridges"];
    let datasets = &bridges["datasets"];
    for name in ras_commander_fast_preprocess_structures::QUALIFIED_BRIDGE_TABLES {
        assert_eq!(
            datasets[name]["bitwise"], true,
            "{name}: {}",
            datasets[name]
        );
    }
    let structures = bridges["structures"].as_array().unwrap();
    assert_eq!(structures.len(), 7);
    for s in structures {
        assert!(s["refused"].is_null(), "{s}");
        for (name, parity) in s["tables"].as_object().unwrap() {
            assert_eq!(parity["bitwise"], true, "{name}: {s}");
        }
    }
    assert_eq!(bridges["family_of_curves"]["status"], "refused");
}

/// RasGeomPreprocess inventory: IBC nodes, node rows, Property Tables and the placeholder 1D
/// network match native on every Bald Eagle fixture.
#[test]
fn inventory_rules_hold() {
    for (case, geometry) in [
        ("bald-p01", "g01"),
        ("bald-p03", "g09"),
        ("bald-p04", "g13"),
        ("bald-p05", "g03"),
        ("bald-p18", "g11"),
    ] {
        let Some(report) = report(case, geometry) else {
            continue;
        };
        let inventory = report["inventory"].as_object().unwrap();
        for key in [
            "ibc_nodes",
            "property_tables",
            "node_attributes",
            "placeholder_1d_network",
        ] {
            assert_eq!(
                inventory[key]["matches"], true,
                "{case} {key}: {}",
                inventory[key]
            );
        }
    }
}
