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

/// Both sides of the Muncie laterals match, including the drawn weir's river-side endpoints.
#[test]
fn lateral_structures_reproduce_both_sides() {
    for (case, geometry) in [("muncie-p03", "g02"), ("muncie-p04", "g04")] {
        let Some(report) = report(case, geometry) else {
            continue;
        };
        let rows = weir(&report);
        assert_eq!(rows.len(), 2, "{case}");
        for (row, headwater_count) in rows.iter().zip([4, 22]) {
            assert!(row["refused"].is_null(), "{case}: {row}");
            assert_eq!(row["stations_bitwise"], true, "{case}: {row}");
            assert_eq!(row["river_headwater"]["status"], "bitwise", "{case}: {row}");
            assert_eq!(row["river_headwater"]["rows"], headwater_count, "{case}");
        }
        let dataset = &report["default_weir_connectivity"]["dataset"];
        assert_eq!(dataset["bitwise"], true, "{case}: {dataset}");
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

/// Rebuild the dataset layout from the finished curve points and per-curve counts.
#[test]
fn bridge_rating_product_layout_matches_retained_curves() {
    use ras_commander_fast_preprocess_structures::output::{bridge_rating_products, compare_group};

    let Some(path) = fixture("bald-p05", "g03") else {
        return;
    };
    let file = Hdf5File::open(&path).unwrap();
    let root = "Geometry/Structures/Property Tables";
    let (families, _) = file.group(root).unwrap().member_names().unwrap();
    assert_eq!(families.len(), 7);
    let mut point_count = 0;
    let mut free_flow_count = 0;
    let mut submerged_count = 0;
    for family in families {
        let path = format!("{root}/{family}");
        let info = file.dataset(&format!("{path}/Info")).unwrap();
        let values = file.dataset(&format!("{path}/Values")).unwrap();
        let info_bytes = info.read_raw_bytes().unwrap();
        let value_bytes = values.read_raw_bytes().unwrap();
        let points: Vec<[f32; 2]> = value_bytes
            .chunks_exact(8)
            .map(|row| {
                [
                    f32::from_le_bytes(row[..4].try_into().unwrap()),
                    f32::from_le_bytes(row[4..].try_into().unwrap()),
                ]
            })
            .collect();
        let mut remaining = points.as_slice();
        let mut curves = Vec::new();
        for row in info_bytes.chunks_exact(8) {
            let count = usize::try_from(i32::from_le_bytes(row[4..].try_into().unwrap())).unwrap();
            let (curve, rest) = remaining.split_at(count);
            curves.push(curve);
            remaining = rest;
        }
        assert!(remaining.is_empty(), "{path}");
        let (free_flow, submerged) = curves.split_first().unwrap();
        point_count += points.len();
        free_flow_count += free_flow.len();
        submerged_count += submerged.len();
        let products = bridge_rating_products(free_flow, submerged).unwrap();
        for (name, dataset) in [("Info", info), ("Values", values)] {
            let shape: Vec<_> = products[name].shape.iter().map(|&dim| dim as u64).collect();
            assert_eq!(shape, dataset.shape(), "{path}/{name}");
        }
        let parity = compare_group(&file, &path, &products).unwrap();
        for name in ["Info", "Values"] {
            assert_eq!(
                parity[name]["bitwise"], true,
                "{path}/{name}: {}",
                parity[name]
            );
        }
    }
    assert_eq!(point_count, 11_838);
    assert_eq!(free_flow_count, 601);
    assert_eq!(submerged_count, 400);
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

/// Native run-file ground, soffit, pier and roadway profiles for both faces of all seven
/// Bald Eagle g03 bridges. The pairs use fixed-width eight-character fields.
#[test]
fn bridge_face_profiles_match_native_run_file() {
    let Some(root) = std::env::var_os("RAS_PREPROCESS_STRUCT_FIXTURES") else {
        fixture_policy::missing(format_args!("set RAS_PREPROCESS_STRUCT_FIXTURES"));
        return;
    };
    let case = PathBuf::from(root).join("bald-p05");
    let path = case.join("bridge-input.g03.hdf");
    let xfile = case.join("native.x03");
    for file in [&path, &xfile] {
        if !file.is_file() {
            fixture_policy::missing(format_args!("{} not found", file.display()));
            return;
        }
    }
    let native = std::fs::read_to_string(xfile).unwrap();
    let lines = native.lines().collect::<Vec<_>>();
    assert_eq!(lines[0], "HEC-RAS 7.0.2 October 2026");
    let file = Hdf5File::open(&path).unwrap();
    let report = ras_commander_fast_preprocess_structures::rating_geometry::report(&file).unwrap();
    let bridges = report.as_array().unwrap();
    assert_eq!(bridges.len(), 7);
    let pier_records = ras_commander_fast_preprocess_structures::input::records(
        &file,
        "Geometry/Structures/Pier Attributes",
    )
    .unwrap();
    let mut start = 0;
    let mut counts = [0; 4];
    for bridge in bridges {
        let name = bridge["name"].as_str().unwrap();
        let offset = lines[start..]
            .iter()
            .position(|line| line.starts_with("Conn  32") && line[63..].trim() == name)
            .unwrap();
        start += offset;
        let bridge_data = start
            + lines[start..]
                .iter()
                .position(|line| *line == "Bridge Data")
                .unwrap();
        let downstream_approach = bridge_data
            + lines[bridge_data..]
                .iter()
                .position(|line| *line == "DS XS")
                .unwrap();
        let sections = lines[bridge_data..downstream_approach]
            .iter()
            .enumerate()
            .filter(|(_, line)| line.split_whitespace().eq(["1", "F"]))
            .map(|(i, _)| bridge_data + i)
            .collect::<Vec<_>>();
        assert_eq!(sections.len(), 2, "{name}");
        let faces = bridge["faces"].as_array().unwrap();
        let table = start
            + lines[start..]
                .iter()
                .position(|line| *line == "Bridge Hydraulic Table Parameters")
                .unwrap();
        let coefficients = table
            + lines[table..]
                .iter()
                .position(|line| *line == "Weir Coefficients")
                .unwrap();
        let weirs = lines[table..coefficients]
            .iter()
            .enumerate()
            .filter(|(_, line)| **line == "Bridge Weir XS")
            .map(|(i, _)| table + i)
            .collect::<Vec<_>>();
        assert_eq!(weirs.len(), 2, "{name}");
        for ((section, face), weir) in sections.into_iter().zip(faces).zip(weirs) {
            assert!(face["refused"].is_null(), "{name}: {face}");
            let (floor, after_floor) = run_file_pairs(&lines, section + 1);
            let roof_gaps: usize = lines[after_floor + 7].trim().parse().unwrap();
            let next = after_floor + 8 + (2 * roof_gaps).div_ceil(10);
            let id = bridge["structure"].as_i64().unwrap();
            let has_piers = pier_records
                .iter()
                .any(|row| row.get("Structure ID").and_then(|v| v.as_i64()) == Some(id));
            let (piered, next) = if has_piers || roof_gaps > 0 {
                let (pairs, at) = run_file_pairs(&lines, next);
                let limits: usize = lines[at].trim().parse().unwrap();
                (pairs, at + 1 + (2 * limits).div_ceil(10))
            } else {
                (floor.clone(), next)
            };
            let (soffit, _) = run_file_pairs(&lines, next);
            let (crest, _) = run_file_pairs(&lines, weir + 2);
            for (i, (key, expected)) in [
                ("floor", floor),
                ("soffit", soffit),
                ("piered_floor", piered),
                ("roadway_crest", crest),
            ]
            .into_iter()
            .enumerate()
            {
                let calculated: Vec<[f32; 2]> = serde_json::from_value(face[key].clone()).unwrap();
                let bits = |points: &[[f32; 2]]| {
                    points
                        .iter()
                        .map(|p| p.map(f32::to_bits))
                        .collect::<Vec<_>>()
                };
                assert_eq!(
                    bits(&calculated),
                    bits(&expected),
                    "{name}, {}: {key}",
                    face["side"]
                );
                counts[i] += expected.len();
            }
        }
        start = downstream_approach;
    }
    assert_eq!(counts, [686, 40, 827, 67]);
}

fn run_file_pairs(lines: &[&str], count_line: usize) -> (Vec<[f32; 2]>, usize) {
    let count = lines[count_line].trim().parse::<usize>().unwrap();
    let end = count_line + 1 + count.div_ceil(5);
    let words = lines[count_line + 1..end]
        .iter()
        .flat_map(|line| {
            line.as_bytes().as_chunks::<8>().0.iter().map(|field| {
                std::str::from_utf8(field)
                    .unwrap()
                    .trim()
                    .parse::<f32>()
                    .unwrap()
            })
        })
        .collect::<Vec<_>>();
    assert_eq!(words.len(), count * 2);
    (words.as_chunks::<2>().0.to_vec(), end)
}
