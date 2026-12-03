//! RasGeomPreprocess products that follow from the structure inventory alone
//! the IBC nodes, the node attribute rows, the structure
//! `Property Tables` group and the placeholder 1D network of all-2D geometries.
//!
//! These are checked against the stored geometry, not written: the engine keeps them as native
//! wrote them. The checks show which rule holds on each fixture.

use anyhow::Result;
use hdf5_reader::Hdf5File;
use ras_commander_fast_preprocess_hdf::attrs::{AttrValue, decode_attributes};
use serde_json::{Value, json};

use crate::input::{Input, records, text};

/// FNV-1a, 64-bit: a pin for the placeholder tables (not a security hash).
pub fn fnv1a(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in bytes {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

/// The placeholder "Fake River / Fake Reach" tables RasGeomPreprocess 7.0.2 writes for a
/// geometry with no 1D reach, pinned from native output: identical bytes on all five
/// BaldEagleCrkMulti2D fixtures (p01, p03, p04, p05, p18).
pub const PLACEHOLDER_PINS: [(&str, u64); 4] = [
    (
        "Geometry/Cross Sections/Property Tables/XSEC Info",
        0x8b23_2db5_27eb_ae93,
    ),
    (
        "Geometry/Cross Sections/Property Tables/XSEC Value",
        0x7c76_df87_396a_939d,
    ),
    (
        "Geometry/Cross Sections/Property Tables/Cell Info",
        0xcbf2_9ce4_8422_2325,
    ),
    (
        "Geometry/Cross Sections/Property Tables/Cell Value",
        0x5467_b0da_1d10_6495,
    ),
];

/// The expected IBC node of a structure: (APART, CIBCTYP, IBCTYP), or `None` for no node.
pub fn expected_ibc(s: &crate::input::Structure) -> Option<(&'static str, &'static str, i64)> {
    if s.is_2d_bridge() {
        return Some(("2D Bridge", "B2", 32));
    }
    if s.kind != "Connection" {
        return None;
    }
    let same_mesh = s.us.is_2d() && s.ds.is_2d() && s.us.area == s.ds.area;
    (!same_mesh).then_some(("SA Connection", "LA", 3))
}

fn strings(file: &Hdf5File, path: &str) -> Option<Vec<String>> {
    let ds = file.dataset(path).ok()?;
    let raw = ds.read_raw_bytes().ok()?;
    let width = match ds.dtype() {
        hdf5_reader::Datatype::String {
            size: hdf5_reader::StringSize::Fixed(n),
            ..
        } => *n as usize,
        _ => return None,
    };
    Some(
        raw.chunks(width.max(1))
            .map(|c| {
                String::from_utf8_lossy(c)
                    .trim_end_matches(['\0', ' '])
                    .to_string()
            })
            .collect(),
    )
}

fn ints(file: &Hdf5File, path: &str) -> Option<Vec<i64>> {
    let ds = file.dataset(path).ok()?;
    let v = ds.read_array::<i32>().ok()?;
    Some(v.iter().map(|&x| i64::from(x)).collect())
}

pub fn check(file: &Hdf5File, input: &Input) -> Result<Value> {
    let mut checks = serde_json::Map::new();
    let has_laterals = input.structures.iter().any(|s| s.kind != "Connection");

    // IBC nodes.
    let expected = input
        .structures
        .iter()
        .filter_map(|s| expected_ibc(s).map(|(a, c, t)| json!([a, s.name, c, t])))
        .collect::<Vec<_>>();
    let base = "Geometry/GeomPreprocess/IBC_CON";
    let native = match (
        strings(file, &format!("{base}/APART")),
        strings(file, &format!("{base}/BPART")),
        strings(file, &format!("{base}/CIBCTYP")),
        ints(file, &format!("{base}/IBCTYP")),
    ) {
        (Some(a), Some(b), Some(c), Some(t)) => a
            .into_iter()
            .zip(b)
            .zip(c)
            .zip(t)
            .map(|(((a, b), c), t)| json!([a, b, c, t]))
            .collect::<Vec<_>>(),
        _ => Vec::new(),
    };
    let sa_nodes = expected.iter().filter(|e| e[0] == "SA Connection").count();
    checks.insert(
        "ibc_nodes".into(),
        if has_laterals {
            json!({"status": "not_checked", "reason": "lateral structures present"})
        } else if sa_nodes >= 2 {
            json!({
                "status": "refused",
                "reason": format!(
                    "{sa_nodes} SA/2D connection IBC nodes: how I1IBC, N1IBC, NLSCON, \
                     snet_type_pt and MSP count with two or more is open"
                ),
            })
        } else {
            json!({"matches": native == expected, "expected": expected, "native": native})
        },
    );

    // Structure Property Tables: one family-of-curves group per 2D bridge, NRCF = their count.
    let bridges = input
        .structures
        .iter()
        .filter(|s| s.is_2d_bridge())
        .collect::<Vec<_>>();
    let pt = "Geometry/Structures/Property Tables";
    let (nrcf, groups) = match file.group(pt) {
        Ok(g) => {
            let attrs = decode_attributes(&g.attributes()?);
            let nrcf = attrs.get("NRCF").and_then(AttrValue::as_i64);
            let (mut groups, _) = g.member_names()?;
            groups.sort();
            (nrcf, groups)
        }
        Err(_) => (None, Vec::new()),
    };
    let mut expected_groups = bridges
        .iter()
        .map(|s| format!("{}, {}", s.us.area, s.name))
        .collect::<Vec<_>>();
    expected_groups.sort();
    checks.insert(
        "property_tables".into(),
        json!({
            "matches": nrcf == Some(bridges.len() as i64) && groups == expected_groups,
            "nrcf": nrcf,
            "expected_nrcf": bridges.len(),
            "groups": groups,
            "expected_groups": expected_groups,
            "note": "SA/2D connections get no family of curves (NRCF counts 2D bridges only); \
                     the 2D-bridge curves themselves are not regenerated",
        }),
    );

    // Node attribute rows of areas, storage areas, connections and the placeholder sections.
    let node_path = "Geometry/GeomPreprocess/Node Info/Node Attributes";
    if !has_laterals && !input.has_river_reaches && file.dataset(node_path).is_ok() {
        let native = records(file, node_path)?
            .iter()
            .map(|r| {
                json!([
                    text(r, "River"),
                    text(r, "Station"),
                    text(r, "Name"),
                    text(r, "Type"),
                    r.get("Snet Type").and_then(AttrValue::as_i64)
                ])
            })
            .collect::<Vec<_>>();
        let mut expected = Vec::new();
        for m in &input.meshes {
            expected.push(json!(["", "", m.name, "2D Area", 8]));
        }
        for sa in &input.storage_areas {
            expected.push(json!(["", "", sa, "Storage Area", 8]));
        }
        for s in &input.structures {
            if s.is_2d_bridge() {
                expected.push(json!(["", "", s.name, "", 32]));
            } else {
                expected.push(json!(["", "", s.name, "SA 2D Conn", 6]));
            }
        }
        for rs in ["100", "0"] {
            expected.push(json!(["Fake River", rs, "", "Cross Section", 1]));
        }
        checks.insert(
            "node_attributes".into(),
            json!({"matches": native == expected, "rows": native.len(), "expected_rows": expected.len()}),
        );
    }

    // Placeholder 1D network.
    if !input.has_river_reaches {
        let mut rows = serde_json::Map::new();
        let mut all = true;
        for (path, pin) in PLACEHOLDER_PINS {
            let hash = file
                .dataset(path)
                .ok()
                .and_then(|d| d.read_raw_bytes().ok())
                .map(|b| fnv1a(&b));
            let ok = hash == Some(pin);
            all &= ok;
            rows.insert(
                path.to_string(),
                json!({"matches": ok, "fnv1a": hash.map(|h| format!("{h:016x}"))}),
            );
        }
        checks.insert(
            "placeholder_1d_network".into(),
            json!({"matches": all, "datasets": rows}),
        );
    }
    Ok(Value::Object(checks))
}
