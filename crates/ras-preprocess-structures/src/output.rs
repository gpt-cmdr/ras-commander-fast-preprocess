//! Native dataset layouts (little-endian compound records) and bitwise comparison.

use std::collections::BTreeMap;

use anyhow::{Context, Result, ensure};
use hdf5_reader::Hdf5File;
use serde_json::{Value, json};

use crate::bridge::BridgeTables;
use crate::weir::Row;

#[derive(Debug, Clone)]
pub struct Dataset {
    pub shape: Vec<usize>,
    /// `[[name, dtype],...]` in field order.
    pub dtype: Value,
    pub bytes: Vec<u8>,
}

pub type Products = BTreeMap<&'static str, Dataset>;

pub const FACES: &str = "2DBR Faces";
pub const CELLS: &str = "2DBR Cells";
pub const US_CELLS: &str = "2DBR US Cells";
pub const DS_CELLS: &str = "2DBR DS Cells";
pub const BU_FACES: &str = "2DBR BU Faces";
pub const BD_FACES: &str = "2DBR BD Faces";
pub const WEIR_CONNECTIVITY: &str = "Default Weir Connectivity";
pub const BRIDGE_TABLES: [&str; 6] = [FACES, CELLS, US_CELLS, DS_CELLS, BU_FACES, BD_FACES];

fn compound(fields: &[(&str, &str)], width: usize, rows: Vec<Vec<u8>>) -> Dataset {
    let count = rows.len();
    let bytes = rows.into_iter().flatten().collect::<Vec<_>>();
    debug_assert_eq!(bytes.len(), count * width);
    Dataset {
        shape: vec![count],
        dtype: json!(fields),
        bytes,
    }
}

fn i4(v: usize) -> [u8; 4] {
    i32::try_from(v).expect("index fits in int32").to_le_bytes()
}

/// The six 2DBR tables, rows grouped by structure in structure order.
pub fn bridge_products(tables: &[BridgeTables]) -> Products {
    let ids = |t: &BridgeTables| [i4(t.structure), i4(t.mesh)];
    let face_fields = [
        ("Structure ID", "<i4"),
        ("Mesh ID", "<i4"),
        ("Face Index", "<i4"),
    ];
    let cell_fields = [
        ("Structure ID", "<i4"),
        ("Mesh ID", "<i4"),
        ("Cell Index", "<i4"),
        ("High Chord", "<f4"),
        ("Low Chord", "<f4"),
    ];
    let station_fields = [
        ("Structure ID", "<i4"),
        ("Mesh ID", "<i4"),
        ("Cell Index", "<i4"),
        ("Station Start", "<f4"),
        ("Station End", "<f4"),
    ];
    let range_fields = [
        ("Structure ID", "<i4"),
        ("Mesh ID", "<i4"),
        ("Face Index", "<i4"),
        ("FP Start Index", "<i4"),
        ("FP End Index", "<i4"),
    ];
    let mut faces = Vec::new();
    let mut cells = Vec::new();
    let mut us = Vec::new();
    let mut ds = Vec::new();
    let mut bu = Vec::new();
    let mut bd = Vec::new();
    for t in tables {
        let [s, m] = ids(t);
        for &f in &t.faces {
            faces.push([s, m, i4(f)].concat());
        }
        for &(c, hi, lo) in &t.cells {
            cells.push([s, m, i4(c), hi.to_le_bytes(), lo.to_le_bytes()].concat());
        }
        for (rows, out) in [(&t.us_cells, &mut us), (&t.ds_cells, &mut ds)] {
            for &(c, a, b) in rows {
                out.push([s, m, i4(c), a.to_le_bytes(), b.to_le_bytes()].concat());
            }
        }
        for (rows, out) in [(&t.bu_faces, &mut bu), (&t.bd_faces, &mut bd)] {
            for &(f, a, b) in rows {
                out.push([s, m, i4(f), i4(a), i4(b)].concat());
            }
        }
    }
    BTreeMap::from([
        (FACES, compound(&face_fields, 12, faces)),
        (CELLS, compound(&cell_fields, 20, cells)),
        (US_CELLS, compound(&station_fields, 20, us)),
        (DS_CELLS, compound(&station_fields, 20, ds)),
        (BU_FACES, compound(&range_fields, 20, bu)),
        (BD_FACES, compound(&range_fields, 20, bd)),
    ])
}

/// Encode the point arrays of one finished bridge rating family for its property-table group.
///
/// Each input row is `[discharge, headwater]`. `Info` contains zero-based row offsets
/// and row counts. `Values` preserves the input words in curve order, beginning
/// with the free-flow curve. Include any terminal points in the supplied curves.
///
/// # Errors
///
/// Returns an error for an empty curve or if the cumulative row count cannot be
/// represented as a signed 32-bit integer.
pub fn bridge_rating_products(
    free_flow: &[[f32; 2]],
    submerged: &[&[[f32; 2]]],
) -> Result<Products> {
    let mut offset = 0i32;
    let mut info = Vec::new();
    let mut values = Vec::new();
    for curve in std::iter::once(free_flow).chain(submerged.iter().copied()) {
        ensure!(
            !curve.is_empty(),
            "bridge rating curve must contain a point"
        );
        let count =
            i32::try_from(curve.len()).context("bridge rating curve has too many points")?;
        let end = offset
            .checked_add(count)
            .context("bridge rating family has too many points")?;
        info.extend_from_slice(&offset.to_le_bytes());
        info.extend_from_slice(&count.to_le_bytes());
        for &[discharge, headwater] in curve {
            values.extend_from_slice(&discharge.to_le_bytes());
            values.extend_from_slice(&headwater.to_le_bytes());
        }
        offset = end;
    }
    Ok(BTreeMap::from([
        (
            "Info",
            Dataset {
                shape: vec![1 + submerged.len(), 2],
                dtype: json!("<i4"),
                bytes: info,
            },
        ),
        (
            "Values",
            Dataset {
                shape: vec![offset as usize, 2],
                dtype: json!("<f4"),
                bytes: values,
            },
        ),
    ]))
}

/// `Default Weir Connectivity`: SID int32, `HW/TW` S2, `RS/FP` S10 (left-justified, null
/// padded), Station float32. Every row must carry a station.
pub fn weir_product(rows: &[Row]) -> Option<Dataset> {
    weir_product_records(
        rows.iter()
            .map(|r| (r.structure, r.side, r.facepoint.to_string(), r.station)),
    )
}

pub(crate) fn weir_product_records<'a, S: AsRef<str>>(
    rows: impl IntoIterator<Item = (usize, &'a str, S, Option<f32>)>,
) -> Option<Dataset> {
    let fields = [
        ("SID", "<i4"),
        ("HW/TW", "|S2"),
        ("RS/FP", "|S10"),
        ("Station", "<f4"),
    ];
    let mut out = Vec::new();
    for (structure, side, reference, station) in rows {
        let station = station?;
        let reference = reference.as_ref();
        if side.len() != 2 || reference.len() > 10 {
            return None;
        }
        let mut rec = vec![0u8; 20];
        rec[..4].copy_from_slice(&i4(structure));
        rec[4..6].copy_from_slice(side.as_bytes());
        rec[6..6 + reference.len()].copy_from_slice(reference.as_bytes());
        rec[16..20].copy_from_slice(&station.to_le_bytes());
        out.push(rec);
    }
    Some(compound(&fields, 20, out))
}

/// The face-point column of a weir map as `(SID, side, face point text)` triples.
pub fn weir_facepoints(rows: &[Row]) -> Vec<(usize, String, String)> {
    rows.iter()
        .map(|r| (r.structure, r.side.to_string(), r.facepoint.to_string()))
        .collect()
}

fn dtype_of(ds: &hdf5_reader::Dataset) -> Value {
    match ds.dtype() {
        hdf5_reader::Datatype::Compound { fields, .. } => json!(
            fields
                .iter()
                .map(|f| (
                    &f.name,
                    ras_commander_fast_preprocess_hdf::attrs::dtype_name(&f.datatype)
                ))
                .collect::<Vec<_>>()
        ),
        primitive => json!(ras_commander_fast_preprocess_hdf::attrs::dtype_name(
            primitive
        )),
    }
}

/// Compare one product with the stored dataset. A product with zero rows matches a dataset
/// that does not exist (native deletes an empty 2DBR table rather than writing it).
pub fn compare_dataset(file: &Hdf5File, path: &str, product: &Dataset) -> Result<Value> {
    let Ok(ds) = file.dataset(path) else {
        let absent_ok = product.shape[0] == 0;
        return Ok(json!({
            "bitwise": absent_ok,
            "status": if absent_ok { "absent_and_empty" } else { "native_dataset_missing" },
            "rust_rows": product.shape[0],
        }));
    };
    let native = ds.read_raw_bytes()?;
    let native_rows = ds.shape().first().copied().unwrap_or(0) as usize;
    let dtype = dtype_of(&ds);
    let dtype_matches = dtype == product.dtype;
    let width = product
        .bytes
        .len()
        .checked_div(product.shape[0])
        .unwrap_or(1)
        .max(1);
    let differing_rows = native
        .chunks(width)
        .zip(product.bytes.chunks(width))
        .filter(|(a, b)| a != b)
        .count()
        + native_rows.abs_diff(product.shape[0]);
    let first_difference = native
        .chunks(width)
        .zip(product.bytes.chunks(width))
        .position(|(a, b)| a != b);
    Ok(json!({
        "bitwise": dtype_matches && native == product.bytes && native_rows == product.shape[0],
        "dtype_matches": dtype_matches,
        "native_rows": native_rows,
        "rust_rows": product.shape[0],
        "differing_rows": differing_rows,
        "first_differing_row": first_difference,
    }))
}

pub fn compare_group(file: &Hdf5File, group: &str, products: &Products) -> Result<Value> {
    let mut out = serde_json::Map::new();
    for (&name, product) in products {
        out.insert(
            name.to_string(),
            compare_dataset(file, &format!("{group}/{name}"), product)?,
        );
    }
    Ok(Value::Object(out))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bridge_rating_products_preserve_curve_boundaries_and_terminal_words() {
        let free_flow = [[0.0, 2.0], [4.0, 4.0]];
        let low_tailwater = [[0.0, 3.0], [1.0, 3.5], [2.0, 4.0]];
        let high_tailwater = [[-0.0, 4.0]];
        let products =
            bridge_rating_products(&free_flow, &[&low_tailwater, &high_tailwater]).unwrap();
        let info = &products["Info"];
        assert_eq!(info.shape, [3, 2]);
        assert_eq!(info.dtype, "<i4");
        assert_eq!(
            info.bytes,
            [0i32, 2, 2, 3, 5, 1].map(i32::to_le_bytes).concat()
        );

        let values = &products["Values"];
        assert_eq!(values.shape, [6, 2]);
        assert_eq!(values.dtype, "<f4");
        assert_eq!(
            values.bytes,
            [
                0.0f32, 2.0, 4.0, 4.0, 0.0, 3.0, 1.0, 3.5, 2.0, 4.0, -0.0, 4.0
            ]
            .map(f32::to_le_bytes)
            .concat()
        );
    }

    #[test]
    fn bridge_rating_products_reject_empty_curves() {
        assert!(bridge_rating_products(&[], &[]).is_err());
        assert!(bridge_rating_products(&[[0.0, 2.0]], &[&[]]).is_err());
    }
}
