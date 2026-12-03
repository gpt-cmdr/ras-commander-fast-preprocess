//! The Stage 4 result file: a new HDF5 file holding the Stage 4 datasets at their geometry-HDF
//! paths (`Geometry/2D Flow Areas/<area>/...`), the area metadata attributes Stage 4 writes, and
//! diagnostics under `Ras Preprocess/`. The input geometry HDF is never opened for writing; the
//! output path must differ from it.

use std::path::Path;

use ras_commander_fast_preprocess_hdf::{Area2D, AttrValue};

use crate::h5write::{Attr, Dataset, File, H5Type, Storage, Values, encode};
use crate::pipeline::AreaStage4;

#[derive(Debug, thiserror::Error)]
pub enum OutputError {
    #[error("refusing to write the result over the input geometry {0}")]
    SameAsInput(String),
    #[error("{0}: {1}")]
    Io(String, std::io::Error),
}

fn f32_bytes(v: impl IntoIterator<Item = f32>) -> Vec<u8> {
    v.into_iter().flat_map(f32::to_le_bytes).collect()
}

fn text(name: &str, s: &str) -> Attr {
    Attr::text(name, s)
}

fn texts(name: &str, items: &[String]) -> Attr {
    let len = items.iter().map(String::len).max().unwrap_or(1).max(1);
    let mut bytes = Vec::with_capacity(len * items.len());
    for s in items {
        let mut b = s.as_bytes().to_vec();
        b.resize(len, 0);
        bytes.extend(b);
    }
    Attr {
        name: name.into(),
        dtype: H5Type::Str { len: len as u32 },
        shape: Some(vec![items.len() as u64]),
        values: Values::Bytes(bytes),
    }
}

fn scalar_f32(name: &str, v: f32) -> Attr {
    Attr {
        name: name.into(),
        dtype: H5Type::Float { size: 4 },
        shape: None,
        values: Values::Bytes(v.to_le_bytes().to_vec()),
    }
}

fn scalar_u8(name: &str, v: u8) -> Attr {
    Attr {
        name: name.into(),
        dtype: H5Type::Int {
            size: 1,
            signed: false,
        },
        shape: None,
        values: Values::Bytes(vec![v]),
    }
}

fn dataset(
    name: String,
    dtype: H5Type,
    shape: Vec<u64>,
    data: Vec<u8>,
    attrs: Vec<Attr>,
) -> Dataset {
    let esize = match dtype {
        H5Type::Int { size, .. } | H5Type::Float { size } => size as usize,
        _ => 1,
    };
    let rows = shape.first().copied().unwrap_or(0);
    let storage = if rows == 0 {
        Storage::default()
    } else {
        let mut chunks = shape.clone();
        chunks[0] = rows.min(32_768);
        Storage {
            chunks: Some(chunks),
            deflate: Some(1),
        }
    };
    Dataset {
        name,
        dtype,
        shape: Some(shape),
        max_shape: None,
        data,
        fill: vec![0; esize],
        storage,
        attrs,
    }
}

/// Write `results` (one entry per area, with the area it came from) to `out_path`.
pub fn write_results(
    input_geometry: &Path,
    out_path: &Path,
    results: &[(&Area2D, &AreaStage4)],
    report_json: &str,
) -> Result<(), OutputError> {
    let same = match (
        std::fs::canonicalize(input_geometry),
        std::fs::canonicalize(out_path),
    ) {
        (Ok(a), Ok(b)) => a == b,
        _ => input_geometry == out_path,
    };
    if same {
        return Err(OutputError::SameAsInput(
            input_geometry.display().to_string(),
        ));
    }
    let mut f = File {
        attrs: vec![
            text("File Type", "Ras Preprocess Stage 4 Results"),
            text("Source Geometry", &input_geometry.display().to_string()),
            text(
                "Producer",
                concat!("ras-preprocess-stage4 ", env!("CARGO_PKG_VERSION")),
            ),
            text("Report", report_json),
        ],
        ..Default::default()
    };
    for (area, r) in results {
        let g = format!("Geometry/2D Flow Areas/{}", area.name);
        let can_plot = |v: &str| text("Can Plot", v);
        let units = area
            .cells_volume_elevation
            .as_ref()
            .map(|t| t.value_units.clone())
            .filter(|u| u.len() == 2)
            .unwrap_or_else(|| {
                if area.root.is_us_customary() == Some(false) {
                    vec!["m".into(), "m^3".into()]
                } else {
                    vec!["ft".into(), "ft^3".into()]
                }
            });
        let n = r.volume_info.len() as u64;
        f.datasets.push(dataset(
            format!("{g}/Cells Volume Elevation Info"),
            H5Type::Int {
                size: 4,
                signed: true,
            },
            vec![n, 2],
            r.volume_info
                .iter()
                .flatten()
                .flat_map(|v| v.to_le_bytes())
                .collect(),
            vec![
                texts("Column", &["Starting Index".into(), "Count".into()]),
                text("Row", "Cell"),
                can_plot("True"),
            ],
        ));
        f.datasets.push(dataset(
            format!("{g}/Cells Volume Elevation Values"),
            H5Type::Float { size: 4 },
            vec![r.volume_values.len() as u64, 2],
            f32_bytes(r.volume_values.iter().flatten().copied()),
            vec![
                texts("Column", &["Elevation".into(), "Volume".into()]),
                text("Row", "row"),
                texts("Units", &units),
                can_plot("True"),
            ],
        ));
        f.datasets.push(dataset(
            format!("{g}/Cells Surface Area"),
            H5Type::Float { size: 4 },
            vec![n],
            f32_bytes(r.surface_area.iter().copied()),
            vec![
                texts("Column", &["Surface Area".into()]),
                text("Row", "Cell"),
                can_plot("False"),
            ],
        ));
        f.datasets.push(dataset(
            format!("{g}/Cells Minimum Elevation"),
            H5Type::Float { size: 4 },
            vec![n],
            f32_bytes(r.minimum_elevation.iter().copied()),
            vec![
                texts("Column", &["Minimum Elevation".into()]),
                text("Row", "Cell"),
                can_plot("False"),
            ],
        ));
        if let Some(fp) = &r.facepoints_elevation {
            f.datasets.push(dataset(
                format!("{g}/FacePoints Elevation"),
                H5Type::Float { size: 4 },
                vec![fp.len() as u64],
                f32_bytes(fp.iter().copied()),
                vec![can_plot("False")],
            ));
        }
        f.datasets.push(dataset(
            format!("Ras Preprocess/{}/Cell Flags", area.name),
            H5Type::Int { size: 1, signed: false },
            vec![n],
            r.cell_flags.clone(),
            vec![text(
                "Bits",
                "1 = stitch TIN rasterized, 2 = stitch TIN build failed (source values kept), 4 = pyramid level > 0, 8 = no terrain data, 16 = masked pixels without terrain before the TIN",
            )],
        ));

        // Area metadata Stage 4 writes; values Stage 4 does not compute are carried over.
        let mut attrs = Vec::new();
        let raw = &area.attributes.raw;
        for key in ["Terrain Filename", "Terrain File Date"] {
            if let Some(s) = raw.get(key).and_then(AttrValue::as_str) {
                attrs.push(text(key, s));
            }
        }
        for key in [
            "Cell Volume Tolerance",
            "Face Profile Tolerance",
            "Face Area Elevation Tolerance",
            "Face Area Conveyance Ratio",
            "Cell Minimum Area Fraction",
            "Laminar Depth",
            "Manning's n",
        ] {
            if let Some(v) = raw.get(key).and_then(AttrValue::as_f32) {
                attrs.push(scalar_f32(key, v));
            }
        }
        for key in ["Multiple Face Mann n", "Composite LC"] {
            if let Some(v) = raw.get(key).and_then(AttrValue::as_i64) {
                attrs.push(scalar_u8(key, v as u8));
            }
        }
        f.group_attrs.push((g, attrs));
    }
    let bytes = encode(&f);
    std::fs::write(out_path, bytes).map_err(|e| OutputError::Io(out_path.display().to_string(), e))
}
