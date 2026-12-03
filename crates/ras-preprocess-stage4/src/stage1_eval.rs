//! Stage 1 parity against native `Faces Profile Info/Values`, the chained Rust Stage 1 →
//! Stage 3 comparison against native face tables, and the separate Stage 1 result file.

use std::path::Path;

use ras_commander_fast_preprocess_core::{FaceRoughness, FaceTableParams, PackedFaceTables, Units};
use ras_commander_fast_preprocess_hdf::{Area2D, AttrValue};
use serde::Serialize;

use crate::h5write::{Attr, Dataset, File, H5Type, Storage, Values, encode};
use crate::stage1::{AreaStage1, flags};

/// Ulp distance between two binary32 values (`u64::MAX` when exactly one is NaN).
pub fn ulp(a: f32, b: f32) -> u64 {
    if a.to_bits() == b.to_bits() {
        return 0;
    }
    if a.is_nan() || b.is_nan() {
        return u64::MAX;
    }
    let ord = |x: f32| {
        let bits = x.to_bits();
        if bits & 0x8000_0000 != 0 {
            -((bits & 0x7fff_ffff) as i64)
        } else {
            bits as i64
        }
    };
    ord(a).abs_diff(ord(b))
}

/// The first differing row of one face.
#[derive(Debug, Clone, Serialize)]
pub struct FaceDiff {
    pub face: usize,
    pub flags: u8,
    pub native_count: usize,
    pub rust_count: usize,
    /// First differing row index (or the shorter count when one is a prefix).
    pub row: usize,
    pub native: Option<[f32; 2]>,
    pub rust: Option<[f32; 2]>,
    pub native_profile: Vec<[f32; 2]>,
    pub rust_profile: Vec<[f32; 2]>,
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct ProfileParity {
    pub faces: usize,
    pub faces_compared: usize,
    pub excluded_stitch_tin_faces: usize,
    pub bitwise_faces: usize,
    pub bitwise_rate: f64,
    pub bitwise_faces_all: usize,
    pub bitwise_rate_all: f64,
    pub count_mismatch_faces: usize,
    /// Over faces with equal counts.
    pub value_mismatch_faces: usize,
    pub max_station_abs_diff: f64,
    pub max_elevation_abs_diff: f64,
    pub max_station_ulp: u64,
    pub max_elevation_ulp: u64,
    /// Mismatching faces whose only differences are at the first or last row.
    pub endpoint_only_faces: usize,
    pub mismatch_multi_tile_faces: usize,
    pub native_points: usize,
    pub rust_points: usize,
    pub facepoints_elevation_bitwise: usize,
    pub facepoints_elevation_total: usize,
    pub facepoints_elevation_max_abs_diff: f64,
    pub first_mismatches: Vec<FaceDiff>,
}

/// Compare Rust Stage 1 with the native profiles stored in `area`. Faces flagged
/// [`flags::STITCH_TIN`] are excluded from the headline rate when `exclude_tin` is set.
pub fn compare_profiles(
    r: &AreaStage1,
    area: &Area2D,
    exclude_tin: bool,
    keep_diffs: usize,
) -> ProfileParity {
    let mut p = ProfileParity {
        faces: r.profile_info.len(),
        ..Default::default()
    };
    let Some(native) = &area.faces_profile else {
        return p;
    };
    p.native_points = native.values.len();
    p.rust_points = r.profile_values.len();
    for f in 0..p.faces {
        let nrow = native.row(f).unwrap_or(&[]);
        let [s, n] = r.profile_info[f];
        let rrow = &r.profile_values[s as usize..(s + n) as usize];
        let excluded = exclude_tin && r.face_flags[f] & flags::STITCH_TIN != 0;
        if excluded {
            p.excluded_stitch_tin_faces += 1;
        } else {
            p.faces_compared += 1;
        }
        let equal = nrow.len() == rrow.len()
            && nrow
                .iter()
                .zip(rrow)
                .all(|(a, b)| a[0].to_bits() == b[0].to_bits() && a[1].to_bits() == b[1].to_bits());
        if equal {
            p.bitwise_faces_all += 1;
            if !excluded {
                p.bitwise_faces += 1;
            }
            continue;
        }
        if excluded {
            continue;
        }
        if r.face_flags[f] & flags::MULTI_TILE != 0 {
            p.mismatch_multi_tile_faces += 1;
        }
        let mut first = nrow.len().min(rrow.len());
        if nrow.len() != rrow.len() {
            p.count_mismatch_faces += 1;
        } else {
            p.value_mismatch_faces += 1;
            let mut rows = Vec::new();
            for (i, (a, b)) in nrow.iter().zip(rrow).enumerate() {
                let ds = (a[0] as f64 - b[0] as f64).abs();
                let de = (a[1] as f64 - b[1] as f64).abs();
                if ds > 0.0
                    || de > 0.0
                    || a[0].to_bits() != b[0].to_bits()
                    || a[1].to_bits() != b[1].to_bits()
                {
                    rows.push(i);
                    p.max_station_abs_diff = p.max_station_abs_diff.max(ds);
                    p.max_elevation_abs_diff = p.max_elevation_abs_diff.max(de);
                    p.max_station_ulp = p.max_station_ulp.max(ulp(a[0], b[0]));
                    p.max_elevation_ulp = p.max_elevation_ulp.max(ulp(a[1], b[1]));
                }
            }
            if rows.iter().all(|&i| i == 0 || i + 1 == nrow.len()) {
                p.endpoint_only_faces += 1;
            }
            first = rows[0];
        }
        if p.first_mismatches.len() < keep_diffs {
            p.first_mismatches.push(FaceDiff {
                face: f,
                flags: r.face_flags[f],
                native_count: nrow.len(),
                rust_count: rrow.len(),
                row: first,
                native: nrow.get(first).copied(),
                rust: rrow.get(first).copied(),
                native_profile: nrow.iter().take(40).copied().collect(),
                rust_profile: rrow.iter().take(40).copied().collect(),
            });
        }
    }
    p.bitwise_rate = if p.faces_compared > 0 {
        p.bitwise_faces as f64 / p.faces_compared as f64
    } else {
        1.0
    };
    p.bitwise_rate_all = if p.faces > 0 {
        p.bitwise_faces_all as f64 / p.faces as f64
    } else {
        1.0
    };
    if let Some(fp) = &area.facepoints_elevation {
        p.facepoints_elevation_total = fp.len();
        for (a, b) in fp.iter().zip(&r.facepoints_elevation) {
            if a.to_bits() == b.to_bits() {
                p.facepoints_elevation_bitwise += 1;
            } else {
                p.facepoints_elevation_max_abs_diff = p
                    .facepoints_elevation_max_abs_diff
                    .max((*a as f64 - *b as f64).abs());
            }
        }
    }
    p
}

/// Per-face Manning's n as workstream A takes it: column 4 of the first native
/// `Faces Area Elevation Values` row (single-n areas).
pub fn native_face_n(area: &Area2D) -> Option<Vec<f32>> {
    let t = area.faces_area_elevation.as_ref()?;
    Some(
        (0..t.len())
            .map(|f| t.row(f).and_then(|r| r.first()).map_or(f32::NAN, |r| r[3]))
            .collect(),
    )
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct ChainParity {
    pub units: &'static str,
    pub faces: usize,
    pub faces_compared: usize,
    pub excluded_faces: usize,
    /// Faces whose Rust table (Info count and every Values row) is bitwise native.
    pub bitwise_tables: usize,
    pub bitwise_rate: f64,
    pub minimum_elevation_bitwise: usize,
    pub low_elevation_centroid_bitwise: usize,
    pub max_values_ulp: u64,
    pub max_values_abs_diff: f64,
    pub table_mismatch_faces_with_profile_mismatch: usize,
    pub table_mismatch_faces_with_bitwise_profile: usize,
    pub error: Option<String>,
}

/// Run Rust Stage 3 on the Rust Stage 1 profiles and compare with the native face tables.
pub fn chain_stage3(
    r: &AreaStage1,
    area: &Area2D,
    units: Units,
    profile_equal: &[bool],
    excluded: &[bool],
) -> ChainParity {
    let mut c = ChainParity {
        units: match units {
            Units::Si => "SI (1.0)",
            Units::UsCustomary => "US (1.486)",
        },
        faces: r.profile_info.len(),
        ..Default::default()
    };
    let (Some(face_n), Some(native)) = (native_face_n(area), area.faces_area_elevation.as_ref())
    else {
        c.error = Some("no native Faces Area Elevation tables".into());
        return c;
    };
    let tol = area.tolerances();
    let params = FaceTableParams {
        elev_tol: tol.face_area_elevation.unwrap_or(0.0),
        conveyance_ratio_tol: tol.face_conveyance_ratio.unwrap_or(0.0),
        laminar_depth: tol.laminar_depth.unwrap_or(0.0),
        units,
    };
    let got: PackedFaceTables = match ras_commander_fast_preprocess_core::compute_face_tables_par(
        &r.profile_info,
        &r.profile_values,
        FaceRoughness::Single { face_n: &face_n },
        &params,
    ) {
        Ok(t) => t,
        Err(e) => {
            c.error = Some(e.to_string());
            return c;
        }
    };
    let nmin = area.faces_minimum_elevation.as_deref().unwrap_or(&[]);
    let ncen = area.faces_low_elevation_centroid.as_deref().unwrap_or(&[]);
    for f in 0..c.faces {
        if excluded[f] {
            c.excluded_faces += 1;
            continue;
        }
        c.faces_compared += 1;
        let nrow = native.row(f).unwrap_or(&[]);
        let [s, n] = got.info[f];
        let rrow = &got.values[s as usize..(s + n) as usize];
        let eq = nrow.len() == rrow.len()
            && nrow
                .iter()
                .zip(rrow)
                .all(|(a, b)| a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()));
        if eq {
            c.bitwise_tables += 1;
        } else {
            if profile_equal[f] {
                c.table_mismatch_faces_with_bitwise_profile += 1;
            } else {
                c.table_mismatch_faces_with_profile_mismatch += 1;
            }
            if nrow.len() == rrow.len() {
                for (a, b) in nrow.iter().zip(rrow) {
                    for (x, y) in a.iter().zip(b) {
                        c.max_values_ulp = c.max_values_ulp.max(ulp(*x, *y));
                        c.max_values_abs_diff =
                            c.max_values_abs_diff.max((*x as f64 - *y as f64).abs());
                    }
                }
            }
        }
        if nmin.get(f).map(|v| v.to_bits()) == got.minimum_elevation.get(f).map(|v| v.to_bits()) {
            c.minimum_elevation_bitwise += 1;
        }
        if ncen.get(f).map(|v| v.to_bits())
            == got.low_elevation_centroid.get(f).map(|v| v.to_bits())
        {
            c.low_elevation_centroid_bitwise += 1;
        }
    }
    c.bitwise_rate = if c.faces_compared > 0 {
        c.bitwise_tables as f64 / c.faces_compared as f64
    } else {
        1.0
    };
    c
}

/// Faces whose Rust profile equals native bitwise.
pub fn profile_equality(r: &AreaStage1, area: &Area2D) -> Vec<bool> {
    let Some(native) = &area.faces_profile else {
        return vec![false; r.profile_info.len()];
    };
    (0..r.profile_info.len())
        .map(|f| {
            let nrow = native.row(f).unwrap_or(&[]);
            let [s, n] = r.profile_info[f];
            let rrow = &r.profile_values[s as usize..(s + n) as usize];
            nrow.len() == rrow.len()
                && nrow.iter().zip(rrow).all(|(a, b)| {
                    a[0].to_bits() == b[0].to_bits() && a[1].to_bits() == b[1].to_bits()
                })
        })
        .collect()
}

#[derive(Debug, thiserror::Error)]
pub enum Stage1OutputError {
    #[error("refusing to write the result over the input geometry {0}")]
    SameAsInput(String),
    #[error("{0}: {1}")]
    Io(String, std::io::Error),
}

fn texts(name: &str, items: &[&str]) -> Attr {
    let len = items.iter().map(|s| s.len()).max().unwrap_or(1).max(1);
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

/// Write the Stage 1 datasets (`Faces Profile Info/Values`, `FacePoints Elevation`, per-face
/// flags) to a new HDF5 file. Refuses the input geometry path.
/// Root attribute naming (`;`-separated defect correction ids) the opt-in corrections of native
/// defects that changed a written file's contents. Absent when none did.
pub const CORRECTIONS_ATTRIBUTE: &str = "ras-commander Corrections";

pub fn write_stage1_results(
    input_geometry: &Path,
    out_path: &Path,
    results: &[(&Area2D, &AreaStage1)],
    report_json: &str,
    corrections: &[&str],
) -> Result<(), Stage1OutputError> {
    let same = match (
        std::fs::canonicalize(input_geometry),
        std::fs::canonicalize(out_path),
    ) {
        (Ok(a), Ok(b)) => a == b,
        _ => input_geometry == out_path,
    };
    if same {
        return Err(Stage1OutputError::SameAsInput(
            input_geometry.display().to_string(),
        ));
    }
    let mut f = File {
        attrs: vec![
            Attr::text("File Type", "Ras Preprocess Stage 1 Results"),
            Attr::text("Source Geometry", &input_geometry.display().to_string()),
            Attr::text(
                "Producer",
                concat!("ras-preprocess-stage4 (stage1) ", env!("CARGO_PKG_VERSION")),
            ),
            Attr::text("Report", report_json),
        ],
        ..Default::default()
    };
    // The file says it differs from native output when a correction changed it.
    if !corrections.is_empty() {
        f.attrs
            .push(Attr::text(CORRECTIONS_ATTRIBUTE, &corrections.join(";")));
    }
    for (area, r) in results {
        let g = format!("Geometry/2D Flow Areas/{}", area.name);
        let units: Vec<String> = area
            .faces_profile
            .as_ref()
            .map(|t| t.value_units.clone())
            .filter(|u| u.len() == 2)
            .unwrap_or_else(|| {
                let u = if area.root.is_us_customary() == Some(false) {
                    "m"
                } else {
                    "ft"
                };
                vec![u.into(), u.into()]
            });
        let uref: Vec<&str> = units.iter().map(String::as_str).collect();
        f.datasets.push(dataset(
            format!("{g}/Faces Profile Info"),
            H5Type::Int {
                size: 4,
                signed: true,
            },
            vec![r.profile_info.len() as u64, 2],
            r.profile_info
                .iter()
                .flatten()
                .flat_map(|v| v.to_le_bytes())
                .collect(),
            vec![
                texts("Column", &["Starting Index", "Count"]),
                Attr::text("Row", "Face"),
                Attr::text("Can Plot", "False"),
            ],
        ));
        f.datasets.push(dataset(
            format!("{g}/Faces Profile Values"),
            H5Type::Float { size: 4 },
            vec![r.profile_values.len() as u64, 2],
            r.profile_values
                .iter()
                .flatten()
                .flat_map(|v| v.to_le_bytes())
                .collect(),
            vec![
                texts("Column", &["Station", "Elevation"]),
                Attr::text("Row", "row"),
                Attr::text("Can Plot", "False"),
                texts("Units", &uref),
            ],
        ));
        f.datasets.push(dataset(
            format!("{g}/FacePoints Elevation"),
            H5Type::Float { size: 4 },
            vec![r.facepoints_elevation.len() as u64],
            r.facepoints_elevation
                .iter()
                .flat_map(|v| v.to_le_bytes())
                .collect(),
            vec![Attr::text("Can Plot", "False")],
        ));
        f.datasets.push(dataset(
            format!("Ras Preprocess/{}/Face Flags", area.name),
            H5Type::Int { size: 1, signed: false },
            vec![r.face_flags.len() as u64],
            r.face_flags.clone(),
            vec![Attr::text(
                "Bits",
                "1 = stored stitch TIN contributed, 2 = empty profile, 4 = several terrain tiles, 8 = several terrain sources",
            )],
        ));
        let mut attrs = Vec::new();
        if let Some(v) = area
            .attributes
            .raw
            .get("Face Profile Tolerance")
            .and_then(AttrValue::as_f32)
        {
            attrs.push(Attr {
                name: "Face Profile Tolerance".into(),
                dtype: H5Type::Float { size: 4 },
                shape: None,
                values: Values::Bytes(v.to_le_bytes().to_vec()),
            });
        }
        f.group_attrs.push((g, attrs));
    }
    std::fs::write(out_path, encode(&f))
        .map_err(|e| Stage1OutputError::Io(out_path.display().to_string(), e))
}
