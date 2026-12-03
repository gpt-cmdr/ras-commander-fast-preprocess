//! Whole-area Stage 3: packed face profiles in, packed face tables out, in face order.
//!
//! The packed layout matches the geometry HDF: `Info` rows are `[start, count]` into a
//! `Values` table. Faces are independent, so the parallel variant maps faces across
//! threads and concatenates in face order; each face is computed serially, so the output
//! is identical for every thread count.

use crate::face_table::{
    FaceTable, FaceTableError, FaceTableParams, compute_face_table, compute_face_table_multi_n,
};
use crate::profile::Point;

/// Face roughness inputs from Stage 2.
#[derive(Clone, Copy, Debug)]
pub enum FaceRoughness<'a> {
    /// `Multiple Face Mann n = False`: one Manning's *n* per face.
    Single { face_n: &'a [f32] },
    /// `Multiple Face Mann n = True`: per-face `(station, n)` breakpoint profiles (packed
    /// like the face profiles). Faces whose profile has at most one breakpoint use the
    /// single-*n* table with `face_n`; `mesh_n` (the area's `Manning's n`) fills missing
    /// breakpoint values. `face_n` is also what the writer emits for rows with `n = 0`.
    Multi {
        face_n: &'a [f32],
        mesh_n: f32,
        mann_info: &'a [[i32; 2]],
        mann_values: &'a [[f32; 2]],
    },
}

impl FaceRoughness<'_> {
    fn face_n(&self) -> &[f32] {
        match self {
            Self::Single { face_n } | Self::Multi { face_n, .. } => face_n,
        }
    }
}

/// Stage 3 outputs for one 2D area, ready for the four HDF datasets.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PackedFaceTables {
    /// `Faces Area Elevation Info`: `[starting index, count]` per face.
    pub info: Vec<[i32; 2]>,
    /// `Faces Area Elevation Values`: `[Z, Area, Wetted Perimeter, Manning's n]`.
    pub values: Vec<[f32; 4]>,
    /// `Faces Minimum Elevation`.
    pub minimum_elevation: Vec<f32>,
    /// `Faces Low Elevation Centroid`.
    pub low_elevation_centroid: Vec<f32>,
}

/// A face-indexed failure.
#[derive(Clone, Debug, PartialEq)]
pub struct BatchError {
    pub face: usize,
    pub error: FaceTableError,
}

impl std::fmt::Display for BatchError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "face {}: {}", self.face, self.error)
    }
}

impl std::error::Error for BatchError {}

struct FaceOutput {
    rows: Vec<[f32; 4]>,
    minimum_elevation: f32,
    low_elevation_centroid: f32,
}

fn packed_slice<'a>(info: &[[i32; 2]], values: &'a [[f32; 2]], face: usize) -> &'a [[f32; 2]] {
    let [start, count] = info[face];
    let (start, count) = (start.max(0) as usize, count.max(0) as usize);
    &values[start..start + count]
}

fn compute_one(
    face: usize,
    profile_info: &[[i32; 2]],
    profile_values: &[[f32; 2]],
    roughness: &FaceRoughness<'_>,
    params: &FaceTableParams,
) -> Result<FaceOutput, BatchError> {
    let wrap = |error| BatchError { face, error };
    let profile = to_points(packed_slice(profile_info, profile_values, face));
    let face_n = roughness.face_n()[face];
    let (table, multi): (FaceTable, bool) = match roughness {
        FaceRoughness::Single { .. } => (
            compute_face_table(&profile, face_n, params).map_err(wrap)?,
            false,
        ),
        FaceRoughness::Multi {
            mesh_n,
            mann_info,
            mann_values,
            ..
        } => {
            let mann = to_points(packed_slice(mann_info, mann_values, face));
            if mann.len() <= 1 {
                (
                    compute_face_table(&profile, face_n, params).map_err(wrap)?,
                    true,
                )
            } else {
                (
                    compute_face_table_multi_n(&profile, &mann, *mesh_n, params).map_err(wrap)?,
                    true,
                )
            }
        }
    };
    Ok(FaceOutput {
        low_elevation_centroid: table.low_elevation_centroid().map_err(wrap)?,
        minimum_elevation: table.minimum_elevation(),
        rows: table.output_rows(face_n, multi).collect(),
    })
}

fn to_points(rows: &[[f32; 2]]) -> Vec<Point> {
    rows.iter().map(|r| Point::new(r[0], r[1])).collect()
}

fn pack(outputs: impl IntoIterator<Item = FaceOutput>, faces: usize) -> PackedFaceTables {
    let mut out = PackedFaceTables {
        info: Vec::with_capacity(faces),
        minimum_elevation: Vec::with_capacity(faces),
        low_elevation_centroid: Vec::with_capacity(faces),
        values: Vec::new(),
    };
    for o in outputs {
        out.info
            .push([out.values.len() as i32, o.rows.len() as i32]);
        out.minimum_elevation.push(o.minimum_elevation);
        out.low_elevation_centroid.push(o.low_elevation_centroid);
        out.values.extend_from_slice(&o.rows);
    }
    out
}

/// Computes all face tables of one 2D area serially. Fails on the first face that the
/// native preprocessor would also reject (e.g. an empty profile).
pub fn compute_face_tables(
    profile_info: &[[i32; 2]],
    profile_values: &[[f32; 2]],
    roughness: FaceRoughness<'_>,
    params: &FaceTableParams,
) -> Result<PackedFaceTables, BatchError> {
    let outputs = (0..profile_info.len())
        .map(|f| compute_one(f, profile_info, profile_values, &roughness, params))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(pack(outputs, profile_info.len()))
}

/// Parallel [`compute_face_tables`] on the current Rayon pool; bit-identical output for
/// any thread count. On failure, reports the lowest failing face index.
#[cfg(feature = "rayon")]
pub fn compute_face_tables_par(
    profile_info: &[[i32; 2]],
    profile_values: &[[f32; 2]],
    roughness: FaceRoughness<'_>,
    params: &FaceTableParams,
) -> Result<PackedFaceTables, BatchError> {
    use rayon::prelude::*;
    let results: Vec<Result<FaceOutput, BatchError>> = (0..profile_info.len())
        .into_par_iter()
        .map(|f| compute_one(f, profile_info, profile_values, &roughness, params))
        .collect();
    let outputs = results.into_iter().collect::<Result<Vec<_>, _>>()?;
    Ok(pack(outputs, profile_info.len()))
}
