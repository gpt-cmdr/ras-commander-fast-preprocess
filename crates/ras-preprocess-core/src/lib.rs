//! Pure, I/O-free hydraulic math for the HEC-RAS 2D geometry preprocessor.
//!
//! The crate currently implements native Stage 3 ("Processing 2D Face Tables (3/4)"):
//! turning a stored face terrain profile (station, elevation) into the face hydraulic
//! property table that HEC-RAS 7.0.1 writes to `Faces Area Elevation Info/Values`,
//! `Faces Minimum Elevation`, and `Faces Low Elevation Centroid`.
//!
//! Bitwise parity with the native preprocessor is the acceptance criterion, so the
//! arithmetic deliberately keeps the native mix of binary32 and binary64 operations and
//! the native operation order. See [`face_table`] for the per-step notes.
//!
//! Determinism: the native profile integration switches to a racy parallel loop for
//! profiles longer than 1,000 points. This crate always integrates serially in segment
//! order, which is the order the native loop uses whenever it does not race. For such
//! long faces the native output is itself run-to-run unstable, and results may differ
//! from any single native run.

// Negated float comparisons (`!(a < b)`) mirror the native code exactly; they differ from
// the "simplified" form when an operand is NaN, so they are intentional.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

pub mod batch;
pub mod cell_polygon;
pub mod cell_volume;
pub mod classification;
pub mod delaunay;
pub mod dotnet;
pub mod face_profile;
pub mod face_table;
pub mod histogram;
pub mod landcover;
mod polygon_edges;
pub mod polygon_raster;
pub mod profile;
pub mod roughness;
pub mod stitch_tin;
pub mod storage_area;
pub mod tin_rules;

#[cfg(feature = "rayon")]
pub use batch::compute_face_tables_par;
pub use batch::{BatchError, FaceRoughness, PackedFaceTables, compute_face_tables};
pub use face_table::{
    FaceTable, FaceTableError, FaceTableParams, HydraulicProperties, LOW_ELEVATION_AREA_FRACTION,
    NATIVE_PARALLEL_PROFILE_POINTS, Units, compute_face_table, compute_face_table_multi_n,
    is_long_face,
};
pub use profile::Point;
