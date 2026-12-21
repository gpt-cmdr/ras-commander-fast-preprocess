//! Typed reads of a HEC-RAS geometry HDF (`.g##.hdf`) 2D flow area.
//!
//! All arrays keep their stored element type; a dataset whose dtype differs from the one listed
//! here is refused rather than converted, so downstream parity checks compare stored bits.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use hdf5_reader::group::Group;
use hdf5_reader::{Dataset, Datatype, Hdf5File};
use serde::Serialize;

use crate::attrs::{AttrValue, decode_attributes, decode_compound_records, dtype_name};
use crate::error::{Error, Result};
use crate::packed::{PackedStats, PackedTable};

/// Group holding every 2D flow area.
pub const FLOW_AREAS_GROUP: &str = "Geometry/2D Flow Areas";
/// Compound table with one record per 2D flow area.
pub const FLOW_AREAS_TABLE: &str = "Geometry/2D Flow Areas/Attributes";

/// Dataset names inside `Geometry/2D Flow Areas/<area>/`.
pub mod names {
    pub const CELLS_CENTER_COORDINATE: &str = "Cells Center Coordinate";
    pub const CELLS_CENTER_MANNINGS_N: &str = "Cells Center Manning's n";
    pub const CELLS_FACE_ORIENTATION_INFO: &str = "Cells Face and Orientation Info";
    pub const CELLS_FACE_ORIENTATION_VALUES: &str = "Cells Face and Orientation Values";
    pub const CELLS_FACEPOINT_INDEXES: &str = "Cells FacePoint Indexes";
    pub const CELLS_MINIMUM_ELEVATION: &str = "Cells Minimum Elevation";
    pub const CELLS_SURFACE_AREA: &str = "Cells Surface Area";
    pub const CELLS_VOLUME_ELEVATION_INFO: &str = "Cells Volume Elevation Info";
    pub const CELLS_VOLUME_ELEVATION_VALUES: &str = "Cells Volume Elevation Values";
    pub const FACEPOINTS_COORDINATE: &str = "FacePoints Coordinate";
    pub const FACEPOINTS_ELEVATION: &str = "FacePoints Elevation";
    pub const FACES_AREA_ELEVATION_INFO: &str = "Faces Area Elevation Info";
    pub const FACES_AREA_ELEVATION_VALUES: &str = "Faces Area Elevation Values";
    pub const FACES_CELL_INDEXES: &str = "Faces Cell Indexes";
    pub const FACES_FACEPOINT_INDEXES: &str = "Faces FacePoint Indexes";
    pub const FACES_LOW_ELEVATION_CENTROID: &str = "Faces Low Elevation Centroid";
    pub const FACES_MINIMUM_ELEVATION: &str = "Faces Minimum Elevation";
    pub const FACES_NORMAL_UNIT_VECTOR_AND_LENGTH: &str = "Faces NormalUnitVector and Length";
    pub const FACES_PERIMETER_INFO: &str = "Faces Perimeter Info";
    pub const FACES_PERIMETER_VALUES: &str = "Faces Perimeter Values";
    pub const FACES_PROFILE_INFO: &str = "Faces Profile Info";
    pub const FACES_PROFILE_VALUES: &str = "Faces Profile Values";
}

/// A stored element type this reader accepts, matched exactly against the HDF5 datatype.
pub trait Element: hdf5_reader::H5Type + Copy + Default + 'static {
    const DTYPE: &'static str;
    fn matches(dtype: &Datatype) -> bool;
}

impl Element for f32 {
    const DTYPE: &'static str = "f4";
    fn matches(dtype: &Datatype) -> bool {
        matches!(dtype, Datatype::FloatingPoint { size: 4, .. })
    }
}

impl Element for f64 {
    const DTYPE: &'static str = "f8";
    fn matches(dtype: &Datatype) -> bool {
        matches!(dtype, Datatype::FloatingPoint { size: 8, .. })
    }
}

impl Element for i32 {
    const DTYPE: &'static str = "i4";
    fn matches(dtype: &Datatype) -> bool {
        matches!(
            dtype,
            Datatype::FixedPoint {
                size: 4,
                signed: true,
                ..
            }
        )
    }
}

/// Metadata of one stored dataset.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct DatasetMeta {
    pub name: String,
    pub shape: Vec<u64>,
    pub dtype: String,
    pub chunks: Option<Vec<u32>>,
    pub attributes: BTreeMap<String, AttrValue>,
}

impl DatasetMeta {
    fn of(ds: &Dataset, name: &str) -> Self {
        Self {
            name: name.to_string(),
            shape: ds.shape().to_vec(),
            dtype: dtype_name(ds.dtype()),
            chunks: ds.chunks(),
            attributes: decode_attributes(&ds.attributes()),
        }
    }

    fn texts(&self, attr: &str) -> Vec<String> {
        self.attributes
            .get(attr)
            .and_then(AttrValue::as_texts)
            .unwrap_or_default()
    }
}

/// A dense row-major matrix whose width is read from the file (`Cells FacePoint Indexes`).
#[derive(Debug, Clone, PartialEq)]
pub struct Matrix<T> {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<T>,
}

impl<T> Matrix<T> {
    pub fn row(&self, r: usize) -> Option<&[T]> {
        self.data.get(r * self.cols..(r + 1) * self.cols)
    }
}

/// Root attributes of the file.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct RootAttributes {
    pub file_type: Option<String>,
    pub file_version: Option<String>,
    pub units_system: Option<String>,
    pub projection: Option<String>,
    /// `ras-commander Corrections`: the `;`-separated ids of the opt-in native-defect corrections
    /// that changed a file written by ras-commander's preprocessor (absent on native output).
    pub ras_commander_corrections: Option<String>,
    /// `ras-commander Producer`: provenance marker stamped on geometries assembled by
    /// `ras-preprocess build-hdf` (absent on native HEC-RAS output).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ras_commander_producer: Option<String>,
}

impl RootAttributes {
    /// `Units System` is `US Customary` (the 1.486 Manning constant applies).
    pub fn is_us_customary(&self) -> Option<bool> {
        self.units_system
            .as_deref()
            .map(|u| u.trim().eq_ignore_ascii_case("US Customary"))
    }
}

/// One record of `Geometry/2D Flow Areas/Attributes`. Fields absent in older versions are `None`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct FlowAreaRecord {
    pub name: String,
    pub locked: Option<bool>,
    pub mann: Option<f32>,
    pub multiple_face_mann_n: Option<bool>,
    pub composite_lc: Option<bool>,
    pub cell_vol_tol: Option<f32>,
    pub cell_min_area_fraction: Option<f32>,
    pub face_profile_tol: Option<f32>,
    pub face_area_tol: Option<f32>,
    pub face_conv_ratio: Option<f32>,
    pub laminar_depth: Option<f32>,
    pub min_face_length_ratio: Option<f32>,
    pub spacing_dx: Option<f32>,
    pub spacing_dy: Option<f32>,
    pub shift_dx: Option<f32>,
    pub shift_dy: Option<f32>,
    /// Real (non-ghost) cells; ghost cells follow them in every per-cell dataset.
    pub cell_count: Option<i64>,
    /// Every stored field, by its stored name.
    pub raw: BTreeMap<String, AttrValue>,
}

impl FlowAreaRecord {
    fn from_raw(raw: BTreeMap<String, AttrValue>) -> Self {
        let f = |k: &str| raw.get(k).and_then(AttrValue::as_f32);
        let b = |k: &str| raw.get(k).and_then(AttrValue::as_bool);
        Self {
            name: raw
                .get("Name")
                .and_then(AttrValue::as_str)
                .unwrap_or_default()
                .to_string(),
            locked: b("Locked"),
            mann: f("Mann"),
            multiple_face_mann_n: b("Multiple Face Mann n"),
            composite_lc: b("Composite LC"),
            cell_vol_tol: f("Cell Vol Tol"),
            cell_min_area_fraction: f("Cell Min Area Fraction"),
            face_profile_tol: f("Face Profile Tol"),
            face_area_tol: f("Face Area Tol"),
            face_conv_ratio: f("Face Conv Ratio"),
            laminar_depth: f("Laminar Depth"),
            min_face_length_ratio: f("Min Face Length Ratio"),
            spacing_dx: f("Spacing dx"),
            spacing_dy: f("Spacing dy"),
            shift_dx: f("Shift dx"),
            shift_dy: f("Shift dy"),
            cell_count: raw.get("Cell Count").and_then(AttrValue::as_i64),
            raw,
        }
    }
}

/// Attributes of the `Geometry/2D Flow Areas/<area>` group (7.0.1 names).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct AreaAttributes {
    pub cell_average_size: Option<f32>,
    pub cell_maximum_index: Option<i64>,
    pub cell_maximum_size: Option<f32>,
    pub cell_minimum_size: Option<f32>,
    pub cell_minimum_area_fraction: Option<f32>,
    pub cell_volume_tolerance: Option<f32>,
    pub composite_lc: Option<bool>,
    pub face_area_conveyance_ratio: Option<f32>,
    pub face_area_elevation_tolerance: Option<f32>,
    pub face_profile_tolerance: Option<f32>,
    pub laminar_depth: Option<f32>,
    pub mannings_n: Option<f32>,
    /// Stored as `f64` (unlike the record's `f32`).
    pub min_face_length_ratio: Option<f64>,
    pub multiple_face_mann_n: Option<bool>,
    /// `[x_min, x_max, y_min, y_max]` as stored.
    pub extents: Option<Vec<f64>>,
    pub data_date: Option<String>,
    pub property_tables_last_computed: Option<String>,
    pub terrain_filename: Option<String>,
    pub terrain_file_date: Option<String>,
    pub version: Option<String>,
    pub connection_profile_hash: Option<Vec<u8>>,
    pub infiltration_override_table_hash: Option<Vec<u8>>,
    pub raw: BTreeMap<String, AttrValue>,
}

impl AreaAttributes {
    fn from_raw(raw: BTreeMap<String, AttrValue>) -> Self {
        let f = |k: &str| raw.get(k).and_then(AttrValue::as_f32);
        let s = |k: &str| raw.get(k).and_then(AttrValue::as_str).map(str::to_string);
        let b = |k: &str| raw.get(k).and_then(AttrValue::as_bool);
        let h = |k: &str| raw.get(k).and_then(AttrValue::as_bytes);
        Self {
            cell_average_size: f("Cell Average Size"),
            cell_maximum_index: raw.get("Cell Maximum Index").and_then(AttrValue::as_i64),
            cell_maximum_size: f("Cell Maximum Size"),
            cell_minimum_size: f("Cell Minimum Size"),
            cell_minimum_area_fraction: f("Cell Minimum Area Fraction"),
            cell_volume_tolerance: f("Cell Volume Tolerance"),
            composite_lc: b("Composite LC"),
            face_area_conveyance_ratio: f("Face Area Conveyance Ratio"),
            face_area_elevation_tolerance: f("Face Area Elevation Tolerance"),
            face_profile_tolerance: f("Face Profile Tolerance"),
            laminar_depth: f("Laminar Depth"),
            mannings_n: f("Manning's n"),
            min_face_length_ratio: raw.get("Min Face Length Ratio").and_then(AttrValue::as_f64),
            multiple_face_mann_n: b("Multiple Face Mann n"),
            extents: raw.get("Extents").and_then(AttrValue::as_f64s),
            data_date: s("Data Date"),
            property_tables_last_computed: s("Property Tables Last Computed"),
            terrain_filename: s("Terrain Filename"),
            terrain_file_date: s("Terrain File Date"),
            version: s("Version"),
            connection_profile_hash: h("Connection Profile Hash"),
            infiltration_override_table_hash: h("Infiltration Override Table Hash"),
            raw,
        }
    }
}

/// The tolerances and roughness settings the preprocessor kernels need, taken from the area
/// group attributes and, where absent there, from the flow-area record.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Tolerances {
    pub face_profile: Option<f32>,
    pub face_area_elevation: Option<f32>,
    pub face_conveyance_ratio: Option<f32>,
    pub laminar_depth: Option<f32>,
    pub cell_volume: Option<f32>,
    pub cell_min_area_fraction: Option<f32>,
    pub mannings_n: Option<f32>,
    pub multiple_face_mann_n: Option<bool>,
    pub composite_lc: Option<bool>,
}

/// Counts of an area's elements and packed tables.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct AreaCounts {
    /// Rows of every per-cell dataset (real cells then ghost cells).
    pub cells_total: usize,
    /// `Cell Count` of the flow-area record.
    pub cells_real: Option<usize>,
    pub cells_ghost: Option<usize>,
    /// Cells whose `Cells Volume Elevation Info` count is non-zero.
    pub cells_with_volume_curves: Option<usize>,
    pub faces: usize,
    pub facepoints: usize,
    pub faces_with_profile: Option<usize>,
    pub faces_with_area_elevation: Option<usize>,
    pub faces_with_perimeter: Option<usize>,
}

/// One 2D flow area's topology and preprocessed property tables.
#[derive(Debug, Clone)]
pub struct Area2D {
    pub name: String,
    pub group_path: String,
    pub root: RootAttributes,
    pub attributes: AreaAttributes,
    pub record: Option<FlowAreaRecord>,
    /// Metadata of every dataset in the area group, in stored order.
    pub datasets: Vec<DatasetMeta>,

    pub cells_center_coordinate: Vec<[f64; 2]>,
    pub cells_face_and_orientation: PackedTable<i32, 2>,
    pub cells_facepoint_indexes: Option<Matrix<i32>>,
    pub cells_center_mannings_n: Option<Vec<f32>>,
    pub faces_facepoint_indexes: Vec<[i32; 2]>,
    pub faces_cell_indexes: Option<Vec<[i32; 2]>>,
    pub faces_normal_unit_vector_and_length: Option<Vec<[f32; 3]>>,
    pub facepoints_coordinate: Vec<[f64; 2]>,
    pub facepoints_elevation: Option<Vec<f32>>,
    pub faces_perimeter: Option<PackedTable<f64, 2>>,
    /// Stage 1 output (7.0.1): `[Station, Elevation]` per face.
    pub faces_profile: Option<PackedTable<f32, 2>>,
    /// Stage 3 output: `[Z, Area, Wetted Perimeter, Manning's n]` per face.
    pub faces_area_elevation: Option<PackedTable<f32, 4>>,
    pub faces_minimum_elevation: Option<Vec<f32>>,
    pub faces_low_elevation_centroid: Option<Vec<f32>>,
    /// Stage 4 output: `[Elevation, Volume]` per cell.
    pub cells_volume_elevation: Option<PackedTable<f32, 2>>,
    pub cells_surface_area: Option<Vec<f32>>,
    pub cells_minimum_elevation: Option<Vec<f32>>,
    /// Any other area dataset whose name mentions Manning's n (per-face n tables of other
    /// versions), read as stored `f32` vectors when they are one-dimensional `f32`.
    pub other_mannings_n: Vec<(String, Vec<f32>)>,
}

impl Area2D {
    pub fn tolerances(&self) -> Tolerances {
        let a = &self.attributes;
        let r = self.record.as_ref();
        Tolerances {
            face_profile: a
                .face_profile_tolerance
                .or(r.and_then(|r| r.face_profile_tol)),
            face_area_elevation: a
                .face_area_elevation_tolerance
                .or(r.and_then(|r| r.face_area_tol)),
            face_conveyance_ratio: a
                .face_area_conveyance_ratio
                .or(r.and_then(|r| r.face_conv_ratio)),
            laminar_depth: a.laminar_depth.or(r.and_then(|r| r.laminar_depth)),
            cell_volume: a.cell_volume_tolerance.or(r.and_then(|r| r.cell_vol_tol)),
            cell_min_area_fraction: a
                .cell_minimum_area_fraction
                .or(r.and_then(|r| r.cell_min_area_fraction)),
            mannings_n: a.mannings_n.or(r.and_then(|r| r.mann)),
            multiple_face_mann_n: a
                .multiple_face_mann_n
                .or(r.and_then(|r| r.multiple_face_mann_n)),
            composite_lc: a.composite_lc.or(r.and_then(|r| r.composite_lc)),
        }
    }

    /// Infer real (non-ghost) cell count when `2D Flow Areas/Attributes` is absent (5.0.x HDFs).
    /// Scans from the front up to the first one-face virtual/ghost cell, matching native.
    pub fn infer_real_cell_count(&self) -> Option<usize> {
        let info = &self.cells_face_and_orientation.info;
        if info.is_empty() {
            return None;
        }
        Some(
            info.iter()
                .position(|&[_, count]| count == 1)
                .unwrap_or(info.len()),
        )
    }

    pub fn counts(&self) -> AreaCounts {
        let cells_total = self.cells_center_coordinate.len();
        let cells_real = self
            .record
            .as_ref()
            .and_then(|r| r.cell_count)
            .and_then(|c| usize::try_from(c).ok())
            .or_else(|| self.infer_real_cell_count());
        let nonempty = |s: Option<PackedStats>| s.map(|s| s.nonempty_rows);
        AreaCounts {
            cells_total,
            cells_real,
            cells_ghost: cells_real.and_then(|r| cells_total.checked_sub(r)),
            cells_with_volume_curves: nonempty(
                self.cells_volume_elevation.as_ref().map(PackedTable::stats),
            ),
            faces: self.faces_facepoint_indexes.len(),
            facepoints: self.facepoints_coordinate.len(),
            faces_with_profile: nonempty(self.faces_profile.as_ref().map(PackedTable::stats)),
            faces_with_area_elevation: nonempty(
                self.faces_area_elevation.as_ref().map(PackedTable::stats),
            ),
            faces_with_perimeter: nonempty(self.faces_perimeter.as_ref().map(PackedTable::stats)),
        }
    }

    /// Cross-check lengths and index ranges of everything read.
    pub fn validate(&self) -> Result<()> {
        let cells = self.cells_center_coordinate.len();
        let faces = self.faces_facepoint_indexes.len();
        let fps = self.facepoints_coordinate.len();
        let path = |n: &str| format!("{}/{n}", self.group_path);
        let same = |n: &str, len: usize, want: usize| -> Result<()> {
            if len == want {
                Ok(())
            } else {
                Err(Error::invalid(
                    path(n),
                    format!("{len} rows, expected {want}"),
                ))
            }
        };
        use names::*;
        same(
            CELLS_FACE_ORIENTATION_INFO,
            self.cells_face_and_orientation.len(),
            cells,
        )?;
        self.cells_face_and_orientation.validate()?;
        if let Some(m) = &self.cells_facepoint_indexes {
            same(CELLS_FACEPOINT_INDEXES, m.rows, cells)?;
        }
        for (n, v) in [
            (CELLS_CENTER_MANNINGS_N, &self.cells_center_mannings_n),
            (CELLS_SURFACE_AREA, &self.cells_surface_area),
            (CELLS_MINIMUM_ELEVATION, &self.cells_minimum_elevation),
        ] {
            if let Some(v) = v {
                same(n, v.len(), cells)?;
            }
        }
        if let Some(t) = &self.cells_volume_elevation {
            same(CELLS_VOLUME_ELEVATION_INFO, t.len(), cells)?;
            t.validate()?;
        }
        for (n, v) in [
            (FACES_MINIMUM_ELEVATION, &self.faces_minimum_elevation),
            (
                FACES_LOW_ELEVATION_CENTROID,
                &self.faces_low_elevation_centroid,
            ),
        ] {
            if let Some(v) = v {
                same(n, v.len(), faces)?;
            }
        }
        if let Some(v) = &self.faces_cell_indexes {
            same(FACES_CELL_INDEXES, v.len(), faces)?;
        }
        if let Some(v) = &self.faces_normal_unit_vector_and_length {
            same(FACES_NORMAL_UNIT_VECTOR_AND_LENGTH, v.len(), faces)?;
        }
        if let Some(v) = &self.facepoints_elevation {
            same(FACEPOINTS_ELEVATION, v.len(), fps)?;
        }
        if let Some(t) = &self.faces_perimeter {
            same(FACES_PERIMETER_INFO, t.len(), faces)?;
            t.validate()?;
        }
        if let Some(t) = &self.faces_profile {
            same(FACES_PROFILE_INFO, t.len(), faces)?;
            t.validate()?;
        }
        if let Some(t) = &self.faces_area_elevation {
            same(FACES_AREA_ELEVATION_INFO, t.len(), faces)?;
            t.validate()?;
        }
        if let Some((i, fp)) = self
            .faces_facepoint_indexes
            .iter()
            .enumerate()
            .find(|(_, p)| p.iter().any(|&x| x < 0 || x as usize >= fps))
        {
            return Err(Error::invalid(
                path(FACES_FACEPOINT_INDEXES),
                format!("face {i} references face point {fp:?} of {fps}"),
            ));
        }
        if let Some((i, v)) = self
            .cells_face_and_orientation
            .values
            .iter()
            .enumerate()
            .find(|(_, v)| v[0] < 0 || v[0] as usize >= faces || v[1].abs() != 1)
        {
            return Err(Error::invalid(
                path(CELLS_FACE_ORIENTATION_VALUES),
                format!("row {i} = {v:?} (faces: {faces})"),
            ));
        }
        Ok(())
    }

    /// Dataset metadata by stored name.
    pub fn dataset(&self, name: &str) -> Option<&DatasetMeta> {
        self.datasets.iter().find(|d| d.name == name)
    }
}

/// Which of an area's large native result tables [`GeometryHdf::read_area_parts`] loads.
///
/// The mesh topology, perimeter, face/cell scalars and attributes are always read. The three
/// packed tables below are the bulk of a large geometry HDF (2.2 of 2.6 GB raw on a
/// 1.5M-cell model) and are needed only to compare with native results or to reuse a stored
/// stage output. A table not requested is `None` in the [`Area2D`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AreaParts {
    /// `Faces Profile Info/Values` (Stage 1 output).
    pub face_profiles: bool,
    /// `Faces Area Elevation Info/Values` (Stage 3 output).
    pub face_tables: bool,
    /// `Cells Volume Elevation Info/Values` (Stage 4 output).
    pub cell_tables: bool,
}

impl AreaParts {
    /// Everything ([`GeometryHdf::read_area`]).
    pub const ALL: Self = Self {
        face_profiles: true,
        face_tables: true,
        cell_tables: true,
    };
    /// None of the packed result tables.
    pub const TOPOLOGY: Self = Self {
        face_profiles: false,
        face_tables: false,
        cell_tables: false,
    };
}

/// Datasets at least this large (raw bytes) are decompressed with chunk-level parallelism on
/// the current Rayon pool, unless `RAS_PREPROCESS_HDF_PARALLEL=0`.
pub const PARALLEL_READ_BYTES: u64 = 16 << 20;

fn parallel_reads_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| {
        std::env::var("RAS_PREPROCESS_HDF_PARALLEL").map_or(true, |v| v.trim() != "0")
    })
}

/// Read a whole dataset into `dst`: serially for small datasets, otherwise with chunk-level
/// parallel decompression (hdf5-reader `read_array_parallel`) and one copy.
fn read_into_fast<T: Element>(
    ds: &Dataset,
    dst: &mut [T],
) -> std::result::Result<(), hdf5_reader::error::Error> {
    let bytes = dst.len() as u64 * std::mem::size_of::<T>() as u64;
    if bytes < PARALLEL_READ_BYTES || !parallel_reads_enabled() || rayon::current_num_threads() < 2
    {
        return ds.read_into(dst);
    }
    let a = ds.read_array_parallel::<T>()?;
    match a.as_slice_memory_order() {
        Some(v) if v.len() == dst.len() => {
            dst.copy_from_slice(v);
            Ok(())
        }
        _ => ds.read_into(dst),
    }
}

/// An open geometry HDF.
pub struct GeometryHdf {
    path: PathBuf,
    file: Hdf5File,
    allow_text_fallback: bool,
}

impl GeometryHdf {
    /// Open read-only (memory-mapped by `hdf5-reader`).
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let file = Hdf5File::open(&path).map_err(|e| Error::hdf5(path.display().to_string(), e))?;
        Ok(Self {
            path,
            file,
            allow_text_fallback: true,
        })
    }

    /// Read a fresh in-memory geometry, resolving authored references against its destination.
    pub fn from_bytes(path: impl AsRef<Path>, bytes: &[u8]) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let file = Hdf5File::from_bytes(bytes)
            .map_err(|error| Error::hdf5(path.display().to_string(), error))?;
        Ok(Self {
            path,
            file,
            allow_text_fallback: false,
        })
    }

    pub(crate) fn allow_text_fallback(&self) -> bool {
        self.allow_text_fallback
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn file(&self) -> &Hdf5File {
        &self.file
    }

    pub fn root_attributes(&self) -> Result<RootAttributes> {
        let root = self.file.root_group().map_err(|e| Error::hdf5("/", e))?;
        let raw = decode_attributes(&root.attributes().map_err(|e| Error::hdf5("/", e))?);
        let s = |k: &str| raw.get(k).and_then(AttrValue::as_str).map(str::to_string);
        Ok(RootAttributes {
            file_type: s("File Type"),
            file_version: s("File Version"),
            units_system: s("Units System"),
            projection: s("Projection"),
            ras_commander_corrections: s("ras-commander Corrections"),
            ras_commander_producer: s(crate::one_d_writeback::BUILD_HDF_PRODUCER_ATTR),
        })
    }

    /// Records of `Geometry/2D Flow Areas/Attributes` (empty when the table is absent).
    pub fn flow_area_records(&self) -> Result<Vec<FlowAreaRecord>> {
        let ds = match self.file.dataset(FLOW_AREAS_TABLE) {
            Ok(ds) => ds,
            Err(_) => return Ok(Vec::new()),
        };
        let raw = ds
            .read_raw_bytes()
            .map_err(|e| Error::hdf5(FLOW_AREAS_TABLE, e))?;
        let records = decode_compound_records(&raw, ds.dtype()).ok_or_else(|| Error::Dtype {
            path: FLOW_AREAS_TABLE.into(),
            expected: "compound".into(),
            found: dtype_name(ds.dtype()),
        })?;
        Ok(records.into_iter().map(FlowAreaRecord::from_raw).collect())
    }

    /// Names of the 2D flow area groups, in stored order.
    pub fn area_names(&self) -> Result<Vec<String>> {
        let group = self
            .file
            .group(FLOW_AREAS_GROUP)
            .map_err(|_| Error::Missing(FLOW_AREAS_GROUP.into()))?;
        let (groups, _) = group
            .member_names()
            .map_err(|e| Error::hdf5(FLOW_AREAS_GROUP, e))?;
        Ok(groups)
    }

    /// Read one 2D flow area. `None` reads the only area and refuses when there are several.
    pub fn read_area(&self, name: Option<&str>) -> Result<Area2D> {
        self.read_area_parts(name, AreaParts::ALL)
    }

    /// [`GeometryHdf::read_area`], loading only the requested packed result tables.
    pub fn read_area_parts(&self, name: Option<&str>, parts: AreaParts) -> Result<Area2D> {
        let available = self.area_names()?;
        let name = match name {
            Some(n) => available
                .iter()
                .find(|a| a.as_str() == n)
                .cloned()
                .ok_or_else(|| Error::UnknownArea {
                    name: n.into(),
                    available: available.clone(),
                })?,
            None if available.len() == 1 => available[0].clone(),
            None => {
                return Err(Error::UnknownArea {
                    name: "<unspecified: several areas>".into(),
                    available,
                });
            }
        };
        let group_path = format!("{FLOW_AREAS_GROUP}/{name}");
        let group = self
            .file
            .group(&group_path)
            .map_err(|e| Error::hdf5(&group_path, e))?;
        let reader = AreaReader::new(&group, &group_path)?;
        let attributes = AreaAttributes::from_raw(decode_attributes(
            &group
                .attributes()
                .map_err(|e| Error::hdf5(&group_path, e))?,
        ));
        let record = self
            .flow_area_records()?
            .into_iter()
            .find(|r| r.name.trim_end() == name);

        use names::*;
        let cells_face_and_orientation = reader
            .packed::<i32, 2>(CELLS_FACE_ORIENTATION_INFO, CELLS_FACE_ORIENTATION_VALUES)?
            .ok_or_else(|| Error::Missing(format!("{group_path}/{CELLS_FACE_ORIENTATION_INFO}")))?;
        let other_mannings_n = reader
            .datasets
            .iter()
            .filter(|m| {
                m.name.contains("Mann")
                    && m.name != CELLS_CENTER_MANNINGS_N
                    && m.shape.len() == 1
                    && m.dtype.ends_with("f4")
            })
            .map(|m| Ok((m.name.clone(), reader.require_vec::<f32>(&m.name)?)))
            .collect::<Result<Vec<_>>>()?;

        let area = Area2D {
            root: self.root_attributes()?,
            cells_center_coordinate: reader.require_rows(CELLS_CENTER_COORDINATE)?,
            cells_face_and_orientation,
            cells_facepoint_indexes: reader.matrix::<i32>(CELLS_FACEPOINT_INDEXES)?,
            cells_center_mannings_n: reader.vec(CELLS_CENTER_MANNINGS_N)?,
            faces_facepoint_indexes: reader.require_rows(FACES_FACEPOINT_INDEXES)?,
            faces_cell_indexes: reader.rows(FACES_CELL_INDEXES)?,
            faces_normal_unit_vector_and_length: reader
                .rows(FACES_NORMAL_UNIT_VECTOR_AND_LENGTH)?,
            facepoints_coordinate: reader.require_rows(FACEPOINTS_COORDINATE)?,
            facepoints_elevation: reader.vec(FACEPOINTS_ELEVATION)?,
            faces_perimeter: reader.packed(FACES_PERIMETER_INFO, FACES_PERIMETER_VALUES)?,
            faces_profile: if parts.face_profiles {
                reader.packed(FACES_PROFILE_INFO, FACES_PROFILE_VALUES)?
            } else {
                None
            },
            faces_area_elevation: if parts.face_tables {
                reader.packed(FACES_AREA_ELEVATION_INFO, FACES_AREA_ELEVATION_VALUES)?
            } else {
                None
            },
            faces_minimum_elevation: reader.vec(FACES_MINIMUM_ELEVATION)?,
            faces_low_elevation_centroid: reader.vec(FACES_LOW_ELEVATION_CENTROID)?,
            cells_volume_elevation: if parts.cell_tables {
                reader.packed(CELLS_VOLUME_ELEVATION_INFO, CELLS_VOLUME_ELEVATION_VALUES)?
            } else {
                None
            },
            cells_surface_area: reader.vec(CELLS_SURFACE_AREA)?,
            cells_minimum_elevation: reader.vec(CELLS_MINIMUM_ELEVATION)?,
            other_mannings_n,
            datasets: reader.datasets,
            name,
            group_path,
            attributes,
            record,
        };
        area.validate()?;
        Ok(area)
    }
}

/// Reads datasets of one area group with exact dtype and shape checks.
struct AreaReader<'g> {
    group: &'g Group,
    base: String,
    present: BTreeSet<String>,
    datasets: Vec<DatasetMeta>,
}

impl<'g> AreaReader<'g> {
    fn new(group: &'g Group, base: &str) -> Result<Self> {
        let (_, names) = group.member_names().map_err(|e| Error::hdf5(base, e))?;
        let mut datasets = Vec::with_capacity(names.len());
        for n in &names {
            let ds = group
                .dataset(n)
                .map_err(|e| Error::hdf5(format!("{base}/{n}"), e))?;
            datasets.push(DatasetMeta::of(&ds, n));
        }
        Ok(Self {
            group,
            base: base.to_string(),
            present: names.into_iter().collect(),
            datasets,
        })
    }

    fn path(&self, name: &str) -> String {
        format!("{}/{name}", self.base)
    }

    fn meta(&self, name: &str) -> Option<&DatasetMeta> {
        self.datasets.iter().find(|d| d.name == name)
    }

    fn open<T: Element>(&self, name: &str) -> Result<Option<Dataset>> {
        if !self.present.contains(name) {
            return Ok(None);
        }
        let ds = self
            .group
            .dataset(name)
            .map_err(|e| Error::hdf5(self.path(name), e))?;
        if !T::matches(ds.dtype()) {
            return Err(Error::Dtype {
                path: self.path(name),
                expected: T::DTYPE.into(),
                found: dtype_name(ds.dtype()),
            });
        }
        Ok(Some(ds))
    }

    /// A `[rows, N]` dataset.
    fn rows<T: Element, const N: usize>(&self, name: &str) -> Result<Option<Vec<[T; N]>>> {
        let Some(ds) = self.open::<T>(name)? else {
            return Ok(None);
        };
        let shape = ds.shape();
        // HEC-RAS writes empty tables as (0, 0) (for example Terrain Stitch TIN Points).
        if shape.len() != 2 || (shape[1] as usize != N && !(shape[0] == 0)) {
            return Err(Error::Shape {
                path: self.path(name),
                expected: format!("[rows, {N}]"),
                found: shape.to_vec(),
            });
        }
        let mut out = vec![[T::default(); N]; shape[0] as usize];
        read_into_fast(&ds, out.as_flattened_mut()).map_err(|e| Error::hdf5(self.path(name), e))?;
        Ok(Some(out))
    }

    fn require_rows<T: Element, const N: usize>(&self, name: &str) -> Result<Vec<[T; N]>> {
        self.rows(name)?
            .ok_or_else(|| Error::Missing(self.path(name)))
    }

    /// A one-dimensional dataset.
    fn vec<T: Element>(&self, name: &str) -> Result<Option<Vec<T>>> {
        let Some(ds) = self.open::<T>(name)? else {
            return Ok(None);
        };
        let shape = ds.shape();
        if shape.len() != 1 {
            return Err(Error::Shape {
                path: self.path(name),
                expected: "[rows]".into(),
                found: shape.to_vec(),
            });
        }
        let mut out = vec![T::default(); shape[0] as usize];
        read_into_fast(&ds, &mut out).map_err(|e| Error::hdf5(self.path(name), e))?;
        Ok(Some(out))
    }

    fn require_vec<T: Element>(&self, name: &str) -> Result<Vec<T>> {
        self.vec(name)?
            .ok_or_else(|| Error::Missing(self.path(name)))
    }

    /// A two-dimensional dataset of any width.
    fn matrix<T: Element>(&self, name: &str) -> Result<Option<Matrix<T>>> {
        let Some(ds) = self.open::<T>(name)? else {
            return Ok(None);
        };
        let shape = ds.shape();
        if shape.len() != 2 {
            return Err(Error::Shape {
                path: self.path(name),
                expected: "[rows, cols]".into(),
                found: shape.to_vec(),
            });
        }
        let (rows, cols) = (shape[0] as usize, shape[1] as usize);
        let mut data = vec![T::default(); rows * cols];
        read_into_fast(&ds, &mut data).map_err(|e| Error::hdf5(self.path(name), e))?;
        Ok(Some(Matrix { rows, cols, data }))
    }

    /// An `Info`/`Values` pair. Either both are present or the table is refused.
    fn packed<T: Element, const N: usize>(
        &self,
        info: &str,
        values: &str,
    ) -> Result<Option<PackedTable<T, N>>> {
        let info_rows = self.rows::<i32, 2>(info)?;
        let value_rows = self.rows::<T, N>(values)?;
        match (info_rows, value_rows) {
            (None, None) => Ok(None),
            (Some(info_rows), Some(value_rows)) => {
                let meta = self.meta(values);
                Ok(Some(PackedTable {
                    info_path: self.path(info),
                    values_path: self.path(values),
                    info: info_rows,
                    values: value_rows,
                    value_columns: meta.map(|m| m.texts("Column")).unwrap_or_default(),
                    value_units: meta.map(|m| m.texts("Units")).unwrap_or_default(),
                }))
            }
            (Some(_), None) => Err(Error::Missing(self.path(values))),
            (None, Some(_)) => Err(Error::Missing(self.path(info))),
        }
    }
}
