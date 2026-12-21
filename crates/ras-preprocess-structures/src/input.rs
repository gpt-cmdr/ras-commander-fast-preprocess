//! Authored structure records and the 2D mesh topology the connectivity tables are built.
//!
//! Everything here is an input that Ras.exe (structure attributes, centerlines, profiles) or the
//! mesh generator (topology) wrote before geometry completion. Nothing is read from the products
//! this crate computes.

use std::collections::BTreeMap;

use anyhow::{Context, Result, bail, ensure};
use hdf5_reader::{H5Type, Hdf5File};
use ras_commander_fast_preprocess_hdf::attrs::{AttrValue, decode_compound_records};

pub type Point = [f64; 2];
pub type Record = BTreeMap<String, AttrValue>;

pub const STRUCTURES: &str = "Geometry/Structures";
pub const FLOW_AREAS: &str = "Geometry/2D Flow Areas";

/// Read a two-column (or N-column) numeric dataset as rows.
pub fn rows<T: H5Type + Copy, const N: usize>(file: &Hdf5File, path: &str) -> Result<Vec<[T; N]>> {
    let ds = file.dataset(path).with_context(|| path.to_owned())?;
    let shape = ds.shape();
    if shape.first() == Some(&0) {
        return Ok(Vec::new());
    }
    ensure!(
        shape.len() == 2 && shape[1] == N as u64,
        "{path} must have {N} columns, found shape {shape:?}"
    );
    let flat = ds.read_array::<T>()?;
    let data = flat.as_slice().context("HDF rows must be contiguous")?;
    Ok(data.as_chunks::<N>().0.to_vec())
}

/// Read a one-dimensional numeric dataset.
pub fn vector<T: H5Type + Copy>(file: &Hdf5File, path: &str) -> Result<Vec<T>> {
    let ds = file.dataset(path).with_context(|| path.to_owned())?;
    ensure!(ds.shape().len() == 1, "{path} must be one-dimensional");
    let flat = ds.read_array::<T>()?;
    Ok(flat
        .as_slice()
        .context("HDF rows must be contiguous")?
        .to_vec())
}

pub fn records(file: &Hdf5File, path: &str) -> Result<Vec<Record>> {
    let ds = file.dataset(path).with_context(|| path.to_owned())?;
    decode_compound_records(&ds.read_raw_bytes()?, ds.dtype())
        .with_context(|| format!("{path} must be a compound dataset"))
}

pub fn text(record: &Record, key: &str) -> String {
    record
        .get(key)
        .and_then(AttrValue::as_str)
        .map(|s| s.trim_end().to_string())
        .unwrap_or_default()
}

fn number(record: &Record, key: &str) -> Result<f32> {
    record
        .get(key)
        .and_then(AttrValue::as_f32)
        .with_context(|| format!("missing structure field {key:?}"))
}

fn integer(record: &Record, key: &str) -> Result<i64> {
    record
        .get(key)
        .and_then(AttrValue::as_i64)
        .with_context(|| format!("missing field {key:?}"))
}

/// One side of a connection: its type (`2D`, `SA`, `XS`) and the storage or 2D area name.
#[derive(Debug, Clone)]
pub struct Side {
    pub kind: String,
    pub area: String,
}

impl Side {
    pub fn is_2d(&self) -> bool {
        self.kind == "2D"
    }
}

/// An index/count pair into `Profile Data`, from `Table Info`.
#[derive(Debug, Clone, Copy, Default)]
pub struct Span {
    pub index: usize,
    pub count: usize,
}

#[derive(Debug, Clone)]
pub struct Structure {
    /// Zero-based row of `Geometry/Structures/Attributes` (the `Structure ID`).
    pub id: usize,
    pub kind: String,
    pub mode: String,
    pub name: String,
    pub us: Side,
    pub ds: Side,
    pub weir_width: f32,
    pub upstream_distance: f32,
    pub weir_skew: f32,
    pub use_override_hw: bool,
    pub use_override_tw: bool,
    /// Centerline parts (each a polyline of float64 XY points).
    pub centerline: Vec<Vec<Point>>,
    pub profiles: BTreeMap<String, Span>,
}

impl Structure {
    pub fn profile<'a>(&self, input: &'a Input, name: &str) -> &'a [[f32; 2]] {
        let span = self.profiles.get(name).copied().unwrap_or_default();
        input
            .profile_data
            .get(span.index..span.index + span.count)
            .unwrap_or(&[])
    }

    pub fn profile_count(&self, name: &str) -> usize {
        self.profiles.get(name).map_or(0, |s| s.count)
    }

    /// A connection whose both sides are one 2D flow area in either bridge-opening mode
    /// (1D rating-curve family `"Bridge Opening"` or direct 2D `"Bridge Opening (2D)"`).
    pub fn is_2d_bridge(&self) -> bool {
        self.kind == "Connection"
            && matches!(self.mode.as_str(), "Bridge Opening" | "Bridge Opening (2D)")
            && self.us.is_2d()
            && self.ds.is_2d()
            && self.us.area == self.ds.area
    }

    /// A 2D bridge using the 1D four-section rating-curve family (`"Bridge Opening"`).
    pub fn is_rated_2d_bridge(&self) -> bool {
        self.is_2d_bridge() && self.mode == "Bridge Opening"
    }

    /// A direct finite-volume 2D bridge opening (`"Bridge Opening (2D)"`).
    pub fn is_direct_2d_bridge(&self) -> bool {
        self.is_2d_bridge() && self.mode == "Bridge Opening (2D)"
    }

    /// The single centerline polyline, when the centerline has exactly one part.
    pub fn line(&self) -> Option<&[Point]> {
        match self.centerline.as_slice() {
            [line] => Some(line),
            _ => None,
        }
    }
}

/// The mesh topology of one 2D flow area.
#[derive(Debug)]
pub struct Mesh {
    pub name: String,
    /// Zero-based row of `Geometry/2D Flow Areas/Attributes` (the `Mesh ID`).
    pub id: usize,
    /// Number of real (non-ghost) cells.
    pub real_cells: usize,
    pub facepoints: Vec<Point>,
    pub facepoint_is_perimeter: Vec<i32>,
    pub facepoint_faces_info: Vec<[i32; 2]>,
    pub facepoint_faces: Vec<[i32; 2]>,
    pub face_facepoints: Vec<[i32; 2]>,
    pub face_cells: Vec<[i32; 2]>,
    pub face_perimeter_info: Vec<[i32; 2]>,
    pub face_perimeter: Vec<Point>,
    pub cell_centers: Vec<Point>,
    pub cell_faces_info: Vec<[i32; 2]>,
    pub cell_faces: Vec<[i32; 2]>,
}

impl Mesh {
    fn read(file: &Hdf5File, name: &str, id: usize, real_cells: usize) -> Result<Self> {
        let g = format!("{FLOW_AREAS}/{name}");
        let p = |n: &str| format!("{g}/{n}");
        let mesh = Self {
            name: name.to_string(),
            id,
            real_cells,
            facepoints: rows(file, &p("FacePoints Coordinate"))?,
            facepoint_is_perimeter: vector(file, &p("FacePoints Is Perimeter"))?,
            facepoint_faces_info: rows(file, &p("FacePoints Face and Orientation Info"))?,
            facepoint_faces: rows(file, &p("FacePoints Face and Orientation Values"))?,
            face_facepoints: rows(file, &p("Faces FacePoint Indexes"))?,
            face_cells: rows(file, &p("Faces Cell Indexes"))?,
            face_perimeter_info: rows(file, &p("Faces Perimeter Info"))?,
            face_perimeter: rows(file, &p("Faces Perimeter Values"))?,
            cell_centers: rows(file, &p("Cells Center Coordinate"))?,
            cell_faces_info: rows(file, &p("Cells Face and Orientation Info"))?,
            cell_faces: rows(file, &p("Cells Face and Orientation Values"))?,
        };
        ensure!(
            mesh.facepoint_faces_info.len() == mesh.facepoints.len()
                && mesh.facepoint_is_perimeter.len() == mesh.facepoints.len()
                && mesh.face_cells.len() == mesh.face_facepoints.len()
                && mesh.face_perimeter_info.len() == mesh.face_facepoints.len()
                && mesh.cell_faces_info.len() == mesh.cell_centers.len()
                && real_cells <= mesh.cell_centers.len(),
            "2D flow area {name:?} has inconsistent topology table lengths"
        );
        Ok(mesh)
    }

    pub fn faces_of_facepoint(&self, fp: usize) -> &[[i32; 2]] {
        let [start, count] = self.facepoint_faces_info[fp];
        &self.facepoint_faces[start as usize..(start + count) as usize]
    }

    pub fn faces_of_cell(&self, cell: usize) -> &[[i32; 2]] {
        let [start, count] = self.cell_faces_info[cell];
        &self.cell_faces[start as usize..(start + count) as usize]
    }

    /// The face polyline: face point A, the stored perimeter points, face point B.
    pub fn face_polyline(&self, face: usize) -> Vec<Point> {
        let [a, b] = self.face_facepoints[face];
        let [start, count] = self.face_perimeter_info[face];
        let mut out = Vec::with_capacity(count as usize + 2);
        out.push(self.facepoints[a as usize]);
        out.extend_from_slice(&self.face_perimeter[start as usize..(start + count) as usize]);
        out.push(self.facepoints[b as usize]);
        out
    }

    /// The cell ring: each face polyline in the cell's stored face order, reversed where the
    /// orientation is negative, without the closing point of each face.
    pub fn cell_ring(&self, cell: usize) -> Vec<Point> {
        let mut ring = Vec::new();
        for &[face, orientation] in self.faces_of_cell(cell) {
            let mut line = self.face_polyline(face as usize);
            if orientation < 0 {
                line.reverse();
            }
            line.pop();
            ring.extend(line);
        }
        ring
    }
}

#[derive(Debug)]
pub struct Input {
    pub structures: Vec<Structure>,
    pub profile_data: Vec<[f32; 2]>,
    pub meshes: Vec<Mesh>,
    /// Whether the geometry has 1D river reaches (decides the placeholder 1D network).
    pub has_river_reaches: bool,
    pub storage_areas: Vec<String>,
}

const PROFILE_NAMES: [&str; 9] = [
    "Centerline Profile",
    "US XS Profile",
    "US BR Profile",
    "US BR Weir Profile",
    "US BR Lid Profile",
    "DS XS Profile",
    "DS BR Profile",
    "DS BR Weir Profile",
    "DS BR Lid Profile",
];

/// Read a start/count span without overflowing the stored integer type.
pub(crate) fn indexed_slice<T>(rows: &[T], start: i32, count: i32) -> Option<&[T]> {
    rows.get(usize::try_from(start).ok()?..)?
        .get(..usize::try_from(count).ok()?)
}

/// Read polylines stored as `<base> Info` / `Parts` / `Points`.
pub fn polylines(file: &Hdf5File, base: &str) -> Result<Vec<Vec<Vec<Point>>>> {
    let info: Vec<[i32; 4]> = rows(file, &format!("{base} Info"))?;
    let parts: Vec<[i32; 2]> = rows(file, &format!("{base} Parts"))?;
    let points: Vec<Point> = rows(file, &format!("{base} Points"))?;
    info.iter()
        .map(|&[start, count, part_start, part_count]| {
            let feature = indexed_slice(&points, start, count)
                .with_context(|| format!("{base}: point range out of bounds"))?;
            indexed_slice(&parts, part_start, part_count)
                .with_context(|| format!("{base}: part range out of bounds"))?
                .iter()
                .map(|&[ps, pc]| {
                    Ok(indexed_slice(feature, ps, pc)
                        .with_context(|| format!("{base}: part points out of bounds"))?
                        .to_vec())
                })
                .collect()
        })
        .collect()
}

impl Input {
    /// Read the structure inputs; `None` when the geometry has no structures table.
    pub fn read(file: &Hdf5File) -> Result<Option<Self>> {
        let attrs_path = format!("{STRUCTURES}/Attributes");
        if file.dataset(&attrs_path).is_err() {
            return Ok(None);
        }
        let attrs = records(file, &attrs_path)?;
        let table = records(file, &format!("{STRUCTURES}/Table Info"))?;
        ensure!(
            table.len() == attrs.len(),
            "Table Info and Attributes differ in length"
        );
        let (_, members) = file.group(STRUCTURES)?.member_names()?;
        let undrawn_free_outflow = attrs
            .iter()
            .all(|row| text(row, "Type") == "Lateral" && text(row, "DS Type") == "--")
            && !members.iter().any(|name| name.starts_with("Centerline "));
        let lines = if undrawn_free_outflow {
            vec![Vec::new(); attrs.len()]
        } else {
            polylines(file, &format!("{STRUCTURES}/Centerline"))?
        };
        ensure!(
            lines.len() == attrs.len(),
            "Centerline Info and Attributes differ in length"
        );
        let profile_data = rows(file, &format!("{STRUCTURES}/Profile Data"))?;
        let mut structures = Vec::with_capacity(attrs.len());
        for (id, ((record, table), centerline)) in attrs.iter().zip(&table).zip(lines).enumerate() {
            let mut profiles = BTreeMap::new();
            for name in PROFILE_NAMES {
                let index = integer(table, &format!("{name} (Index)"))?;
                let count = integer(table, &format!("{name} (Count)"))?;
                ensure!(
                    index >= 0 && count >= 0,
                    "negative {name} span for structure {id}"
                );
                let span = Span {
                    index: index as usize,
                    count: count as usize,
                };
                ensure!(
                    span.index + span.count <= profile_data.len(),
                    "{name} of structure {id} lies outside Profile Data"
                );
                profiles.insert(name.to_string(), span);
            }
            let flag = |k: &str| record.get(k).and_then(AttrValue::as_bool).unwrap_or(false);
            structures.push(Structure {
                id,
                kind: text(record, "Type"),
                mode: text(record, "Mode"),
                name: text(record, "Connection"),
                us: Side {
                    kind: text(record, "US Type"),
                    area: text(record, "US SA/2D"),
                },
                ds: Side {
                    kind: text(record, "DS Type"),
                    area: text(record, "DS SA/2D"),
                },
                weir_width: number(record, "Weir Width")?,
                upstream_distance: number(record, "Upstream Distance")?,
                weir_skew: number(record, "Weir Skew")?,
                use_override_hw: flag("Use Override HW Connectivity"),
                use_override_tw: flag("Use Override TW Connectivity"),
                centerline,
                profiles,
            });
        }
        let mut meshes = Vec::new();
        let areas_path = format!("{FLOW_AREAS}/Attributes");
        if file.dataset(&areas_path).is_ok() {
            for (id, record) in records(file, &areas_path)?.iter().enumerate() {
                let name = text(record, "Name");
                let cells = integer(record, "Cell Count")?;
                if cells < 0 {
                    bail!("2D flow area {name:?} has a negative Cell Count");
                }
                meshes.push(Mesh::read(file, &name, id, cells as usize)?);
            }
        }
        let has_river_reaches = file
            .dataset("Geometry/River Centerlines/Attributes")
            .is_ok_and(|ds| ds.shape().first().copied().unwrap_or(0) > 0);
        let storage_areas = match file.dataset("Geometry/Storage Areas/Attributes") {
            Ok(_) => records(file, "Geometry/Storage Areas/Attributes")?
                .iter()
                .map(|r| text(r, "Name"))
                .collect(),
            Err(_) => Vec::new(),
        };
        Ok(Some(Self {
            structures,
            profile_data,
            meshes,
            has_river_reaches,
            storage_areas,
        }))
    }

    pub fn mesh(&self, name: &str) -> Option<&Mesh> {
        self.meshes.iter().find(|m| m.name == name)
    }
}
