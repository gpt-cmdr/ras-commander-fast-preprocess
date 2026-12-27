//! The terrain HDF's `/Modifications` layers read into the native per-type rules, Stage 4
//! application per sub-grid pixel and the Stage 1 obstruction of face profiles.
//!
//! Sources of the rules:
//! -,.
//! - `ras-commander-fast-map`'s implemented rules (ribbon TIN, ground-line systems, control
//!   points, perimeter TIN), ported in [`super::fm`] and [`super::tin`];
//! - native HEC-RAS 7.0.1 outputs on controlled cases.

use std::path::Path;
use std::sync::Arc;

use hdf5_reader::Hdf5File;
use ras_commander_fast_preprocess_core::dotnet::math_pow;
use ras_commander_fast_preprocess_core::face_profile::SortAlgorithm;
use ras_commander_fast_preprocess_core::polygon_raster::RasterGrid;
use ras_commander_fast_preprocess_core::profile::Point;
use ras_commander_fast_preprocess_hdf::attrs::{AttrValue, decode_attributes};
use ras_commander_fast_preprocess_hdf::landcover::{CompoundTable, read_compound};

use super::affine::{
    PierCap, PierShape, RectangleShape, TreeShape, TriangleShape, extent_contains_point,
    extents_overlap, overlaps_polyline,
};
use super::buffer::buffer_polygon;
use super::contain::Rings;
use super::ellipse::{EllipseCrossingRule, EllipseShape};
use super::fm::{self, ControlPoint, ElevationType, GroundLine, GroundLineSubtype, LengthUnits};
use super::gdip::GdiMatrix;
use super::order::PolygonIndex;
use super::splice::{FaceProfile, replace_for_release};
use super::tin;
use super::tincut::TinCut;
use crate::terrain::TerrainError;

pub const NODATA: f32 = -9999.0;

fn parse_et(s: &str) -> Option<ElevationType> {
    match s.trim() {
        "SetValue" => Some(ElevationType::SetValue),
        "SetIfHigher" => Some(ElevationType::SetIfHigher),
        "SetIfLower" => Some(ElevationType::SetIfLower),
        "Add" => Some(ElevationType::Add),
        _ => None,
    }
}

/// Merge one modification elevation against an existing terrain value (binary32), returning
/// `(new_value, used_mod_value)`.
#[inline]
pub fn combine_with_flag(base: f32, m: f32, et: ElevationType) -> (f32, bool) {
    if base == NODATA {
        return (m, true);
    }
    if m == NODATA {
        return (base, false);
    }
    match et {
        ElevationType::SetValue => (m, true),
        ElevationType::Add => (base + m, true),
        ElevationType::SetIfHigher => {
            if m > base {
                (m, true)
            } else {
                (base, false)
            }
        }
        ElevationType::SetIfLower => {
            if m < base {
                (m, true)
            } else {
                (base, false)
            }
        }
    }
}

/// the native routine (binary32).
#[inline]
pub fn combine(base: f32, m: f32, et: ElevationType) -> f32 {
    combine_with_flag(base, m, et).0
}

/// A polygon feature: its TIN (constant polygons too), the buffered Stage 1 footprint.
#[derive(Debug, Clone)]
pub struct PolygonFeature {
    pub index: usize,
    pub et: ElevationType,
    pub bbox: [f64; 4],
    pub tin: TinCut,
    pub footprint: Rings,
}

/// A ground line (or system) feature: its ribbon TIN and Stage 1 footprint.
#[derive(Debug, Clone)]
pub struct GroundLineFeature {
    pub index: usize,
    pub et: ElevationType,
    /// The Stage 4 combine window: the centreline extent grown by the full Max Reach.
    pub window: [f64; 4],
    pub tin: TinCut,
    pub footprint: Option<Rings>,
    /// Only legacy channels cut into the terrain use the 6.6 envelope rules.
    pub legacy_channel: bool,
    /// Generated endpoint profiles stay undensified for 6.6 faces only.
    pub face_tin: Option<TinCut>,
}

#[derive(Debug, Clone)]
pub struct EllipseFeature {
    pub index: usize,
    pub et: ElevationType,
    pub value: f32,
    pub shape: EllipseShape,
}

#[derive(Debug, Clone)]
pub struct RectangleFeature {
    pub index: usize,
    pub et: ElevationType,
    pub value: f32,
    pub shape: RectangleShape,
}

#[derive(Debug, Clone)]
pub struct TriangleFeature {
    pub index: usize,
    pub et: ElevationType,
    pub value: f32,
    pub shape: TriangleShape,
}

#[derive(Debug, Clone)]
pub struct PierFeature {
    pub index: usize,
    pub et: ElevationType,
    pub value: f32,
    pub shape: PierShape,
}

#[derive(Debug, Clone)]
pub struct TreeFeature {
    pub index: usize,
    pub et: ElevationType,
    pub value: f32,
    pub shape: TreeShape,
}

/// Per-layer precomputed Stage 1 schedule over one 2D area's faces.
#[derive(Debug, Clone)]
pub enum Stage1LayerPlan {
    None,
    /// Indexed polygon layer: global feature order from the union of per-face spatial-index queries.
    PolygonOrder(Vec<usize>),
    /// Tree layer: per tree feature, sorted indices of faces that hit that tree (used to mirror
    /// native's repeated root-wad profile obstruction across all faces).
    TreeHits(Vec<Vec<usize>>),
}

/// A polygon layer: its built features in ID order and, from 48 features, its spatial index,
/// which sets the order native visits them in (see [`super::order`]).
#[derive(Debug, Clone)]
pub struct PolygonLayer {
    pub features: Vec<PolygonFeature>,
    pub index: Option<PolygonIndex>,
}

#[derive(Debug, Clone)]
pub enum LayerKind {
    Polygons(PolygonLayer),
    GroundLines(Vec<GroundLineFeature>),
    Ellipses(Vec<EllipseFeature>),
    Rectangles(Vec<RectangleFeature>),
    Triangles(Vec<TriangleFeature>),
    Piers(Vec<PierFeature>),
    Trees(Vec<TreeFeature>),
}

#[derive(Debug, Clone)]
pub struct ModLayer {
    pub name: String,
    pub priority: Option<i64>,
    pub kind: LayerKind,
}

/// The modification layers in application order (descending Priority; Priority 0 last).
#[derive(Debug, Clone, Default)]
pub struct Modifications {
    pub layers: Vec<ModLayer>,
    /// Features skipped as native skips them (no TIN, NaN value), for the report.
    pub skipped: usize,
    /// Ground-line layers whose Stage 1 face profiles HEC-RAS 7.0.1 got wrong and 7.0.2 fixed
    /// ([`GroundLineSystemFix`]), in application order. Empty when the fix changes nothing.
    pub ground_line_system_fixes: Vec<GroundLineSystemFix>,
    /// How Stage 1 crosses faces with rotated non-circular ellipses (defect W-1); set from
    /// [`crate::terrain::TerrainOptions::ellipse_crossings`] when the terrain opens.
    pub ellipse_crossings: EllipseCrossingRule,
}

/// What [`Modifications::obstruct_face`] did to one face.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct FaceObstruction {
    /// Whether any modification changed the face.
    pub hit: bool,
    /// Layers (indices into [`Modifications::layers`]) where a correction changed this face's
    /// contained intervals from native's (today only [`EllipseCrossingRule::Corrected`]).
    pub corrected_layers: Vec<usize>,
}

/// A ground-line layer on which HEC-RAS 7.0.2's fix "Line Terrain Modifications Not Applying
/// Profile In Multiple Systems" changes the Stage 1 face profiles.
///
/// HEC-RAS 7.0.1 obstructed the face profiles with the layer's features in ID order only up to
/// and including the first system of two or more members (`System Name`); the later features
/// were drawn into the cell rasters (Stage 4) but left the face profiles on the unmodified
/// terrain (workstreams L, U, V; `docs/native-defects.md` V-1). HEC-RAS 7.0.2 obstructs with
/// every feature, and so does this engine, always: there is no 7.0.1 mode. A layer is listed
/// when at least one built feature lies after that cutoff, so that 7.0.1 would have skipped it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GroundLineSystemFix {
    /// The modification layer's name.
    pub layer: String,
    /// The features (or systems, by their last member's ID) that 7.0.1 would have left out of
    /// the face profiles.
    pub features_7_0_1_skipped: usize,
}

/// What the builder needs from the unmodified terrain.
pub trait TerrainSampler {
    /// the native routine: -9999 where there is no data.
    fn point_elevation(&self, x: f64, y: f64) -> f32;
    /// the native routine. Its thinning, like the
    /// perimeter-profile filter, evaluates the Douglas-Peucker cross product in binary32 in 7.0.1
    /// preprocessing: binary64 (which fast-map's RAS Mapper exports need) breaks 8 of the 41
    /// controlled and transplanted cases, binary64 in either filter alone breaks all 5 tested.
    fn polyline_profile(&self, pts: &[[f64; 2]], filter_tol: f32) -> Vec<Point>;
}

/// A layer as stored, before the terrain-dependent build.
#[derive(Debug, Clone)]
enum RawKind {
    Polygons {
        features: Vec<(fm::Polygon, bool)>,
        cps: Vec<ControlPoint>,
    },
    GroundLines {
        subtype: GroundLineSubtype,
        features: Vec<GroundLine>,
        cps: Vec<ControlPoint>,
    },
    CachedEncroachment(PolygonFeature),
    LegacyLevee(GroundLineFeature),
    Ellipses(Vec<EllipseFeature>),
    Rectangles(Vec<RectangleFeature>),
    Triangles(Vec<TriangleFeature>),
    Piers(Vec<PierFeature>),
    Trees(Vec<TreeFeature>),
}

#[derive(Debug, Clone)]
struct RawLayer {
    name: String,
    priority: Option<i64>,
    kind: RawKind,
}

/// The stored layers of a terrain, read once; [`RawModifications::build`] turns them into the
/// evaluable [`Modifications`] given the unmodified terrain.
#[derive(Debug, Clone)]
pub struct RawModifications {
    layers: Vec<RawLayer>,
    units: LengthUnits,
}

#[derive(serde::Deserialize)]
struct PreparedLevee1 {
    release: String,
    layer: String,
    terrain_sha256: String,
    points: Vec<[f64; 3]>,
    triangles: Vec<[i32; 3]>,
}

fn checked_prepared_tin(points: Vec<[f64; 3]>, triangles: Vec<[i32; 3]>) -> Result<TinCut, String> {
    // Fast-Map validates the native topology before drawing any triangles.
    if !points
        .iter()
        .all(|&[x, y, z]| x.is_finite() && y.is_finite() && (z as f32).is_finite())
    {
        return Err("invalid prepared terrain TIN vertex".into());
    }
    for &indices in &triangles {
        let [Some(a), Some(b), Some(c)] =
            indices.map(|i| usize::try_from(i).ok().and_then(|i| points.get(i)))
        else {
            return Err("prepared terrain TIN triangle index out of bounds".into());
        };
        let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        if !area.is_finite() || area <= 0.0 {
            return Err("prepared terrain TIN triangle must have positive finite area".into());
        }
    }

    TinCut::new(tin::CleanTin {
        points,
        triangles,
        crossings: 0,
    })
    .ok_or_else(|| "empty prepared terrain TIN".into())
}

fn h5(label: &str) -> impl Fn(hdf5_reader::error::Error) -> TerrainError + '_ {
    move |e| TerrainError::Hdf5(label.to_string(), e.to_string())
}

fn read_f64_rows(file: &Hdf5File, path: &str) -> Result<(Vec<f64>, usize), String> {
    let ds = file.dataset(path).map_err(|e| format!("{path}: {e}"))?;
    let cols = ds.shape().get(1).copied().unwrap_or(1) as usize;
    let v: Vec<f64> = ds
        .read_array::<f64>()
        .map_err(|e| format!("{path}: {e}"))?
        .iter()
        .copied()
        .collect();
    Ok((v, cols.max(1)))
}

/// Read a 2D `f64` or `f32` dataset as `f64` rows (accepting both binary64 and binary32).
fn read_float_rows(file: &Hdf5File, path: &str) -> Result<(Vec<f64>, usize), String> {
    let ds = file.dataset(path).map_err(|e| format!("{path}: {e}"))?;
    let cols = ds.shape().get(1).copied().unwrap_or(1) as usize;
    let v: Vec<f64> = match ds.read_array::<f64>() {
        Ok(arr) => arr.iter().copied().collect(),
        Err(_) => ds
            .read_array::<f32>()
            .map_err(|e| format!("{path}: {e}"))?
            .iter()
            .map(|&x| x as f64)
            .collect(),
    };
    Ok((v, cols.max(1)))
}

fn read_f64_2(file: &Hdf5File, path: &str) -> Result<Vec<[f64; 2]>, String> {
    let (v, cols) = read_f64_rows(file, path)?;
    Ok(v.chunks_exact(cols).map(|c| [c[0], c[1]]).collect())
}

fn read_i32_n(file: &Hdf5File, path: &str, n: usize) -> Result<Vec<Vec<i32>>, String> {
    let ds = file.dataset(path).map_err(|e| format!("{path}: {e}"))?;
    let v: Vec<i32> = ds
        .read_array::<i32>()
        .map_err(|e| format!("{path}: {e}"))?
        .iter()
        .copied()
        .collect();
    Ok(v.chunks_exact(n).map(|c| c.to_vec()).collect())
}

fn read_control_points(file: &Hdf5File, base: &str) -> Result<Vec<ControlPoint>, String> {
    let p = format!("{base}/Control Points/Points");
    let Ok(ds) = file.dataset(&p) else {
        return Ok(Vec::new());
    };
    if ds.shape().first().copied().unwrap_or(0) == 0 {
        return Ok(Vec::new());
    }
    let (v, cols) = read_f64_rows(file, &p)?;
    let attrs = read_compound(file, &format!("{base}/Control Points/Attributes"))
        .map_err(|e| e.to_string())?;
    let n = v.len() / cols;
    let mut out = Vec::with_capacity(n);
    for k in 0..n {
        let elevation = match &attrs {
            Some(a) if a.rows.len() == n => a.f32(k, "Elevation") as f64,
            _ if cols >= 3 => v[k * cols + 2],
            _ => f64::NAN,
        };
        out.push(ControlPoint {
            x: v[k * cols],
            y: v[k * cols + 1],
            elevation,
        });
    }
    Ok(out)
}

/// The project length units from the terrain HDF (`Units` attribute on `/Terrain` or the root);
/// feet when absent.
fn terrain_units(file: &Hdf5File) -> LengthUnits {
    for path in ["Terrain", ""] {
        let attrs = if path.is_empty() {
            file.root_group().ok().and_then(|g| g.attributes().ok())
        } else {
            file.group(path).ok().and_then(|g| g.attributes().ok())
        };
        if let Some(a) = attrs {
            let a = decode_attributes(&a);
            for key in ["Units", "Units System", "Horizontal Units"] {
                if let Some(s) = a.get(key).and_then(AttrValue::as_str) {
                    let s = s.to_ascii_lowercase();
                    if s.contains("meter") || s.contains("metre") || s.contains("si ") || s == "si"
                    {
                        return LengthUnits::Meters;
                    }
                    return LengthUnits::Feet;
                }
            }
        }
    }
    LengthUnits::Feet
}

/// A layer the reader refuses, with the reason.
#[derive(Debug, Clone)]
pub struct Refusal {
    pub layer: String,
    pub form: String,
}

impl RawModifications {
    /// Read every layer. `Ok(None)`: no modifications. `Err(Unsupported)`: a layer has a form
    /// that is not established; every such layer is listed.
    pub fn read(
        file: &Hdf5File,
        label: &str,
        units: Option<LengthUnits>,
    ) -> Result<Option<Self>, TerrainError> {
        Self::read_from_terrain(file, label, units, None)
    }

    pub(crate) fn read_from_terrain(
        file: &Hdf5File,
        label: &str,
        units: Option<LengthUnits>,
        terrain_path: Option<&Path>,
    ) -> Result<Option<Self>, TerrainError> {
        let Ok(group) = file.group("Modifications") else {
            return Ok(None);
        };
        let (groups, datasets) = group.member_names().map_err(h5(label))?;
        if groups.is_empty() && datasets.is_empty() {
            return Ok(None);
        }
        let mut refused: Vec<Refusal> = datasets
            .iter()
            .map(|d| Refusal {
                layer: d.clone(),
                form: "a dataset, not a layer group".into(),
            })
            .collect();
        let mut layers = Vec::new();
        let units = units.unwrap_or_else(|| terrain_units(file));
        for name in &groups {
            let phase3_path = terrain_path.filter(|_| groups.len() == 1 && datasets.is_empty());
            match Self::read_layer(file, name, phase3_path, units) {
                Ok(Some(l)) => layers.push(l),
                Ok(None) => {}
                Err(r) => refused.push(r),
            }
        }
        if !refused.is_empty() {
            refused.sort_by(|a, b| a.layer.cmp(&b.layer));
            let list: Vec<String> = refused
                .iter()
                .map(|r| format!("{} ({})", r.layer, r.form))
                .collect();
            return Err(TerrainError::UnsupportedModification(format!(
                "{label}: /Modifications holds {} layer(s); the terrain is refused because these layers \
                 have unsupported or unavailable native HEC-RAS inputs: {}",
                groups.len() + datasets.len(),
                list.join("; ")
            )));
        }
        // Group enumeration order, stable-sorted by ascending Priority (missing = int.MaxValue),
        // applied in reverse.
        layers.sort_by_key(|l| l.priority.unwrap_or(i32::MAX as i64));
        layers.reverse();
        Ok(Some(Self { layers, units }))
    }

    fn read_layer(
        file: &Hdf5File,
        name: &str,
        phase3_path: Option<&Path>,
        units: LengthUnits,
    ) -> Result<Option<RawLayer>, Refusal> {
        let refuse = |form: String| Refusal {
            layer: name.to_string(),
            form,
        };
        let base = format!("Modifications/{name}");
        let g = file
            .group(&base)
            .map_err(|e| refuse(format!("unreadable group: {e}")))?;
        let attrs = decode_attributes(
            &g.attributes()
                .map_err(|e| refuse(format!("unreadable attributes: {e}")))?,
        );
        let ty = attrs
            .get("Type")
            .and_then(AttrValue::as_str)
            .unwrap_or("")
            .to_string();
        let sub = attrs
            .get("Subtype")
            .and_then(AttrValue::as_str)
            .unwrap_or("")
            .to_string();
        let priority = attrs.get("Priority").and_then(AttrValue::as_i64);
        let form = || format!("Type={ty:?} Subtype={sub:?}");
        let kind =
            match ty.as_str() {
                "Polygon" => Self::read_polygons(file, &base)
                    .map_err(|why| refuse(format!("{}: {why}", form())))?,
                "Circle" => Self::read_ellipses(file, &base)
                    .map_err(|why| refuse(format!("{}: {why}", form())))?,
                "Rectangle" => Self::read_rectangles(file, &base)
                    .map_err(|why| refuse(format!("{}: {why}", form())))?,
                "Triangle" => Self::read_triangles(file, &base)
                    .map_err(|why| refuse(format!("{}: {why}", form())))?,
                "Pier" => Self::read_piers(file, &base)
                    .map_err(|why| refuse(format!("{}: {why}", form())))?,
                "Tree" => Self::read_trees(file, &base)
                    .map_err(|why| refuse(format!("{}: {why}", form())))?,
                "Levee" => {
                    let st = match sub.as_str() {
                        "Levee" => GroundLineSubtype::Levee,
                        "Channel" => GroundLineSubtype::Channel,
                        _ => {
                            return Err(refuse(format!(
                                "{}: ground-line subtype not supported",
                                form()
                            )));
                        }
                    };
                    Self::read_ground_lines(file, &base, st)
                        .map_err(|why| refuse(format!("{}: {why}", form())))?
                }
                "Encroachment Polygon" => {
                    let path = phase3_path.ok_or_else(|| {
                        refuse(format!(
                            "{}: requires a terrain path and a single modification layer",
                            form()
                        ))
                    })?;
                    let references = ["BaseResultsSourceFilename", "ResultsSourceFilename"]
                        .map(|key| attrs.get(key).and_then(AttrValue::as_str));
                    Self::read_cached_encroachment(file, &base, path, references)
                        .map_err(|why| refuse(format!("{}: {why}", form())))?
                }
                "Levee1" if sub == "Levee" => {
                    let path = phase3_path.ok_or_else(|| {
                        refuse(format!(
                            "{}: requires a terrain path and a single modification layer",
                            form()
                        ))
                    })?;
                    Self::read_levee1(file, &base, path, name, units)
                        .map_err(|why| refuse(format!("{}: {why}", form())))?
                }
                _ => return Err(refuse(format!("{}: form not supported", form()))),
            };
        Ok(Some(RawLayer {
            name: name.to_string(),
            priority,
            kind,
        }))
    }

    fn read_ellipses(file: &Hdf5File, base: &str) -> Result<RawKind, String> {
        let attrs = read_compound(file, &format!("{base}/Attributes"))
            .map_err(|e| e.to_string())?
            .ok_or("no Attributes")?;
        let (v, cols) = read_f64_rows(file, &format!("{base}/Circles"))?;
        if cols < 4 {
            return Err(format!("Circles has {cols} columns"));
        }
        let rows: Vec<&[f64]> = v.chunks_exact(cols).collect();
        if rows.len() != attrs.rows.len() {
            return Err(format!(
                "{} circles, {} attribute rows",
                rows.len(),
                attrs.rows.len()
            ));
        }
        let mut feats = Vec::new();
        for (k, c) in rows.iter().enumerate() {
            let et_s = attrs.text(k, "Elevation Type");
            let et =
                parse_et(&et_s).ok_or_else(|| format!("circle {k}: elevation type {et_s:?}"))?;
            let value = attrs.f32(k, "Elevation Value");
            let angle = if cols >= 5 { c[4] } else { 0.0 };
            // Native skips an invalid ellipse or a NaN Elevation Value.
            if value.is_nan()
                || !(c[2] > 0.0 && c[3] > 0.0)
                || !c[..4].iter().all(|x| x.is_finite())
            {
                continue;
            }
            feats.push(EllipseFeature {
                index: k,
                et,
                value,
                shape: EllipseShape {
                    center: [c[0], c[1]],
                    rx: c[2],
                    ry: c[3],
                    angle,
                },
            });
        }
        Ok(RawKind::Ellipses(feats))
    }

    fn read_rectangles(file: &Hdf5File, base: &str) -> Result<RawKind, String> {
        let attrs = read_compound(file, &format!("{base}/Attributes"))
            .map_err(|e| e.to_string())?
            .ok_or("no Attributes")?;
        let dpath = format!("{base}/Rectangles");
        if file.dataset(&dpath).is_err() && attrs.rows.is_empty() {
            return Ok(RawKind::Rectangles(Vec::new()));
        }
        let (v, cols) = read_float_rows(file, &dpath)?;
        if cols != 5 {
            return Err(format!("Rectangles has {cols} columns (expected 5)"));
        }
        let rows: Vec<&[f64]> = v.chunks_exact(cols).collect();
        if rows.len() != attrs.rows.len() {
            return Err(format!(
                "{} rectangles, {} attribute rows",
                rows.len(),
                attrs.rows.len()
            ));
        }
        let mut feats = Vec::new();
        for (k, c) in rows.iter().enumerate() {
            let et_s = attrs.text(k, "Elevation Type");
            let et =
                parse_et(&et_s).ok_or_else(|| format!("rectangle {k}: elevation type {et_s:?}"))?;
            let value = attrs.f32(k, "Elevation Value");
            let shape = RectangleShape::new([c[0], c[1]], c[2], c[3], c[4]);
            if value.is_nan() || !shape.is_valid() {
                continue;
            }
            feats.push(RectangleFeature {
                index: k,
                et,
                value,
                shape,
            });
        }
        Ok(RawKind::Rectangles(feats))
    }

    fn read_triangles(file: &Hdf5File, base: &str) -> Result<RawKind, String> {
        let attrs = read_compound(file, &format!("{base}/Attributes"))
            .map_err(|e| e.to_string())?
            .ok_or("no Attributes")?;
        let dpath = format!("{base}/Triangles");
        if file.dataset(&dpath).is_err() && attrs.rows.is_empty() {
            return Ok(RawKind::Triangles(Vec::new()));
        }
        let (v, cols) = read_float_rows(file, &dpath)?;
        if cols != 9 {
            return Err(format!("Triangles has {cols} columns (expected 9)"));
        }
        let rows: Vec<&[f64]> = v.chunks_exact(cols).collect();
        if rows.len() != attrs.rows.len() {
            return Err(format!(
                "{} triangles, {} attribute rows",
                rows.len(),
                attrs.rows.len()
            ));
        }
        let mut feats = Vec::new();
        for (k, c) in rows.iter().enumerate() {
            let et_s = attrs.text(k, "Elevation Type");
            let et =
                parse_et(&et_s).ok_or_else(|| format!("triangle {k}: elevation type {et_s:?}"))?;
            let value = attrs.f32(k, "Elevation Value");
            let shape = TriangleShape::from_points(
                [c[0], c[1]],
                [c[2], c[3]],
                [c[4], c[5]],
                [c[6], c[7]],
                c[8],
            );
            if value.is_nan() || !shape.is_valid() {
                continue;
            }
            feats.push(TriangleFeature {
                index: k,
                et,
                value,
                shape,
            });
        }
        Ok(RawKind::Triangles(feats))
    }

    fn read_piers(file: &Hdf5File, base: &str) -> Result<RawKind, String> {
        let attrs = read_compound(file, &format!("{base}/Attributes"))
            .map_err(|e| e.to_string())?
            .ok_or("no Attributes")?;
        let dpath = format!("{base}/Piers");
        if file.dataset(&dpath).is_err() && attrs.rows.is_empty() {
            return Ok(RawKind::Piers(Vec::new()));
        }
        let (v, cols) = read_float_rows(file, &dpath)?;
        if cols != 15 {
            return Err(format!("Piers has {cols} columns (expected 15)"));
        }
        let rows: Vec<&[f64]> = v.chunks_exact(cols).collect();
        if rows.len() != attrs.rows.len() {
            return Err(format!(
                "{} piers, {} attribute rows",
                rows.len(),
                attrs.rows.len()
            ));
        }
        let mut feats = Vec::new();
        for (k, c) in rows.iter().enumerate() {
            let et_s = attrs.text(k, "Elevation Type");
            let et = parse_et(&et_s).ok_or_else(|| format!("pier {k}: elevation type {et_s:?}"))?;
            let value = attrs.f32(k, "Elevation Value");
            // Pier geometry fallback: pick center & width from body if non-zero,
            // else top cap if non-zero, else (overwriting if both set) bottom cap.
            let (mut center, mut width) = ([0.0, 0.0], 0.0);
            if c[0] != 0.0 && c[1] != 0.0 {
                center = [c[0], c[1]];
                width = c[2];
            } else {
                if c[4] != 0.0 && c[5] != 0.0 {
                    center = [c[4], c[5]];
                    width = c[6] * 2.0;
                }
                if c[9] != 0.0 && c[10] != 0.0 {
                    center = [c[9], c[10]];
                    width = c[11] * 2.0;
                }
            }
            let top_type = c[8].round() as i32;
            let bot_type = c[13].round() as i32;
            let shape =
                PierShape::from_params(center, c[14], width, c[3], c[7], top_type, c[12], bot_type)
                    .map_err(|e| format!("pier {k}: {e}"))?;
            if value.is_nan() || !shape.is_valid() {
                continue;
            }
            feats.push(PierFeature {
                index: k,
                et,
                value,
                shape,
            });
        }
        Ok(RawKind::Piers(feats))
    }

    fn read_cached_encroachment(
        file: &Hdf5File,
        base: &str,
        terrain_path: &Path,
        references: [Option<&str>; 2],
    ) -> Result<RawKind, String> {
        use ras_commander_fast_preprocess_hdf::resolve_reference;
        use std::io::ErrorKind;

        let folder = terrain_path.parent().unwrap_or(Path::new("."));
        for (key, reference) in ["BaseResultsSourceFilename", "ResultsSourceFilename"]
            .into_iter()
            .zip(references)
        {
            let reference = reference
                .map(str::trim)
                .filter(|path| !path.is_empty())
                .ok_or_else(|| format!("{key}: missing native results reference"))?;
            let source = resolve_reference(folder, reference).map_err(|error| error.to_string())?;
            match source.metadata() {
                Err(error) if error.kind() == ErrorKind::NotFound => {}
                _ => return Err(format!("{key}: native results are present or inaccessible")),
            }
        }

        let dataset = |kind: &str, width: u64| {
            let field = format!("{base}/{kind}");
            let dataset = file.dataset(&field).map_err(|e| format!("{field}: {e}"))?;
            if dataset.shape().len() != 2 || dataset.shape()[1] != width {
                return Err(format!("{field}: expected {width} columns"));
            }
            Ok(dataset)
        };
        let polygon_info = dataset("Polygon Info", 4)?;
        let polygon_parts = dataset("Polygon Parts", 2)?;
        let polygon_points = dataset("Polygon Points", 2)?;
        let polygon_point_count =
            i32::try_from(polygon_points.shape()[0]).map_err(|e| e.to_string())?;
        if polygon_info.shape()[0] != 1
            || polygon_parts.shape()[0] != 1
            || polygon_point_count < 4
            || !polygon_info
                .read_array::<i32>()
                .map_err(|e| e.to_string())?
                .iter()
                .copied()
                .eq([0, polygon_point_count, 0, 1])
            || !polygon_parts
                .read_array::<i32>()
                .map_err(|e| e.to_string())?
                .iter()
                .copied()
                .eq([0, polygon_point_count])
        {
            return Err("expected a single cached polygon ring with complete point ranges".into());
        }

        let RawKind::Polygons { mut features, cps } = Self::read_polygons(file, base)? else {
            unreachable!("polygon reader returns polygon data")
        };
        if features.len() != 1 || !cps.is_empty() {
            return Err("expected one cached polygon without control points".into());
        }
        let (feature, _) = features.pop().expect("one cached polygon");
        if feature.elevation_type != ElevationType::SetIfHigher {
            return Err("cached encroachment polygon requires SetIfHigher".into());
        }
        let [ring] = feature.rings.as_slice() else {
            return Err("expected a single polygon ring".into());
        };
        if ring.len() < 4
            || ring.first() != ring.last()
            || !ring.iter().flatten().all(|v| v.is_finite())
        {
            return Err("expected a finite closed polygon ring".into());
        }

        let info = dataset("TIN Info", 4)?;
        let points = dataset("TIN Points", 3)?;
        let triangles = dataset("TIN Triangles", 3)?;
        if info.shape()[0] != 1 || points.shape()[0] < 3 || triangles.shape()[0] == 0 {
            return Err("expected one nonempty cached TIN".into());
        }
        let point_count = i32::try_from(points.shape()[0]).map_err(|e| e.to_string())?;
        let triangle_count = i32::try_from(triangles.shape()[0]).map_err(|e| e.to_string())?;
        let info = info.read_array::<i32>().map_err(|e| e.to_string())?;
        if !info.iter().copied().eq([0, point_count, 0, triangle_count]) {
            return Err("cached TIN ranges do not match the stored arrays".into());
        }
        let points = points.read_array::<f64>().map_err(|e| e.to_string())?;
        let points: Vec<_> = points
            .iter()
            .copied()
            .collect::<Vec<_>>()
            .as_chunks::<3>()
            .0
            .to_vec();
        let triangles = triangles.read_array::<i32>().map_err(|e| e.to_string())?;
        let triangles = triangles
            .iter()
            .copied()
            .collect::<Vec<_>>()
            .as_chunks::<3>()
            .0
            .to_vec();

        let tin = checked_prepared_tin(points, triangles)?;
        let bbox = bbox_of(feature.rings.iter().flatten());
        let footprint = Rings::new(buffer_polygon(&feature.rings, 1.0));
        if footprint.rings.is_empty() {
            return Err("invalid cached encroachment polygon footprint".into());
        }
        Ok(RawKind::CachedEncroachment(PolygonFeature {
            index: 0,
            et: ElevationType::SetIfHigher,
            bbox,
            footprint,
            tin,
        }))
    }

    fn read_levee1(
        file: &Hdf5File,
        base: &str,
        terrain_path: &Path,
        name: &str,
        units: LengthUnits,
    ) -> Result<RawKind, String> {
        let attrs = read_compound(file, &format!("{base}/Attributes"))
            .map_err(|error| error.to_string())?
            .ok_or("missing Attributes")?;
        if attrs.rows.len() != 1 || attrs.text(0, "Elevation Type") != "SetIfHigher" {
            return Err("expected one Levee1 feature with SetIfHigher".into());
        }
        let info = read_i32_n(file, &format!("{base}/Polyline Info"), 4)?;
        let parts = read_i32_n(file, &format!("{base}/Polyline Parts"), 2)?;
        let points = read_f64_2(file, &format!("{base}/Polyline Points"))?;
        let n = i32::try_from(points.len()).map_err(|error| error.to_string())?;
        if info.len() != 1
            || info[0].as_slice() != [0, n, 0, 1]
            || parts.len() != 1
            || parts[0].as_slice() != [0, n]
            || n < 2
            || !points.iter().flatten().all(|value| value.is_finite())
        {
            return Err("expected a finite, single-part Levee1 centerline".into());
        }

        let sections = read_compound(file, &format!("{base}/Control Cross Sections/Attributes"))
            .map_err(|error| error.to_string())?
            .ok_or("missing control cross sections")?;
        let templates = read_compound(
            file,
            &format!("{base}/Control Cross Sections/Trapezoidal Data"),
        )
        .map_err(|error| error.to_string())?
        .ok_or("missing trapezoidal control sections")?;
        if sections.rows.is_empty() || sections.rows.len() != templates.rows.len() {
            return Err("expected a trapezoidal template for every control section".into());
        }
        let mut reach = 0.0f32;
        for (i, section) in sections.rows.iter().enumerate() {
            let width = templates.f32(i, "MaxReach");
            if section.get("Mod FID").and_then(AttrValue::as_i64) != Some(0)
                || !matches!(
                    sections.text(i, "Cross Section Type").as_str(),
                    "Trapezoida" | "Trapezoidal"
                )
                || !width.is_finite()
                || width <= 0.0
            {
                return Err(format!("unsupported Levee1 control section {i}"));
            }
            reach = reach.max(width);
        }
        let ring = fm::ground_line_footprint(&points, f64::from(reach))
            .ok_or("invalid Levee1 ground-line footprint")?;
        let footprint = Rings::new(vec![ring]);

        let mut sidecar = terrain_path.as_os_str().to_os_string();
        sidecar.push(".levee1.json");
        let sidecar = Path::new(&sidecar);
        let tin = match std::fs::read(sidecar) {
            Ok(bytes) => {
                let prepared: PreparedLevee1 = serde_json::from_slice(&bytes)
                    .map_err(|error| format!("invalid prepared Levee1 TIN: {error}"))?;
                if prepared.release != "7.0.2" || prepared.layer != name {
                    return Err(
                        "prepared Levee1 TIN must identify this layer and release 7.0.2".into(),
                    );
                }
                let actual_hash =
                    ras_commander_fast_preprocess_hdf::digest::file_sha256(terrain_path)
                        .map_err(|error| format!("cannot hash source terrain HDF: {error}"))?;
                if !prepared.terrain_sha256.eq_ignore_ascii_case(&actual_hash) {
                    return Err("prepared Levee1 TIN source terrain SHA-256 differs".into());
                }
                checked_prepared_tin(prepared.points, prepared.triangles)?
            }
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
                Self::build_levee1(file, base, &points, &sections, &templates, units)?
            }
            Err(error) => return Err(format!("cannot read prepared Levee1 TIN: {error}")),
        };
        Ok(RawKind::LegacyLevee(GroundLineFeature {
            index: 0,
            et: ElevationType::SetIfHigher,
            window: footprint.bbox,
            tin,
            footprint: Some(footprint),
            legacy_channel: false,
            face_tin: None,
        }))
    }

    fn build_levee1(
        file: &Hdf5File,
        base: &str,
        points: &[[f64; 2]],
        sections: &CompoundTable,
        templates: &CompoundTable,
        units: LengthUnits,
    ) -> Result<TinCut, String> {
        if units != LengthUnits::Feet || !read_control_points(file, base)?.is_empty() {
            return Err(
                "authored Levee1 construction requires feet and no elevation control points".into(),
            );
        }
        let total = fm::centerline_length(points);
        if !total.is_finite() || points.windows(2).any(|pair| pair[0] == pair[1]) {
            return Err("invalid Levee1 centerline stations".into());
        }
        let info = read_i32_n(file, &format!("{base}/Profile Info"), 2)?;
        let (values, cols) = read_float_rows(file, &format!("{base}/Profile Values"))?;
        let profile: Vec<(f32, f32)> = values
            .as_chunks::<2>()
            .0
            .iter()
            .map(|&[station, elevation]| (station as f32, elevation as f32))
            .collect();
        if cols != 2
            || info.len() != 1
            || info[0].as_slice() != [0, i32::try_from(profile.len()).map_err(|e| e.to_string())?]
            || !profile.first().is_some_and(|p| p.0 == 0.0)
            || !profile
                .last()
                .is_some_and(|p| (f64::from(p.0) - total).abs() <= 0.01)
            || profile
                .iter()
                .any(|&(s, z)| !s.is_finite() || !z.is_finite() || z == fm::NODATA)
            || profile.windows(2).any(|p| p[0].0 >= p[1].0)
        {
            return Err(
                "authored Levee1 construction requires a complete, finite centerline profile"
                    .into(),
            );
        }
        let xs = format!("{base}/Control Cross Sections");
        let info = read_i32_n(file, &format!("{xs}/Polyline Info"), 4)?;
        let parts = read_i32_n(file, &format!("{xs}/Polyline Parts"), 2)?;
        let lines = read_f64_2(file, &format!("{xs}/Polyline Points"))?;
        let profile_info = read_i32_n(file, &format!("{xs}/Profile Info"), 2)?;
        if info.len() != sections.rows.len()
            || parts.len() != info.len()
            || lines.len() != 2 * info.len()
            || profile_info.len() != info.len()
            || profile_info.iter().any(|row| row.as_slice() != [0, 0])
        {
            return Err("expected one two-point line per trapezoidal control section".into());
        }

        let mut cross_sections = Vec::with_capacity(info.len());
        let mut section_lines = Vec::with_capacity(info.len());
        let mut previous = 0.0;
        for (i, line) in lines.as_chunks::<2>().0.iter().enumerate() {
            let index = i32::try_from(i).map_err(|e| e.to_string())?;
            let section = fm::ControlXs {
                station: sections.f32(i, "Station"),
                elevation: sections.f32(i, "Elevation"),
                width: templates.f32(i, "Width"),
                left_slope: templates.f32(i, "LeftSideSlope"),
                right_slope: templates.f32(i, "RightSideSlope"),
                reach: templates.f32(i, "MaxReach"),
                transition: templates.f32(i, "TransitionPercent"),
            };
            if info[i].as_slice()
                != [
                    index
                        .checked_mul(2)
                        .ok_or("too many Levee1 control sections")?,
                    2,
                    index,
                    1,
                ]
                || parts[i].as_slice() != [0, 2]
                || !line.iter().flatten().all(|v| v.is_finite())
                || (fm::centerline_length(line) - f64::from(section.reach)).abs() > 0.01
                || !section.station.is_finite()
                || section.station <= previous
                || f64::from(section.station) >= total
                || !section.elevation.is_finite()
                || section.elevation == fm::NODATA
                || !section.width.is_finite()
                || section.width <= 0.0
                || section.width >= section.reach
                || !section.left_slope.is_finite()
                || section.left_slope <= 0.0
                || !section.right_slope.is_finite()
                || section.right_slope <= 0.0
                || !(0.0..=100.0).contains(&section.transition)
            {
                return Err(format!("unsupported authored Levee1 control section {i}"));
            }
            previous = section.station;
            cross_sections.push(section);
            section_lines.push(*line);
        }
        let tin = fm::legacy_levee_tin(points, profile, cross_sections, &section_lines, units)
            .ok_or("could not construct authored Levee1 ribbons")?;
        checked_prepared_tin(tin.points, tin.triangles)
    }

    fn read_trees(file: &Hdf5File, base: &str) -> Result<RawKind, String> {
        let attrs = read_compound(file, &format!("{base}/Attributes"))
            .map_err(|e| e.to_string())?
            .ok_or("no Attributes")?;
        let dpath = format!("{base}/Trees");
        if file.dataset(&dpath).is_err() && attrs.rows.is_empty() {
            return Ok(RawKind::Trees(Vec::new()));
        }
        let (v, cols) = read_float_rows(file, &dpath)?;
        if cols != 8 {
            return Err(format!("Trees has {cols} columns (expected 8)"));
        }
        let rows: Vec<&[f64]> = v.chunks_exact(cols).collect();
        if rows.len() != attrs.rows.len() {
            return Err(format!(
                "{} trees, {} attribute rows",
                rows.len(),
                attrs.rows.len()
            ));
        }
        let mut feats = Vec::new();
        for (k, c) in rows.iter().enumerate() {
            let et_s = attrs.text(k, "Elevation Type");
            let et = parse_et(&et_s).ok_or_else(|| format!("tree {k}: elevation type {et_s:?}"))?;
            let value = attrs.f32(k, "Elevation Value");
            let trunk_type = c[4].round() as i32;
            let shape =
                TreeShape::from_params([c[0], c[1]], c[7], c[2], c[3], trunk_type, c[5], c[6])
                    .map_err(|e| format!("tree {k}: {e}"))?;
            // Keep NaN `value` features here because native raster and profile obstruction
            // overwrite `value = 0.0` for `Add` before testing for NaN.
            feats.push(TreeFeature {
                index: k,
                et,
                value,
                shape,
            });
        }
        Ok(RawKind::Trees(feats))
    }

    fn read_ground_lines(
        file: &Hdf5File,
        base: &str,
        subtype: GroundLineSubtype,
    ) -> Result<RawKind, String> {
        let attrs = read_compound(file, &format!("{base}/Attributes"))
            .map_err(|e| e.to_string())?
            .ok_or("no Attributes")?;
        let info = read_i32_n(file, &format!("{base}/Polyline Info"), 4)?;
        let pts = read_f64_2(file, &format!("{base}/Polyline Points"))?;
        let pinfo = read_i32_n(file, &format!("{base}/Profile Info"), 2).unwrap_or_default();
        let pvals: Vec<[f64; 2]> = match file.dataset(&format!("{base}/Profile Values")) {
            Ok(ds) => {
                let pv: Vec<f32> = ds
                    .read_array::<f32>()
                    .map_err(|e| e.to_string())?
                    .iter()
                    .copied()
                    .collect();
                pv.chunks_exact(2)
                    .map(|c| [c[0] as f64, c[1] as f64])
                    .collect()
            }
            Err(_) => Vec::new(),
        };
        if info.len() != attrs.rows.len() {
            return Err("feature and attribute row counts differ".into());
        }
        let cps = read_control_points(file, base)?;
        let mut feats = Vec::new();
        for (k, row) in info.iter().enumerate() {
            let fname = attrs.text(k, "Name");
            let et_s = attrs.text(k, "Elevation Type");
            let et = parse_et(&et_s)
                .ok_or_else(|| format!("feature {fname:?}: elevation type {et_s:?}"))?;
            let system_name = attrs.text(k, "System Name");
            if row[3] != 1 {
                return Err(format!("feature {fname:?}: {} parts", row[3]));
            }
            let (p0, pn) = (row[0] as usize, row[1] as usize);
            let points: Vec<[f64; 2]> = pts
                .get(p0..p0 + pn)
                .ok_or("point index out of range")?
                .to_vec();
            let profile: Vec<[f64; 2]> = match pinfo.get(k) {
                Some(q) => pvals
                    .get(q[0] as usize..(q[0] + q[1]) as usize)
                    .ok_or("profile index out of range")?
                    .to_vec(),
                None => Vec::new(),
            };
            let top = attrs.f32(k, "Top Width") as f64;
            let reach = attrs.f32(k, "Max Reach") as f64;
            if top.is_nan() && reach.is_finite() {
                return Err(format!(
                    "feature {fname:?}: NaN Top Width with a finite Max Reach"
                ));
            }
            feats.push(GroundLine {
                elevation_type: et,
                top_width: top,
                left_slope: attrs.f32(k, "Left Slope") as f64,
                right_slope: attrs.f32(k, "Right Slope") as f64,
                max_reach: reach,
                points,
                profile,
                system_name,
                transition_percent: attrs.rows[k]
                    .get("Transition Percent")
                    .and_then(AttrValue::as_f32)
                    .map_or(0.0, |v| v as f64),
                elev_pt_tolerance: attrs.rows[k]
                    .get("Elev Pt Tolerance")
                    .and_then(AttrValue::as_f32)
                    .map_or(0.0, |v| v as f64),
            });
        }
        if !cps.is_empty() && feats.iter().any(|f| !f.system_name.trim().is_empty()) {
            return Err("named ground-line systems with control points (not supported)".into());
        }
        Ok(RawKind::GroundLines {
            subtype,
            features: feats,
            cps,
        })
    }

    fn read_polygons(file: &Hdf5File, base: &str) -> Result<RawKind, String> {
        let attrs = read_compound(file, &format!("{base}/Attributes"))
            .map_err(|e| e.to_string())?
            .ok_or("no Attributes")?;
        let info = read_i32_n(file, &format!("{base}/Polygon Info"), 4)?;
        let parts = read_i32_n(file, &format!("{base}/Polygon Parts"), 2)?;
        let ppath = format!("{base}/Polygon Points");
        let pds = file.dataset(&ppath).map_err(|e| format!("{ppath}: {e}"))?;
        let (pv, pcols) = read_f64_rows(file, &ppath)?;
        // Decode point-table columns:
        // 4 cols -> (X, Y, Z, M); 3 cols -> Z if column 2 is named "Z", else M; <3 cols -> XY only.
        let has_z = if pcols == 4 {
            true
        } else if pcols == 3 {
            let pattrs = decode_attributes(&pds.attributes());
            pattrs
                .get("Column")
                .and_then(AttrValue::as_texts)
                .is_some_and(|cols| cols.get(2).is_some_and(|c| c == "Z"))
        } else {
            false
        };
        if info.len() != attrs.rows.len() {
            return Err(format!(
                "{} features, {} attribute rows",
                info.len(),
                attrs.rows.len()
            ));
        }
        let cps = read_control_points(file, base)?;
        // Optional stored perimeter profiles.
        let prof_info = read_i32_n(file, &format!("{base}/Profile Info"), 2).ok();
        let prof_vals: Vec<[f64; 2]> = match file.dataset(&format!("{base}/Profile Values")) {
            Ok(ds) => {
                let v: Vec<f32> = ds
                    .read_array::<f32>()
                    .map_err(|e| e.to_string())?
                    .iter()
                    .copied()
                    .collect();
                v.chunks_exact(2)
                    .map(|c| [c[0] as f64, c[1] as f64])
                    .collect()
            }
            Err(_) => Vec::new(),
        };
        let mut feats = Vec::new();
        for (k, row) in info.iter().enumerate() {
            let et_s = attrs.text(k, "Elevation Type");
            let et = parse_et(&et_s).ok_or_else(|| format!("elevation type {et_s:?}"))?;
            let gen_b = attrs.i64(k, "Generate Boundary Elevations").unwrap_or(0) != 0;
            let shape_z = attrs.i64(k, "Use ShapeFile Z Elevations").unwrap_or(0) != 0;
            let (part0, nparts) = (row[2] as usize, row[3] as usize);
            let mut rings = Vec::new();
            let mut vertex_z = Vec::new();
            for p in parts
                .get(part0..part0 + nparts)
                .ok_or("part index out of range")?
            {
                let (s0, n) = (row[0] as usize + p[0] as usize, p[1] as usize);
                if (s0 + n) * pcols > pv.len() {
                    return Err("point index out of range".into());
                }
                let ring: Vec<[f64; 2]> = (s0..s0 + n)
                    .map(|i| [pv[i * pcols], pv[i * pcols + 1]])
                    .collect();
                if has_z {
                    vertex_z.extend((s0..s0 + n).map(|i| pv[i * pcols + 2]));
                }
                rings.push(ring);
            }
            if shape_z && nparts != 1 {
                return Err(format!(
                    "polygon {k}: multi-part polygon with shape-file Z elevations (native throws IndexOutOfRangeException)"
                ));
            }
            if shape_z && !gen_b && (!has_z || vertex_z.iter().any(|z| !z.is_finite())) {
                return Err(format!(
                    "polygon {k}: shape-file Z elevations requested but finite Z coordinates are absent"
                ));
            }
            let profile: Vec<[f64; 2]> = match &prof_info {
                Some(pi) if k < pi.len() => {
                    let (s, n) = (pi[k][0] as usize, pi[k][1] as usize);
                    prof_vals
                        .get(s..s + n)
                        .map(|v| v.to_vec())
                        .unwrap_or_default()
                }
                _ => Vec::new(),
            };
            let poly = fm::Polygon {
                elevation_type: et,
                elevation: attrs.f32(k, "Elevation Value") as f64,
                rings,
                generate_boundary: gen_b,
                use_shape_z: shape_z,
                profile,
                vertex_z,
                elev_pt_tolerance: attrs.rows[k]
                    .get("Elev Pt Tolerance")
                    .and_then(AttrValue::as_f32)
                    .map_or(0.0, |v| v as f64),
            };
            // Whether the perimeter must be sampled from the terrain (decided at build time).
            feats.push((poly, gen_b));
        }
        Ok(RawKind::Polygons {
            features: feats,
            cps,
        })
    }

    /// Whether any feature needs the unmodified terrain to build (default ground-line profiles,
    /// boundary elevations sampled along a perimeter).
    pub fn needs_terrain(&self) -> bool {
        self.layers.iter().any(|l| match &l.kind {
            RawKind::GroundLines { features, cps, .. } => {
                cps.is_empty() && features.iter().any(|f| f.profile.is_empty())
            }
            RawKind::Polygons { features, .. } => features
                .iter()
                .any(|(f, gen_b)| *gen_b && f.profile.is_empty()),
            RawKind::Ellipses(_)
            | RawKind::Rectangles(_)
            | RawKind::Triangles(_)
            | RawKind::Piers(_)
            | RawKind::CachedEncroachment(_)
            | RawKind::LegacyLevee(_)
            | RawKind::Trees(_) => false,
        })
    }

    /// Build every feature's TIN and footprint.
    pub fn build(
        &self,
        sampler: Option<&dyn TerrainSampler>,
    ) -> Result<Modifications, TerrainError> {
        self.build_for_release(sampler, false)
    }

    pub(crate) fn build_for_release(
        &self,
        sampler: Option<&dyn TerrainSampler>,
        legacy_66: bool,
    ) -> Result<Modifications, TerrainError> {
        let units = self.units;
        let si = units == LengthUnits::Meters;
        let mut out = Modifications::default();
        for l in &self.layers {
            let kind = match &l.kind {
                RawKind::Ellipses(f) => LayerKind::Ellipses(f.clone()),
                RawKind::Rectangles(f) => LayerKind::Rectangles(f.clone()),
                RawKind::Triangles(f) => LayerKind::Triangles(f.clone()),
                RawKind::Piers(f) => LayerKind::Piers(f.clone()),
                RawKind::Trees(f) => LayerKind::Trees(f.clone()),
                RawKind::Polygons { features, cps } => {
                    let mut feats = Vec::new();
                    // Every feature's box goes into the spatial index, skipped ones included.
                    let raw_boxes: Vec<Option<[f64; 4]>> = features
                        .iter()
                        .map(|(f, _)| {
                            (f.rings.iter().any(|r| !r.is_empty()))
                                .then(|| bbox_of(f.rings.iter().flatten()))
                        })
                        .collect();
                    let mut built: Vec<Option<usize>> = vec![None; features.len()];
                    for (k, (f, _)) in features.iter().enumerate() {
                        // Native skips an invalid polygon or one whose `Elevation Value` is NaN
                        // (even when `Use ShapeFile Z` or `Generate Boundary Elevations` is set).
                        let total_pts: usize = f.rings.iter().map(Vec::len).sum();
                        if f.elevation.is_nan() || f.rings.is_empty() || total_pts == 0 {
                            out.skipped += 1;
                            continue;
                        }
                        let mut f = f.clone();
                        let perimeter_cp = f.generate_boundary
                            && !f.use_shape_z
                            && cps.iter().any(|c| {
                                !c.elevation.is_nan()
                                    && !fm::point_in_rings(&f.rings, c.x, c.y)
                                    && f.rings
                                        .iter()
                                        .any(|r| near_ring(r, c.x, c.y, f.elev_pt_tolerance))
                            });
                        if f.generate_boundary && !perimeter_cp && f.profile.is_empty() {
                            if f.rings.len() != 1 {
                                return Err(TerrainError::UnsupportedModification(format!(
                                    "terrain modification layer {:?} polygon {k}: multi-part polygons sampling boundary elevations from the terrain are not supported",
                                    l.name
                                )));
                            }
                            if legacy_66 {
                                return Err(TerrainError::UnsupportedModification(format!(
                                    "terrain modification layer {:?} polygon {k}: boundary elevations sampled from the terrain are not qualified for HEC-RAS 6.6",
                                    l.name
                                )));
                            }
                            // Boundary elevations sampled from the terrain along the perimeter:
                            // the Stage 1 sampler at tolerance 0.01, without modifications.
                            let Some(s) = sampler else {
                                return Err(TerrainError::UnsupportedModification(format!(
                                    "terrain modification layer {:?} polygon {k}: boundary elevations sampled from the terrain need the terrain sampler",
                                    l.name
                                )));
                            };
                            let mut ring = f.rings[0].clone();
                            if ring.first() != ring.last() {
                                ring.push(ring[0]);
                            }
                            let p = s.polyline_profile(&ring, 0.01);
                            f.profile = p.iter().map(|q| [q.x as f64, q.y as f64]).collect();
                            if f.profile.is_empty() {
                                // No terrain under the perimeter: native would have no profile; fall back to the constant.
                                f.generate_boundary = false;
                                f.use_shape_z = false;
                            }
                        }
                        let tin = match fm::polygon_tin(&f, cps, units, &l.name, false) {
                            Ok(Some(t)) => t,
                            Ok(None) => {
                                out.skipped += 1;
                                continue;
                            }
                            Err(fm::MapError::Unsupported(m) | fm::MapError::Invalid(m)) => {
                                return Err(TerrainError::UnsupportedModification(format!(
                                    "terrain modification: {m}"
                                )));
                            }
                        };
                        let Some(tin) = TinCut::new(tin) else {
                            out.skipped += 1;
                            continue;
                        };
                        let bbox = bbox_of(f.rings.iter().flatten());
                        let footprint = Rings::new(buffer_polygon(&f.rings, 1.0));
                        built[k] = Some(feats.len());
                        feats.push(PolygonFeature {
                            index: k,
                            et: f.elevation_type,
                            bbox,
                            tin,
                            footprint,
                        });
                    }
                    let index = PolygonIndex::new(&raw_boxes, &built);
                    LayerKind::Polygons(PolygonLayer {
                        features: feats,
                        index,
                    })
                }
                RawKind::CachedEncroachment(feature) => LayerKind::Polygons(PolygonLayer {
                    features: vec![feature.clone()],
                    index: None,
                }),
                RawKind::LegacyLevee(feature) => LayerKind::GroundLines(vec![feature.clone()]),
                RawKind::GroundLines {
                    subtype,
                    features,
                    cps,
                } => {
                    let (system_of, systems) = fm::ground_line_systems(features);
                    // Stage 1 obstructs the face profiles with every feature, as HEC-RAS 7.0.2
                    // does. Native 7.0.1 stopped after the first system with more than one
                    // member, in ID order (cases l2t, l3t); 7.0.2 fixed that ("Line Terrain
                    // Modifications Not Applying Profile In Multiple Systems", workstream V).
                    // The 7.0.1 cutoff is computed only to tell the user when the fix changes
                    // this layer's result ([`GroundLineSystemFix`]).
                    let cutoff_7_0_1 = systems
                        .iter()
                        .filter(|m| m.len() > 1)
                        .min_by_key(|m| m.iter().min().copied())
                        .and_then(|m| m.iter().max().copied());
                    let mut skipped_7_0_1 = 0usize;
                    let mut feats = Vec::new();
                    for (fi, f) in features.iter().enumerate() {
                        let legacy_channel = legacy_66
                            && *subtype == GroundLineSubtype::Channel
                            && f.elevation_type == ElevationType::SetIfLower;
                        let mut face_tin = None;
                        let (tin, reach, points) = match system_of[fi] {
                            None => {
                                let default = if f.profile.is_empty() && cps.is_empty() {
                                    let Some(s) = sampler else {
                                        return Err(TerrainError::UnsupportedModification(
                                            format!(
                                                "terrain modification layer {:?} feature {fi}: a ground line without a profile needs the terrain sampler",
                                                l.name
                                            ),
                                        ));
                                    };
                                    let (a, b) = (f.points[0], f.points[f.points.len() - 1]);
                                    let len = fm::centerline_length(&f.points);
                                    let prof = vec![
                                        (0.0f32, s.point_elevation(a[0], a[1])),
                                        (len as f32, s.point_elevation(b[0], b[1])),
                                    ];
                                    if std::env::var_os("RAS_PREPROCESS_DEBUG_MODS").is_some() {
                                        eprintln!(
                                            "mods: layer {:?} feature {fi}: default profile {:?} ({:?})",
                                            l.name,
                                            prof,
                                            prof.iter().map(|p| p.1.to_bits()).collect::<Vec<_>>()
                                        );
                                    }
                                    Some(prof)
                                } else {
                                    None
                                };
                                if legacy_channel && default.is_some() {
                                    face_tin = fm::ground_line_tin_for_release(
                                        f,
                                        *subtype,
                                        units,
                                        cps,
                                        default.as_deref(),
                                        true,
                                    )
                                    .and_then(TinCut::new);
                                }
                                (
                                    fm::ground_line_tin(
                                        f,
                                        *subtype,
                                        units,
                                        cps,
                                        default.as_deref(),
                                    ),
                                    f.max_reach as f32,
                                    f.points.clone(),
                                )
                            }
                            Some(sid) if systems[sid].iter().max() == Some(&fi) => {
                                let tin = fm::system_tin(features, &systems[sid], *subtype, units);
                                let reach = systems[sid]
                                    .iter()
                                    .map(|&k| features[k].max_reach as f32)
                                    .fold(f32::NAN, f32::max);
                                let pts: Vec<[f64; 2]> = systems[sid]
                                    .iter()
                                    .flat_map(|&k| features[k].points.iter().copied())
                                    .collect();
                                (tin, reach, pts)
                            }
                            Some(_) => continue,
                        };
                        // Diagnostic: RAS_PREPROCESS_DUMP_GL_TIN="<layer>:<feature>:<out.json>" writes the
                        // feature's ribbon TIN (points x, y, z; triangles) for comparison with native
                        // the native routine (workstream T, S-3).
                        if let (Ok(spec), Some(t)) =
                            (std::env::var("RAS_PREPROCESS_DUMP_GL_TIN"), tin.as_ref())
                        {
                            let mut it = spec.splitn(3, ':');
                            if let (Some(ln), Some(fid), Some(path)) =
                                (it.next(), it.next(), it.next())
                                && ln == l.name
                                && fid.parse::<usize>().ok() == Some(fi)
                            {
                                let pts: Vec<String> = t
                                    .points
                                    .iter()
                                    .map(|p| format!("[{:?},{:?},{:?}]", p[0], p[1], p[2]))
                                    .collect();
                                let tris: Vec<String> = t
                                    .triangles
                                    .iter()
                                    .map(|q| format!("[{},{},{}]", q[0], q[1], q[2]))
                                    .collect();
                                let _ = std::fs::write(
                                    path,
                                    format!(
                                        "{{\"points\":[{}],\"triangles\":[{}]}}",
                                        pts.join(","),
                                        tris.join(",")
                                    ),
                                );
                            }
                        }
                        let Some(tin) = tin.and_then(TinCut::new) else {
                            out.skipped += 1;
                            continue;
                        };
                        let c = bbox_of(points.iter());
                        let r = reach as f64;
                        let window = [c[0] - r, c[1] - r, c[2] + r, c[3] + r];
                        let footprint = fm::ground_line_footprint(&points, r).map(|ring| Rings {
                            param_station: true,
                            ..Rings::new(vec![ring])
                        });
                        let _ = si;
                        if cutoff_7_0_1.is_some_and(|c| fi > c) {
                            skipped_7_0_1 += 1;
                        }
                        feats.push(GroundLineFeature {
                            index: fi,
                            et: f.elevation_type,
                            window,
                            tin,
                            footprint,
                            legacy_channel,
                            face_tin,
                        });
                    }
                    if skipped_7_0_1 > 0 {
                        out.ground_line_system_fixes.push(GroundLineSystemFix {
                            layer: l.name.clone(),
                            features_7_0_1_skipped: skipped_7_0_1,
                        });
                    }
                    LayerKind::GroundLines(feats)
                }
            };
            out.layers.push(ModLayer {
                name: l.name.clone(),
                priority: l.priority,
                kind,
            });
        }
        Ok(out)
    }
}

fn near_ring(ring: &[[f64; 2]], x: f64, y: f64, tol: f64) -> bool {
    let mut r = ring.to_vec();
    if r.first() != r.last() {
        r.push(r[0]);
    }
    r.windows(2).any(|w| {
        let (a, b) = (w[0], w[1]);
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let l2 = dx * dx + dy * dy;
        let t = if l2 > 0.0 {
            (((x - a[0]) * dx + (y - a[1]) * dy) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        ((a[0] + t * dx - x).powi(2) + (a[1] + t * dy - y).powi(2)).sqrt() <= tol as f32 as f64
    })
}

fn bbox_of<'a>(pts: impl Iterator<Item = &'a [f64; 2]>) -> [f64; 4] {
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for p in pts {
        b = [
            b[0].min(p[0]),
            b[1].min(p[1]),
            b[2].max(p[0]),
            b[3].max(p[1]),
        ];
    }
    b
}

/// Pixel rows/cols of `grid` whose cells hold `b` (`[min_x, min_y, max_x, max_y]`), clamped.
fn cell_window(grid: &RasterGrid, b: [f64; 4]) -> Option<(usize, usize, usize, usize)> {
    if b[0] > grid.max_x || b[2] < grid.min_x || b[1] > grid.max_y || b[3] < grid.min_y {
        return None;
    }
    let cs = grid.cell_size;
    let (rows, cols) = (grid.rows as i64, grid.cols as i64);
    let c0 = (((b[0] - grid.min_x) / cs).floor() as i64).clamp(0, cols - 1) as usize;
    let c1 = (((b[2] - grid.min_x) / cs).floor() as i64).clamp(0, cols - 1) as usize;
    let r0 = (((grid.max_y - b[3]) / cs).floor() as i64).clamp(0, rows - 1) as usize;
    let r1 = (((grid.max_y - b[1]) / cs).floor() as i64).clamp(0, rows - 1) as usize;
    Some((r0, r1, c0, c1))
}

thread_local! {
    static SCRATCH: std::cell::RefCell<Vec<f32>> = const { std::cell::RefCell::new(Vec::new()) };
    static IDS: std::cell::RefCell<Vec<u32>> = const { std::cell::RefCell::new(Vec::new()) };
    static ORDER: std::cell::RefCell<(Vec<usize>, Vec<bool>)> = const { std::cell::RefCell::new((Vec::new(), Vec::new())) };
}

impl Modifications {
    /// Whether every modification layer is a polygon layer (the only kind whose point
    /// operators are qualified against native 7.0.2 pipe-node sampling).
    pub fn only_polygon_layers(&self) -> bool {
        self.layers
            .iter()
            .all(|layer| matches!(layer.kind, LayerKind::Polygons(_)))
    }

    /// Apply the point operators to one base terrain sample: layers in application order,
    /// features in enumeration order, each operator seeing the result of the ones before it.
    pub fn apply_point(&self, x: f64, y: f64, mut elevation: f32) -> f32 {
        let mut order = Vec::new();
        let mut seen = Vec::new();
        for layer in &self.layers {
            match &layer.kind {
                LayerKind::Polygons(polygons) => {
                    let mut apply = |feature: &PolygonFeature| {
                        if let Some(z) = feature.tin.point_z(x, y) {
                            elevation = combine(elevation, z, feature.et);
                        }
                    };
                    if let Some(index) = &polygons.index {
                        index.query_extent([x, x, y, y], &mut order, &mut seen);
                        order.sort_unstable();
                        for &i in &order {
                            apply(&polygons.features[i]);
                        }
                    } else {
                        polygons.features.iter().for_each(apply);
                    }
                }
                // Ground lines
                // each feature's ribbon TIN, systems as one TIN over all members, in
                // ascending ID order; the first triangle in the TIN index's order that holds the
                // point supplies the value. Native keeps, per named system, the member it meets
                // first scanning its spatial-index candidates from the end, and orders the kept
                // features by that member's ID; members share one modification type, so only the
                // order among overlapping features could differ from the system's last member.
                LayerKind::GroundLines(lines) => {
                    for line in lines {
                        if let Some(z) = line.tin.point_z(x, y) {
                            elevation = combine(elevation, z, line.et);
                        }
                    }
                }
                // Ellipses and circles: features in ID order; a point applies when it is
                // inside the modification box's extent (inclusive) and the ellipse contains it
                // (inclusive, binary64).
                LayerKind::Ellipses(ellipses) => {
                    for ellipse in ellipses {
                        let [min_x, min_y, max_x, max_y] = ellipse.shape.modification_box();
                        if (min_x..=max_x).contains(&x)
                            && (min_y..=max_y).contains(&y)
                            && ellipse.shape.contains(x, y)
                        {
                            elevation = combine(elevation, ellipse.value, ellipse.et);
                        }
                    }
                }
                LayerKind::Rectangles(rects) => {
                    for rect in rects {
                        if extent_contains_point(rect.shape.mbb.bbox, x, y)
                            && rect.shape.contains_point(x, y)
                        {
                            elevation = combine(elevation, rect.value, rect.et);
                        }
                    }
                }
                LayerKind::Triangles(tris) => {
                    for tri in tris {
                        if extent_contains_point(tri.shape.mbb.bbox, x, y)
                            && tri.shape.contains_point(x, y)
                        {
                            elevation = combine(elevation, tri.value, tri.et);
                        }
                    }
                }
                LayerKind::Piers(piers) => {
                    for pier in piers {
                        if extent_contains_point(pier.shape.mbb.bbox, x, y)
                            && pier.shape.contains_point(x, y)
                        {
                            elevation = combine(elevation, pier.value, pier.et);
                        }
                    }
                }
                // Native tree point obstruction does not zero `value` for `Add`, does not add
                // trunk diameter, and adds half the root-wad width when modified inside the root wad.
                LayerKind::Trees(trees) => {
                    for tree in trees {
                        if !tree.shape.is_valid() || tree.value.is_nan() {
                            continue;
                        }
                        if extent_contains_point(tree.shape.mbb.bbox, x, y) {
                            let (any_hit, rw_hit, _) = tree.shape.contains_point_parts(x, y);
                            if any_hit {
                                let extra = if rw_hit {
                                    (tree.shape.root_wad_diameter as f32) / 2.0
                                } else {
                                    0.0
                                };
                                let (mut new_v, used) =
                                    combine_with_flag(elevation, tree.value, tree.et);
                                if used {
                                    new_v += extra;
                                }
                                elevation = new_v;
                            }
                        }
                    }
                }
            }
        }
        elevation
    }

    /// Stage 4: every layer in application order over a
    /// resampled sub-grid (`values` row-major over `grid`).
    pub fn apply_grid(&self, grid: &RasterGrid, values: &mut [f32]) {
        let cols = grid.cols as usize;
        SCRATCH.with(|sc| {
            let mut buf = sc.borrow_mut();
            buf.resize(values.len(), f32::NAN);
            let tin_pass = |tin: &TinCut,
                            window: [f64; 4],
                            et: ElevationType,
                            values: &mut [f32],
                            buf: &mut Vec<f32>| {
                let e = tin.extent;
                if e[0] > grid.max_x || e[1] < grid.min_x || e[2] > grid.max_y || e[3] < grid.min_y
                {
                    return;
                }
                let Some((r0, r1, c0, c1)) = cell_window(grid, window) else {
                    return;
                };
                // Only the triangles binned near this sub-grid can write to it; the subset keeps
                // the triangle order, so the result equals a full rasterization.
                IDS.with(|ids| {
                    let mut ids = ids.borrow_mut();
                    tin.triangles_near([grid.min_x, grid.max_x, grid.min_y, grid.max_y], &mut ids);
                    buf.fill(f32::NAN);
                    tin::rasterize_subset(&tin.tin, &ids, grid, buf)
                });
                for r in r0..=r1 {
                    for c in c0..=c1 {
                        let z = buf[r * cols + c];
                        if !z.is_nan() {
                            let v = &mut values[r * cols + c];
                            *v = combine(*v, z, et);
                        }
                    }
                }
            };
            for layer in &self.layers {
                match &layer.kind {
                    // In spatial-index order: the bins over the raster extent, row by row.
                    LayerKind::Polygons(pl) => match &pl.index {
                        Some(ix) => ORDER.with(|o| {
                            let (out, seen) = &mut *o.borrow_mut();
                            ix.query_extent(
                                [grid.min_x, grid.max_x, grid.min_y, grid.max_y],
                                out,
                                seen,
                            );
                            for &i in out.iter() {
                                let f = &pl.features[i];
                                tin_pass(&f.tin, f.bbox, f.et, values, &mut buf);
                            }
                        }),
                        None => {
                            for f in &pl.features {
                                tin_pass(&f.tin, f.bbox, f.et, values, &mut buf);
                            }
                        }
                    },
                    LayerKind::GroundLines(fs) => {
                        for f in fs {
                            tin_pass(&f.tin, f.window, f.et, values, &mut buf);
                        }
                    }
                    LayerKind::Ellipses(fs) => {
                        for f in fs {
                            let Some((r0, r1, c0, c1)) = cell_window(grid, f.shape.bbox()) else {
                                continue;
                            };
                            for r in r0..=r1 {
                                let y = grid.cell_center_y(r as i32);
                                for c in c0..=c1 {
                                    if f.shape.contains(grid.cell_center_x(c as i32), y) {
                                        let v = &mut values[r * cols + c];
                                        *v = combine(*v, f.value, f.et);
                                    }
                                }
                            }
                        }
                    }
                    LayerKind::Rectangles(fs) => {
                        for f in fs {
                            let Some((r0, r1, c0, c1)) = cell_window(grid, f.shape.mbb.bbox) else {
                                continue;
                            };
                            for r in r0..=r1 {
                                let y = grid.cell_center_y(r as i32);
                                for c in c0..=c1 {
                                    if f.shape.contains_point(grid.cell_center_x(c as i32), y) {
                                        let v = &mut values[r * cols + c];
                                        *v = combine(*v, f.value, f.et);
                                    }
                                }
                            }
                        }
                    }
                    LayerKind::Triangles(fs) => {
                        for f in fs {
                            let Some((r0, r1, c0, c1)) = cell_window(grid, f.shape.mbb.bbox) else {
                                continue;
                            };
                            for r in r0..=r1 {
                                let y = grid.cell_center_y(r as i32);
                                for c in c0..=c1 {
                                    if f.shape.contains_point(grid.cell_center_x(c as i32), y) {
                                        let v = &mut values[r * cols + c];
                                        *v = combine(*v, f.value, f.et);
                                    }
                                }
                            }
                        }
                    }
                    LayerKind::Piers(fs) => {
                        let grid_ext = [grid.min_x, grid.min_y, grid.max_x, grid.max_y];
                        for f in fs {
                            let Some((r0, r1, c0, c1)) = cell_window(grid, f.shape.mbb.bbox) else {
                                continue;
                            };
                            let top_in_view = f
                                .shape
                                .top_cap
                                .as_ref()
                                .is_some_and(|c| extents_overlap(grid_ext, c.mbb_bbox()));
                            let bot_in_view = f
                                .shape
                                .bottom_cap
                                .as_ref()
                                .is_some_and(|c| extents_overlap(grid_ext, c.mbb_bbox()));
                            let body_in_view = f
                                .shape
                                .body
                                .as_ref()
                                .is_some_and(|b| extents_overlap(grid_ext, b.mbb.bbox));
                            // Native pier raster obstruction rotates cell centers once using the
                            // top cap when it is an ellipse overlapping the raster tile, skipping
                            // a second rotation for the bottom cap even when it is also an ellipse.
                            let rot_mat = if top_in_view
                                && let Some(PierCap::Ellipse { shape, .. }) = &f.shape.top_cap
                            {
                                Some(GdiMatrix::rotate_at(
                                    shape.angle as f32,
                                    shape.center[0] as f32,
                                    shape.center[1] as f32,
                                ))
                            } else if bot_in_view
                                && let Some(PierCap::Ellipse { shape, .. }) = &f.shape.bottom_cap
                            {
                                Some(GdiMatrix::rotate_at(
                                    shape.angle as f32,
                                    shape.center[0] as f32,
                                    shape.center[1] as f32,
                                ))
                            } else {
                                None
                            };
                            for r in r0..=r1 {
                                let y = grid.cell_center_y(r as i32);
                                for c in c0..=c1 {
                                    let x = grid.cell_center_x(c as i32);
                                    let rot_y = rot_mat
                                        .map(|m| m.apply(x as f32, y as f32).1 as f64)
                                        .unwrap_or(0.0);
                                    if f.shape.contains_rotated_pt(
                                        x,
                                        y,
                                        rot_y,
                                        body_in_view,
                                        top_in_view,
                                        bot_in_view,
                                    ) {
                                        let v = &mut values[r * cols + c];
                                        *v = combine(*v, f.value, f.et);
                                    }
                                }
                            }
                        }
                    }
                    LayerKind::Trees(fs) => {
                        for f in fs {
                            let mut val = if f.et == ElevationType::Add {
                                0.0f32
                            } else {
                                f.value
                            };
                            if val.is_nan() {
                                continue;
                            }
                            val += f.shape.trunk_diameter as f32;
                            let Some((r0, r1, c0, c1)) = cell_window(grid, f.shape.mbb.bbox) else {
                                continue;
                            };
                            let rw_extra = (f.shape.root_wad_diameter as f32) / 2.0
                                - (f.shape.trunk_diameter as f32) / 2.0;
                            for r in r0..=r1 {
                                let y = grid.cell_center_y(r as i32);
                                for c in c0..=c1 {
                                    let x = grid.cell_center_x(c as i32);
                                    let (any_hit, rw_hit, _) = f.shape.contains_point_parts(x, y);
                                    if any_hit {
                                        let extra = if rw_hit { rw_extra } else { 0.0 };
                                        let v = &mut values[r * cols + c];
                                        let (mut new_v, used) = combine_with_flag(*v, val, f.et);
                                        if used {
                                            new_v += extra;
                                        }
                                        *v = new_v;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        });
    }

    /// The union bounding box of every feature (`[min_x, min_y, max_x, max_y]`).
    pub fn extent(&self) -> Option<[f64; 4]> {
        let mut b: Option<[f64; 4]> = None;
        let mut add = |e: [f64; 4]| {
            if !e.iter().all(|v| v.is_finite()) {
                return;
            }
            b = Some(match b {
                None => e,
                Some(o) => [
                    o[0].min(e[0]),
                    o[1].min(e[1]),
                    o[2].max(e[2]),
                    o[3].max(e[3]),
                ],
            })
        };
        for l in &self.layers {
            match &l.kind {
                LayerKind::Polygons(pl) => pl.features.iter().for_each(|f| add(f.footprint.bbox)),
                LayerKind::GroundLines(fs) => fs.iter().for_each(|f| {
                    let e = f.tin.extent;
                    add([e[0], e[2], e[1], e[3]]);
                    if let Some(fp) = &f.footprint {
                        add(fp.bbox);
                    }
                }),
                // Native's Stage 1 candidate box is the rotated circumscribing rectangle's, wider
                // than the ellipse's own (W-1: a face outside the ellipse's box can get an interval).
                LayerKind::Ellipses(fs) => fs.iter().for_each(|f| {
                    add(f.shape.bbox());
                    add(f.shape.modification_box());
                }),
                LayerKind::Rectangles(fs) => fs.iter().for_each(|f| add(f.shape.mbb.bbox)),
                LayerKind::Triangles(fs) => fs.iter().for_each(|f| add(f.shape.mbb.bbox)),
                LayerKind::Piers(fs) => fs.iter().for_each(|f| {
                    add(f.shape.mbb.bbox);
                    if let Some(b) = &f.shape.body {
                        add(b.mbb.bbox);
                    }
                    if let Some(tc) = &f.shape.top_cap {
                        add(tc.mbb_bbox());
                    }
                    if let Some(bc) = &f.shape.bottom_cap {
                        add(bc.mbb_bbox());
                    }
                }),
                LayerKind::Trees(fs) => fs.iter().for_each(|f| {
                    add(f.shape.mbb.bbox);
                    add(f.shape.trunk.mbb_bbox());
                    add(f.shape.root_wad.mbb.bbox);
                }),
            }
        }
        b
    }

    /// Stage 1 on one face: `pts` the face polyline, `seg_len` its native
    /// segment lengths, `total` their sum. `pf` is the profile after the end stations.
    /// Returns whether any modification changed the face.
    /// Per layer, the Stage 1 schedule over one 2D area's face polylines:
    /// - Indexed polygon layers: global feature order from the union of per-face spatial-index
    ///   queries, faces in index order.
    /// - Tree layers: per tree feature, sorted indices of faces that hit that tree (to reproduce
    ///   native's repeated root-wad profile obstruction across all faces).
    pub fn stage1_orders<'a>(
        &self,
        faces: impl Fn(usize) -> &'a [[f64; 2]],
        nf: usize,
    ) -> Vec<Stage1LayerPlan> {
        self.layers
            .iter()
            .map(|l| match &l.kind {
                LayerKind::Polygons(pl) => match &pl.index {
                    Some(ix) => Stage1LayerPlan::PolygonOrder(ix.union_over((0..nf).map(&faces))),
                    None => Stage1LayerPlan::None,
                },
                LayerKind::Trees(ts) => {
                    let per_tree = ts
                        .iter()
                        .map(|t| {
                            let val = if t.et == ElevationType::Add {
                                0.0f32
                            } else {
                                t.value
                            };
                            if !t.shape.is_valid() || val.is_nan() {
                                return Vec::new();
                            }
                            let mut hits = Vec::new();
                            for f in 0..nf {
                                let pts = faces(f);
                                if !overlaps_polyline(t.shape.mbb.bbox, pts) {
                                    continue;
                                }
                                if t.shape.contains_polyline(pts) {
                                    hits.push(f);
                                    continue;
                                }
                                let seg_len: Vec<f64> = pts
                                    .windows(2)
                                    .map(|w| {
                                        math_pow(
                                            math_pow(w[1][0] - w[0][0], 2.0)
                                                + math_pow(w[1][1] - w[0][1], 2.0),
                                            0.5,
                                        )
                                    })
                                    .collect();
                                let mut total = 0.0;
                                for &sl in &seg_len {
                                    total += sl;
                                }
                                if !t
                                    .shape
                                    .contained_subsegments(pts, &seg_len, total)
                                    .is_empty()
                                {
                                    hits.push(f);
                                }
                            }
                            hits
                        })
                        .collect();
                    Stage1LayerPlan::TreeHits(per_tree)
                }
                _ => Stage1LayerPlan::None,
            })
            .collect()
    }

    #[allow(clippy::too_many_arguments)]
    pub fn obstruct_face(
        &self,
        face: usize,
        pts: &[[f64; 2]],
        seg_len: &[f64],
        total: f64,
        pf: &mut FaceProfile,
        algo: SortAlgorithm,
        orders: &[Stage1LayerPlan],
    ) -> Result<FaceObstruction, TerrainError> {
        let mut touched_any = false;
        let mut corrected_layers = Vec::new();
        let debug = debug_face(face);
        super::splice::TRACE.with(|t| t.set(debug));
        for (li, layer) in self.layers.iter().enumerate() {
            let mut sorted = false;
            let mut splice = |pf: &mut FaceProfile,
                              iv: &[[f64; 2]],
                              sub: &[Point],
                              et: ElevationType,
                              fidx: usize,
                              legacy: bool| {
                for s in iv {
                    if !sorted {
                        pf.sort(algo);
                        sorted = true;
                    }
                    if debug {
                        eprintln!(
                            "mods face {face}: layer {:?} feature {fidx} interval {:?} ({:?} f32) sub {:?}",
                            layer.name,
                            s,
                            [s[0] as f32, s[1] as f32],
                            sub.iter()
                                .map(|p| (p.x, p.y, p.y.to_bits()))
                                .collect::<Vec<_>>()
                        );
                        eprintln!(
                            "   before {:?}",
                            pf.pts.iter().map(|p| (p.x, p.y)).collect::<Vec<_>>()
                        );
                    }

                    replace_for_release(pf, s[0] as f32, s[1] as f32, sub, et, algo, legacy);
                    if debug {
                        eprintln!(
                            "   after  {:?}",
                            pf.pts.iter().map(|p| (p.x, p.y)).collect::<Vec<_>>()
                        );
                    }
                    touched_any = true;
                }
            };
            let mut splice_const = |pf: &mut FaceProfile,
                                    iv: &[[f64; 2]],
                                    val: f32,
                                    et: ElevationType,
                                    fidx: usize| {
                for s in iv {
                    let sub = [Point::new(s[0] as f32, val), Point::new(s[1] as f32, val)];
                    splice(pf, std::slice::from_ref(s), &sub, et, fidx, false);
                }
            };
            match &layer.kind {
                LayerKind::Polygons(pl) => {
                    let order: Box<dyn Iterator<Item = usize> + '_> = match orders.get(li) {
                        Some(Stage1LayerPlan::PolygonOrder(o)) => Box::new(o.iter().copied()),
                        _ => Box::new(0..pl.features.len()),
                    };
                    for i in order {
                        let f = &pl.features[i];
                        let iv = f.footprint.contained(pts, seg_len, total);
                        if iv.is_empty() {
                            continue;
                        }
                        let Some(sub) = f.tin.face_profile(pts, algo) else {
                            continue;
                        };
                        splice(pf, &iv, &sub, f.et, f.index, false);
                    }
                }
                LayerKind::GroundLines(fs) => {
                    for f in fs {
                        let Some(fp) = &f.footprint else { continue };
                        let iv = fp.contained(pts, seg_len, total);
                        if iv.is_empty() {
                            continue;
                        }
                        let tin = f.face_tin.as_ref().unwrap_or(&f.tin);
                        let Some(sub) = tin.face_profile(pts, algo) else {
                            continue;
                        };
                        splice(pf, &iv, &sub, f.et, f.index, f.legacy_channel);
                    }
                }
                LayerKind::Ellipses(fs) => {
                    for f in fs {
                        let tangent = |e: super::ellipse::EllipseTangent| {
                            TerrainError::UnsupportedModification(format!(
                                "terrain modification layer {:?} ellipse {}: face {face} segment {} is tangent to the ellipse in binary32 (zero discriminant); HEC-RAS throws an exception here and writes no tables",
                                layer.name, f.index, e.segment
                            ))
                        };
                        let iv = f
                            .shape
                            .contained_with(self.ellipse_crossings, pts, seg_len, total)
                            .map_err(tangent)?;
                        if self.ellipse_crossings == EllipseCrossingRule::Corrected
                            && f.shape.is_rotated_ellipse()
                            && !corrected_layers.contains(&li)
                        {
                            // Native may throw where the correction does not; that counts as a change.
                            let native = f.shape.contained(pts, seg_len, total).ok();
                            if !same_splices(native.as_deref(), &iv) {
                                corrected_layers.push(li);
                            }
                        }
                        splice_const(pf, &iv, f.value, f.et, f.index);
                    }
                }
                LayerKind::Rectangles(fs) => {
                    for f in fs {
                        if !overlaps_polyline(f.shape.mbb.bbox, pts) {
                            continue;
                        }
                        let iv = if f.shape.contains_polyline(pts) {
                            vec![[0.0, total]]
                        } else {
                            f.shape.contained_subsegments(pts, seg_len, total)
                        };
                        splice_const(pf, &iv, f.value, f.et, f.index);
                    }
                }
                LayerKind::Triangles(fs) => {
                    for f in fs {
                        if !overlaps_polyline(f.shape.mbb.bbox, pts) {
                            continue;
                        }
                        let iv = if f.shape.contains_polyline(pts) {
                            vec![[0.0, total]]
                        } else {
                            f.shape.contained_subsegments(pts, seg_len, total)
                        };
                        splice_const(pf, &iv, f.value, f.et, f.index);
                    }
                }
                LayerKind::Piers(fs) => {
                    for f in fs {
                        if !overlaps_polyline(f.shape.mbb.bbox, pts) {
                            continue;
                        }
                        let tangent = |e: super::ellipse::EllipseTangent| {
                            TerrainError::UnsupportedModification(format!(
                                "terrain modification layer {:?} pier {}: face {face} segment {} is tangent to an ellipse nose cap in binary32 (zero discriminant); HEC-RAS throws an exception here and writes no tables",
                                layer.name, f.index, e.segment
                            ))
                        };
                        let iv = if f.shape.contains_polyline(pts) {
                            vec![[0.0, total]]
                        } else {
                            f.shape
                                .contained_subsegments(pts, seg_len, total)
                                .map_err(tangent)?
                        };
                        splice_const(pf, &iv, f.value, f.et, f.index);
                    }
                }
                LayerKind::Trees(fs) => {
                    for (ti, f) in fs.iter().enumerate() {
                        let mut val = if f.et == ElevationType::Add {
                            0.0f32
                        } else {
                            f.value
                        };
                        if !f.shape.is_valid() || val.is_nan() {
                            continue;
                        }
                        val += f.shape.trunk_diameter as f32;
                        let rw_val = val + (f.shape.root_wad_diameter as f32) / 2.0
                            - (f.shape.trunk_diameter as f32) / 2.0;
                        let hits = match orders.get(li) {
                            Some(Stage1LayerPlan::TreeHits(v)) => {
                                v.get(ti).map_or(&[][..], Vec::as_slice)
                            }
                            _ => &[],
                        };
                        let k_before = hits.partition_point(|&i| i < face);
                        let k_after = hits.len() - k_before;
                        let rw_iv = if (k_before > 0 || k_after > 0)
                            && overlaps_polyline(f.shape.root_wad.mbb.bbox, pts)
                        {
                            if f.shape.root_wad.contains_polyline(pts) {
                                vec![[0.0, total]]
                            } else {
                                f.shape.root_wad.contained_subsegments(pts, seg_len, total)
                            }
                        } else {
                            Vec::new()
                        };
                        for _ in 0..k_before {
                            splice_const(pf, &rw_iv, rw_val, f.et, f.index);
                        }
                        if overlaps_polyline(f.shape.mbb.bbox, pts) {
                            let iv = if f.shape.contains_polyline(pts) {
                                vec![[0.0, total]]
                            } else {
                                f.shape.contained_subsegments(pts, seg_len, total)
                            };
                            splice_const(pf, &iv, val, f.et, f.index);
                        }
                        for _ in 0..k_after {
                            splice_const(pf, &rw_iv, rw_val, f.et, f.index);
                        }
                    }
                }
            }
        }
        Ok(FaceObstruction {
            hit: touched_any,
            corrected_layers,
        })
    }
}

/// Whether two interval lists splice the same way (ends cast to binary32, reversed intervals
/// swapped, empty ones skipped, as `replace_subsection` does).
fn same_splices(a: Option<&[[f64; 2]]>, b: &[[f64; 2]]) -> bool {
    let norm = |v: &[[f64; 2]]| -> Vec<(u32, u32)> {
        v.iter()
            .filter_map(|s| {
                let (x, y) = (s[0] as f32, s[1] as f32);
                let (x, y) = if x > y { (y, x) } else { (x, y) };
                (x != y).then_some((x.to_bits(), y.to_bits()))
            })
            .collect()
    };
    a.is_some_and(|a| norm(a) == norm(b))
}

/// `RAS_PREPROCESS_DEBUG_FACE=<face index>`: trace the splices of one face.
fn debug_face(face: usize) -> bool {
    static V: std::sync::OnceLock<Option<usize>> = std::sync::OnceLock::new();
    V.get_or_init(|| {
        std::env::var("RAS_PREPROCESS_DEBUG_FACE")
            .ok()?
            .trim()
            .parse()
            .ok()
    }) == &Some(face)
}

/// Shared handle used by the terrain.
pub type SharedModifications = Arc<Modifications>;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn multipart_polygon_with_terrain_sampled_boundary_is_refused() {
        let poly = fm::Polygon {
            elevation_type: ElevationType::SetValue,
            elevation: 100.0,
            rings: vec![
                vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 0.0]],
                vec![[20.0, 0.0], [30.0, 0.0], [30.0, 10.0], [20.0, 0.0]],
            ],
            generate_boundary: true,
            use_shape_z: false,
            profile: Vec::new(),
            vertex_z: Vec::new(),
            elev_pt_tolerance: 20.0,
        };
        let raw = RawModifications {
            layers: vec![RawLayer {
                name: "MpBoundary".into(),
                priority: Some(0),
                kind: RawKind::Polygons {
                    features: vec![(poly, true)],
                    cps: Vec::new(),
                },
            }],
            units: LengthUnits::Feet,
        };
        match raw.build(None) {
            Err(TerrainError::UnsupportedModification(m)) => {
                assert!(
                    m.contains("MpBoundary") && m.contains("multi-part polygons sampling boundary"),
                    "{m}"
                );
            }
            other => panic!("expected UnsupportedModification, got {other:?}"),
        }
    }

    /// Counts how often a build asks for a terrain profile.
    struct FlatTerrain(std::sync::atomic::AtomicUsize);

    impl TerrainSampler for FlatTerrain {
        fn point_elevation(&self, _x: f64, _y: f64) -> f32 {
            5.0
        }
        fn polyline_profile(&self, points: &[[f64; 2]], _tolerance: f32) -> Vec<Point> {
            self.0.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let mut at = 0.0;
            let mut out = vec![Point { x: 0.0, y: 5.0 }];
            for pair in points.windows(2) {
                at += (pair[1][0] - pair[0][0]).hypot(pair[1][1] - pair[0][1]);
                out.push(Point {
                    x: at as f32,
                    y: 5.0,
                });
            }
            out
        }
    }

    #[test]
    fn terrain_sampled_polygon_boundary_is_refused_for_66_before_sampling() {
        let layer = |profile: Vec<[f64; 2]>| RawModifications {
            layers: vec![RawLayer {
                name: "Pond".into(),
                priority: Some(0),
                kind: RawKind::Polygons {
                    features: vec![(
                        fm::Polygon {
                            elevation_type: ElevationType::SetValue,
                            elevation: 100.0,
                            rings: vec![vec![
                                [0.0, 0.0],
                                [10.0, 0.0],
                                [10.0, 10.0],
                                [0.0, 10.0],
                                [0.0, 0.0],
                            ]],
                            generate_boundary: true,
                            use_shape_z: false,
                            profile,
                            vertex_z: Vec::new(),
                            elev_pt_tolerance: 20.0,
                        },
                        true,
                    )],
                    cps: Vec::new(),
                },
            }],
            units: LengthUnits::Feet,
        };
        let sampled = |s: &FlatTerrain| s.0.load(std::sync::atomic::Ordering::Relaxed);
        let terrain = FlatTerrain(Default::default());
        match layer(Vec::new()).build_for_release(Some(&terrain), true) {
            Err(TerrainError::UnsupportedModification(m)) => {
                assert!(m.contains("Pond") && m.contains("HEC-RAS 6.6"), "{m}");
            }
            other => panic!("expected UnsupportedModification, got {other:?}"),
        }
        assert_eq!(sampled(&terrain), 0);
        // 7.x still samples, and a stored profile needs no sampling in either release.
        layer(Vec::new())
            .build_for_release(Some(&terrain), false)
            .unwrap();
        assert_eq!(sampled(&terrain), 1);
        let stored = layer(vec![[0.0, 5.0], [40.0, 5.0]]);
        stored.build_for_release(Some(&terrain), true).unwrap();
        assert_eq!(sampled(&terrain), 1);
    }
}
