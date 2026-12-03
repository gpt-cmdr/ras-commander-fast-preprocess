//! The terrain HDF's `/Modifications` layers read into the native per-type rules, Stage 4
//! application per sub-grid pixel and the Stage 1 obstruction of face profiles.
//!
//! Sources of the rules:
//! -,.
//! - `ras-commander-fast-map`'s implemented rules (ribbon TIN, ground-line systems, control
//!   points, perimeter TIN), ported in [`super::fm`] and [`super::tin`];
//! - native HEC-RAS 7.0.1 outputs on controlled cases.

use std::sync::Arc;

use hdf5_reader::Hdf5File;
use ras_commander_fast_preprocess_core::face_profile::SortAlgorithm;
use ras_commander_fast_preprocess_core::polygon_raster::RasterGrid;
use ras_commander_fast_preprocess_core::profile::Point;
use ras_commander_fast_preprocess_hdf::attrs::{AttrValue, decode_attributes};
use ras_commander_fast_preprocess_hdf::landcover::read_compound;

use super::buffer::buffer_polygon;
use super::contain::Rings;
use super::ellipse::{EllipseCrossingRule, EllipseShape};
use super::fm::{self, ControlPoint, ElevationType, GroundLine, GroundLineSubtype, LengthUnits};
use super::order::PolygonIndex;
use super::splice::{FaceProfile, replace_subsection};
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

/// the native routine (binary32).
#[inline]
pub fn combine(base: f32, m: f32, et: ElevationType) -> f32 {
    if base == NODATA {
        return m;
    }
    if m == NODATA {
        return base;
    }
    match et {
        ElevationType::SetValue => m,
        ElevationType::Add => base + m,
        ElevationType::SetIfHigher => {
            if m > base {
                m
            } else {
                base
            }
        }
        ElevationType::SetIfLower => {
            if m < base {
                m
            } else {
                base
            }
        }
    }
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
}

#[derive(Debug, Clone)]
pub struct EllipseFeature {
    pub index: usize,
    pub et: ElevationType,
    pub value: f32,
    pub shape: EllipseShape,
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
    Ellipses(Vec<EllipseFeature>),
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
        for name in &groups {
            match Self::read_layer(file, name) {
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
                 have forms whose native HEC-RAS 7.0.1 rules are not reproduced: {}",
                groups.len() + datasets.len(),
                list.join("; ")
            )));
        }
        // Group enumeration order, stable-sorted by ascending Priority (missing = int.MaxValue),
        // applied in reverse.
        layers.sort_by_key(|l| l.priority.unwrap_or(i32::MAX as i64));
        layers.reverse();
        Ok(Some(Self {
            layers,
            units: units.unwrap_or_else(|| terrain_units(file)),
        }))
    }

    fn read_layer(file: &Hdf5File, name: &str) -> Result<Option<RawLayer>, Refusal> {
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
        let kind = match ty.as_str() {
            "Polygon" => Self::read_polygons(file, &base)
                .map_err(|why| refuse(format!("{}: {why}", form())))?,
            "Circle" => Self::read_ellipses(file, &base)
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
            // Encroachment polygons, Levee1, Pier, Tree, Rectangle, Triangle: not established.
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
        let (pv, pcols) = read_f64_rows(file, &ppath)?;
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
            if shape_z {
                return Err(
                    "polygon with shape-file Z elevations (vertex Z storage not supported)".into(),
                );
            }
            let (part0, nparts) = (row[2] as usize, row[3] as usize);
            let mut rings = Vec::new();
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
                rings.push(ring);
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
                use_shape_z: false,
                profile,
                vertex_z: Vec::new(),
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
            RawKind::Ellipses(_) => false,
        })
    }

    /// Build every feature's TIN and footprint.
    pub fn build(
        &self,
        sampler: Option<&dyn TerrainSampler>,
    ) -> Result<Modifications, TerrainError> {
        let units = self.units;
        let si = units == LengthUnits::Meters;
        let mut out = Modifications::default();
        for l in &self.layers {
            let kind = match &l.kind {
                RawKind::Ellipses(f) => LayerKind::Ellipses(f.clone()),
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
                        // Native skips an invalid polygon or one whose Elevation Value is NaN.
                        if f.elevation.is_nan() || f.rings.is_empty() {
                            out.skipped += 1;
                            continue;
                        }
                        let mut f = f.clone();
                        if f.rings.len() != 1 {
                            return Err(TerrainError::UnsupportedModification(format!(
                                "terrain modification layer {:?} polygon {k}: multi-part polygons are not supported",
                                l.name
                            )));
                        }
                        let perimeter_cp = f.generate_boundary
                            && cps.iter().any(|c| {
                                !c.elevation.is_nan()
                                    && !point_in_ring(&f.rings[0], c.x, c.y)
                                    && near_ring(&f.rings[0], c.x, c.y, f.elev_pt_tolerance)
                            });
                        if f.generate_boundary && !perimeter_cp && f.profile.is_empty() {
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

fn point_in_ring(ring: &[[f64; 2]], x: f64, y: f64) -> bool {
    let n = ring.len();
    let mut inside = false;
    let mut j = n - 1;
    for i in 0..n {
        let (xi, yi) = (ring[i][0], ring[i][1]);
        let (xj, yj) = (ring[j][0], ring[j][1]);
        if (yi > y) != (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi {
            inside = !inside;
        }
        j = i;
    }
    inside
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
                }
            }
        });
    }

    /// The union bounding box of every feature (`[min_x, min_y, max_x, max_y]`).
    pub fn extent(&self) -> Option<[f64; 4]> {
        let mut b: Option<[f64; 4]> = None;
        let mut add = |e: [f64; 4]| {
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
            }
        }
        b
    }

    /// Stage 1 on one face: `pts` the face polyline, `seg_len` its native
    /// segment lengths, `total` their sum. `pf` is the profile after the end stations.
    /// Returns whether any modification changed the face.
    /// Per layer, the Stage 1 feature order of an indexed polygon layer over one 2D area's face
    /// polylines (`None`: ID order). Native obstructs every face of the area with the layer's
    /// features in the order of their first appearance in the per-face spatial-index queries,
    /// faces in index order. Workstream O rejected, on native 7.0.1 oracles, the per-face
    /// query order, the same union with each face's results filtered by box overlap, and ID order.
    pub fn stage1_orders<'a>(
        &self,
        faces: impl Fn(usize) -> &'a [[f64; 2]],
        nf: usize,
    ) -> Vec<Option<Vec<usize>>> {
        self.layers
            .iter()
            .map(|l| match &l.kind {
                LayerKind::Polygons(pl) => pl
                    .index
                    .as_ref()
                    .map(|ix| ix.union_over((0..nf).map(&faces))),
                _ => None,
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
        orders: &[Option<Vec<usize>>],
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
                              fidx: usize| {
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
                    replace_subsection(pf, s[0] as f32, s[1] as f32, sub, et, algo);
                    if debug {
                        eprintln!(
                            "   after  {:?}",
                            pf.pts.iter().map(|p| (p.x, p.y)).collect::<Vec<_>>()
                        );
                    }
                    touched_any = true;
                }
            };
            match &layer.kind {
                LayerKind::Polygons(pl) => {
                    let order: Box<dyn Iterator<Item = usize> + '_> =
                        match orders.get(li).and_then(|o| o.as_ref()) {
                            Some(o) => Box::new(o.iter().copied()),
                            None => Box::new(0..pl.features.len()),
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
                        splice(pf, &iv, &sub, f.et, f.index);
                    }
                }
                LayerKind::GroundLines(fs) => {
                    for f in fs {
                        let Some(fp) = &f.footprint else { continue };
                        let iv = fp.contained(pts, seg_len, total);
                        if iv.is_empty() {
                            continue;
                        }
                        let Some(sub) = f.tin.face_profile(pts, algo) else {
                            continue;
                        };
                        splice(pf, &iv, &sub, f.et, f.index);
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
                        for s in &iv {
                            let sub = [
                                Point::new(s[0] as f32, f.value),
                                Point::new(s[1] as f32, f.value),
                            ];
                            splice(pf, std::slice::from_ref(s), &sub, f.et, f.index);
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
