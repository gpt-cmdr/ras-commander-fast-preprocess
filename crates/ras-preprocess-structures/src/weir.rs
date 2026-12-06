//! `Geometry/Structures/Default Weir Connectivity`.
//!
//! Ras.exe computes the table while it converts the text geometry. Rows are grouped by
//! structure, all HW (upstream side) rows before all TW (downstream side) rows; RS/FP is the
//! zero-based face point index as left-justified text; a storage-area side has no rows.
//!
//! - **Same-area connections** (levees, Sayers Dam, 2D bridges): one face walk along the
//!   centerline, copied to the TW side. Stations come from the fraction path.
//! - **Two-area connections** (SA → 2D, 2D → other 2D) and the 2D side of lateral structures: a
//!   perimeter walk on each 2D side. Stations come from the absolute path,
//!   rounded with VB `Round`.
//!
//! All arithmetic follows Ras.exe's x87 extended precision ([`crate::x87`]). A structure without
//! a centerline weir profile has every station 0.0.
//!
//! Refused: the river (HW) side of lateral structures (cross-section stations, not studied), the
//! 3-decimal rounding branch, profiles not starting at station 0, multi-part centerlines and a
//! two-area side without a weir profile; none has a native fixture.

use serde_json::{Value, json};

use crate::input::{Input, Mesh, Point, Structure};
use crate::river::Headwater;
use crate::walk::{Walk, faces_along_polyline, implicit_crest_walk, perimeter_walk};
use crate::x87::{self, Ext};

#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    pub structure: usize,
    pub side: &'static str,
    pub facepoint: usize,
    /// `None` when the station is not reproduced.
    pub station: Option<f32>,
}

/// The weir map of one structure, or why it is refused.
#[derive(Debug, Clone)]
pub struct StructureMap {
    pub structure: usize,
    pub name: String,
    /// `"same-area"` or `"two-area"`.
    pub path: &'static str,
    pub rows: Vec<Row>,
    /// Why the structure's rows are not reproduced (the rows are then empty).
    pub refused: Option<String>,
    /// Why the stations are not reproduced (the face points may still be).
    pub stations_refused: Option<String>,
    pub notes: Vec<String>,
    /// The 2D-side rows of a refused lateral structure, for the parity report only.
    pub diagnostic_rows: Vec<Row>,
}

pub fn build(input: &Input) -> Vec<StructureMap> {
    input
        .structures
        .iter()
        .map(|s| structure_map(input, s, None))
        .collect()
}

pub(crate) fn build_with_headwaters<'a>(
    input: &Input,
    headwater: impl Fn(usize) -> Option<&'a Headwater>,
) -> Vec<StructureMap> {
    input
        .structures
        .iter()
        .map(|s| structure_map(input, s, headwater(s.id)))
        .collect()
}

/// Sum of the length kernel over consecutive vertices, accumulated in double.
pub(crate) fn polyline_length(points: &[Point]) -> f64 {
    points.windows(2).fold(0.0, |sum, w| {
        (Ext::new(sum) + Ext::new(x87::length(w[0], w[1]))).f64()
    })
}

/// The walked face's polyline oriented from the step's start face point.
fn oriented_face(mesh: &Mesh, face: usize, forward: bool) -> Vec<Point> {
    let mut line = mesh.face_polyline(face);
    if !forward {
        line.reverse();
    }
    line
}

/// Nearest point of a polyline to `p` (strict less, first minimum wins; t clamped), returned as
/// the along-line distance of that point.
pub(crate) fn along_nearest(line: &[Point], p: Point) -> f64 {
    let mut best: Option<(f64, f64)> = None;
    let mut before = 0.0f64;
    for w in line.windows(2) {
        let length = x87::length(w[0], w[1]);
        let t = if w[0] == w[1] {
            0.0
        } else {
            x87::projection(w[0], w[1], p).clamp(0.0, 1.0)
        };
        let q = [
            (Ext::new(w[0][0]) + Ext::new(t) * (Ext::new(w[1][0]) - Ext::new(w[0][0]))).f64(),
            (Ext::new(w[0][1]) + Ext::new(t) * (Ext::new(w[1][1]) - Ext::new(w[0][1]))).f64(),
        ];
        let d = x87::distance(q, p);
        let along = (Ext::new(before) + Ext::new(t) * Ext::new(length)).f64();
        if best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, along));
        }
        before = (Ext::new(before) + Ext::new(length)).f64();
    }
    best.map_or(0.0, |b| b.1)
}

/// The weir profile's first and last stations.
fn profile_ends(input: &Input, s: &Structure) -> Option<(f32, f32)> {
    let p = s.profile(input, "Centerline Profile");
    Some((p.first()?[0], p.last()?[0]))
}

/// Same-area stations: float32 fractions of the walked face chain, applied to the
/// weir profile re-stationed by the start and end offsets.
pub fn same_area_stations(mesh: &Mesh, walk: &Walk, line: &[Point], p1: f32, pn: f32) -> Vec<f32> {
    let fps = walk.facepoints();
    let n = fps.len();
    // Chain length L over the walked faces' polylines in walk order.
    let mut chain = Vec::new();
    for st in &walk.steps {
        chain.extend(oriented_face(mesh, st.face, st.forward));
    }
    let total = polyline_length(&chain);
    // Fractions from the faces' lengths in stored A→B order.
    let mut fractions = vec![0.0f32; n];
    let mut cumulative = 0.0f64;
    for (k, st) in walk.steps.iter().enumerate() {
        let face_length = polyline_length(&mesh.face_polyline(st.face));
        cumulative = (Ext::new(cumulative) + Ext::new(face_length)).f64();
        fractions[k + 1] = (Ext::new(cumulative) / Ext::new(total)).f32();
    }
    // Start and end offsets on the straight first and last face-point segments.
    let fp = |k: usize| mesh.facepoints[fps[k]];
    let t = x87::projection(fp(0), fp(1), line[0]);
    let a = (Ext::new(t) * Ext::new(x87::distance(fp(0), fp(1)))).f32();
    let t = x87::projection(fp(n - 2), fp(n - 1), line[line.len() - 1]);
    let b = ((Ext::new(1.0) - Ext::new(t)) * Ext::new(x87::distance(fp(n - 2), fp(n - 1)))).f32();
    let first = (Ext::from(p1) - Ext::from(a)).f32();
    let last = (Ext::from(pn) + Ext::from(b)).f32();
    let span = (Ext::from(last) - Ext::from(first)).f32();
    fractions
        .into_iter()
        .map(|f| (Ext::from(span) * Ext::from(f) + Ext::from(first)).f32())
        .collect()
}

/// Two-area stations: interior face points at their nearest centerline station;
/// the first and last face points at the along-face distance to the line ends; VB `Round`.
pub fn two_area_stations(
    mesh: &Mesh,
    walk: &Walk,
    line: &[Point],
    p1: f32,
    digits: u32,
) -> Vec<f32> {
    let fps = walk.facepoints();
    let n = fps.len();
    let centerline_length = polyline_length(line);
    let p1 = Ext::from(p1);
    let mut out = Vec::with_capacity(n);
    for (k, &fp) in fps.iter().enumerate() {
        let station = if k == 0 {
            // The negated along-face distance (native clamps a positive result to 0, which a
            // negated distance never is).
            let st = walk.steps[0];
            let face = oriented_face(mesh, st.face, st.forward);
            (p1 - Ext::new(along_nearest(&face, line[0]))).f32()
        } else if k == n - 1 {
            let st = walk.steps[n - 2];
            let face = oriented_face(mesh, st.face, st.forward);
            let along = along_nearest(&face, line[line.len() - 1]);
            let remaining = (Ext::new(polyline_length(&face)) - Ext::new(along)).f64();
            (Ext::new(centerline_length) + Ext::new(remaining) + p1).f32()
        } else {
            (Ext::new(along_nearest(line, mesh.facepoints[fp])) + p1).f32()
        };
        out.push(x87::vb_round(station, digits));
    }
    out
}

fn refuse(map: &mut StructureMap, why: impl Into<String>) {
    map.refused = Some(why.into());
    map.rows.clear();
}

/// The implicit crest is projected onto the 2D perimeter route at both ends.
fn implicit_stations(
    mesh: &Mesh,
    walk: &Walk,
    ends: &[Point],
    crest_length: f32,
) -> Option<Vec<f32>> {
    let faces: Vec<_> = walk
        .steps
        .iter()
        .map(|step| oriented_face(mesh, step.face, step.forward))
        .collect();
    let mut distances = Vec::with_capacity(faces.len() + 1);
    distances.push(0.0);
    for f in &faces {
        let length = (Ext::new(*distances.last()?) + Ext::new(polyline_length(f))).f64();
        distances.push(length);
    }
    let start = Ext::new(along_nearest(faces.first()?, ends[0]));
    let last = along_nearest(faces.last()?, ends[1]);
    let span = Ext::new(distances[faces.len() - 1]) + Ext::new(last) - start;
    if span.f64() <= 0.0 || !span.f64().is_finite() {
        return None;
    }
    Some(
        distances
            .into_iter()
            .map(|d| {
                let fraction = ((Ext::new(d) - start) / span).f32();
                (Ext::from(fraction) * Ext::from(crest_length)).f32()
            })
            .collect(),
    )
}

fn structure_map(input: &Input, s: &Structure, headwater: Option<&Headwater>) -> StructureMap {
    let same_area = s.us.is_2d() && s.ds.is_2d() && s.us.area == s.ds.area;
    let mut map = StructureMap {
        structure: s.id,
        name: s.name.clone(),
        path: if same_area { "same-area" } else { "two-area" },
        rows: Vec::new(),
        refused: None,
        stations_refused: None,
        notes: Vec::new(),
        diagnostic_rows: Vec::new(),
    };
    let lateral = s.kind != "Connection";
    if lateral && s.kind != "Lateral" {
        refuse(
            &mut map,
            format!("{} structures are not reproduced", s.kind),
        );
        return map;
    }
    if headwater.is_some() && s.ds.kind == "SA" {
        return map;
    }
    let implicit = match headwater.and_then(|h| h.implicit_tailwater.as_ref()) {
        Some(Ok(ends)) => Some(ends.as_slice()),
        Some(Err(error)) => {
            refuse(&mut map, format!("the undrawn lateral crest: {error}"));
            return map;
        }
        None => None,
    };
    let Some(line) = implicit.or_else(|| s.line().filter(|l| l.len() >= 2)) else {
        refuse(
            &mut map,
            format!(
                "the centerline has {} parts; only single-part centerlines of two or more points \
                 are reproduced",
                s.centerline.len()
            ),
        );
        return map;
    };
    let ends = profile_ends(input, s);
    if let Some((p1, _)) = ends
        && p1 != 0.0
    {
        map.stations_refused = Some(format!(
            "the weir profile starts at {p1}, not 0; no native fixture exercises that branch"
        ));
    }
    let centerline_length = polyline_length(line);
    if implicit.is_none() && !same_area && centerline_length < 10.0 {
        map.stations_refused = Some(
            "centerline shorter than 10: Ras.exe may round to 3 decimals; that branch has no \
             native fixture"
                .into(),
        );
    }
    let mut rows = Vec::new();
    for (label, side) in [("HW", &s.us), ("TW", &s.ds)] {
        if !side.is_2d() {
            if lateral && side.kind == "XS" {
                if label == "HW" && headwater.is_some() {
                    continue;
                }
                map.notes.push(format!(
                    "{label}: river side (cross-section stations) is not reproduced"
                ));
                map.refused = Some(
                    "the river side of a lateral structure lists cross-section stations, which \
                     are not reproduced"
                        .into(),
                );
            }
            continue;
        }
        let Some(mesh) = input.mesh(&side.area) else {
            refuse(
                &mut map,
                format!("{label} side names an unknown 2D flow area {:?}", side.area),
            );
            return map;
        };
        let (walk, stations) = if same_area {
            let walk = faces_along_polyline(mesh, line);
            if walk.stopped_early || walk.steps.is_empty() {
                refuse(
                    &mut map,
                    "the face walk stopped before the face point nearest the line end (the \
                     native walk-failure branch has no fixture)",
                );
                return map;
            }
            let stations = match ends {
                None => vec![0.0f32; walk.steps.len() + 1],
                Some((p1, pn)) => same_area_stations(mesh, &walk, line, p1, pn),
            };
            (walk, Some(stations))
        } else {
            let walk = if implicit.is_some() {
                implicit_crest_walk(mesh, line)
            } else {
                perimeter_walk(mesh, line)
            };
            let walk = match walk {
                Ok(w) => w,
                Err(why) => {
                    refuse(&mut map, format!("{label} perimeter walk: {why}"));
                    return map;
                }
            };
            let stations = if implicit.is_some() {
                ends.and_then(|(_, pn)| implicit_stations(mesh, &walk, line, pn))
            } else {
                ends.map(|(p1, _)| two_area_stations(mesh, &walk, line, p1, 2))
            };
            if stations.is_none() {
                map.stations_refused = Some(
                    if implicit.is_some() {
                        "undrawn crest endpoints do not span a positive distance along the mesh"
                    } else {
                        "a two-area side without a weir profile has no native fixture"
                    }
                    .into(),
                );
            }
            (walk, stations)
        };
        if let Some(st) = &stations
            && st.windows(2).any(|w| w[1] <= w[0])
            && st.iter().any(|&v| v != 0.0)
        {
            refuse(
                &mut map,
                format!(
                    "{label}: computed weir stationing is not increasing (Ras.exe reports a data \
                     error)"
                ),
            );
            return map;
        }
        let stations_ok = map.stations_refused.is_none();
        rows.extend(
            walk.facepoints()
                .into_iter()
                .enumerate()
                .map(|(k, facepoint)| Row {
                    structure: s.id,
                    side: label,
                    facepoint,
                    station: stations.as_ref().filter(|_| stations_ok).map(|st| st[k]),
                }),
        );
    }
    if map.refused.is_some() {
        map.diagnostic_rows = rows;
    } else {
        map.rows = rows;
    }
    map
}

pub fn report(maps: &[StructureMap]) -> Value {
    json!(
        maps.iter()
            .map(|m| json!({
                "structure": m.structure,
                "name": m.name,
                "path": m.path,
                "rows": m.rows.len(),
                "refused": m.refused,
                "stations_refused": m.stations_refused,
                "notes": m.notes,
            }))
            .collect::<Vec<_>>()
    )
}
