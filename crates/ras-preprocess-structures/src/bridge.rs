//! The six `Geometry/Structures/2DBR *` tables of 2D bridges.
//!
//! RAS Mapper writes them during geometry completion for each connection in bridge-opening
//! mode whose both sides are the same 2D flow area. They bind the bridge to the mesh: the cells
//! under the deck with their high and low chords, the faces the bridge replaces, the cells under
//! the upstream and downstream cross sections with their stations, and the faces along the
//! upstream and downstream bridge faces.

use std::collections::BTreeSet;

use crate::input::{Input, Mesh, Point, Structure};
use crate::walk::{
    Walk, cell_polygon, crossing_fraction, edge_crossing, faces_along_polyline, nearest_station,
    point_in_polygon, polygon_contains, project, segment_length,
};

/// One bridge's rows, in the native row order of each table.
#[derive(Debug, Clone, Default)]
pub struct BridgeTables {
    pub structure: usize,
    pub mesh: usize,
    pub faces: Vec<usize>,
    /// (cell, high chord, low chord)
    pub cells: Vec<(usize, f32, f32)>,
    /// (cell, station start, station end)
    pub us_cells: Vec<(usize, f32, f32)>,
    pub ds_cells: Vec<(usize, f32, f32)>,
    /// (face, face point start, face point end)
    pub bu_faces: Vec<(usize, usize, usize)>,
    pub bd_faces: Vec<(usize, usize, usize)>,
}

#[derive(Debug, Clone)]
pub struct BridgeResult {
    pub structure: usize,
    pub name: String,
    pub tables: Option<BridgeTables>,
    pub refused: Option<String>,
}

/// Remove consecutive duplicate points (within 0.001), then Douglas-Peucker with the given
/// tolerance, keeping the first and last points.
fn simplify(line: &[Point], tolerance: f64) -> Vec<Point> {
    let mut unique: Vec<Point> = Vec::with_capacity(line.len());
    for &p in line {
        if unique.last().is_none_or(|q| segment_length(*q, p) > 0.001) {
            unique.push(p);
        }
    }
    if unique.len() <= 2 {
        return unique;
    }
    let mut keep = vec![false; unique.len()];
    keep[0] = true;
    *keep.last_mut().unwrap() = true;
    let mut stack = vec![(0usize, unique.len() - 1)];
    while let Some((first, last)) = stack.pop() {
        if last <= first + 1 {
            continue;
        }
        let a = unique[first];
        let b = unique[last];
        let chord = segment_length(a, b);
        let mut best = (first, -1.0f64);
        for (i, p) in unique.iter().enumerate().take(last).skip(first + 1) {
            let cross = ((b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])).abs();
            let d = if chord == 0.0 {
                segment_length(a, *p)
            } else {
                cross / chord
            };
            if d > best.1 {
                best = (i, d);
            }
        }
        if best.1 > tolerance {
            keep[best.0] = true;
            stack.push((first, best.0));
            stack.push((best.0, last));
        }
    }
    unique
        .into_iter()
        .zip(keep)
        .filter_map(|(p, k)| k.then_some(p))
        .collect()
}

/// Translate a two-point line by `distance` along its left unit normal (−dy, dx)/length, or
/// along the opposite (right) normal. Axis-aligned segments use the sign rules.
fn offset(line: &[Point; 2], distance: f64, left: bool) -> [Point; 2] {
    let [[x0, y0], [x1, y1]] = *line;
    let dx = x1 - x0;
    let dy = y1 - y0;
    let (nx, ny) = if dx == 0.0 {
        (sign(-dy), 0.0)
    } else if dy == 0.0 {
        (0.0, sign(dx))
    } else {
        let length = (dx * dx + dy * dy).powf(std::hint::black_box(0.5));
        (-dy / length, dx / length)
    };
    let s = if left { distance } else { -distance };
    [[x0 + s * nx, y0 + s * ny], [x1 + s * nx, y1 + s * ny]]
}

fn sign(v: f64) -> f64 {
    if v > 0.0 {
        1.0
    } else if v < 0.0 {
        -1.0
    } else {
        0.0
    }
}

/// `Profile Data` lookup: the first point with x > station; before the first point its y;
/// otherwise y1 + s·(station − x1) with the slope and the offset in float32; beyond the last
/// point its y.
fn profile_value(profile: &[[f32; 2]], station: f32) -> f32 {
    for (i, &[x, y]) in profile.iter().enumerate() {
        if x > station {
            if i == 0 {
                return y;
            }
            let [x1, y1] = profile[i - 1];
            let slope = (y - y1) / (x - x1);
            return y1 + slope * (station - x1);
        }
    }
    profile.last().map_or(f32::NAN, |p| p[1])
}

/// Where a face's polyline crosses the segment joining its two cell centres, when that crossing
/// lies at more than 5 % and less than 95 % of the face length; otherwise the polyline's length
/// midpoint.
fn face_midside(mesh: &Mesh, face: usize) -> Point {
    let line = mesh.face_polyline(face);
    let lengths = line
        .windows(2)
        .map(|w| segment_length(w[0], w[1]))
        .collect::<Vec<_>>();
    let total: f64 = lengths.iter().sum();
    let [a, b] = mesh.face_cells[face];
    let n = mesh.cell_centers.len() as i32;
    if a >= 0 && b >= 0 && a < n && b < n {
        let ca = mesh.cell_centers[a as usize];
        let cb = mesh.cell_centers[b as usize];
        let mut along = 0.0;
        for (i, w) in line.windows(2).enumerate() {
            if let Some(t) = crossing_fraction(w[0], w[1], ca, cb) {
                let fraction = (along + t * lengths[i]) / total;
                if fraction > 0.05 && fraction < 0.95 {
                    return [
                        w[0][0] + t * (w[1][0] - w[0][0]),
                        w[0][1] + t * (w[1][1] - w[0][1]),
                    ];
                }
                break;
            }
            along += lengths[i];
        }
    }
    let half = total / 2.0;
    let mut along = 0.0;
    for (i, w) in line.windows(2).enumerate() {
        if along + lengths[i] >= half {
            let t = (half - along) / lengths[i];
            return [
                w[0][0] + t * (w[1][0] - w[0][0]),
                w[0][1] + t * (w[1][1] - w[0][1]),
            ];
        }
        along += lengths[i];
    }
    line[line.len() - 1]
}

/// Cell rings and bounding boxes of the real cells of a mesh.
pub struct CellGeometry {
    pub rings: Vec<Vec<Point>>,
    pub boxes: Vec<[f64; 4]>,
    /// the native routine rings, for containment.
    pub polygons: Vec<Vec<Point>>,
}

impl CellGeometry {
    pub fn of(mesh: &Mesh) -> Self {
        let rings = (0..mesh.real_cells)
            .map(|c| mesh.cell_ring(c))
            .collect::<Vec<_>>();
        let boxes = rings
            .iter()
            .map(|r| {
                r.iter().fold(
                    [
                        f64::INFINITY,
                        f64::INFINITY,
                        f64::NEG_INFINITY,
                        f64::NEG_INFINITY,
                    ],
                    |[x0, y0, x1, y1], p| [x0.min(p[0]), y0.min(p[1]), x1.max(p[0]), y1.max(p[1])],
                )
            })
            .collect();
        let polygons = (0..mesh.real_cells)
            .map(|c| cell_polygon(mesh, c))
            .collect();
        Self {
            rings,
            boxes,
            polygons,
        }
    }
}

/// the native routine, one segment at a time.
///
/// Within a segment of length L, a cell containing both ends spans [0, L]. Otherwise each ring
/// edge is intersected with the segment; the range is [L·min t, L·max t], with 0 when the start
/// is inside and L when the end is inside. Each edge is taken from its later ring point to its
/// earlier one, which reproduces native's crossing parameters bitwise where the parameter is
/// within rounding of zero (13 of 14 BaldEagleCrkMulti2D p05 lists; the stored ring order runs
/// the other way). Stations accumulate in float64 and are cast to float32. Rows are sorted by
/// station start, station end and cell, and consecutive rows of one cell are merged. Rows from
/// later segments are appended rather than merged first, as 7.0.2 does.
fn cells_under_polyline(geometry: &CellGeometry, line: &[Point]) -> Vec<(usize, f32, f32)> {
    let mut rows: Vec<(f32, f32, usize)> = Vec::new();
    let mut base = 0.0f64;
    for pair in line.windows(2) {
        let [a, b] = [pair[0], pair[1]];
        let length = segment_length(a, b);
        let lo = [a[0].min(b[0]) - 1e-6, a[1].min(b[1]) - 1e-6];
        let hi = [a[0].max(b[0]) + 1e-6, a[1].max(b[1]) + 1e-6];
        for (cell, ring) in geometry.rings.iter().enumerate() {
            let bx = geometry.boxes[cell];
            if bx[0] > hi[0] || bx[2] < lo[0] || bx[1] > hi[1] || bx[3] < lo[1] {
                continue;
            }
            let polygon = &geometry.polygons[cell];
            let start_inside = polygon_contains(polygon, bx, a);
            let end_inside = polygon_contains(polygon, bx, b);
            if start_inside && end_inside {
                rows.push(((base) as f32, (base + length) as f32, cell));
                continue;
            }
            let n = ring.len();
            let mut tmin = f64::INFINITY;
            let mut tmax = f64::NEG_INFINITY;
            for i in 0..n {
                let p1 = ring[(i + 1) % n];
                let p2 = ring[i];
                if let Some(t) = edge_crossing(p1, p2, a, b) {
                    tmin = tmin.min(t);
                    tmax = tmax.max(t);
                }
            }
            if tmin > tmax {
                continue;
            }
            let s0 = if start_inside { 0.0 } else { length * tmin };
            let s1 = if end_inside { length } else { length * tmax };
            rows.push(((base + s0) as f32, (base + s1) as f32, cell));
        }
        base += length;
    }
    rows.sort_by(|x, y| {
        x.0.partial_cmp(&y.0)
            .unwrap()
            .then(x.1.partial_cmp(&y.1).unwrap())
            .then(x.2.cmp(&y.2))
    });
    let mut merged: Vec<(usize, f32, f32)> = Vec::with_capacity(rows.len());
    for (s, e, c) in rows {
        match merged.last_mut() {
            Some(last) if last.0 == c => last.2 = last.2.max(e),
            _ => merged.push((c, s, e)),
        }
    }
    merged
}

fn face_ranges(mesh: &Mesh, walk: &Walk) -> Vec<(usize, usize, usize)> {
    let mut out = walk
        .steps
        .iter()
        .map(|s| {
            let [a, b] = mesh.face_facepoints[s.face];
            let (a, b) = (a as usize, b as usize);
            if s.forward {
                (s.face, a, b)
            } else {
                (s.face, b, a)
            }
        })
        .collect::<Vec<_>>();
    out.sort();
    out
}

fn polyline_length(line: &[Point]) -> f64 {
    line.windows(2).map(|w| segment_length(w[0], w[1])).sum()
}

/// the native routine: a structure with a valid width,
/// centerline and profile is not georeferenced exactly when the deck width (float32, compared as
/// double) exceeds the centerline length.
pub fn is_georeferenced(width: f64, centerline: &[Point]) -> bool {
    width <= polyline_length(centerline)
}

fn refuse(s: &Structure, why: impl Into<String>) -> BridgeResult {
    BridgeResult {
        structure: s.id,
        name: s.name.clone(),
        tables: None,
        refused: Some(why.into()),
    }
}

pub fn build(
    input: &Input,
    geometry: &mut dyn FnMut(&Mesh) -> std::rc::Rc<CellGeometry>,
) -> Vec<BridgeResult> {
    input
        .structures
        .iter()
        .filter(|s| s.is_2d_bridge())
        .map(|s| bridge(input, s, geometry))
        .collect()
}

fn bridge(
    input: &Input,
    s: &Structure,
    geometry: &mut dyn FnMut(&Mesh) -> std::rc::Rc<CellGeometry>,
) -> BridgeResult {
    if s.mode != "Bridge Opening" {
        return refuse(
            s,
            format!(
                "mode {:?}: the face rule of \"Bridge Opening (2D)\" is characterised but has no \
                 native fixture",
                s.mode
            ),
        );
    }
    let Some(mesh) = input.mesh(&s.us.area) else {
        return refuse(s, format!("unknown 2D flow area {:?}", s.us.area));
    };
    let Some(raw) = s.line() else {
        return refuse(s, "the centerline does not have exactly one part");
    };
    let width = s.weir_width;
    let upstream = s.upstream_distance;
    if !(width.is_finite() && width > 0.0 && upstream.is_finite() && upstream >= 0.0) {
        return refuse(s, "deck width or upstream distance is missing");
    }
    if !is_georeferenced(f64::from(width), raw) {
        return refuse(
            s,
            format!(
                "not georeferenced (deck width {width} exceeds the centerline length {:.3}): the \
                 deck width would be scaled by the centerline length over the longest profile's \
                 station range, which has no native fixture",
                polyline_length(raw)
            ),
        );
    }
    if s.weir_skew != 0.0 && s.weir_skew.is_finite() && s.weir_skew.abs() <= 45.0 {
        return refuse(
            s,
            format!(
                "skew {}: the skewed offset (atan used where tan is expected, a defect \
                 candidate) has no native fixture",
                s.weir_skew
            ),
        );
    }
    let line = simplify(raw, f64::from(width) / 2.0 / 16.0);
    let line: [Point; 2] = match line.as_slice() {
        [a, b] => [*a, *b],
        _ => {
            return refuse(
                s,
                format!(
                    "the simplified centerline has {} points; offset joins of multi-segment \
                     lines are not reproduced",
                    line.len()
                ),
            );
        }
    };
    for name in [
        "US BR Weir Profile",
        "US BR Lid Profile",
        "DS BR Weir Profile",
        "DS BR Lid Profile",
    ] {
        if s.profile_count(name) == 0 {
            return refuse(s, format!("the {name} is empty"));
        }
    }
    let extended = width + 2.0f32 * upstream;
    let half = f64::from(width) / 2.0;
    let half_extended = f64::from(extended) / 2.0;
    let bd = offset(&line, half, true);
    let bu = offset(&line, half, false);
    let xs2 = offset(&line, half_extended, true);
    let xs3 = offset(&line, half_extended, false);

    let centre_walk = faces_along_polyline(mesh, &line);
    if centre_walk.stopped_early {
        return refuse(s, "the centerline face walk stopped early");
    }
    let deck = [bd[0], bd[1], bu[1], bu[0]];
    let mut cells: BTreeSet<usize> = (0..mesh.real_cells)
        .filter(|&c| point_in_polygon(&deck, mesh.cell_centers[c]))
        .collect();
    let walked: BTreeSet<usize> = centre_walk.steps.iter().map(|st| st.face).collect();
    for &face in &walked {
        for c in mesh.face_cells[face] {
            if c >= 0 {
                cells.insert(c as usize);
            }
        }
    }
    let mut candidates: BTreeSet<usize> = walked.clone();
    for &c in &cells {
        if c < mesh.cell_faces_info.len() {
            candidates.extend(mesh.faces_of_cell(c).iter().map(|f| f[0] as usize));
        }
    }
    let reach = half * 1.02;
    let faces = candidates
        .into_iter()
        .filter(|&face| {
            let count = mesh.face_cells[face]
                .iter()
                .filter(|&&c| c >= 0 && cells.contains(&(c as usize)))
                .count();
            count == 2
                || walked.contains(&face)
                || (count == 1 && nearest_station(&line, face_midside(mesh, face)).0 <= reach)
        })
        .collect::<Vec<_>>();

    let profile = |name: &str| s.profile(input, name);
    let chords = cells
        .iter()
        .map(|&c| {
            let centre = mesh.cell_centers[c];
            let (d1, s1) = nearest_station(&bu, centre);
            let (d2, s2) = nearest_station(&bd, centre);
            let both = d1 < f64::from(width) && d2 < f64::from(width);
            let value = |up: &str, down: &str| {
                let h1 = profile_value(profile(up), s1 as f32);
                let h2 = profile_value(profile(down), s2 as f32);
                if both {
                    ((f64::from(h1) * d2 + f64::from(h2) * d1) / (d1 + d2)) as f32
                } else if d1 < d2 {
                    h1
                } else {
                    h2
                }
            };
            (
                c,
                value("US BR Weir Profile", "DS BR Weir Profile"),
                value("US BR Lid Profile", "DS BR Lid Profile"),
            )
        })
        .collect::<Vec<_>>();

    let geometry = geometry(mesh);
    let us_cells = cells_under_polyline(&geometry, &xs3);
    let ds_cells = cells_under_polyline(&geometry, &xs2);
    let up = us_cells.iter().map(|r| r.0).collect::<BTreeSet<_>>();
    let shared = ds_cells
        .iter()
        .filter(|r| up.contains(&r.0))
        .map(|r| r.0)
        .take(10)
        .collect::<Vec<_>>();
    if !shared.is_empty() {
        return refuse(
            s,
            format!(
                "SAConn Bridge: '{}' this structure is not aligned with the mesh faces (cells \
                 under both cross sections: {shared:?})",
                s.name
            ),
        );
    }
    let bu_walk = faces_along_polyline(mesh, &bu);
    let bd_walk = faces_along_polyline(mesh, &bd);
    let _ = project;
    BridgeResult {
        structure: s.id,
        name: s.name.clone(),
        refused: None,
        tables: Some(BridgeTables {
            structure: s.id,
            mesh: mesh.id,
            faces,
            cells: chords,
            us_cells,
            ds_cells,
            bu_faces: face_ranges(mesh, &bu_walk),
            bd_faces: face_ranges(mesh, &bd_walk),
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn profile_lookup_follows_the_forward_scan() {
        let p = [[0.0f32, 10.0], [10.0, 20.0], [20.0, 0.0]];
        assert_eq!(profile_value(&p, -1.0), 10.0);
        assert_eq!(profile_value(&p, 5.0), 15.0);
        assert_eq!(profile_value(&p, 10.0), 20.0);
        assert_eq!(profile_value(&p, 25.0), 0.0);
    }

    #[test]
    fn offsets_follow_the_left_normal() {
        let line = [[0.0, 0.0], [10.0, 0.0]];
        assert_eq!(offset(&line, 2.0, true), [[0.0, 2.0], [10.0, 2.0]]);
        assert_eq!(offset(&line, 2.0, false), [[0.0, -2.0], [10.0, -2.0]]);
        let up = [[0.0, 0.0], [0.0, 10.0]];
        assert_eq!(offset(&up, 1.0, true), [[-1.0, 0.0], [-1.0, 10.0]]);
    }

    #[test]
    fn simplification_keeps_ends_and_drops_collinear_points() {
        let line = [[0.0, 0.0], [5.0, 0.0001], [5.0, 0.0001], [10.0, 0.0]];
        assert_eq!(simplify(&line, 0.1), vec![[0.0, 0.0], [10.0, 0.0]]);
    }
}
