//! Planar primitives and the face walk along a polyline.

use std::collections::BTreeMap;

use crate::input::{Mesh, Point};

/// The nearest point of a polyline to a point.
#[derive(Debug, Clone, Copy)]
pub struct Projection {
    /// Segment index (the first minimum wins ties).
    pub segment: usize,
    /// Fraction along the segment, clamped to [0, 1].
    pub t: f64,
    /// Distance from the point to the nearest point.
    pub distance: f64,
    pub point: Point,
}

impl Projection {
    /// Whether `self` lies further along the polyline than `other`.
    pub fn advances(&self, other: &Projection) -> bool {
        self.segment > other.segment || (self.segment == other.segment && self.t > other.t)
    }
}

pub fn project(line: &[Point], p: Point) -> Projection {
    let mut best: Option<Projection> = None;
    for (segment, pair) in line.windows(2).enumerate() {
        let [a, b] = [pair[0], pair[1]];
        let dx = b[0] - a[0];
        let dy = b[1] - a[1];
        let l2 = dx * dx + dy * dy;
        let t = if l2 == 0.0 {
            0.0
        } else {
            (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0)
        };
        let q = [a[0] + t * dx, a[1] + t * dy];
        let distance = (p[0] - q[0]).hypot(p[1] - q[1]);
        if best.is_none_or(|b| distance < b.distance) {
            best = Some(Projection {
                segment,
                t,
                distance,
                point: q,
            });
        }
    }
    best.unwrap_or(Projection {
        segment: 0,
        t: 0.0,
        distance: f64::INFINITY,
        point: p,
    })
}

/// Distance to the nearest point of the polyline and that point's station (float64 sum of the
/// segment lengths before it plus the fraction of its segment).
pub fn nearest_station(line: &[Point], p: Point) -> (f64, f64) {
    let pr = project(line, p);
    let mut station = 0.0;
    for i in 0..pr.segment {
        station += segment_length(line[i], line[i + 1]);
    }
    station += pr.t * segment_length(line[pr.segment], line[pr.segment + 1]);
    (pr.distance, station)
}

pub fn segment_length(a: Point, b: Point) -> f64 {
    (b[0] - a[0]).hypot(b[1] - a[1])
}

/// The face point nearest a point: a sequential strict-less scan, so the first minimum wins.
pub fn nearest_facepoint(mesh: &Mesh, p: Point) -> usize {
    let mut best = (0usize, f64::INFINITY);
    for (i, q) in mesh.facepoints.iter().enumerate() {
        let dx = q[0] - p[0];
        let dy = q[1] - p[1];
        let d = dx * dx + dy * dy;
        if d < best.1 {
            best = (i, d);
        }
    }
    best.0
}

/// One walked face: the face, whether it is traversed from its A point, and the face points.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Step {
    pub face: usize,
    pub forward: bool,
    pub from: usize,
    pub to: usize,
}

/// The walk's start face point and the faces walked.
#[derive(Debug, Clone)]
pub struct Walk {
    pub start: usize,
    pub end: usize,
    pub steps: Vec<Step>,
    /// Whether the walk stopped before reaching the end face point.
    pub stopped_early: bool,
}

impl Walk {
    /// The face points visited: the start, then the far face point of each walked face.
    pub fn facepoints(&self) -> Vec<usize> {
        std::iter::once(self.start)
            .chain(self.steps.iter().map(|s| s.to))
            .collect()
    }
}

/// the native routine, the same-mesh walk of Ras.exe.
///
/// Start at the face point nearest the first vertex. From the current face point, examine each
/// incident face in its stored order, project the face's other face point onto the polyline and
/// accept it only if it advances; among accepted candidates keep the one nearest the polyline
/// (first minimum). Stop at the face point nearest the last vertex.
pub fn faces_along_polyline(mesh: &Mesh, line: &[Point]) -> Walk {
    let start = nearest_facepoint(mesh, line[0]);
    let end = nearest_facepoint(mesh, line[line.len() - 1]);
    let mut current = start;
    let mut position = project(line, mesh.facepoints[current]);
    let mut steps = Vec::new();
    // A walk can never visit more face points than the mesh has.
    for _ in 0..=mesh.facepoints.len() {
        if current == end {
            break;
        }
        let mut best: Option<(usize, usize, Projection)> = None;
        for &[face, _] in mesh.faces_of_facepoint(current) {
            let face = face as usize;
            let [a, b] = mesh.face_facepoints[face];
            let other = if a as usize == current {
                b as usize
            } else {
                a as usize
            };
            let pr = project(line, mesh.facepoints[other]);
            if pr.advances(&position) && best.is_none_or(|(_, _, b)| pr.distance < b.distance) {
                best = Some((face, other, pr));
            }
        }
        let Some((face, other, pr)) = best else {
            break;
        };
        let forward = mesh.face_facepoints[face][0] as usize == current;
        steps.push(Step {
            face,
            forward,
            from: current,
            to: other,
        });
        current = other;
        position = pr;
    }
    Walk {
        start,
        end,
        stopped_early: current != end,
        steps,
    }
}

/// Whether a face lies on the mesh perimeter: one of its cells is missing or a ghost cell.
pub fn is_perimeter_face(mesh: &Mesh, face: usize) -> bool {
    mesh.face_cells[face]
        .iter()
        .any(|&c| c < 0 || c as usize >= mesh.real_cells)
}

/// Where a line end meets its nearest perimeter face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EndFace {
    /// The end projects strictly inside the face: both face points are listed.
    Whole(usize),
    /// The nearest point is this face point: the list starts or ends there.
    Vertex(usize),
}

fn end_face(mesh: &Mesh, faces: &[usize], p: Point) -> Option<EndFace> {
    let mut best: Option<(usize, Projection, usize)> = None;
    for &face in faces {
        let line = mesh.face_polyline(face);
        let pr = project(&line, p);
        if best.is_none_or(|(_, b, _)| pr.distance < b.distance) {
            best = Some((face, pr, line.len()));
        }
    }
    let (face, pr, points) = best?;
    let [a, b] = mesh.face_facepoints[face];
    Some(if pr.segment == 0 && pr.t <= 0.0 {
        EndFace::Vertex(a as usize)
    } else if pr.segment + 2 == points && pr.t >= 1.0 {
        EndFace::Vertex(b as usize)
    } else {
        EndFace::Whole(face)
    })
}

/// The perimeter walk of a two-area connection side.
///
/// Only perimeter faces are walked. The start face is the perimeter face nearest the line's
/// first vertex and the end face the one nearest its last vertex (first minimum in face order).
/// An end face is listed whole when the line end projects strictly inside it; when the nearest
/// point is one of its face points, the list starts or ends at that face point. The perimeter is
/// walked from start to end in the direction with fewer faces: the native direction rule
/// was not established, so a tie is refused.
pub fn perimeter_walk(mesh: &Mesh, line: &[Point]) -> Result<Walk, String> {
    walk_perimeter(mesh, line, false)
}

pub(crate) fn implicit_crest_walk(mesh: &Mesh, line: &[Point]) -> Result<Walk, String> {
    walk_perimeter(mesh, line, true)
}

fn walk_perimeter(mesh: &Mesh, line: &[Point], implicit: bool) -> Result<Walk, String> {
    let faces = (0..mesh.face_facepoints.len())
        .filter(|&f| is_perimeter_face(mesh, f))
        .collect::<Vec<_>>();
    // Ring of perimeter face points: each has exactly two perimeter faces.
    let mut links: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for &f in &faces {
        let [a, b] = mesh.face_facepoints[f];
        links.entry(a as usize).or_default().push((f, b as usize));
        links.entry(b as usize).or_default().push((f, a as usize));
    }
    if links.values().any(|l| l.len() != 2) {
        return Err("the mesh perimeter is not a simple ring of faces".into());
    }
    let first = *links
        .keys()
        .next()
        .ok_or("the mesh has no perimeter faces")?;
    // ring[i] and ring[i + 1] are joined by via[i].
    let mut ring = vec![first];
    let mut via = Vec::new();
    let (mut prev_face, mut current) = links[&first][0];
    via.push(prev_face);
    while current != first {
        if ring.len() >= links.len() {
            return Err("broken perimeter ring".into());
        }
        ring.push(current);
        let &(face, next) = links[&current]
            .iter()
            .find(|(f, _)| *f != prev_face)
            .ok_or("broken perimeter ring")?;
        via.push(face);
        prev_face = face;
        current = next;
    }
    if ring.len() != links.len() {
        return Err("the mesh perimeter has more than one ring".into());
    }
    let m = ring.len() as i64;
    let pos = ring
        .iter()
        .enumerate()
        .map(|(i, &fp)| (fp, i as i64))
        .collect::<BTreeMap<_, _>>();
    let start = end_face(mesh, &faces, line[0]).ok_or("no perimeter face")?;
    let end = end_face(mesh, &faces, line[line.len() - 1]).ok_or("no perimeter face")?;
    // Two projections within one perimeter face give the same face count in either
    // direction. The undrawn crest follows its endpoint order along the face.
    if implicit
        && let (EndFace::Whole(a), EndFace::Whole(b)) = (start, end)
        && a == b
    {
        let face = mesh.face_polyline(a);
        let upstream = project(&face, line[0]);
        let downstream = project(&face, line[line.len() - 1]);
        let us = (upstream.segment, upstream.t);
        let ds = (downstream.segment, downstream.t);
        if us == ds {
            return Err("the undrawn crest endpoints project to the same point".into());
        }
        let forward = us < ds;
        let [first, last] = mesh.face_facepoints[a].map(|p| p as usize);
        let (from, to) = if forward {
            (first, last)
        } else {
            (last, first)
        };
        return Ok(Walk {
            start: from,
            end: to,
            steps: vec![Step {
                face: a,
                forward,
                from,
                to,
            }],
            stopped_early: false,
        });
    }
    let wrap = |p: i64| p.rem_euclid(m);
    // (first, last) ring positions of a whole face along direction `dir`.
    let span = |face: usize, dir: i64| {
        let [a, b] = mesh.face_facepoints[face];
        let (pa, pb) = (pos[&(a as usize)], pos[&(b as usize)]);
        if wrap(pa + dir) == pb {
            (pa, pb)
        } else {
            (pb, pa)
        }
    };
    let route = |dir: i64| {
        let s = match start {
            EndFace::Whole(f) => span(f, dir).0,
            EndFace::Vertex(fp) => pos[&fp],
        };
        let e = match end {
            EndFace::Whole(f) => span(f, dir).1,
            EndFace::Vertex(fp) => pos[&fp],
        };
        (s, wrap((e - s) * dir))
    };
    let forward = route(1);
    let backward = route(-1);
    if forward.1 == backward.1 {
        return Err(format!(
            "both perimeter directions take {} faces (the direction rule was not supported)",
            forward.1
        ));
    }
    let (dir, (s, n)) = if forward.1 < backward.1 {
        (1, forward)
    } else {
        (-1, backward)
    };
    if n == 0 {
        return Err("the perimeter walk has no face".into());
    }
    let mut steps = Vec::with_capacity(n as usize);
    for k in 0..n {
        let p = wrap(s + k * dir);
        let q = wrap(p + dir);
        let face = if dir == 1 {
            via[p as usize]
        } else {
            via[q as usize]
        };
        let from = ring[p as usize];
        steps.push(Step {
            face,
            forward: mesh.face_facepoints[face][0] as usize == from,
            from,
            to: ring[q as usize],
        });
    }
    Ok(Walk {
        start: ring[s as usize],
        end: ring[wrap(s + n * dir) as usize],
        stopped_early: false,
        steps,
    })
}

/// The cell polygon of the native routine: the cell's faces in stored order; a
/// face where the cell is cell A contributes its A point (first face only), its internal points
/// and its B point; where the cell is cell B, its B point (first face only), its internal points
/// reversed and its A point. The list is then reversed and closed with its first point.
pub fn cell_polygon(mesh: &Mesh, cell: usize) -> Vec<Point> {
    let mut ring: Vec<Point> = Vec::new();
    for (k, &[face, _]) in mesh.faces_of_cell(cell).iter().enumerate() {
        let face = face as usize;
        let [a, b] = mesh.face_facepoints[face];
        let [start, count] = mesh.face_perimeter_info[face];
        let internal = &mesh.face_perimeter[start as usize..(start + count) as usize];
        if mesh.face_cells[face][0] as usize == cell {
            if k == 0 {
                ring.push(mesh.facepoints[a as usize]);
            }
            ring.extend_from_slice(internal);
            ring.push(mesh.facepoints[b as usize]);
        } else {
            if k == 0 {
                ring.push(mesh.facepoints[b as usize]);
            }
            ring.extend(internal.iter().rev());
            ring.push(mesh.facepoints[a as usize]);
        }
    }
    ring.reverse();
    if let Some(&p) = ring.first() {
        ring.push(p);
    }
    ring
}

/// the native routine: strict bounding-box rejection, then even-odd counting along a
/// vertical ray with no tolerance. An edge (x1, y1)–(x2, y2) counts when x1 ≤ px < x2 or
/// x2 ≤ px < x1, and py > y1·r + y2·(1 − r) with r = (x2 − px)/(x2 − x1). The ring is closed.
pub fn polygon_contains(ring: &[Point], bbox: [f64; 4], p: Point) -> bool {
    let [px, py] = p;
    if px < bbox[0] || px > bbox[2] || py < bbox[1] || py > bbox[3] {
        return false;
    }
    let mut inside = false;
    for w in ring.windows(2) {
        let [x1, y1] = w[0];
        let [x2, y2] = w[1];
        if (x1 <= px && px < x2) || (x2 <= px && px < x1) {
            let r = (x2 - px) / (x2 - x1);
            if py > y1 * r + y2 * (1.0 - r) {
                inside = !inside;
            }
        }
    }
    inside
}

/// [min x, min y, max x, max y] of a ring.
pub fn bounding_box(ring: &[Point]) -> [f64; 4] {
    ring.iter().fold(
        [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ],
        |[x0, y0, x1, y1], p| [x0.min(p[0]), y0.min(p[1]), x1.max(p[0]), y1.max(p[1])],
    )
}

/// Ray-crossing point-in-polygon (the ring is implicitly closed).
pub fn point_in_polygon(ring: &[Point], p: Point) -> bool {
    let [x, y] = p;
    let mut inside = false;
    let n = ring.len();
    if n == 0 {
        return false;
    }
    let mut j = n - 1;
    for i in 0..n {
        let [xi, yi] = ring[i];
        let [xj, yj] = ring[j];
        if (yi > y) != (yj > y) {
            let xc = xi + (y - yi) * (xj - xi) / (yj - yi);
            if x < xc {
                inside = !inside;
            }
        }
        j = i;
    }
    inside
}

const EPS: f64 = 1e-6;

/// the native routine as characterised: an MBR overlap test with tolerance 1e-6, then the
/// parametric crossing. Segment 1 is the polygon edge, segment 2 the profile; returns the
/// profile parameter, clamped to [0, 1] when it lies within the tolerance outside.
pub fn edge_crossing(p1: Point, p2: Point, q1: Point, q2: Point) -> Option<f64> {
    if p1[0].max(p2[0]) < q1[0].min(q2[0]) - EPS
        || p1[0].min(p2[0]) > q1[0].max(q2[0]) + EPS
        || p1[1].max(p2[1]) < q1[1].min(q2[1]) - EPS
        || p1[1].min(p2[1]) > q1[1].max(q2[1]) + EPS
    {
        return None;
    }
    let rx = p2[0] - p1[0];
    let ry = p2[1] - p1[1];
    let sx = q2[0] - q1[0];
    let sy = q2[1] - q1[1];
    let den = rx * sy - ry * sx;
    if den == 0.0 {
        return None;
    }
    let qpx = q1[0] - p1[0];
    let qpy = q1[1] - p1[1];
    let t1 = (qpx * sy - qpy * sx) / den;
    let t2 = (qpx * ry - qpy * rx) / den;
    let ok = |t: f64| -EPS < t && t < 1.0 + EPS;
    (ok(t1) && ok(t2)).then(|| t2.clamp(0.0, 1.0))
}

/// The crossing of segment p1-p2 with q1-q2 as the fraction along p1-p2 (both inclusive).
pub fn crossing_fraction(p1: Point, p2: Point, q1: Point, q2: Point) -> Option<f64> {
    let rx = p2[0] - p1[0];
    let ry = p2[1] - p1[1];
    let sx = q2[0] - q1[0];
    let sy = q2[1] - q1[1];
    let den = rx * sy - ry * sx;
    if den == 0.0 {
        return None;
    }
    let qpx = q1[0] - p1[0];
    let qpy = q1[1] - p1[1];
    let t1 = (qpx * sy - qpy * sx) / den;
    let t2 = (qpx * ry - qpy * rx) / den;
    ((0.0..=1.0).contains(&t1) && (0.0..=1.0).contains(&t2)).then_some(t1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn undrawn_crest_follows_two_projections_on_one_face() {
        let mesh = Mesh {
            name: "square".into(),
            id: 0,
            real_cells: 1,
            facepoints: vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
            facepoint_is_perimeter: vec![1; 4],
            facepoint_faces_info: vec![],
            facepoint_faces: vec![],
            face_facepoints: vec![[0, 1], [1, 2], [2, 3], [3, 0]],
            face_cells: vec![[0, -1]; 4],
            face_perimeter_info: vec![[0, 0]; 4],
            face_perimeter: vec![],
            cell_centers: vec![],
            cell_faces_info: vec![],
            cell_faces: vec![],
        };
        let crest = [[8.0, -1.0], [2.0, -1.0]];
        assert_eq!(
            implicit_crest_walk(&mesh, &crest).unwrap().facepoints(),
            [1, 0]
        );
        assert!(perimeter_walk(&mesh, &crest).is_err());
    }

    #[test]
    fn containment_is_half_open_along_x_and_strict_in_y() {
        let ring = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
        let bbox = bounding_box(&ring);
        assert!(polygon_contains(&ring, bbox, [0.5, 0.5]));
        // The left edge is inside, the right edge outside (x1 <= px < x2).
        assert!(polygon_contains(&ring, bbox, [0.0, 0.5]));
        assert!(!polygon_contains(&ring, bbox, [1.0, 0.5]));
        // On the bottom edge py > y fails: outside; on the top edge inside.
        assert!(!polygon_contains(&ring, bbox, [0.5, 0.0]));
        assert!(polygon_contains(&ring, bbox, [0.5, 1.0]));
        assert!(!polygon_contains(&ring, bbox, [1.5, 0.5]));
    }
}
