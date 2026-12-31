//! Compile external and internal 2D boundary condition lines against a 2D mesh.

use std::collections::HashMap;
use std::io::{self, ErrorKind};

use ras_commander_fast_preprocess_hdf::{Area2D, PackedTable, authored_geometry::BoundaryLine};

type Point = [f64; 2];

const NET_NAN: f32 = f32::from_bits(0xffc0_0000);

/// HEC-RAS 2D boundary condition line classification (`Geometry/Boundary Condition Lines/Attributes` `Type`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BoundaryKind {
    External,
    Internal,
}

impl BoundaryKind {
    pub fn as_hdf_type(self) -> &'static str {
        match self {
            Self::External => "External",
            Self::Internal => "Internal",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FaceRow {
    pub face: i32,
    pub first: i32,
    pub last: i32,
    pub start: f32,
    pub end: f32,
    pub(crate) station_start: f64,
    pub(crate) station_end: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CellRow {
    pub cell: i32,
    pub start: f32,
    pub end: f32,
}

/// Compiled type, length, and mesh bindings for one 2D boundary condition line.
#[derive(Debug)]
pub struct CompiledBoundary {
    pub kind: BoundaryKind,
    pub length: f64,
    pub external_faces: Vec<FaceRow>,
    pub internal_cells: Vec<CellRow>,
    pub internal_faces: Vec<FaceRow>,
}

struct Edge {
    face: i32,
    first: i32,
    last: i32,
    line: Vec<Point>,
    length: f64,
}

/// Classify a 2D boundary condition line against the 2D flow area's closed perimeter
/// and compute its exact External or Internal mesh bindings. Refuses fail-closed if
/// the line crosses or ambiguously touches the perimeter or fails mesh binding checks.
pub fn compile_boundary_line(
    line: &BoundaryLine,
    perimeter: &[Point],
    area: &Area2D,
    physical: usize,
    fp_faces: &PackedTable<i32, 2>,
) -> io::Result<CompiledBoundary> {
    let kind = classify_boundary_line(line, perimeter)?;
    match kind {
        BoundaryKind::External => {
            let (length, external_faces) = external_faces(line, perimeter, area, physical)?;
            if external_faces.is_empty() {
                return Err(refuse(&format!(
                    "external boundary condition line {:?} bound zero exterior faces",
                    line.name
                )));
            }
            Ok(CompiledBoundary {
                kind,
                length,
                external_faces,
                internal_cells: Vec::new(),
                internal_faces: Vec::new(),
            })
        }
        BoundaryKind::Internal => {
            let (length, internal_cells, internal_faces) =
                internal_bindings(line, area, physical, fp_faces)?;
            Ok(CompiledBoundary {
                kind,
                length,
                external_faces: Vec::new(),
                internal_cells,
                internal_faces,
            })
        }
    }
}

/// Classify a 2D boundary condition line as `External` (outside or hugging the perimeter)
/// or `Internal` (strictly inside the 2D flow area perimeter). Refuses fail-closed on
/// degenerate polylines or lines that cross or ambiguously touch the perimeter.
pub fn classify_boundary_line(
    line: &BoundaryLine,
    perimeter: &[Point],
) -> io::Result<BoundaryKind> {
    if line.points.len() < 2 {
        return Err(refuse(&format!(
            "boundary condition line {:?} has fewer than two vertices",
            line.name
        )));
    }
    if line.points.iter().flatten().any(|v| !v.is_finite()) {
        return Err(refuse(&format!(
            "boundary condition line {:?} has non-finite coordinates",
            line.name
        )));
    }
    let total_len = polyline_length(&line.points);
    if !total_len.is_finite() || total_len <= 0.0 {
        return Err(refuse(&format!(
            "boundary condition line {:?} has zero or non-finite length",
            line.name
        )));
    }
    let ring = closed_ring(perimeter)?;
    let max_coord = ring
        .iter()
        .chain(&line.points)
        .flatten()
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    // Fixed-width 16-character coordinates in .g## text round perimeter-snapped
    // vertices to ~1e-9 relative precision (<= ~0.01 ft on 1e7 state-plane coords).
    let on_perim_tol = (2e-9 * max_coord).max(1e-6);

    let mut has_inside = false;
    let mut has_outside = false;
    let mut has_on_perim = false;
    let mut record = |pt: Point| match locate_point(pt, &ring, on_perim_tol) {
        PointLocation::StrictlyInside => has_inside = true,
        PointLocation::OnPerimeter => has_on_perim = true,
        PointLocation::StrictlyOutside => has_outside = true,
    };

    for &pt in &line.points {
        record(pt);
    }
    for seg in line.points.windows(2) {
        let [a, b] = [seg[0], seg[1]];
        if distance(a, b) == 0.0 {
            continue;
        }
        let seg_box = [
            a[0].min(b[0]) - on_perim_tol,
            a[0].max(b[0]) + on_perim_tol,
            a[1].min(b[1]) - on_perim_tol,
            a[1].max(b[1]) + on_perim_tol,
        ];
        let mut ts = vec![0.0_f64, 1.0_f64];
        for edge in ring.windows(2) {
            let [e0, e1] = [edge[0], edge[1]];
            if e0[0].max(e1[0]) < seg_box[0]
                || e0[0].min(e1[0]) > seg_box[1]
                || e0[1].max(e1[1]) < seg_box[2]
                || e0[1].min(e1[1]) > seg_box[3]
            {
                continue;
            }
            if let Some(t) = segment_crossing_t(a, b, e0, e1, 1e-12) {
                ts.push(t);
            }
            // Include projections of perimeter vertices near the segment so a chord
            // grazing a corner vertex still splits into sub-intervals on both sides.
            for v in [e0, e1] {
                if let Some((t, d)) = project_point_to_segment(v, a, b)
                    && d <= on_perim_tol
                {
                    ts.push(t);
                }
            }
        }
        ts.sort_by(f64::total_cmp);
        for &t in &ts {
            record([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
        }
        for pair in ts.windows(2) {
            if pair[1] - pair[0] <= 1e-12 {
                continue;
            }
            let tm = 0.5 * (pair[0] + pair[1]);
            record([a[0] + tm * (b[0] - a[0]), a[1] + tm * (b[1] - a[1])]);
        }
    }

    match (has_inside, has_outside, has_on_perim) {
        (true, false, false) => Ok(BoundaryKind::Internal),
        (false, true, _) | (false, false, true) => Ok(BoundaryKind::External),
        (true, true, _) => Err(refuse(&format!(
            "boundary condition line {:?} crosses the 2D flow area perimeter (ambiguous External/Internal type)",
            line.name
        ))),
        (true, false, true) => Err(refuse(&format!(
            "boundary condition line {:?} touches the 2D flow area perimeter while entering the interior (ambiguous External/Internal type)",
            line.name
        ))),
        (false, false, false) => Err(refuse(&format!(
            "boundary condition line {:?} could not be classified against the 2D perimeter",
            line.name
        ))),
    }
}

/// Compute `Length`, `Internal Cells`, and `Internal Faces` for an internal 2D BC line.
pub fn internal_bindings(
    line: &BoundaryLine,
    area: &Area2D,
    physical: usize,
    fp_faces: &PackedTable<i32, 2>,
) -> io::Result<(f64, Vec<CellRow>, Vec<FaceRow>)> {
    let total_length = polyline_length(&line.points);
    if !total_length.is_finite() || total_length <= 0.0 {
        return Err(refuse(&format!(
            "internal boundary condition line {:?} has zero or non-finite length",
            line.name
        )));
    }
    let cells = internal_cells(line, area, physical, total_length)?;
    let faces = internal_faces(line, area, physical, fp_faces)?;
    Ok((total_length, cells, faces))
}

/// Trace real 2D cells crossed by an internal boundary condition polyline, returning
/// ordered `(Cell Index, Station Start, Station End)` rows covering `[0, total_length]`.
fn internal_cells(
    line: &BoundaryLine,
    area: &Area2D,
    physical: usize,
    total_length: f64,
) -> io::Result<Vec<CellRow>> {
    let face_cells = area
        .faces_cell_indexes
        .as_ref()
        .ok_or_else(|| refuse("missing Faces Cell Indexes"))?;
    if physical == 0 || physical > area.cells_face_and_orientation.len() {
        return Err(refuse("invalid physical cell count"));
    }
    let fps = &area.facepoints_coordinate;
    let face_fps = &area.faces_facepoint_indexes;
    let perim_table = area.faces_perimeter.as_ref();

    let mut line_box = [
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ];
    let mut max_coord = 1.0_f64;
    for &[x, y] in &line.points {
        line_box[0] = line_box[0].min(x);
        line_box[1] = line_box[1].max(x);
        line_box[2] = line_box[2].min(y);
        line_box[3] = line_box[3].max(y);
        max_coord = max_coord.max(x.abs()).max(y.abs());
    }
    let bbox_margin = (1e-9 * max_coord).max(1e-6);

    // Pre-filter real cells by AABB overlap with the BC polyline.
    let mut candidates: Vec<(usize, [f64; 4], Vec<Point>)> = Vec::new();
    for cell in 0..physical {
        let Some(incident) = area.cells_face_and_orientation.row(cell) else {
            return Err(refuse("missing cell face incidence row"));
        };
        let mut cbox = [
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ];
        for &[face_id, _] in incident {
            let face = face_id as usize;
            let [a, b] = face_fps[face];
            for pt in [fps[a as usize], fps[b as usize]] {
                cbox[0] = cbox[0].min(pt[0]);
                cbox[1] = cbox[1].max(pt[0]);
                cbox[2] = cbox[2].min(pt[1]);
                cbox[3] = cbox[3].max(pt[1]);
            }
            if let Some(internal) = perim_table.and_then(|t| t.row(face)) {
                for &pt in internal {
                    cbox[0] = cbox[0].min(pt[0]);
                    cbox[1] = cbox[1].max(pt[0]);
                    cbox[2] = cbox[2].min(pt[1]);
                    cbox[3] = cbox[3].max(pt[1]);
                }
            }
        }
        if cbox[1] < line_box[0] - bbox_margin
            || cbox[0] > line_box[1] + bbox_margin
            || cbox[3] < line_box[2] - bbox_margin
            || cbox[2] > line_box[3] + bbox_margin
        {
            continue;
        }
        let ring = cell_polygon(cell, incident, face_cells, face_fps, fps, perim_table)?;
        candidates.push((cell, cbox, ring));
    }

    const PARAM_TOL: f64 = 1e-7;
    const BREAK_EPS: f64 = 1e-12;
    let mut merged: Vec<(usize, f64, f64)> = Vec::new();
    let mut base_station = 0.0_f64;

    for seg in line.points.windows(2) {
        let [a, b] = [seg[0], seg[1]];
        let seg_len = distance(a, b);
        if seg_len == 0.0 {
            continue;
        }
        let sbox = [
            a[0].min(b[0]) - bbox_margin,
            a[0].max(b[0]) + bbox_margin,
            a[1].min(b[1]) - bbox_margin,
            a[1].max(b[1]) + bbox_margin,
        ];
        let mut seg_intervals: Vec<(f64, f64, usize)> = Vec::new();

        for (cell, cbox, ring) in &candidates {
            if cbox[1] < sbox[0] || cbox[0] > sbox[1] || cbox[3] < sbox[2] || cbox[2] > sbox[3] {
                continue;
            }
            let mut ts = vec![0.0_f64, 1.0_f64];
            for edge in ring.windows(2) {
                let (lo, hi) = canonical_edge(edge[0], edge[1]);
                if let Some(t) = segment_crossing_t(a, b, lo, hi, BREAK_EPS) {
                    ts.push(t);
                }
            }
            ts.sort_by(f64::total_cmp);
            let mut breaks: Vec<f64> = Vec::with_capacity(ts.len());
            for t in ts {
                if let Some(&last) = breaks.last()
                    && (t - last).abs() <= BREAK_EPS
                {
                    if t == 1.0 {
                        *breaks.last_mut().unwrap() = 1.0;
                    }
                    continue;
                }
                breaks.push(t);
            }
            let mut cell_spans: Vec<(f64, f64)> = Vec::new();
            for pair in breaks.windows(2) {
                let (ta, tb) = (pair[0], pair[1]);
                if tb - ta <= BREAK_EPS {
                    continue;
                }
                let tm = 0.5 * (ta + tb);
                let mid = [a[0] + tm * (b[0] - a[0]), a[1] + tm * (b[1] - a[1])];
                if point_in_polygon(ring, mid) {
                    if let Some(prev) = cell_spans.last_mut()
                        && (ta - prev.1).abs() <= BREAK_EPS
                    {
                        prev.1 = tb;
                    } else {
                        cell_spans.push((ta, tb));
                    }
                }
            }
            for (t0, t1) in cell_spans {
                seg_intervals.push((t0, t1, *cell));
            }
        }

        seg_intervals.sort_by(|x, y| {
            x.0.total_cmp(&y.0)
                .then_with(|| x.1.total_cmp(&y.1))
                .then_with(|| x.2.cmp(&y.2))
        });

        if seg_intervals.is_empty() {
            return Err(refuse(&format!(
                "internal boundary condition line {:?} crosses no real 2D mesh cells",
                line.name
            )));
        }
        if seg_intervals[0].0 > PARAM_TOL {
            return Err(refuse(&format!(
                "internal boundary condition line {:?} start lies outside real 2D mesh cells",
                line.name
            )));
        }
        if 1.0 - seg_intervals.last().unwrap().1 > PARAM_TOL {
            return Err(refuse(&format!(
                "internal boundary condition line {:?} end lies outside real 2D mesh cells",
                line.name
            )));
        }
        for pair in seg_intervals.windows(2) {
            let (prev, next) = (pair[0], pair[1]);
            if next.0 < prev.1 - PARAM_TOL {
                return Err(refuse(&format!(
                    "internal boundary condition line {:?} has ambiguous overlapping cell crossings (cells {} and {})",
                    line.name, prev.2, next.2
                )));
            }
            if next.0 > prev.1 + PARAM_TOL {
                return Err(refuse(&format!(
                    "internal boundary condition line {:?} leaves an uncovered gap between cells {} and {}",
                    line.name, prev.2, next.2
                )));
            }
        }

        let station_tol = 1e-6 * total_length.max(1.0);
        for (idx, &(t0, t1, cell)) in seg_intervals.iter().enumerate() {
            let s0 = if idx == 0 && t0 <= PARAM_TOL {
                base_station
            } else {
                base_station + t0 * seg_len
            };
            let s1 = if idx + 1 == seg_intervals.len() && 1.0 - t1 <= PARAM_TOL {
                base_station + seg_len
            } else {
                base_station + t1 * seg_len
            };
            if let Some(prev) = merged.last_mut()
                && prev.0 == cell
                && (s0 - prev.2).abs() <= station_tol
            {
                prev.2 = s1;
            } else {
                merged.push((cell, s0, s1));
            }
        }
        base_station += seg_len;
    }

    if merged.is_empty() {
        return Err(refuse(&format!(
            "internal boundary condition line {:?} bound zero cells",
            line.name
        )));
    }
    merged[0].1 = 0.0;
    if let Some(last) = merged.last_mut() {
        last.2 = total_length;
    }

    let mut rows = Vec::with_capacity(merged.len());
    for (cell, s0, s1) in merged {
        let start = s0 as f32;
        let end = s1 as f32;
        if !start.is_finite() || !end.is_finite() || end < start {
            return Err(refuse(&format!(
                "internal boundary condition line {:?} produced invalid cell stationing",
                line.name
            )));
        }
        rows.push(CellRow {
            cell: i32::try_from(cell).map_err(|_| refuse("cell index overflow"))?,
            start,
            end,
        });
    }
    Ok(rows)
}

#[derive(Clone, Copy)]
struct PolyProjection {
    segment: usize,
    t: f64,
    distance: f64,
}

impl PolyProjection {
    fn advances(self, other: Self) -> bool {
        self.segment > other.segment || (self.segment == other.segment && self.t > other.t)
    }
}

fn project_onto_polyline(line: &[Point], p: Point) -> PolyProjection {
    let mut best: Option<PolyProjection> = None;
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
            best = Some(PolyProjection {
                segment,
                t,
                distance,
            });
        }
    }
    best.unwrap_or(PolyProjection {
        segment: 0,
        t: 0.0,
        distance: f64::INFINITY,
    })
}

fn nearest_facepoint(facepoints: &[Point], p: Point) -> io::Result<usize> {
    if facepoints.is_empty() {
        return Err(refuse("mesh has no face points"));
    }
    let mut best = (0usize, f64::INFINITY);
    for (i, q) in facepoints.iter().enumerate() {
        let dx = q[0] - p[0];
        let dy = q[1] - p[1];
        let d2 = dx * dx + dy * dy;
        if d2 < best.1 {
            best = (i, d2);
        }
    }
    Ok(best.0)
}

/// Walk the mesh faces along an internal boundary condition line using the native
/// HEC-RAS 7.0.2 `FacesAlongPolyline` same-mesh walk: start at the nearest face point
/// to the first vertex, step along incident faces in stored `FacePoints Face and
/// Orientation` order to the advancing neighbor nearest the full polyline, and stop
/// at the nearest face point to the last vertex. Because the native walk projects
/// candidates against the whole polyline rather than segment-by-segment, a tight
/// U-bend whose start and end snap to adjacent face points steps directly across
/// that connecting edge (while wider bends follow the loop). Refuses fail-closed if
/// any walked face is a perimeter face rather than an interior face between two
/// physical cells.
fn internal_faces(
    line: &BoundaryLine,
    area: &Area2D,
    physical: usize,
    fp_faces: &PackedTable<i32, 2>,
) -> io::Result<Vec<FaceRow>> {
    let fps = &area.facepoints_coordinate;
    let face_fps = &area.faces_facepoint_indexes;
    let face_cells = area
        .faces_cell_indexes
        .as_ref()
        .ok_or_else(|| refuse("missing Faces Cell Indexes"))?;
    if fp_faces.len() != fps.len() {
        return Err(refuse(
            "FacePoints Face and Orientation Info length does not match FacePoints Coordinate",
        ));
    }
    let start = nearest_facepoint(fps, line.points[0])?;
    let end = nearest_facepoint(fps, *line.points.last().unwrap())?;
    let mut current = start;
    let mut position = project_onto_polyline(&line.points, fps[current]);
    let mut rows = Vec::new();
    for _ in 0..=fps.len() {
        if current == end {
            break;
        }
        let Some(incident) = fp_faces.row(current) else {
            return Err(refuse("missing facepoint face incidence row"));
        };
        let mut best: Option<(usize, usize, PolyProjection)> = None;
        for &[face_id, _] in incident {
            let face = face_id as usize;
            let [a, b] = face_fps[face];
            let other = if a as usize == current {
                b as usize
            } else if b as usize == current {
                a as usize
            } else {
                return Err(refuse(
                    "facepoint face incidence does not reference facepoint",
                ));
            };
            let pr = project_onto_polyline(&line.points, fps[other]);
            if pr.advances(position) && best.is_none_or(|(_, _, b)| pr.distance < b.distance) {
                best = Some((face, other, pr));
            }
        }
        let Some((face, other, pr)) = best else {
            break;
        };
        let Some(&[c0, c1]) = face_cells.get(face) else {
            return Err(refuse(&format!(
                "internal boundary condition line {:?} face {face} out of range",
                line.name
            )));
        };
        let is_interior_face =
            c0 >= 0 && (c0 as usize) < physical && c1 >= 0 && (c1 as usize) < physical && c0 != c1;
        if !is_interior_face {
            return Err(refuse(&format!(
                "internal boundary condition line {:?} walks onto perimeter face {face}",
                line.name
            )));
        }
        rows.push(FaceRow {
            face: i32::try_from(face).map_err(|_| refuse("face index overflow"))?,
            first: i32::try_from(current).map_err(|_| refuse("facepoint index overflow"))?,
            last: i32::try_from(other).map_err(|_| refuse("facepoint index overflow"))?,
            start: NET_NAN,
            end: NET_NAN,
            station_start: f64::NAN,
            station_end: f64::NAN,
        });
        current = other;
        position = pr;
    }
    if current != end {
        return Err(refuse(&format!(
            "internal boundary condition line {:?} face walk stopped before reaching end facepoint {end}",
            line.name
        )));
    }
    if rows.is_empty() {
        return Err(refuse(&format!(
            "internal boundary condition line {:?} spans zero internal faces (start and end project to facepoint {start})",
            line.name
        )));
    }
    Ok(rows)
}

fn cell_polygon(
    cell: usize,
    incident: &[[i32; 2]],
    face_cells: &[[i32; 2]],
    face_fps: &[[i32; 2]],
    fps: &[Point],
    perim_table: Option<&PackedTable<f64, 2>>,
) -> io::Result<Vec<Point>> {
    let mut ring = Vec::with_capacity(incident.len() + 1);
    for (k, &[face_id, _]) in incident.iter().enumerate() {
        let face = face_id as usize;
        let [a, b] = face_fps[face];
        let internal = perim_table.and_then(|t| t.row(face)).unwrap_or(&[]);
        if face_cells[face][0] as usize == cell {
            if k == 0 {
                ring.push(fps[a as usize]);
            }
            ring.extend_from_slice(internal);
            ring.push(fps[b as usize]);
        } else {
            if k == 0 {
                ring.push(fps[b as usize]);
            }
            ring.extend(internal.iter().rev().copied());
            ring.push(fps[a as usize]);
        }
    }
    if ring.len() < 4 || ring.first() != ring.last() {
        return Err(refuse("physical cell does not form a closed polygon"));
    }
    Ok(ring)
}

fn closed_ring(perimeter: &[Point]) -> io::Result<Vec<Point>> {
    if perimeter.len() < 3 || perimeter.iter().flatten().any(|v| !v.is_finite()) {
        return Err(refuse("invalid 2D flow area perimeter"));
    }
    let mut ring = perimeter.to_vec();
    if ring.first() != ring.last() {
        ring.push(ring[0]);
    }
    if ring.len() < 4 {
        return Err(refuse(
            "2D flow area perimeter has fewer than three distinct vertices",
        ));
    }
    Ok(ring)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum PointLocation {
    StrictlyInside,
    OnPerimeter,
    StrictlyOutside,
}

fn locate_point(pt: Point, ring: &[Point], tol: f64) -> PointLocation {
    if distance_to_ring(pt, ring) <= tol {
        PointLocation::OnPerimeter
    } else if point_in_polygon(ring, pt) {
        PointLocation::StrictlyInside
    } else {
        PointLocation::StrictlyOutside
    }
}

fn distance_to_ring(pt: Point, ring: &[Point]) -> f64 {
    let mut best = f64::INFINITY;
    for edge in ring.windows(2) {
        let d = project_point_to_segment(pt, edge[0], edge[1])
            .map_or_else(|| distance(pt, edge[0]), |(_, d)| d);
        if d < best {
            best = d;
        }
    }
    best
}

fn project_point_to_segment(pt: Point, a: Point, b: Point) -> Option<(f64, f64)> {
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    let l2 = dx * dx + dy * dy;
    if l2 == 0.0 {
        return None;
    }
    let t = (((pt[0] - a[0]) * dx + (pt[1] - a[1]) * dy) / l2).clamp(0.0, 1.0);
    let q = [a[0] + t * dx, a[1] + t * dy];
    Some((t, distance(pt, q)))
}

/// Half-open ray-casting point-in-polygon over a closed ring (`ring[0] == ring[n-1]`).
fn point_in_polygon(ring: &[Point], pt: Point) -> bool {
    let [x, y] = pt;
    let mut inside = false;
    for edge in ring.windows(2) {
        let [x1, y1] = edge[0];
        let [x2, y2] = edge[1];
        if (y1 > y) != (y2 > y) {
            let xc = x1 + (y - y1) * (x2 - x1) / (y2 - y1);
            if x < xc {
                inside = !inside;
            }
        }
    }
    inside
}

fn canonical_edge(a: Point, b: Point) -> (Point, Point) {
    let key = |p: Point| (p[0].to_bits(), p[1].to_bits());
    if key(a) <= key(b) { (a, b) } else { (b, a) }
}

/// Parametric intersection `t` along segment `p1 -> p2` with segment `q1 -> q2`.
fn segment_crossing_t(p1: Point, p2: Point, q1: Point, q2: Point, eps: f64) -> Option<f64> {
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
    let t = (qpx * sy - qpy * sx) / den;
    let u = (qpx * ry - qpy * rx) / den;
    ((-eps..=1.0 + eps).contains(&t) && (-eps..=1.0 + eps).contains(&u)).then(|| t.clamp(0.0, 1.0))
}

fn polyline_length(points: &[Point]) -> f64 {
    points.windows(2).map(|w| distance(w[0], w[1])).sum()
}

/// Order the faces on the exterior arc traversed by the authored BC line.
/// The ghost column of Faces Cell Indexes identifies the exterior faces.
pub fn external_faces(
    line: &BoundaryLine,
    perimeter: &[Point],
    area: &Area2D,
    physical: usize,
) -> io::Result<(f64, Vec<FaceRow>)> {
    let cells = area
        .faces_cell_indexes
        .as_ref()
        .ok_or_else(|| refuse("missing Faces Cell Indexes"))?;
    let mut edges = Vec::new();
    for (i, (&[_, cell], &[first, last])) in
        cells.iter().zip(&area.faces_facepoint_indexes).enumerate()
    {
        if cell < physical as i32 {
            continue;
        }
        let a = area.facepoints_coordinate[first as usize];
        let b = area.facepoints_coordinate[last as usize];
        let mut points = vec![a, b];
        if let Some(curve) = area.faces_perimeter.as_ref().and_then(|p| p.row(i)) {
            points.splice(1..1, curve.iter().copied());
        }
        let length = points.windows(2).map(|p| distance(p[0], p[1])).sum();
        edges.push(Edge {
            face: i as i32,
            first,
            last,
            line: points,
            length,
        });
    }
    walk_boundary_with_perimeter(line, &edges, Some(perimeter))
}

#[cfg(test)]
fn walk_boundary(line: &BoundaryLine, edges: &[Edge]) -> io::Result<(f64, Vec<FaceRow>)> {
    walk_boundary_with_perimeter(line, edges, None)
}

fn walk_boundary_with_perimeter(
    line: &BoundaryLine,
    edges: &[Edge],
    perimeter: Option<&[Point]>,
) -> io::Result<(f64, Vec<FaceRow>)> {
    let by_start: HashMap<_, _> = edges
        .iter()
        .enumerate()
        .map(|(i, e)| (e.first, i))
        .collect();
    let by_end: HashMap<_, _> = edges.iter().enumerate().map(|(i, e)| (e.last, i)).collect();
    if edges.is_empty() || by_start.len() != edges.len() || by_end.len() != edges.len() {
        return Err(refuse("mesh boundary is empty or branches"));
    }
    let first = *line
        .points
        .first()
        .ok_or_else(|| refuse("missing boundary start"))?;
    let last = *line
        .points
        .last()
        .ok_or_else(|| refuse("missing boundary end"))?;
    let mut start = project(first, edges)?;
    let mut end = project(last, edges)?;
    if same_station(edges, start, end) {
        return Err(refuse("coincident projected boundary endpoints"));
    }
    // Native HEC-RAS projects external BC endpoints against the area's closed CCW
    // perimeter polyline and derives the start/end face offsets by subtracting the
    // containing face's start-point perimeter station. Reproducing that subtraction
    // preserves native binary32 Station Start/End rounding when a BC endpoint lies
    // on a perimeter facepoint.
    if let Some(perim) = perimeter
        && let Ok(ring) = ccw_closed_ring(perim)
    {
        let seg_lens: Vec<f64> = ring.windows(2).map(|w| distance(w[0], w[1])).collect();
        let mut cum = Vec::with_capacity(ring.len());
        cum.push(0.0);
        for &l in &seg_lens {
            cum.push(cum.last().copied().unwrap_or(0.0) + l);
        }
        let p_tot = cum.last().copied().unwrap_or(0.0);
        if p_tot > 0.0 && p_tot.is_finite() {
            refine_offset_from_perimeter(&ring, &seg_lens, &cum, p_tot, edges, first, &mut start);
            refine_offset_from_perimeter(&ring, &seg_lens, &cum, p_tot, edges, last, &mut end);
        }
    }
    let forward = arc(edges, &by_start, start, end, true)?;
    let reverse = arc(edges, &by_end, start, end, false)?;
    // Choose the perimeter arc containing the projected midpoint of the authored
    // boundary line, matching native boundary binding (resolves longer-side and
    // equal-length arcs).
    if let Some(mid_pt) = polyline_midpoint(&line.points)
        && let Ok(mid) = project(mid_pt, edges)
        && !same_station(edges, start, mid)
        && !same_station(edges, end, mid)
    {
        let fwd_mid = arc(edges, &by_start, start, mid, true)?.0;
        let rev_mid = arc(edges, &by_end, start, mid, false)?.0;
        let on_fwd = forward.0.is_finite() && forward.0 > 0.0 && fwd_mid <= forward.0;
        let on_rev = reverse.0.is_finite() && reverse.0 > 0.0 && rev_mid <= reverse.0;
        if on_fwd && !on_rev {
            return Ok(forward);
        }
        if on_rev && !on_fwd {
            return Ok(reverse);
        }
    }
    let (shorter, longer) = if forward.0 < reverse.0 {
        (forward, reverse)
    } else {
        (reverse, forward)
    };
    if !shorter.0.is_finite() || shorter.0 <= 0.0 || shorter.0 == longer.0 {
        return Err(refuse("ambiguous exterior boundary arc"));
    }
    Ok(shorter)
}

fn ccw_closed_ring(perimeter: &[Point]) -> io::Result<Vec<Point>> {
    let mut ring = closed_ring(perimeter)?;
    let [x0, y0] = ring[0];
    let winding = ring
        .windows(2)
        .map(|w| (w[0][0] - x0) * (w[1][1] - y0) - (w[1][0] - x0) * (w[0][1] - y0))
        .sum::<f64>();
    if winding < 0.0 {
        ring.reverse();
    }
    Ok(ring)
}

fn project_onto_perimeter(ring: &[Point], seg_lens: &[f64], cum: &[f64], pt: Point) -> Option<f64> {
    let mut best: Option<(f64, f64)> = None;
    for (k, edge) in ring.windows(2).enumerate() {
        let [a, b] = [edge[0], edge[1]];
        let dx = b[0] - a[0];
        let dy = b[1] - a[1];
        let l2 = dx * dx + dy * dy;
        if l2 == 0.0 {
            continue;
        }
        let t = (((pt[0] - a[0]) * dx + (pt[1] - a[1]) * dy) / l2).clamp(0.0, 1.0);
        let q = [a[0] + t * dx, a[1] + t * dy];
        let d = distance(pt, q);
        if best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, cum[k] + t * seg_lens[k]));
        }
    }
    best.map(|(_, s)| s)
}

fn refine_offset_from_perimeter(
    ring: &[Point],
    seg_lens: &[f64],
    cum: &[f64],
    p_tot: f64,
    edges: &[Edge],
    pt: Point,
    along: &mut Along,
) {
    let edge = &edges[along.edge];
    let Some(s_pt) = project_onto_perimeter(ring, seg_lens, cum, pt) else {
        return;
    };
    let Some(s_edge_start) = project_onto_perimeter(ring, seg_lens, cum, edge.line[0]) else {
        return;
    };
    let mut delta = s_pt - s_edge_start;
    if delta < -0.5 * p_tot {
        delta += p_tot;
    } else if delta > 0.5 * p_tot {
        delta -= p_tot;
    }
    if (delta - along.offset).abs() <= 1e-3 * edge.length.max(1.0) {
        along.offset = delta;
    }
}

fn polyline_midpoint(points: &[Point]) -> Option<Point> {
    if points.len() < 2 {
        return None;
    }
    let total: f64 = points.windows(2).map(|w| distance(w[0], w[1])).sum();
    if total <= 0.0 || !total.is_finite() {
        return None;
    }
    let target = 0.5 * total;
    let mut acc = 0.0;
    for w in points.windows(2) {
        let seg = distance(w[0], w[1]);
        if acc + seg >= target && seg > 0.0 {
            let t = ((target - acc) / seg).clamp(0.0, 1.0);
            return Some([
                w[0][0] + t * (w[1][0] - w[0][0]),
                w[0][1] + t * (w[1][1] - w[0][1]),
            ]);
        }
        acc += seg;
    }
    points.last().copied()
}

fn refuse(message: &str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

fn distance(a: Point, b: Point) -> f64 {
    let [dx, dy] = [b[0] - a[0], b[1] - a[1]];
    (dx * dx + dy * dy).sqrt()
}

#[derive(Clone, Copy)]
struct Along {
    edge: usize,
    offset: f64,
}

fn same_station(edges: &[Edge], a: Along, b: Along) -> bool {
    let vertex = |station: Along| {
        let edge = &edges[station.edge];
        if station.offset == 0.0 {
            Some(edge.first)
        } else if station.offset == edge.length {
            Some(edge.last)
        } else {
            None
        }
    };
    (a.edge == b.edge && a.offset == b.offset)
        || vertex(a)
            .zip(vertex(b))
            .is_some_and(|(first, last)| first == last)
}

/// Map the point to a perimeter station, retaining the containing mesh edge
/// and the distance along its native face polyline.
fn project(point: Point, edges: &[Edge]) -> io::Result<Along> {
    let mut best = None::<(f64, Along)>;
    let resolution = 16.0 * f64::EPSILON * point[0].abs().max(point[1].abs()).max(1.0);
    for (i, edge) in edges.iter().enumerate() {
        let mut station = 0.0;
        for p in edge.line.windows(2) {
            let [dx, dy] = [p[1][0] - p[0][0], p[1][1] - p[0][1]];
            let length2 = dx * dx + dy * dy;
            if length2 == 0.0 {
                continue;
            }
            let mut fraction =
                (((point[0] - p[0][0]) * dx + (point[1] - p[0][1]) * dy) / length2).clamp(0.0, 1.0);
            let length = length2.sqrt();
            if fraction * length <= resolution {
                fraction = 0.0;
            } else if (1.0 - fraction) * length <= resolution {
                fraction = 1.0;
            }
            let along = [p[0][0] + fraction * dx, p[0][1] + fraction * dy];
            let error = distance(along, point);
            let offset = if fraction == 1.0 {
                station + length
            } else {
                station + fraction * length
            };
            if best.is_none_or(|(old, _)| error + resolution < old) {
                best = Some((error, Along { edge: i, offset }));
            }
            station += length;
        }
    }
    best.map(|(_, p)| p)
        .ok_or_else(|| refuse("no finite exterior boundary segments"))
}

fn arc(
    edges: &[Edge],
    next: &HashMap<i32, usize>,
    mut start: Along,
    mut end: Along,
    forward: bool,
) -> io::Result<(f64, Vec<FaceRow>)> {
    let endpoints = |edge: &Edge| {
        if forward {
            (edge.first, edge.last)
        } else {
            (edge.last, edge.first)
        }
    };
    if !forward {
        start.offset = edges[start.edge].length - start.offset;
        end.offset = edges[end.edge].length - end.offset;
    }
    let mut index = start.edge;
    let mut rows = Vec::new();
    let mut station = if start.offset == 0.0 {
        0.0
    } else {
        -start.offset
    };
    for _ in 0..=edges.len() {
        let edge = &edges[index];
        let (first, last) = endpoints(edge);
        let mut finish = station + edge.length;
        if finish == 0.0 {
            finish = 0.0;
        }
        rows.push(FaceRow {
            face: edge.face,
            first,
            last,
            start: station as f32,
            end: finish as f32,
            station_start: station,
            station_end: finish,
        });
        if index == end.edge && (index != start.edge || end.offset > start.offset || rows.len() > 1)
        {
            return Ok((station + end.offset, rows));
        }
        index = *next
            .get(&last)
            .ok_or_else(|| refuse("open boundary traversal"))?;
        station = finish;
    }
    // An endpoint on a different island cannot be bound to this perimeter.
    Ok((f64::INFINITY, Vec::new()))
}

/// Convert a legacy boundary arc to the offset display polyline. The
/// normal is taken from the CCW area perimeter, irrespective of BC direction.
pub fn import_legacy_line(line: &BoundaryLine, perimeter: &[Point]) -> io::Result<BoundaryLine> {
    let mut edges = Vec::new();
    for (i, pair) in perimeter.windows(2).enumerate() {
        let length = distance(pair[0], pair[1]);
        if length > 0.0 {
            edges.push(Edge {
                face: i as i32,
                first: 0,
                last: 0,
                line: pair.to_vec(),
                length,
            });
        }
    }
    if let (Some(&first), Some(&last)) = (perimeter.first(), perimeter.last())
        && first != last
    {
        edges.push(Edge {
            face: edges.len() as i32,
            first: 0,
            last: 0,
            line: vec![last, first],
            length: distance(last, first),
        });
    }
    let projected = |point| -> io::Result<(Along, Point)> {
        let along = project(point, &edges)?;
        let edge = &edges[along.edge];
        let ratio = along.offset / edge.length;
        Ok((
            along,
            [
                edge.line[0][0] + ratio * (edge.line[1][0] - edge.line[0][0]),
                edge.line[0][1] + ratio * (edge.line[1][1] - edge.line[0][1]),
            ],
        ))
    };
    let (a, pa) = projected(line.points[0])?;
    let (b, pb) = projected(
        *line
            .points
            .last()
            .ok_or_else(|| refuse("empty boundary line"))?,
    )?;
    let n = edges.len();
    let stations = edges
        .iter()
        .scan(0.0, |start, edge| {
            let here = *start;
            *start += edge.length;
            Some(here)
        })
        .collect::<Vec<_>>();
    let perimeter_length = stations[n - 1] + edges[n - 1].length;
    let delta = stations[b.edge] + b.offset - stations[a.edge] - a.offset;
    let direct = delta.rem_euclid(perimeter_length);
    let forward = direct <= perimeter_length / 2.0;
    let mut index = a.edge;
    let mut start = pa;
    let mut points = Vec::new();
    for step in 0..=n {
        let edge = &edges[index];
        let hit = index == b.edge && (step > 0 || (b.offset >= a.offset) == forward);
        let end = if hit {
            pb
        } else {
            edge.line[usize::from(forward)]
        };
        if distance(start, end) > 8.0 * f64::EPSILON * start[0].abs().max(start[1].abs()) {
            let dx = edge.line[1][0] - edge.line[0][0];
            let dy = edge.line[1][1] - edge.line[0][1];
            let normal = [dy / edge.length * 10.0, -dx / edge.length * 10.0];
            for p in [start, end] {
                let q = [p[0] + normal[0], p[1] + normal[1]];
                if points.last() != Some(&q) {
                    points.push(q);
                }
            }
        }
        if hit {
            return Ok(BoundaryLine {
                name: line.name.clone(),
                area: line.area.clone(),
                points,
            });
        }
        start = end;
        index = if forward {
            (index + 1) % n
        } else {
            (index + n - 1) % n
        };
    }
    Err(refuse("cannot trace legacy boundary perimeter"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn edges(vertices: &[Point]) -> Vec<Edge> {
        vertices
            .iter()
            .zip(vertices.iter().cycle().skip(1))
            .enumerate()
            .map(|(i, (&start, &end))| Edge {
                face: i as i32,
                first: i as i32,
                last: ((i + 1) % vertices.len()) as i32,
                line: vec![start, end],
                length: distance(start, end),
            })
            .collect()
    }

    #[test]
    fn coincident_stations_are_refused_before_either_walk() {
        let edges = edges(&[[0., 0.], [100., 0.], [100., 72.1], [0., 72.1]]);
        let line = BoundaryLine {
            name: "Loop".into(),
            area: "Area".into(),
            points: vec![[1., 0.], [50., 0.], [1., 0.]],
        };
        assert!(
            walk_boundary(&line, &edges)
                .unwrap_err()
                .to_string()
                .contains("coincident")
        );
        assert!(same_station(
            &edges,
            Along {
                edge: 0,
                offset: 100.0
            },
            Along {
                edge: 1,
                offset: 0.0
            }
        ));
        assert!(!same_station(
            &edges,
            Along {
                edge: 0,
                offset: 99.0
            },
            Along {
                edge: 1,
                offset: 0.0
            }
        ));
    }

    #[test]
    fn legacy_display_offset_can_cross_to_the_other_bank() {
        let perimeter = [
            [0., 0.],
            [30., 0.],
            [30., 30.],
            [19., 30.],
            [19., 8.],
            [11., 8.],
            [11., 30.],
            [0., 30.],
        ];
        let edges = edges(&perimeter);
        let authored = BoundaryLine {
            name: "Right bank".into(),
            area: "Area".into(),
            points: vec![[19., 14.], [19., 23.]],
        };
        let display = import_legacy_line(&authored, &perimeter).unwrap();
        let (_, actual) = walk_boundary(&authored, &edges).unwrap();
        let (_, offset) = walk_boundary(&display, &edges).unwrap();
        assert_eq!(actual.iter().map(|r| r.face).collect::<Vec<_>>(), [3]);
        assert_eq!(offset.iter().map(|r| r.face).collect::<Vec<_>>(), [5]);
    }

    #[test]
    fn walk_boundary_selects_arc_closest_to_authored_midpoint() {
        let edges = edges(&[[0., 0.], [100., 0.], [100., 100.], [0., 100.]]);
        // Endpoints at (90, 0) and (10, 0) sit 80 ft apart along bottom face 0,
        // while the authored polyline runs around the top edge (midpoint at (50, 100)).
        let line = BoundaryLine {
            name: "Long arc".into(),
            area: "Area".into(),
            points: vec![[90., 0.], [100., 100.], [0., 100.], [10., 0.]],
        };
        let (_, rows) = walk_boundary(&line, &edges).unwrap();
        let faces: Vec<i32> = rows.iter().map(|r| r.face).collect();
        assert!(faces.contains(&2), "expected long top arc, got {faces:?}");
    }

    #[test]
    fn classifies_internal_and_external_lines_and_refuses_ambiguous_geometry() {
        let square = [[0., 0.], [100., 0.], [100., 100.], [0., 100.], [0., 0.]];
        let mk = |name: &str, points: Vec<Point>| BoundaryLine {
            name: name.into(),
            area: "Area".into(),
            points,
        };

        assert_eq!(
            classify_boundary_line(&mk("Inside", vec![[20., 50.], [80., 50.]]), &square).unwrap(),
            BoundaryKind::Internal
        );
        assert_eq!(
            classify_boundary_line(&mk("Outside", vec![[-5., 20.], [-5., 80.]]), &square).unwrap(),
            BoundaryKind::External
        );
        assert_eq!(
            classify_boundary_line(&mk("OnEdge", vec![[0., 20.], [0., 80.]]), &square).unwrap(),
            BoundaryKind::External
        );

        // Fixed-width decimal truncation at large projected coordinates (~1e7) can move a
        // perimeter-snapped vertex ~0.001 inside without making the line internal.
        let big = [
            [2_000_000.0, 10_000_000.0],
            [2_001_000.0, 10_000_000.0],
            [2_001_000.0, 10_001_000.0],
            [2_000_000.0, 10_001_000.0],
            [2_000_000.0, 10_000_000.0],
        ];
        assert_eq!(
            classify_boundary_line(
                &mk(
                    "SnappedBig",
                    vec![
                        [2_000_000.0 - 0.0002, 10_000_200.0],
                        [2_000_000.0 + 0.0005, 10_000_800.0],
                    ],
                ),
                &big,
            )
            .unwrap(),
            BoundaryKind::External
        );
        assert_eq!(
            classify_boundary_line(
                &mk(
                    "InternalBig",
                    vec![[2_000_400.0, 10_000_200.0], [2_000_400.0, 10_000_800.0]],
                ),
                &big,
            )
            .unwrap(),
            BoundaryKind::Internal
        );

        // Straddling perimeter (one vertex outside, one inside) must refuse.
        let err = classify_boundary_line(&mk("Cross", vec![[-10., 50.], [50., 50.]]), &square)
            .unwrap_err()
            .to_string();
        assert!(err.contains("crosses"), "unexpected err: {err}");

        // Endpoints on perimeter whose chord cuts across the interior must refuse.
        let err = classify_boundary_line(&mk("Chord", vec![[0., 0.], [100., 100.]]), &square)
            .unwrap_err()
            .to_string();
        assert!(err.contains("touches"), "unexpected err: {err}");

        // Both endpoints outside while segment slices through the interior must refuse.
        let err = classify_boundary_line(&mk("Slice", vec![[-10., 50.], [110., 50.]]), &square)
            .unwrap_err()
            .to_string();
        assert!(err.contains("crosses"), "unexpected err: {err}");

        // Concave U-shape: both endpoints strictly inside, segment crosses outside notch.
        let u_shape = [
            [0., 0.],
            [100., 0.],
            [100., 100.],
            [70., 100.],
            [70., 30.],
            [30., 30.],
            [30., 100.],
            [0., 100.],
            [0., 0.],
        ];
        let err = classify_boundary_line(&mk("JumpNotch", vec![[15., 80.], [85., 80.]]), &u_shape)
            .unwrap_err()
            .to_string();
        assert!(err.contains("crosses"), "unexpected err: {err}");

        // Interior segment grazing a reflex perimeter vertex must refuse consistently,
        // even when neither adjacent sub-interval midpoint lies on the perimeter.
        let reflex = [
            [0., 0.],
            [30., 0.],
            [30., 30.],
            [20., 30.],
            [15., 15.],
            [10., 30.],
            [0., 30.],
            [0., 0.],
        ];
        let err = classify_boundary_line(&mk("ReflexTouch", vec![[5., 15.], [25., 15.]]), &reflex)
            .unwrap_err()
            .to_string();
        assert!(err.contains("touches"), "unexpected err: {err}");
        assert_eq!(
            classify_boundary_line(&mk("BelowReflex", vec![[5., 10.], [25., 10.]]), &reflex)
                .unwrap(),
            BoundaryKind::Internal
        );
        assert_eq!(
            classify_boundary_line(
                &mk(
                    "ExteriorGrazeCorner",
                    vec![[35., 25.], [30., 30.], [25., 35.]]
                ),
                &reflex,
            )
            .unwrap(),
            BoundaryKind::External
        );

        // Degenerate lines must refuse.
        assert!(
            classify_boundary_line(&mk("Zero", vec![[50., 50.], [50., 50.]]), &square).is_err()
        );
        assert!(classify_boundary_line(&mk("OnePt", vec![[50., 50.]]), &square).is_err());
        assert!(
            classify_boundary_line(&mk("NaN", vec![[f64::NAN, 50.], [80., 50.]]), &square).is_err()
        );
    }

    #[test]
    fn perimeter_refined_walk_handles_cw_rings_and_vertex_zero_wrap() {
        let ccw = [[0., 0.], [100., 0.], [100., 100.], [0., 100.]];
        let cw: Vec<Point> = ccw.iter().rev().copied().collect();
        let edges = edges(&ccw);
        // Crosses perimeter vertex 0 in the reverse (CW) direction from (25, 0) to (0, 25).
        let line = BoundaryLine {
            name: "WrapOutlet".into(),
            area: "Area".into(),
            points: vec![[25., -1.], [-1., -1.], [-1., 25.]],
        };
        let (len_ccw, rows_ccw) = walk_boundary_with_perimeter(&line, &edges, Some(&ccw)).unwrap();
        let (len_cw, rows_cw) = walk_boundary_with_perimeter(&line, &edges, Some(&cw)).unwrap();
        assert_eq!(len_ccw, 50.0);
        assert_eq!(len_cw, 50.0);
        assert_eq!(rows_ccw, rows_cw);
        assert_eq!(
            rows_ccw.iter().map(|r| r.face).collect::<Vec<_>>(),
            vec![0, 3]
        );
    }
}
