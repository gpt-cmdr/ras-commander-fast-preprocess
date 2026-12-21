//! One-dimensional conduit mesh and the order of its cells and faces.

use anyhow::{Context, Result, ensure};

use crate::input::{Input, Link, distance};
use crate::offset;
use crate::shape::Point;
use crate::volume;

pub type Vertex = [f64; 3];

#[derive(Debug)]
pub struct Face {
    pub link: usize,
    pub station: f32,
    pub cell: [i32; 2],
    pub elevation: f32,
    pub points: [Vertex; 2],
}

#[derive(Debug)]
pub struct Cell {
    pub node: Option<usize>,
    pub link: Option<usize>,
    pub faces: Vec<usize>,
    pub upstream: Vec<usize>,
    pub downstream: Vec<usize>,
    pub rings: Vec<Vec<Vertex>>,
    pub minimum: f32,
}

#[derive(Default, Debug)]
pub struct Mesh {
    pub links: Vec<usize>,
    pub nodes: Vec<usize>,
    pub faces: Vec<Face>,
    pub cells: Vec<Cell>,
}

#[derive(Debug)]
pub struct Hydraulics {
    /// Surface connections for the mesh (radii, effective offsets, stations). Native 7.0.2 builds
    /// the mesh from the **stored** `Node Type` (`Culvert Opening` or `External`) and samples no
    /// terrain there.
    pub horizontal: Vec<bool>,
    /// Surface connections for the node volume tables. Native refreshes the node attributes in
    /// memory from a terrain sample with the modifications applied and builds the tables from
    /// that refresh, which it never writes to a 7.0.2 geometry. The two differ when the stored
    /// type is stale, for example under a terrain modification (native defect P1-7).
    pub volume_horizontal: Vec<bool>,
    pub inverts: Vec<[f32; 2]>,
    pub radii: Vec<[f64; 2]>,
}

impl Hydraulics {
    pub fn new(input: &Input, on_surface: &[bool]) -> Self {
        Self::with_terrain_mods(input, on_surface, false)
    }

    /// `refreshed_mesh` applies correction `hecras-pipe-node-terrain-mods`: the mesh uses the
    /// refreshed node types, as the volume tables do.
    pub fn with_terrain_mods(input: &Input, on_surface: &[bool], refreshed_mesh: bool) -> Self {
        let volume_horizontal = input
            .nodes
            .iter()
            .enumerate()
            .map(|(index, node)| {
                let mut attached = node.connections();
                match (attached.next(), attached.next()) {
                    (Some(link), None) => {
                        node.invert + input.links[link].rise >= node.reference()
                            && (on_surface[index] || node.reference().is_finite())
                    }
                    _ => false,
                }
            })
            .collect::<Vec<_>>();
        let horizontal = if refreshed_mesh {
            volume_horizontal.clone()
        } else {
            input
                .nodes
                .iter()
                .map(|node| node.stored_horizontal)
                .collect()
        };
        let mut inverts = Vec::new();
        let mut radii = Vec::new();
        for link in &input.links {
            inverts.push(std::array::from_fn(|end| {
                if let Some(invert) = link.stored_inverts[end] {
                    return invert;
                }
                let index = link.ends[end];
                let offset = if horizontal[index] {
                    0.0
                } else {
                    link.offsets[end]
                };
                input.nodes[index].invert + offset
            }));
            radii.push(
                link.ends
                    .map(|index| input.nodes[index].radius(horizontal[index])),
            );
        }
        Self {
            horizontal,
            volume_horizontal,
            inverts,
            radii,
        }
    }

    pub fn elevation(&self, input: &Input, link: usize, station: f64) -> f32 {
        volume::elevation(
            station,
            input.links[link].length,
            self.radii[link],
            self.inverts[link],
        )
    }
}

/// A conduit's two offset sides. Native tries the co-linear offset first and falls back to the
/// plain offset ([`offset::plain_sides`]) when it fails. The engine takes the fallback when a
/// co-linear side has a NaN or decreasing M or crosses itself.
enum OffsetLine {
    Colinear {
        sides: [Vec<Vertex>; 2],
        distances: [Vec<f64>; 2],
    },
    Plain {
        sides: [Vec<Vertex>; 2],
    },
}

fn monotonic(side: &[Vertex]) -> bool {
    side.iter().all(|point| point[2].is_finite())
        && side.windows(2).all(|pair| pair[0][2] <= pair[1][2])
}

impl OffsetLine {
    fn new(link: &Link) -> Result<Self> {
        let sides = Self::colinear(link)?;
        if !sides
            .iter()
            .all(|side| monotonic(side) && !offset_crosses(side))
        {
            // Native trims the co-linear sides and then smooths the outside bends; in both
            // native gap fixtures the trimmed sides lose monotonic M and the smoothing throws.
            // Native then builds the plain offset.
            return Ok(Self::Plain {
                sides: offset::plain_sides(&link.points, link.width())?,
            });
        }
        let distances = sides.each_ref().map(|side| {
            let mut distances = vec![0.0];
            for pair in side.windows(2) {
                let dx = pair[1][0] - pair[0][0];
                let dy = pair[1][1] - pair[0][1];
                distances.push(distances.last().unwrap() + offset::pow_length(dx, dy));
            }
            distances
        });
        Ok(Self::Colinear { sides, distances })
    }

    fn colinear(link: &Link) -> Result<[Vec<Vertex>; 2]> {
        let half = link.width() / 2.0;
        let mut pts = Vec::with_capacity(link.points.len());
        for &p in &link.points {
            if pts.last().is_none_or(|&q: &Point| {
                offset::pow_length(p[0] - q[0], p[1] - q[1]) >= f64::from(0.001f32)
            }) {
                pts.push(p);
            }
        }
        ensure!(
            pts.len() >= 2,
            "conduit {:?} collapsed to fewer than 2 points after deduplication",
            link.name
        );
        let mut stations = vec![0.0];
        let mut directions = Vec::with_capacity(pts.len().saturating_sub(1));
        for pair in pts.windows(2) {
            let len = offset::pow_length(pair[1][0] - pair[0][0], pair[1][1] - pair[0][1]);
            stations.push(stations.last().unwrap() + len);
            directions.push([
                (pair[1][0] - pair[0][0]) / len,
                (pair[1][1] - pair[0][1]) / len,
            ]);
        }
        let mut sides = [Vec::new(), Vec::new()];
        for (side, offset) in sides.iter_mut().zip([half, -half]) {
            for (index, (&point, &station)) in pts.iter().zip(&stations).enumerate() {
                let a = directions[index.saturating_sub(1)];
                let b = directions[index.min(directions.len() - 1)];
                let dot = a[0] * b[0] + a[1] * b[1];
                let cross = a[0] * b[1] - a[1] * b[0];
                ensure!(
                    dot > -1.0 + 1e-12,
                    "conduit {:?} has a reversing centerline",
                    link.name
                );
                let na = [-offset * a[1], offset * a[0]];
                let nb = [-offset * b[1], offset * b[0]];
                if index == 0 || index + 1 == stations.len() || cross == 0.0 {
                    side.push([point[0] + na[0], point[1] + na[1], station]);
                    continue;
                }
                let inside = offset * cross > 0.0;
                let sign = if inside { 1.0 } else { -1.0 };
                let previous = pts[index - 1];
                let next = pts[index + 1];
                let displaced =
                    |p: Point, n: Point, sign: f64| [p[0] + sign * n[0], p[1] + sign * n[1]];
                let pa = displaced(previous, na, sign);
                let qa = displaced(point, na, sign);
                let pb = displaced(point, nb, sign);
                let qb = displaced(next, nb, sign);
                let sub = |p: Point, q: Point| [p[0] - q[0], p[1] - q[1]];
                let det = |p: Point, q: Point| p[0] * q[1] - p[1] * q[0];
                let va = sub(qa, pa);
                let vb = sub(qb, pb);
                let d = sub(pb, pa);
                let denom = det(va, vb);
                let t = det(d, vb) / denom;
                let u = det(d, va) / denom;
                let m0 = stations[index - 1] + t * (station - stations[index - 1]);
                let m1 = station + u * (stations[index + 1] - station);
                if inside {
                    let [x, y] = at_fraction(pa, qa, t);
                    side.push([x, y, m0]);
                    side.push([x, y, m1]);
                } else {
                    let incoming =
                        at_fraction(displaced(previous, na, 1.0), displaced(point, na, 1.0), t);
                    let outgoing =
                        at_fraction(displaced(point, nb, 1.0), displaced(next, nb, 1.0), u);
                    let start = displaced(point, na, 1.0);
                    let finish = displaced(point, nb, 1.0);
                    let mut arc = vec![incoming, start];
                    subdivide_arc_by_chord_ratio(&mut arc, point, half, start, finish, 0.95, 0.0);
                    arc.push(finish);
                    arc.push(outgoing);
                    let length: f64 = arc
                        .windows(2)
                        .map(|p| offset::pow_length(p[1][0] - p[0][0], p[1][1] - p[0][1]))
                        .sum();
                    let slope = (m1 - m0) / length;
                    let mut along = 0.0;
                    side.push([incoming[0], incoming[1], m0]);
                    for segment in arc.windows(2) {
                        along += offset::pow_length(
                            segment[1][0] - segment[0][0],
                            segment[1][1] - segment[0][1],
                        );
                        let m = m0 + along * slope;
                        side.push([segment[1][0], segment[1][1], m]);
                    }
                }
            }
        }
        Ok(sides)
    }

    fn face(&self, station: f64) -> Result<[Vertex; 2]> {
        match self {
            Self::Colinear { .. } => Ok(std::array::from_fn(|side| self.point_at(side, station).0)),
            Self::Plain { sides } => Ok([
                offset::locate(&sides[0], station)?.point,
                offset::locate(&sides[1], station)?.point,
            ]),
        }
    }

    fn point_at(&self, side: usize, station: f64) -> (Vertex, f64) {
        let Self::Colinear { sides, distances } = self else {
            unreachable!("only the co-linear offset interpolates by M")
        };
        let line = &sides[side];
        let distances = &distances[side];
        let length = *distances.last().unwrap();
        if station < length {
            return (interpolate(line, station), station);
        }
        // The native station lookup falls back to along-percent sampling when
        // a requested M exceeds the offset side's XY length.
        let along = station / line.last().unwrap()[2] * length;
        let upper = distances
            .partition_point(|&d| d < along)
            .clamp(1, distances.len() - 1);
        let t = ((along - distances[upper - 1]) / (distances[upper] - distances[upper - 1]))
            .clamp(0.0, 1.0);
        let point = lerp(line[upper - 1], line[upper], t);
        (point, point[2])
    }

    fn strip(&self, start: f64, finish: f64) -> Result<Vec<Vertex>> {
        let Self::Colinear { sides, .. } = self else {
            let Self::Plain { sides } = self else {
                unreachable!()
            };
            let segment = |side: &[Vertex]| -> Result<Vec<Vertex>> {
                let from = offset::locate(side, start)?;
                let to = offset::locate(side, finish)?;
                Ok(offset::side_strip(side, from, to))
            };
            let mut ring = segment(&sides[0])?;
            ring.extend(segment(&sides[1])?.into_iter().rev());
            ring.push(ring[0]);
            return Ok(ring);
        };
        let segment = |side: usize| {
            let (first, lower) = self.point_at(side, start);
            let (last, upper) = self.point_at(side, finish);
            std::iter::once(first)
                .chain(
                    sides[side]
                        .iter()
                        .copied()
                        .filter(move |p| lower < p[2] && p[2] < upper),
                )
                .chain(std::iter::once(last))
                .collect::<Vec<_>>()
        };
        let mut ring = segment(0);
        ring.extend(segment(1).into_iter().rev());
        ring.push(ring[0]);
        Ok(ring)
    }
}

// The two colocated mitre points carry different stations but form no XY segment.
fn offset_crosses(side: &[Vertex]) -> bool {
    let segments: Vec<_> = side
        .windows(2)
        .map(|pair| [pair[0], pair[1]].map(|[x, y, _]| [x, y]))
        .filter(|[a, b]| a != b)
        .collect();
    let orientation = |a: Point, b: Point, p: Point| {
        (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
    };
    for (i, &[a, b]) in segments.iter().enumerate() {
        for &[c, d] in &segments[(i + 2).min(segments.len())..] {
            let ab = [orientation(a, b, c), orientation(a, b, d)];
            let cd = [orientation(c, d, a), orientation(c, d, b)];
            if ab[0] * ab[1] < 0.0 && cd[0] * cd[1] < 0.0 {
                return true;
            }
        }
    }
    false
}

fn at_fraction(a: Point, b: Point, fraction: f64) -> Point {
    lerp(a, b, fraction)
}

fn lerp<const N: usize>(a: [f64; N], b: [f64; N], t: f64) -> [f64; N] {
    std::array::from_fn(|i| a[i] + (b[i] - a[i]) * t)
}

/// Recursively bisect an outside-bend arc whenever the chord midpoint's radial distance
/// divided by `radius` falls below `tol` (0.95), projecting the midpoint radially by `1.0 / ratio`.
/// Stops when `ratio <= 0.0` or when `ratio` repeats `prev_ratio` (rounding-limited arc).
fn subdivide_arc_by_chord_ratio(
    out: &mut Vec<Point>,
    center: Point,
    radius: f64,
    start: Point,
    end: Point,
    tol: f64,
    prev_ratio: f64,
) {
    let mid = [
        start[0] + 0.5 * (end[0] - start[0]),
        start[1] + 0.5 * (end[1] - start[1]),
    ];
    let dx = mid[0] - center[0];
    let dy = mid[1] - center[1];
    let dist = offset::pow_length(dx, dy);
    let ratio = dist / radius;
    if ratio < tol && ratio > 0.0 && ratio != prev_ratio {
        let scale = 1.0 / ratio;
        let pushed = [center[0] + dx * scale, center[1] + dy * scale];
        subdivide_arc_by_chord_ratio(out, center, radius, start, pushed, tol, ratio);
        out.push(pushed);
        subdivide_arc_by_chord_ratio(out, center, radius, pushed, end, tol, ratio);
    }
}

fn interpolate(line: &[Vertex], station: f64) -> Vertex {
    let upper = line
        .partition_point(|p| p[2] < station)
        .clamp(1, line.len() - 1);
    let [a, b] = [line[upper - 1], line[upper]];
    let fraction = ((station - a[2]) / (b[2] - a[2])).clamp(0.0, 1.0);
    lerp(a, b, fraction)
}

pub const NAN: f32 = f32::from_bits(0xffc0_0000);
const NAN_M: f64 = f64::from_bits(0xfff8_0000_0000_0000);

impl Mesh {
    pub fn build(input: &Input, name: &str, hydraulic: &Hydraulics) -> Result<Self> {
        let mut mesh = Self::default();
        let mut seen = vec![false; input.nodes.len()];
        let mut offsets = Vec::new();
        let mut ranges = vec![None; input.links.len()];
        for (index, link) in input.links.iter().enumerate() {
            if !link.network.eq_ignore_ascii_case(name) {
                continue;
            }
            mesh.links.push(index);
            for id in link.ends {
                if !std::mem::replace(&mut seen[id], true) {
                    mesh.nodes.push(id);
                }
            }
            if link.instantaneous {
                continue;
            }
            let offset = OffsetLine::new(link)?;
            let radii = link
                .ends
                .map(|id| input.nodes[id].radius(input.nodes[id].stored_horizontal) as f32);
            let counts = link.ends.map(|id| input.nodes[id].count());
            let stations = volume::stations(link.length, link.max_cell, radii, counts)
                .with_context(|| format!("discretizing conduit {:?}", link.name))?;
            let first = mesh.faces.len();
            for station in stations {
                mesh.faces.push(Face {
                    link: index,
                    station,
                    cell: [-1, -1],
                    elevation: hydraulic.elevation(input, index, f64::from(station)),
                    points: offset.face(f64::from(station))?,
                });
            }
            let last = mesh.faces.len() - 1;
            for up in first..last {
                let ds = up + 1;
                let [a, b] = [&mesh.faces[up], &mesh.faces[ds]];
                let minimum = a.elevation.min(b.elevation);
                let rings = vec![offset.strip(f64::from(a.station), f64::from(b.station))?];
                let cell = i32::try_from(mesh.cells.len())?;
                mesh.cells.push(Cell {
                    node: None,
                    link: Some(index),
                    faces: vec![up, ds],
                    upstream: vec![up],
                    downstream: vec![ds],
                    rings,
                    minimum,
                });
                mesh.faces[up].cell[1] = cell;
                mesh.faces[ds].cell[0] = cell;
            }
            ranges[index] = Some((first, last, offsets.len()));
            offsets.push(offset);
        }

        for &id in &mesh.nodes {
            let node = &input.nodes[id];
            let mut upstream = Vec::new();
            let mut downstream = Vec::new();
            let mut pieces = Vec::new();
            let cell = i32::try_from(mesh.cells.len())?;
            for &index in &node.incoming {
                if let Some((_, last, offset)) = ranges[index] {
                    let face = &mut mesh.faces[last];
                    face.cell[1] = cell;
                    upstream.push(last);
                    pieces.push(
                        offsets[offset]
                            .strip(f64::from(face.station), input.links[index].length)?,
                    );
                }
            }
            for &index in &node.outgoing {
                if let Some((first, _, offset)) = ranges[index] {
                    let face = &mut mesh.faces[first];
                    face.cell[0] = cell;
                    downstream.push(first);
                    pieces.push(offsets[offset].strip(0.0, f64::from(face.station))?);
                }
            }
            if pieces.is_empty() {
                continue;
            }
            let mut faces = upstream
                .iter()
                .chain(&downstream)
                .copied()
                .collect::<Vec<_>>();
            if node.stored_horizontal {
                for &index in &node.incoming {
                    if let Some((_, _, offset)) = ranges[index] {
                        let link = &input.links[index];
                        faces.push(mesh.faces.len());
                        downstream.push(mesh.faces.len());
                        mesh.faces.push(Face {
                            link: index,
                            station: link.raw_length as f32,
                            cell: [cell, -1],
                            elevation: node.invert,
                            points: offsets[offset].face(link.length)?,
                        });
                    }
                }
                for &index in &node.outgoing {
                    if let Some((_, _, offset)) = ranges[index] {
                        faces.push(mesh.faces.len());
                        upstream.push(mesh.faces.len());
                        mesh.faces.push(Face {
                            link: index,
                            station: 0.0,
                            cell: [-1, cell],
                            elevation: node.invert,
                            points: offsets[offset].face(0.0)?,
                        });
                    }
                }
            } else {
                let radius = if node.area > 0.0 {
                    node.radius(false)
                } else {
                    node.connections()
                        .map(|index| input.links[index].width())
                        .fold(0.0, f64::max)
                        / 2.0
                };
                pieces.push(
                    circle(node.point, radius)
                        .into_iter()
                        .rev()
                        .map(|[x, y]| [x, y, NAN_M])
                        .collect(),
                );
            }
            let minimum = faces
                .iter()
                .map(|&f| mesh.faces[f].elevation)
                .fold(node.invert, f32::min);
            let rings = union(&pieces).with_context(|| format!("pipe node {:?}", node.name))?;
            mesh.cells.push(Cell {
                node: Some(id),
                link: None,
                faces,
                upstream,
                downstream,
                rings,
                minimum,
            });
        }
        Ok(mesh)
    }
}

pub fn circle(center: Point, radius: f64) -> Vec<Point> {
    let step = (std::f64::consts::TAU / 24.0) as f32;
    let mut angle = 0.0;
    let mut points = Vec::with_capacity(25);
    for _ in 0..24 {
        angle += step;
        let a = f64::from(angle);
        points.push([center[0] + radius * a.cos(), center[1] + radius * a.sin()]);
    }
    points.push(points[0]);
    points
}

fn union(pieces: &[Vec<Vertex>]) -> Result<Vec<Vec<Vertex>>> {
    let pieces = pieces
        .iter()
        .map(|ring| {
            ring.iter()
                .map(|p| [(p[0] * 1000.0) as i64, (p[1] * 1000.0) as i64])
                .collect()
        })
        .collect::<Vec<_>>();
    let rings = ras_commander_fast_preprocess_stage4::mods::integer_polygon_union(&pieces)
        .map_err(anyhow::Error::msg)?;
    let mut result = Vec::new();
    for path in rings {
        let mut ring: Vec<_> = path
            .into_iter()
            .rev()
            .map(|[x, y]| [x as f64 * 0.001, y as f64 * 0.001, NAN_M])
            .collect();
        if let Some(&first) = ring.last() {
            ring.rotate_right(1);
            ring.push(first);
            let length: f64 = ring
                .windows(2)
                .map(|pair| distance([pair[0][0], pair[0][1]], [pair[1][0], pair[1][1]]))
                .sum();
            if polygon_area(&ring).abs() / length >= 0.001 {
                result.push(ring);
            }
        }
    }
    ensure!(!result.is_empty(), "union leaves no pipe node polygon");
    Ok(result)
}

pub fn polygon_area(ring: &[Vertex]) -> f64 {
    let origin = ring[0];
    ring.windows(2)
        .map(|p| {
            (p[0][0] - origin[0]) * (p[1][1] - origin[1])
                - (p[1][0] - origin[0]) * (p[0][1] - origin[1])
        })
        .sum::<f64>()
        / 2.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn subdivide_arc_stops_when_chord_ratio_repeats() {
        let center = [0.0, 0.0];
        let radius = 10.0;
        let start = [10.0, 0.0];
        let end = [0.0, 10.0];
        let mid = [5.0, 5.0];
        let ratio = offset::pow_length(mid[0], mid[1]) / radius;
        let mut out = Vec::new();
        subdivide_arc_by_chord_ratio(&mut out, center, radius, start, end, 0.95, ratio);
        assert!(out.is_empty());
    }
}
