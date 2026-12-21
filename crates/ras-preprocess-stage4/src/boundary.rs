//! Compile external boundary faces by walking the outside of a 2D mesh.

use std::collections::HashMap;
use std::io::{self, ErrorKind};

use ras_commander_fast_preprocess_hdf::{Area2D, authored_geometry::BoundaryLine};

type Point = [f64; 2];

#[derive(Debug)]
pub struct FaceRow {
    pub face: i32,
    pub first: i32,
    pub last: i32,
    pub start: f32,
    pub end: f32,
}

struct Edge {
    face: i32,
    first: i32,
    last: i32,
    line: Vec<Point>,
    length: f64,
}

/// Order the faces on the exterior arc traversed by the authored BC line.
/// The ghost column of Faces Cell Indexes identifies the exterior faces.
pub fn external_faces(
    line: &BoundaryLine,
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
    walk_boundary(line, &edges)
}

fn walk_boundary(line: &BoundaryLine, edges: &[Edge]) -> io::Result<(f64, Vec<FaceRow>)> {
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
    let start = project(first, edges)?;
    let end = project(last, edges)?;
    if same_station(edges, start, end) {
        return Err(refuse("coincident projected boundary endpoints"));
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
}
