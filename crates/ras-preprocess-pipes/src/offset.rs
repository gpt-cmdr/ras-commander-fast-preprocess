//! HEC-RAS 7.0.2 conduit offset sides: self-intersection trimming and the plain offset that
//! the mesher falls back to when the co-linear offset fails.
//!
//! Qualified bitwise
//! on the native `sharp-turn` (conduit 110) and `offset-crossing` (conduit 95) fixtures.

use anyhow::{Result, bail, ensure};

use crate::mesh::Vertex;
use crate::shape::Point;

/// Tolerance of the native segment-intersection test.
const TOLERANCE: f64 = 1e-6;
/// Arc subdivision stops once the chord midpoint lies this close to the radius.
const ARC_RATIO: f64 = 0.95;

/// `pow(pow(dx, 2) + pow(dy, 2), 0.5)` through the C runtime, as native.NET does.
///
/// The runtime `pow` is not always the correctly rounded square root, so the exponent is hidden
/// from the optimizer, which would otherwise replace the call with `sqrt`.
pub fn pow_length(dx: f64, dy: f64) -> f64 {
    (dx * dx + dy * dy).powf(std::hint::black_box(0.5))
}

fn sqrt_length(a: [f64; 2], b: [f64; 2]) -> f64 {
    let x = b[0] - a[0];
    let y = b[1] - a[1];
    (x * x + y * y).sqrt()
}

fn xy(p: Vertex) -> Point {
    [p[0], p[1]]
}

/// A crossing found by the native segment test: the XY point (from the unclamped parameter on
/// the first segment) and each segment's M at its clamped parameter.
pub struct Crossing {
    pub point: Point,
    pub m: [f64; 2],
}

/// the native routine with tolerance 1e-6. Parallel and colinear segments never intersect.
pub fn intersect(first: [Vertex; 2], second: [Vertex; 2]) -> Option<Crossing> {
    let [a, b] = first;
    let [c, e] = second;
    let separated = |axis: usize| {
        a[axis].min(b[axis]) - TOLERANCE > c[axis].max(e[axis]) + TOLERANCE
            || c[axis].min(e[axis]) - TOLERANCE > a[axis].max(b[axis]) + TOLERANCE
    };
    if separated(0) || separated(1) {
        return None;
    }
    let [d1x, d1y] = [b[0] - a[0], b[1] - a[1]];
    let [d2x, d2y] = [e[0] - c[0], e[1] - c[1]];
    let denominator = d2y * d1x - d2x * d1y;
    if denominator == 0.0 {
        return None;
    }
    let t1 = (d2x * (a[1] - c[1]) - d2y * (a[0] - c[0])) / denominator;
    let t2 = (d1x * (a[1] - c[1]) - d1y * (a[0] - c[0])) / denominator;
    let inside = |t: f64| -TOLERANCE < t && t < 1.0 + TOLERANCE;
    if !(inside(t1) && inside(t2)) {
        return None;
    }
    let m = |p: Vertex, q: Vertex, t: f64| {
        let t = t.clamp(0.0, 1.0);
        p[2] + t * (q[2] - p[2])
    };
    Some(Crossing {
        point: [a[0] + t1 * d1x, a[1] + t1 * d1y],
        m: [m(a, b, t1), m(c, e, t2)],
    })
}

/// the native routine on one side, in the plain offset's variant.
///
/// For each segment, the farthest later, non-adjacent segment that crosses it wins: the loop
/// between them is cut out and the crossing, with the average of the two segments' M, replaces
/// the segment's end point. Returns the number of trims.
pub fn trim_self_intersections(points: &mut Vec<Vertex>) -> usize {
    if points.len() <= 3 {
        return 0;
    }
    let original_segments = points.len() - 1;
    let mut removed = 0;
    let mut trims = 0;
    let mut i = 0;
    while i + 2 < points.len() {
        // Candidates are every later segment, farthest first, renumbered after earlier trims.
        for original in (2..original_segments).rev() {
            let Some(j) = original.checked_sub(removed) else {
                continue;
            };
            if j < i + 2 || j + 1 >= points.len() {
                continue;
            }
            let Some(crossing) = intersect([points[i], points[i + 1]], [points[j], points[j + 1]])
            else {
                continue;
            };
            let [first, second] = crossing.m;
            points[i + 1] = [crossing.point[0], crossing.point[1], (first + second) / 2.0];
            points.drain(i + 2..=j);
            removed += j - (i + 1);
            trims += 1;
            break;
        }
        i += 1;
    }
    trims
}

/// One side of the plain (fallback) offset, before trimming.
fn plain_side(stream: &[Point], m: &[f64], half: f64, left: bool) -> Vec<Vertex> {
    struct Segment {
        start: Vertex,
        end: Vertex,
        vertex: usize,
    }
    let segments = stream
        .windows(2)
        .enumerate()
        .map(|(k, pair)| {
            let [p, q] = [pair[0], pair[1]];
            let [dx, dy] = [q[0] - p[0], q[1] - p[1]];
            let normal = if dx == 0.0 {
                [(-dy).signum(), 0.0]
            } else if dy == 0.0 {
                [0.0, dx.signum()]
            } else {
                let length = pow_length(dx, dy);
                [-dy / length, dx / length]
            };
            // Left adds half the width times the normal; right subtracts it.
            let shift = |point: Point, mm: f64| -> Vertex {
                if left {
                    [point[0] + half * normal[0], point[1] + half * normal[1], mm]
                } else {
                    [point[0] - half * normal[0], point[1] - half * normal[1], mm]
                }
            };
            Segment {
                start: shift(p, m[k]),
                end: shift(q, m[k + 1]),
                vertex: k,
            }
        })
        .collect::<Vec<_>>();
    let mut side = vec![segments[0].start];
    let mut previous = &segments[0];
    for current in &segments[1..] {
        if xy(current.start) == xy(current.end) {
            continue;
        }
        if let Some(crossing) =
            intersect([previous.start, previous.end], [current.start, current.end])
        {
            let [first, second] = crossing.m;
            side.push([crossing.point[0], crossing.point[1], (first + second) / 2.0]);
        } else {
            side.push(previous.end);
            let center = stream[current.vertex];
            let vertex_m = m[current.vertex];
            append_arc(
                &mut side,
                center,
                half,
                vertex_m,
                xy(previous.end),
                xy(current.start),
                0.0,
            );
        }
        previous = current;
    }
    side.push(previous.end);
    side
}

/// Recursive arc between two offset points around a stream vertex. Each point carries the
/// vertex M.
fn append_arc(
    side: &mut Vec<Vertex>,
    center: Point,
    radius: f64,
    m: f64,
    start: Point,
    finish: Point,
    parent: f64,
) {
    let midpoint = [(start[0] + finish[0]) / 2.0, (start[1] + finish[1]) / 2.0];
    let ratio = sqrt_length(center, midpoint) / radius;
    if ratio != 0.0 && ratio != parent && ratio < ARC_RATIO {
        let scale = 1.0 / ratio;
        let pushed = [
            center[0] + (midpoint[0] - center[0]) * scale,
            center[1] + (midpoint[1] - center[1]) * scale,
        ];
        append_arc(side, center, radius, m, start, pushed, ratio);
        append_arc(side, center, radius, m, pushed, finish, ratio);
    } else {
        side.push([finish[0], finish[1], m]);
    }
}

/// Douglas–Peucker with the native distance (|cross| / chord length) and a strict test.
fn douglas_peucker(points: &[Point], tolerance: f64) -> Vec<Point> {
    fn recurse(points: &[Point], keep: &mut [bool], first: usize, last: usize, tolerance: f64) {
        if last <= first + 1 {
            return;
        }
        let [ax, ay] = points[first];
        let [bx, by] = points[last];
        let [dx, dy] = [bx - ax, by - ay];
        let chord = (dx.powi(2) + dy.powi(2)).sqrt();
        let mut farthest = (f64::NEG_INFINITY, first);
        for (k, &[px, py]) in points.iter().enumerate().take(last).skip(first + 1) {
            let distance = (dx * (py - ay) - dy * (px - ax)).abs() / chord;
            if distance > farthest.0 {
                farthest = (distance, k);
            }
        }
        if farthest.0 > tolerance {
            keep[farthest.1] = true;
            recurse(points, keep, first, farthest.1, tolerance);
            recurse(points, keep, farthest.1, last, tolerance);
        }
    }
    if points.len() < 3 {
        return points.to_vec();
    }
    let mut keep = vec![false; points.len()];
    keep[0] = true;
    *keep.last_mut().unwrap() = true;
    recurse(points, &mut keep, 0, points.len() - 1, tolerance.max(1e-12));
    points
        .iter()
        .zip(keep)
        .filter_map(|(&p, k)| k.then_some(p))
        .collect()
}

/// The plain offset sides `[left, right]` of a connected conduit line, trimmed.
pub fn plain_sides(line: &[Point], width: f64) -> Result<[Vec<Vertex>; 2]> {
    let filtered = douglas_peucker(&douglas_peucker(line, 0.0), 0.0);
    let near = f64::from(0.001f32);
    let mut stream = vec![filtered[0]];
    for &point in &filtered[1..] {
        if sqrt_length(*stream.last().unwrap(), point) >= near {
            stream.push(point);
        }
    }
    let stream = douglas_peucker(&stream, (width * 0.5) / 16.0);
    ensure!(stream.len() >= 2, "conduit line collapses to a point");
    let mut m = vec![0.0];
    for pair in stream.windows(2) {
        let length = pow_length(pair[1][0] - pair[0][0], pair[1][1] - pair[0][1]);
        m.push(m.last().unwrap() + length);
    }
    let half = width * 0.5;
    Ok([true, false].map(|left| {
        let mut side = plain_side(&stream, &m, half, left);
        trim_self_intersections(&mut side);
        side
    }))
}

/// A face station located on a plain side: the point, its segment and fraction.
#[derive(Clone, Copy)]
pub struct Located {
    pub point: Vertex,
    pub segment: usize,
    pub fraction: f64,
}

fn xy_length(side: &[Vertex]) -> f64 {
    let mut total = 0.0;
    for pair in side.windows(2) {
        total += sqrt_length(xy(pair[0]), xy(pair[1]));
    }
    total
}

fn lerp(a: Vertex, b: Vertex, t: f64) -> Vertex {
    std::array::from_fn(|i| a[i] + (b[i] - a[i]) * t)
}

/// The native station lookup on a plain side, scanned from segment 0.
pub fn locate(side: &[Vertex], station: f64) -> Result<Located> {
    let last = side.len() - 2;
    if station <= 0.0 {
        return Ok(Located {
            point: side[0],
            segment: 0,
            fraction: 0.0,
        });
    }
    let length = xy_length(side);
    if station >= length {
        let fraction = station / side[side.len() - 1][2];
        let point = if fraction >= 1.0 {
            side[side.len() - 1]
        } else {
            let target = length * fraction;
            let mut along = 0.0;
            let mut found = side[side.len() - 1];
            for pair in side.windows(2) {
                let segment = sqrt_length(xy(pair[0]), xy(pair[1]));
                if along + segment >= target {
                    found = lerp(pair[0], pair[1], (target - along) / segment);
                    break;
                }
                along += segment;
            }
            found
        };
        let [p, q] = [side[last], side[last + 1]];
        let [dx, dy] = [q[0] - p[0], q[1] - p[1]];
        let squared = pow_length(dx, dy).powi(2);
        return Ok(Located {
            point,
            segment: last,
            fraction: ((point[0] - p[0]) * dx + (point[1] - p[1]) * dy) / squared,
        });
    }
    for (segment, pair) in side.windows(2).enumerate() {
        let [p, q] = [pair[0], pair[1]];
        if p[2] > q[2] {
            bail!("the offset side's M decreases before station {station}");
        }
        if station == p[2] {
            return Ok(Located {
                point: p,
                segment,
                fraction: 0.0,
            });
        }
        if station == q[2] {
            return Ok(Located {
                point: q,
                segment,
                fraction: 1.0,
            });
        }
        if p[2] < station && station < q[2] {
            let fraction = (station - p[2]) / (q[2] - p[2]);
            return Ok(Located {
                point: lerp(p, q, fraction),
                segment,
                fraction,
            });
        }
    }
    bail!("station {station} lies on no segment of the offset side")
}

/// The part of a plain side between two located stations, as a cell ring takes it.
pub fn side_strip(side: &[Vertex], from: Located, to: Located) -> Vec<Vertex> {
    let mut strip = vec![from.point];
    strip.extend(side.iter().take(to.segment + 1).skip(from.segment + 1));
    if to.fraction > 0.0 {
        strip.push(to.point);
    }
    strip
}
