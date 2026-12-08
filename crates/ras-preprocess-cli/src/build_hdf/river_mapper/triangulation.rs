//! Ordered constrained triangulation for the carrier-free witness.

use std::collections::{BTreeMap, BTreeSet};

use anyhow::{Context, Result, bail, ensure};

use super::{XY, cross, delta, distance};

pub(super) type Point = [f64; 4];
pub(super) type Triangle = [usize; 3];
pub(super) type Strip = (Vec<Point>, Vec<Triangle>);
type Edge = [usize; 2];
type Adjacency = BTreeMap<Edge, usize>;

const SUPER_VERTICES: usize = 8;
const NEAR: f64 = 0.1;

pub(super) fn xy(p: Point) -> XY {
    [p[0], p[1]]
}

pub(super) fn near(a: Point, b: Point) -> f64 {
    distance(xy(a), xy(b))
}

fn orientation(a: Point, b: Point, c: Point) -> f64 {
    cross(delta(xy(b), xy(a)), delta(xy(c), xy(a)))
}

fn triangle_edges([a, b, c]: Triangle) -> [Edge; 3] {
    [[a, b], [b, c], [c, a]]
}

fn unordered(a: usize, b: usize) -> Edge {
    [a.min(b), a.max(b)]
}

fn in_circumcircle(triangle: [Point; 3], p: Point) -> bool {
    let [a, b, c] = triangle.map(|v| delta(xy(v), xy(p)));
    let norm = |[x, y]: XY| x * x + y * y;
    let determinant = norm(a) * cross(b, c) - norm(b) * cross(a, c) + norm(c) * cross(a, b);
    if determinant <= 0.0 {
        return false;
    }
    let [a, b, c] = triangle;
    for [first, second] in [[a, b], [b, c], [c, a]] {
        for axis in 0..2 {
            let other = 1 - axis;
            if first[axis] == second[axis]
                && second[axis] == p[axis]
                && !(first[other].min(second[other])..=first[other].max(second[other]))
                    .contains(&p[other])
            {
                return false;
            }
        }
    }
    true
}

fn interpolate(a: Point, b: Point, fraction: f64) -> Point {
    std::array::from_fn(|i| a[i] + fraction * (b[i] - a[i]))
}

fn span_edges(line: &[Point], close: bool) -> impl Iterator<Item = [Point; 2]> + '_ {
    line.windows(2)
        .map(|p| [p[0], p[1]])
        .chain(close.then(|| [line[line.len() - 1], line[0]]))
}

fn adjacency_for(triangles: &[Triangle]) -> Result<Adjacency> {
    let mut adjacency = Adjacency::new();
    for (i, &triangle) in triangles.iter().enumerate() {
        for edge in triangle_edges(triangle) {
            ensure!(
                adjacency.insert(edge, i).is_none(),
                "duplicate directed TIN edge"
            );
        }
    }
    Ok(adjacency)
}

struct Mesh {
    origin: XY,
    points: Vec<Point>,
    triangles: Vec<Triangle>,
    neighbors: Adjacency,
    current: usize,
    perimeter: BTreeSet<Edge>,
}

impl Mesh {
    fn new(perimeter: &[Point], lines: &[Vec<Point>; 3]) -> Result<Self> {
        let (mut low, mut high) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for p in perimeter.iter().chain(lines.iter().flatten()) {
            ensure!(
                p[..2].iter().all(|v| v.is_finite()),
                "nonfinite strip bounds"
            );
            for axis in 0..2 {
                low[axis] = low[axis].min(p[axis]);
                high[axis] = high[axis].max(p[axis]);
            }
        }
        let [dx, dy] = delta(high, low);
        ensure!(dx >= 1.0 && dy >= 1.0, "degenerate strip bounds");
        for (axis, side, other) in [(0, dx, dy), (1, dy, dx)] {
            if side / other < 0.125 {
                let extra = (other * 0.125 - side) * 0.5;
                low[axis] -= extra;
                high[axis] += extra;
            }
        }
        let [x, y] = delta(high, low);
        let margin = x.max(y) * 0.05;
        let [mid_x, mid_y] = [x * 0.5, y * 0.5];
        let points = [
            [mid_x, y + 2.0 * margin],
            [x + margin, y + margin],
            [x + 2.0 * margin, mid_y],
            [x + margin, -margin],
            [mid_x, -2.0 * margin],
            [-margin, -margin],
            [-2.0 * margin, mid_y],
            [-margin, y + margin],
        ]
        .into_iter()
        .map(|[x, y]| [x, y, f64::NAN, f64::NAN])
        .collect();
        let mut triangles = vec![[0, 7, 6], [6, 5, 4], [4, 3, 2], [2, 1, 0]];
        triangles.extend(if high[0] - low[0] > high[1] - low[1] {
            [[0, 6, 4], [0, 4, 2]]
        } else {
            [[0, 6, 2], [6, 4, 2]]
        });
        Ok(Self {
            origin: low,
            points,
            neighbors: adjacency_for(&triangles)?,
            triangles,
            current: 0,
            perimeter: BTreeSet::new(),
        })
    }

    fn normalize(&self, [x, y, z, m]: Point) -> Point {
        [x - self.origin[0], y - self.origin[1], z, m]
    }

    fn locate(&mut self, p: Point) -> Result<usize> {
        let mut prior = None;
        for _ in 0..self.triangles.len() {
            let edges = triangle_edges(self.triangles[self.current]);
            let values = edges.map(|[a, b]| orientation(self.points[a], self.points[b], p));
            let mut choice = 0;
            for i in 1..3 {
                if values[i] < values[choice] {
                    choice = i;
                }
            }
            if values[choice] >= 0.0 {
                return Ok(self.current);
            }
            let [a, b] = edges[choice];
            let next = *self
                .neighbors
                .get(&[b, a])
                .context("point outside seeded TIN")?;
            if prior == Some(next) {
                return Ok(self.current);
            }
            prior = Some(self.current);
            self.current = next;
        }
        bail!("TIN location walk did not converge")
    }

    fn nearest(&self, p: Point, triangle: usize) -> usize {
        self.triangles[triangle]
            .into_iter()
            .min_by(|&a, &b| near(p, self.points[a]).total_cmp(&near(p, self.points[b])))
            .expect("triangle has three vertices")
    }

    fn replace_finite(&mut self, vertex: usize, p: Point) {
        for (old, new) in self.points[vertex][2..].iter_mut().zip(&p[2..]) {
            if new.is_finite() {
                *old = *new;
            }
        }
    }

    fn fill(&mut self, vertex: usize, mut cavity: Vec<usize>) -> Result<()> {
        let deleted = cavity.iter().copied().collect::<BTreeSet<_>>();
        let mut boundary = Vec::new();
        for &i in cavity.iter().rev() {
            for [a, b] in triangle_edges(self.triangles[i]) {
                if self
                    .neighbors
                    .get(&[b, a])
                    .is_none_or(|adj| !deleted.contains(adj))
                {
                    boundary.push([a, b]);
                }
            }
        }
        for &slot in &cavity {
            for edge in triangle_edges(self.triangles[slot]) {
                let previous = self.neighbors.remove(&edge);
                debug_assert_eq!(previous, Some(slot));
            }
        }
        for [a, b] in boundary {
            let triangle = [a, b, vertex];
            let slot = if let Some(slot) = cavity.pop() {
                self.triangles[slot] = triangle;
                slot
            } else {
                let slot = self.triangles.len();
                self.triangles.push(triangle);
                slot
            };
            for edge in triangle_edges(triangle) {
                ensure!(
                    self.neighbors.insert(edge, slot).is_none(),
                    "duplicate directed TIN edge"
                );
            }
        }
        ensure!(
            cavity.is_empty(),
            "insertion failed to replace deleted triangle slots"
        );
        Ok(())
    }

    fn insert(&mut self, p: Point) -> Result<bool> {
        let start = self.locate(p)?;
        let nearest = self.nearest(p, start);
        if near(p, self.points[nearest]) <= NEAR {
            self.replace_finite(nearest, p);
            return Ok(false);
        }
        let vertex = self.points.len();
        self.points.push(p);
        let mut removed = BTreeSet::new();
        let mut cavity = Vec::new();
        let mut scan = vec![start];
        while let Some(i) = scan.pop() {
            if !removed.insert(i) {
                continue;
            }
            cavity.push(i);
            for [a, b] in triangle_edges(self.triangles[i]) {
                if let Some(&next) = self.neighbors.get(&[b, a])
                    && !removed.contains(&next)
                    && in_circumcircle(self.triangles[next].map(|v| self.points[v]), p)
                {
                    scan.push(next);
                }
            }
        }
        self.fill(vertex, cavity)?;
        Ok(true)
    }

    fn seed(&mut self, line: &[Point], closed: bool, max_edge: f64) -> Result<()> {
        for &p in line {
            self.insert(self.normalize(p))?;
        }
        // Subdivisions round in the original coordinate system before translation.
        for [a, b] in span_edges(line, closed) {
            let segments = (near(a, b) / max_edge).ceil();
            ensure!(
                segments.is_finite() && segments <= 1_000.0,
                "invalid TIN subdivision count"
            );
            for i in 1..segments as usize {
                self.insert(self.normalize(interpolate(a, b, i as f64 / segments)))?;
            }
        }
        Ok(())
    }

    fn refine_flat(&mut self, limit: f64) -> Result<()> {
        for _ in 0..4096 {
            let (mut longest, mut center) = (limit, None);
            for &t in &self.triangles {
                if t.iter().any(|&v| v < SUPER_VERTICES) {
                    continue;
                }
                let [a, b, c] = t.map(|v| self.points[v]);
                if !(2..4)
                    .any(|axis| a[axis].is_finite() && a[axis] == b[axis] && b[axis] == c[axis])
                {
                    continue;
                }
                let edge = near(a, b).max(near(b, c)).max(near(c, a));
                if edge > longest {
                    longest = edge;
                    center = Some([
                        (a[0] + b[0] + c[0]) / 3.0,
                        (a[1] + b[1] + c[1]) / 3.0,
                        f64::NAN,
                        f64::NAN,
                    ]);
                }
            }
            let Some(center) = center else { return Ok(()) };
            if !self.insert(center)? {
                return Ok(());
            }
        }
        bail!("flat triangle refinement did not converge")
    }

    fn refine_long(&mut self, limit: f64) -> Result<()> {
        for _ in 0..4096 {
            let mut changed = false;
            for i in 0..self.triangles.len() {
                for side in 0..3 {
                    let [a, b] = triangle_edges(self.triangles[i])[side];
                    if a.min(b) < SUPER_VERTICES {
                        continue;
                    }
                    let (a, b) = (self.points[a], self.points[b]);
                    if near(a, b) > limit {
                        let mut middle = interpolate(a, b, 0.5);
                        middle[2..].fill(f64::NAN);
                        if !self.insert(middle)? {
                            break;
                        }
                        changed = true;
                    }
                }
            }
            if !changed {
                return Ok(());
            }
        }
        bail!("long edge refinement did not converge")
    }

    /// Walk the fan of triangles around the start vertex toward the target.
    fn directed_triangle(&self, mut i: usize, start: usize, end: usize) -> Result<(usize, Edge)> {
        let a = self.points[start];
        let b = self.points[end];
        for _ in 0..self.triangles.len() {
            let t = self.triangles[i];
            let j = t
                .iter()
                .position(|&v| v == start)
                .context("invalid constraint fan")?;
            let [left, right] = [t[(j + 1) % 3], t[(j + 2) % 3]];
            let across = if orientation(a, self.points[left], b) < 0.0 {
                [left, start]
            } else if orientation(a, self.points[right], b) > 0.0 {
                [start, right]
            } else {
                return Ok((i, [left, right]));
            };
            i = *self
                .neighbors
                .get(&across)
                .context("constraint fan crossed the seed boundary")?;
        }
        bail!("constraint fan walk did not converge")
    }

    fn enforce(&mut self, mut a: Point, b: Point, outer: bool) -> Result<()> {
        let i = self.locate(b)?;
        let end = self.nearest(b, i);
        for _ in 0..4096 {
            let i = self.locate(a)?;
            let start = self.nearest(a, i);
            if start == end {
                return Ok(());
            }
            let (row, [left, right]) = self.directed_triangle(i, start, end)?;
            if self.triangles[row].contains(&end) {
                if outer {
                    self.perimeter.insert(unordered(start, end));
                }
                return Ok(());
            }
            let (p, q) = (self.points[start], self.points[end]);
            let (c, d) = (self.points[left], self.points[right]);
            let direction = delta(xy(q), xy(p));
            let across = delta(xy(d), xy(c));
            let offset = delta(xy(p), xy(c));
            let determinant = across[1] * direction[0] - across[0] * direction[1];
            ensure!(determinant != 0.0, "parallel edge during constraint split");
            let fraction = (across[0] * offset[1] - across[1] * offset[0]) / determinant;
            let hit = interpolate(p, q, fraction);
            if let Some(v) = [left, right]
                .into_iter()
                .find(|&v| near(hit, self.points[v]) <= NEAR)
            {
                if outer {
                    self.perimeter.insert(unordered(start, v));
                }
                self.replace_finite(v, hit);
                a = self.points[v];
            } else {
                let vertex = self.points.len();
                self.points.push(hit);
                let adjacent = *self
                    .neighbors
                    .get(&[right, left])
                    .context("open constraint edge")?;
                if self.perimeter.remove(&unordered(left, right)) {
                    for v in [left, right] {
                        self.perimeter.insert(unordered(v, vertex));
                    }
                }
                if outer {
                    self.perimeter.insert(unordered(start, vertex));
                }
                self.fill(vertex, vec![row, adjacent])?;
                a = hit;
            }
        }
        bail!("constraint traversal did not converge")
    }

    fn finish(self) -> Result<Strip> {
        let mut todo = Vec::new();
        let mut outside = vec![false; self.triangles.len()];
        for (i, t) in self.triangles.iter().enumerate() {
            if t.iter().any(|&v| v < SUPER_VERTICES) {
                outside[i] = true;
                todo.push(i);
            }
        }
        while let Some(i) = todo.pop() {
            for [a, b] in triangle_edges(self.triangles[i]) {
                if let Some(&next) = self.neighbors.get(&[b, a])
                    && !outside[next]
                    && !self.perimeter.contains(&unordered(a, b))
                {
                    outside[next] = true;
                    todo.push(next);
                }
            }
        }
        let triangles = self
            .triangles
            .into_iter()
            .zip(outside)
            .filter_map(|(t, outside)| (!outside).then_some(t))
            .collect::<Vec<_>>();
        ensure!(!triangles.is_empty(), "no triangles inside the strip");
        let used = triangles.iter().flatten().copied().collect::<BTreeSet<_>>();
        let mut remap = vec![0; self.points.len()];
        let mut points = Vec::with_capacity(used.len());
        for index in used {
            remap[index] = points.len();
            let [x, y, z, m] = self.points[index];
            points.push([x + self.origin[0], y + self.origin[1], z, m]);
        }
        let triangles = triangles.into_iter().map(|t| t.map(|v| remap[v])).collect();
        Ok((points, triangles))
    }
}

pub(super) fn constrained(
    perimeter: &[Point],
    lines: &[Vec<Point>; 3],
    max_edge: f64,
    max_flat: f64,
) -> Result<Strip> {
    let mut mesh = Mesh::new(perimeter, lines)?;
    mesh.seed(perimeter, true, max_edge)?;
    for line in lines {
        mesh.seed(line, false, max_edge)?;
    }
    mesh.refine_flat(max_flat)?;
    mesh.refine_long(max_edge)?;
    for line in lines {
        for [a, b] in span_edges(line, false) {
            mesh.enforce(mesh.normalize(a), mesh.normalize(b), false)?;
        }
    }
    for [a, b] in span_edges(perimeter, true) {
        mesh.enforce(mesh.normalize(a), mesh.normalize(b), true)?;
    }
    mesh.finish()
}

#[test]
fn constraint_splits_edge_and_reuses_triangle_slots_in_order() -> Result<()> {
    let triangles = vec![[0, 1, 2], [0, 2, 3]];
    let mut mesh = Mesh {
        origin: [0.0, 0.0],
        points: vec![
            [0.0, 0.0, 1.0, -2.0],
            [4.0, 0.0, 1.0, 1.0],
            [4.0, 2.0, 0.0, 2.0],
            [0.0, 2.0, 0.0, -1.0],
        ],
        neighbors: adjacency_for(&triangles)?,
        triangles,
        current: 0,
        perimeter: BTreeSet::new(),
    };
    mesh.enforce(mesh.points[1], mesh.points[3], false)?;
    assert_eq!(mesh.points[4], [2.0, 1.0, 0.5, 0.0]);
    assert_eq!(mesh.triangles, [[3, 0, 4], [2, 3, 4], [0, 1, 4], [1, 2, 4]]);
    assert_eq!(mesh.neighbors, adjacency_for(&mesh.triangles)?);
    Ok(())
}

#[test]
fn insertion_updates_directed_edges_for_reused_and_new_slots() -> Result<()> {
    let points = [
        [0.0, 0.0, 1.0, -2.0],
        [9.0, 0.0, 1.0, 1.0],
        [6.0, 7.0, 0.0, 2.0],
        [0.0, 5.0, 0.0, -1.0],
        [2.0, 2.0, 0.5, 0.0],
        [5.0, 3.0, 0.5, 0.0],
    ];
    let mut mesh = Mesh::new(&points[..4], &Default::default())?;
    for point in points {
        assert!(mesh.insert(mesh.normalize(point))?);
        assert_eq!(mesh.neighbors, adjacency_for(&mesh.triangles)?);
    }
    let triangles = mesh.triangles.clone();
    assert!(!mesh.insert(mesh.normalize(points[4]))?);
    assert_eq!(mesh.triangles, triangles);
    assert_eq!(mesh.neighbors, adjacency_for(&triangles)?);
    Ok(())
}
