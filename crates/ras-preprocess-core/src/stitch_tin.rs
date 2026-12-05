//! Terrain stitch TIN: the constrained Delaunay triangulation RAS Mapper builds across
//! terrain-source edges, and its rasterization onto a sample grid.
//!
//! A registered terrain marks, per render block, the block sides that face missing or
//! lower-priority data ("stitch edges", mask bits 1-4). When a resample visits more than one
//! stitch edge, native HEC-RAS 7.0.1 triangulates the edges' end points, enforces every edge as
//! a constrained edge, deletes the triangles that touch the enclosing octagon, that span more
//! than about two render blocks, or that lie on the data side of an edge, and then rasterizes
//! the remaining triangles over the grid. Every grid pixel whose centre a triangle covers takes
//! the triangle's planar elevation, overwriting the value the sources gave it. This fills the
//! gap between two terrain sources and pixels no source covers.
//!
//! This module is the I/O-free port. [`build_stitch_tin`] is the Stage 4 builder, and
//! [`Tin::rasterize`] is the native triangle scan (the native routine).
//! [`Tin::from_stored`] wraps a triangulation stored in `Terrain.hdf` (`Stitch TIN Points`,
//! `Stitch TIN Triangles`), which Stage 1 face profiles use. Everything is binary64 in the native operation order; the
//! `Math.Pow` distances go through [`crate::dotnet::math_pow`].
//!
//! Native quirks kept on purpose: insertion-hole bookkeeping that reuses deleted triangle slots
//! in stack (last-in, first-out) order, edge flags that persist across loop iterations, and the
//! clockwise/counter-clockwise deletion sweep that continues from where the clockwise sweep
//! stopped. Inputs whose native run would throw (collinear circumcircle, walking off the
//! triangulation) return [`StitchTinError`] instead.

use crate::dotnet::math_pow;
use crate::polygon_raster::RasterGrid;

/// Number of octagon "super" points the factory starts.
pub const SUPER_POINT_COUNT: i32 = 8;

/// Near-point tolerance of the Stage 4 stitch TIN.
pub const STAGE4_TOLERANCE: f64 = 0.01;

/// A TIN vertex: position, elevation and measure (the native point type). Stitch points carry the render
/// block's corner elevation in `z` and the render-block size in `m`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TinPoint {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub m: f64,
}

impl TinPoint {
    pub const fn new(x: f64, y: f64, z: f64, m: f64) -> Self {
        Self { x, y, z, m }
    }

    /// `the native point type(x, y)`: elevation and measure undefined.
    const fn xy(x: f64, y: f64) -> Self {
        Self {
            x,
            y,
            z: f64::NAN,
            m: f64::NAN,
        }
    }

    #[inline]
    fn translate(self, d: TinPoint) -> Self {
        Self {
            x: self.x + d.x,
            y: self.y + d.y,
            z: self.z + d.z,
            m: self.m + d.m,
        }
    }

    /// the native routine: `Pow(Pow(dx, 2) + Pow(dy, 2), 0.5)`.
    #[inline]
    fn distance_to(&self, o: &TinPoint) -> f64 {
        math_pow(
            math_pow(self.x - o.x, 2.0) + math_pow(self.y - o.y, 2.0),
            0.5,
        )
    }

    /// the native routine: `Sqrt(Pow(dx, 2) + Pow(dy, 2))`.
    #[inline]
    fn distance_to_xy(&self, px: f64, py: f64) -> f64 {
        (math_pow(self.x - px, 2.0) + math_pow(self.y - py, 2.0)).sqrt()
    }

    /// the native routine, edges inclusive.
    #[inline]
    fn close_to_xy(&self, px: f64, py: f64, distance: f64) -> bool {
        let dx = (self.x - px).abs();
        if dx > distance {
            return false;
        }
        let dy = (self.y - py).abs();
        if dy > distance {
            return false;
        }
        !((math_pow(dx, 2.0) + math_pow(dy, 2.0)).sqrt() > distance)
    }

    #[inline]
    fn close_to(&self, p: &TinPoint, distance: f64) -> bool {
        self.close_to_xy(p.x, p.y, distance)
    }
}

/// A directed stitch edge (the native segment type). Native orients stitch edges clockwise around the data
/// block, so the data lies on the right of `a → b`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StitchSegment {
    pub a: TinPoint,
    pub b: TinPoint,
}

impl StitchSegment {
    #[inline]
    fn translate(self, d: TinPoint) -> Self {
        Self {
            a: self.a.translate(d),
            b: self.b.translate(d),
        }
    }

    #[inline]
    fn has_z(&self) -> bool {
        !self.a.z.is_nan() & !self.b.z.is_nan()
    }

    #[inline]
    fn has_m(&self) -> bool {
        !self.a.m.is_nan() & !self.b.m.is_nan()
    }

    /// the native routine.
    fn point_at_fraction(&self, t: f64) -> TinPoint {
        TinPoint {
            x: self.a.x + t * (self.b.x - self.a.x),
            y: self.a.y + t * (self.b.y - self.a.y),
            z: if self.has_z() {
                self.a.z + t * (self.b.z - self.a.z)
            } else {
                f64::NAN
            },
            m: if self.has_m() {
                self.a.m + t * (self.b.m - self.a.m)
            } else {
                f64::NAN
            },
        }
    }

    fn mbr_overlaps(&self, s: &StitchSegment, tol: f64) -> bool {
        let (max_x, min_x) = (self.a.x.max(self.b.x), self.a.x.min(self.b.x));
        let (max_y, min_y) = (self.a.y.max(self.b.y), self.a.y.min(self.b.y));
        let (s_max_x, s_min_x) = (s.a.x.max(s.b.x), s.a.x.min(s.b.x));
        let (s_max_y, s_min_y) = (s.a.y.max(s.b.y), s.a.y.min(s.b.y));
        !(max_x + tol < s_min_x
            || min_x - tol > s_max_x
            || min_y - tol > s_max_y
            || max_y + tol < s_min_y)
    }

    /// the native routine: `t1` (and `t2`) are
    /// only assigned when the bounding boxes overlap and the lines are not parallel, as native.
    fn intersects(&self, s: &StitchSegment, t1: &mut f64, t2: &mut f64, eps: f64) -> bool {
        if !self.mbr_overlaps(s, eps) {
            return false;
        }
        let n = self.b.x - self.a.x;
        let n2 = self.b.y - self.a.y;
        let n3 = s.b.x - s.a.x;
        let n4 = s.b.y - s.a.y;
        let n5 = n4 * n - n3 * n2;
        if n5 == 0.0 {
            return false;
        }
        let n6 = self.a.y - s.a.y;
        let n7 = self.a.x - s.a.x;
        *t1 = (n3 * n6 - n4 * n7) / n5;
        *t2 = (n * n6 - n2 * n7) / n5;
        if *t1 >= 0.0 && *t1 <= 1.0 && *t2 >= 0.0 && *t2 <= 1.0 {
            return true;
        }
        if *t1 > -eps && *t1 < 1.0 + eps && *t2 > -eps && *t2 < 1.0 + eps {
            *t1 = t1.clamp(0.0, 1.0);
            *t2 = t2.clamp(0.0, 1.0);
            return true;
        }
        false
    }

    /// the native routine (perpendicular distance, or to the nearer end).
    fn distance_to_point(&self, p: &TinPoint) -> f64 {
        let length = self.a.distance_to(&self.b);
        if length == 0.0 {
            return self.a.distance_to_xy(p.x, p.y);
        }
        let n = p.x - self.a.x;
        let n2 = p.y - self.a.y;
        let n3 = ((self.b.x - self.a.x) * n + (self.b.y - self.a.y) * n2) / length;
        if n3 < 0.0 {
            return self.a.distance_to_xy(p.x, p.y);
        }
        if n3 > length {
            return self.b.distance_to_xy(p.x, p.y);
        }
        let n4 = self.a.distance_to_xy(p.x, p.y);
        let n5 = n4 * n4 - n3 * n3;
        if n5 > 0.0 { n5.sqrt() } else { 0.0 }
    }
}

/// Why a native run would have thrown.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StitchTinError {
    /// A circumcircle of three collinear points was requested.
    Collinear,
    /// A point location or edge walk left the triangulation.
    OffTriangulation(&'static str),
    /// A walk did not terminate within the safety bound (native would loop forever).
    NoProgress(&'static str),
}

impl std::fmt::Display for StitchTinError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Collinear => write!(f, "stitch TIN: collinear circumcircle"),
            Self::OffTriangulation(w) => write!(f, "stitch TIN: {w} left the triangulation"),
            Self::NoProgress(w) => write!(f, "stitch TIN: {w} did not terminate"),
        }
    }
}

impl std::error::Error for StitchTinError {}

/// A finished triangulation: vertices and counter-clockwise or clockwise triangles (native order
/// is kept; [`Tin::rasterize`] does not depend on winding).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Tin {
    pub points: Vec<TinPoint>,
    pub triangles: Vec<[i32; 3]>,
}

impl Tin {
    /// A stored triangulation (`Terrain/Stitch TIN Points` `[x, y, z, m]` and
    /// `Terrain/Stitch TIN Triangles` `[p0, p1, p2]`), as Stage 1 reads it.
    pub fn from_stored(points: Vec<TinPoint>, triangles: Vec<[i32; 3]>) -> Self {
        Self { points, triangles }
    }

    pub fn triangle_count(&self) -> usize {
        self.triangles.len()
    }

    /// The three vertices of triangle `t`.
    pub fn triangle_points(&self, t: usize) -> [TinPoint; 3] {
        let [a, b, c] = self.triangles[t];
        [
            self.points[a as usize],
            self.points[b as usize],
            self.points[c as usize],
        ]
    }

    /// `[min_x, max_x, min_y, max_y]` of the vertices the triangles use, or `None`.
    pub fn extent(&self) -> Option<[f64; 4]> {
        let mut e: Option<[f64; 4]> = None;
        for tri in &self.triangles {
            for &p in tri {
                let q = self.points[p as usize];
                e = Some(match e {
                    None => [q.x, q.x, q.y, q.y],
                    Some([a, b, c, d]) => [a.min(q.x), b.max(q.x), c.min(q.y), d.max(q.y)],
                });
            }
        }
        e
    }

    /// the native routine: every pixel whose centre a triangle covers
    /// takes the triangle plane's elevation (binary64, rounded to binary32), in triangle order,
    /// overwriting what was there. Returns whether any pixel was set.
    pub fn rasterize(&self, grid: &RasterGrid, values: &mut [f32]) -> bool {
        let Some([min_x, max_x, min_y, max_y]) = self.extent() else {
            return false;
        };
        if !grid.overlaps(min_x, max_x, min_y, max_y) {
            return false;
        }
        let mut set = false;
        for t in 0..self.triangles.len() {
            let [p0, p1, p2] = self.triangle_points(t);
            compute_cells_z(grid, p0, p1, p2, |n, z| {
                values[n] = z;
                set = true;
            });
        }
        set
    }

    /// Planar elevation of triangle `t` at `(x, y)` (the native routine.Z` from its three vertices).
    pub fn plane_z(&self, t: usize, x: f64, y: f64) -> f64 {
        let [p0, p1, p2] = self.triangle_points(t);
        Plane::through(p0, p1, p2).z(x, y)
    }
}

/// the native routine (elevation part).
#[derive(Clone, Copy, Debug)]
struct Plane {
    a: f64,
    b: f64,
    c: f64,
    d: f64,
}

impl Plane {
    fn through(p0: TinPoint, p1: TinPoint, p2: TinPoint) -> Self {
        let (d1x, d1y, d1z) = (p1.x - p0.x, p1.y - p0.y, p1.z - p0.z);
        let (d2x, d2y, d2z) = (p2.x - p0.x, p2.y - p0.y, p2.z - p0.z);
        let a = d1y * d2z - d1z * d2y;
        let b = d1z * d2x - d1x * d2z;
        let c = d1x * d2y - d1y * d2x;
        let d = (0.0 - a) * p0.x - b * p0.y - c * p0.z;
        Self { a, b, c, d }
    }

    #[inline]
    fn z(&self, x: f64, y: f64) -> f64 {
        if self.c == 0.0 {
            return 0.0;
        }
        (0.0 - self.d - self.a * x - self.b * y) / self.c
    }

    #[inline]
    fn dz_dx(&self) -> f64 {
        (0.0 - self.a) / self.c
    }
}

/// the native routine.
fn sort3_by_y(a: &mut TinPoint, b: &mut TinPoint, c: &mut TinPoint) {
    if !(a.y <= b.y) || !(b.y <= c.y) {
        if a.y <= c.y && c.y <= b.y {
            std::mem::swap(b, c);
        } else if b.y <= a.y && a.y <= c.y {
            std::mem::swap(a, b);
        } else if b.y <= c.y && c.y <= a.y {
            std::mem::swap(a, b);
            std::mem::swap(b, c);
        } else if c.y <= a.y && a.y <= b.y {
            std::mem::swap(a, b);
            std::mem::swap(a, c);
        } else {
            std::mem::swap(a, c);
        }
    }
}

/// the native routine: the scanline fill over pixel-centre rows.
pub fn compute_cells_z(
    g: &RasterGrid,
    mut p0: TinPoint,
    mut p1: TinPoint,
    mut p2: TinPoint,
    mut fill: impl FnMut(usize, f32),
) {
    if (p0.x < g.min_x && p1.x < g.min_x && p2.x < g.min_x)
        || (p0.x > g.max_x && p1.x > g.max_x && p2.x > g.max_x)
        || (p0.y < g.min_y && p1.y < g.min_y && p2.y < g.min_y)
        || (p0.y > g.max_y && p1.y > g.max_y && p2.y > g.max_y)
    {
        return;
    }
    let plane = Plane::through(p0, p1, p2);
    let num = plane.dz_dx() * g.cell_size;
    sort3_by_y(&mut p0, &mut p1, &mut p2);
    if p0.y == p2.y {
        return;
    }
    let first_row = if p2.y > g.max_y {
        0
    } else {
        let mut r = g.row(p2.y);
        if p2.y < g.cell_center_y(r) {
            r += 1;
        }
        r
    };
    let last_row = if p0.y < g.min_y {
        g.rows - 1
    } else {
        let mut r = g.row(p0.y);
        if p0.y > g.cell_center_y(r) {
            r -= 1;
        }
        r
    };
    if first_row > last_row {
        return;
    }
    let num4 = (p2.x - p0.x) / (p2.y - p0.y);
    let num5 = (p2.x - p1.x) / (p2.y - p1.y);
    let num6 = (p1.x - p0.x) / (p1.y - p0.y);
    let num7 = num4 * g.cell_size;
    let num8 = num5 * g.cell_size;
    let num9 = num6 * g.cell_size;
    let mut num10 = g.cell_center_y(first_row);
    let mut num11 = p2.x + num4 * (num10 - p2.y);
    let mut num12 = p2.x + num5 * (num10 - p2.y);
    let mut num13 = p1.x + num6 * (num10 - p1.y);
    for i in first_row..=last_row {
        let base = i as i64 * g.cols as i64;
        let mut n = num11;
        let mut n2 = if !(num10 > p1.y) && !num13.is_nan() {
            num13
        } else {
            num12
        };
        if n > n2 {
            std::mem::swap(&mut n, &mut n2);
        }
        let mut c0 = g.col(n);
        if g.cell_center_x(c0) < n {
            c0 += 1;
        }
        let mut c1 = g.col(n2);
        if g.cell_center_x(c1) > n2 {
            c1 -= 1;
        }
        if c1 >= 0 && c0 < g.cols {
            if c0 < 0 {
                c0 = 0;
            }
            if c1 >= g.cols {
                c1 = g.cols - 1;
            }
            let x = g.cell_center_x(c0);
            let mut z = plane.z(x, num10);
            for j in c0..=c1 {
                if i >= 0 && i < g.rows {
                    fill((base + j as i64) as usize, z as f32);
                }
                z += num;
            }
        }
        num10 -= g.cell_size;
        num11 -= num7;
        num12 -= num8;
        num13 -= num9;
    }
}

/// the native routine: vertices, neighbours across edges 0 (p0→p1), 1 (p1→p2), 2 (p2→p0),
/// and flags (bits 0-2 breakline edges, 3-5 perimeter edges, 6 deleted).
#[derive(Clone, Copy, Debug)]
struct DevTri {
    p: [i32; 3],
    at: [i32; 3],
    flags: u8,
}

impl DevTri {
    fn new(p0: i32, p1: i32, p2: i32, at0: i32, at1: i32, at2: i32) -> Self {
        Self {
            p: [p0, p1, p2],
            at: [at0, at1, at2],
            flags: 0,
        }
    }
    #[inline]
    fn deleted(&self) -> bool {
        self.flags & 0x40 != 0
    }
    #[inline]
    fn mark_deleted(&mut self) {
        self.flags |= 64;
    }
    fn set_edge(&mut self, e: usize, perimeter: bool) {
        self.flags |= match (e, perimeter) {
            (0, true) => 8,
            (0, false) => 1,
            (1, true) => 16,
            (1, false) => 2,
            (_, true) => 32,
            (_, false) => 4,
        };
    }
    #[inline]
    fn edge_breakline(&self, e: usize) -> bool {
        self.flags & (1 << e) != 0
    }
    #[inline]
    fn edge_perimeter(&self, e: usize) -> bool {
        self.flags & (8 << e) != 0
    }
    #[inline]
    fn edge_constrained(&self, e: usize) -> bool {
        self.edge_breakline(e) || self.edge_perimeter(e)
    }
    fn is_super(&self) -> bool {
        self.p.iter().any(|&p| p < SUPER_POINT_COUNT)
    }
    /// the native routine: `None` when `pt` is not a vertex (native leaves the flag unchanged).
    fn cw(&self, pt: i32) -> Option<(i32, bool)> {
        (0..3)
            .find(|&k| self.p[k] == pt)
            .map(|k| (self.at[k], self.edge_constrained(k)))
    }
    /// the native routine.
    fn ccw(&self, pt: i32) -> Option<(i32, bool)> {
        (0..3).find(|&k| self.p[k] == pt).map(|k| {
            let e = (k + 2) % 3;
            (self.at[e], self.edge_constrained(e))
        })
    }
}

#[derive(Clone, Copy, Debug)]
struct HoleEdge {
    p0: i32,
    p1: i32,
    outside: i32,
    inside: i32,
}

/// Safety bound on walks that native runs unbounded.
const WALK_LIMIT: usize = 1 << 22;

/// the native routine restricted to stitch segments (no perimeter, breaklines or mass points,
/// no maximum edge length, no flat-triangle refinement).
struct Factory {
    tol: f64,
    points: Vec<TinPoint>,
    tris: Vec<DevTri>,
    deleted: Vec<i32>,
    offset: TinPoint,
    last_t: i32,
}

#[inline]
fn cross(a: &TinPoint, b: &TinPoint, c: &TinPoint) -> f64 {
    (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)
}

#[inline]
fn min3_index(d0: f64, d1: f64, d2: f64) -> usize {
    if d0 < d1 {
        if d0 < d2 { 0 } else { 2 }
    } else if d1 < d2 {
        1
    } else {
        2
    }
}

impl Factory {
    fn tri(&self, t: i32) -> Result<&DevTri, StitchTinError> {
        if t < 0 {
            return Err(StitchTinError::OffTriangulation("triangle lookup"));
        }
        self.tris
            .get(t as usize)
            .ok_or(StitchTinError::OffTriangulation("triangle lookup"))
    }

    fn tri_mut(&mut self, t: i32) -> Result<&mut DevTri, StitchTinError> {
        if t < 0 {
            return Err(StitchTinError::OffTriangulation("triangle lookup"));
        }
        self.tris
            .get_mut(t as usize)
            .ok_or(StitchTinError::OffTriangulation("triangle lookup"))
    }

    #[inline]
    fn pt(&self, p: i32) -> TinPoint {
        self.points[p as usize]
    }

    fn add_triangle(&mut self, p0: i32, p1: i32, p2: i32, at0: i32, at1: i32, at2: i32) -> i32 {
        let t = DevTri::new(p0, p1, p2, at0, at1, at2);
        if let Some(n) = self.deleted.pop() {
            self.tris[n as usize] = t;
            n
        } else {
            self.tris.push(t);
            self.tris.len() as i32 - 1
        }
    }

    /// the native routine, with the native walk start kept between calls.
    fn find_triangle(&mut self, point: &TinPoint) -> i32 {
        if self.last_t < 0 {
            self.last_t = 0;
        }
        if self.last_t > self.tris.len() as i32 - 1 {
            self.last_t = 0;
        }
        let mut num = 0usize;
        let mut prev = -1i32;
        loop {
            let tri = self.tris[self.last_t as usize];
            let cp = [
                cross(&self.pt(tri.p[0]), &self.pt(tri.p[1]), point),
                cross(&self.pt(tri.p[1]), &self.pt(tri.p[2]), point),
                cross(&self.pt(tri.p[2]), &self.pt(tri.p[0]), point),
            ];
            let k = min3_index(cp[0], cp[1], cp[2]);
            if cp[k] >= 0.0 {
                return self.last_t;
            }
            let next = tri.at[k];
            if prev == next {
                return self.last_t;
            }
            prev = self.last_t;
            self.last_t = next;
            num += 1;
            if self.last_t == -1 || num == self.tris.len() {
                break;
            }
        }
        -1
    }

    fn closest_point(&self, point: &TinPoint, p0: i32, p1: i32, p2: i32) -> i32 {
        let n = point.distance_to(&self.pt(p0));
        let n2 = point.distance_to(&self.pt(p1));
        let n3 = point.distance_to(&self.pt(p2));
        if n < n2 {
            if n < n3 { p0 } else { p2 }
        } else if n2 < n3 {
            p1
        } else {
            p2
        }
    }

    /// the native routine: the containing triangle and the vertex within tolerance.
    fn find_triangle_and_point(&mut self, point: &TinPoint) -> (i32, i32) {
        let t = self.find_triangle(point);
        if t == -1 {
            return (-1, -1);
        }
        let tri = self.tris[t as usize];
        let tol = self.tol;
        if point.close_to(&self.pt(tri.p[0]), tol)
            || point.close_to(&self.pt(tri.p[1]), tol)
            || point.close_to(&self.pt(tri.p[2]), tol)
        {
            (t, self.closest_point(point, tri.p[0], tri.p[1], tri.p[2]))
        } else {
            (t, -1)
        }
    }

    /// the native routine.
    fn find_triangle_and_nearest(&mut self, point: &TinPoint) -> (i32, i32) {
        let t = self.find_triangle(point);
        if t == -1 {
            return (-1, -1);
        }
        let tri = self.tris[t as usize];
        (t, self.closest_point(point, tri.p[0], tri.p[1], tri.p[2]))
    }

    fn update_point_zm(&mut self, p: i32, point: &TinPoint) {
        let q = &mut self.points[p as usize];
        if !point.z.is_nan() {
            q.z = point.z;
        }
        if !point.m.is_nan() {
            q.m = point.m;
        }
    }

    fn set_edge_type(
        &mut self,
        t: i32,
        pa: i32,
        pb: i32,
        perimeter: bool,
    ) -> Result<(), StitchTinError> {
        let edge_of = |tri: &DevTri| -> Option<usize> {
            (0..3).find(|&e| {
                let (u, v) = (tri.p[e], tri.p[(e + 1) % 3]);
                (u == pa && v == pb) || (u == pb && v == pa)
            })
        };
        let mut neighbour = 0i32; // native: `int num = default(int)`
        {
            let tri = self.tri_mut(t)?;
            if let Some(e) = edge_of(tri) {
                tri.set_edge(e, perimeter);
                neighbour = tri.at[e];
            }
        }
        if neighbour != -1 {
            let tri = self.tri_mut(neighbour)?;
            if let Some(e) = edge_of(tri) {
                tri.set_edge(e, perimeter);
            }
        }
        Ok(())
    }

    fn circumcircle_contains(
        &self,
        tri: &DevTri,
        point: &TinPoint,
    ) -> Result<bool, StitchTinError> {
        let (a, b, c) = (self.pt(tri.p[0]), self.pt(tri.p[1]), self.pt(tri.p[2]));
        let num = b.x - a.x;
        let num2 = b.y - a.y;
        let num3 = num * num + num2 * num2;
        let num4 = c.x - a.x;
        let num5 = c.y - a.y;
        let num6 = num4 * num4 + num5 * num5;
        let num7 = 2.0 * (num * num5 - num2 * num4);
        if num7 == 0.0 {
            return Err(StitchTinError::Collinear);
        }
        let cx = a.x + (num5 * num3 - num2 * num6) / num7;
        let cy = a.y + (num * num6 - num4 * num3) / num7;
        let r = a.distance_to_xy(cx, cy);
        Ok(point.close_to_xy(cx, cy, r))
    }

    /// the native routine.
    fn inside_hole(&self, at: i32, point: &TinPoint) -> Result<bool, StitchTinError> {
        if at == -1 {
            return Ok(false);
        }
        let tri = *self.tri(at)?;
        if tri.deleted() || !self.circumcircle_contains(&tri, point)? {
            return Ok(false);
        }
        let (p, q, r) = (self.pt(tri.p[0]), self.pt(tri.p[1]), self.pt(tri.p[2]));
        let xcol = |u: &TinPoint, v: &TinPoint| u.x == v.x && v.x == point.x;
        let ycol = |u: &TinPoint, v: &TinPoint| u.y == v.y && v.y == point.y;
        let beyond_y = |u: &TinPoint, v: &TinPoint| {
            (point.y > u.y && point.y > v.y) || (point.y < u.y && point.y < v.y)
        };
        let beyond_x = |u: &TinPoint, v: &TinPoint| {
            (point.x > u.x && point.x > v.x) || (point.x < u.x && point.x < v.x)
        };
        let ok = !(xcol(&p, &q) && beyond_y(&p, &q))
            && !(xcol(&p, &r) && beyond_y(&p, &r))
            && !(xcol(&q, &r) && beyond_y(&q, &r))
            && !(ycol(&p, &q) && beyond_x(&p, &q))
            && !(ycol(&p, &r) && beyond_x(&p, &r))
            && !(ycol(&q, &r) && beyond_x(&q, &r));
        Ok(ok)
    }

    /// the native routine: Bowyer–Watson insertion; `false` when the point merged into an
    /// existing vertex within tolerance (its elevation and measure are updated).
    fn insert_point(
        &mut self,
        mut point: TinPoint,
        translate: bool,
    ) -> Result<bool, StitchTinError> {
        if translate {
            point = point.translate(self.offset);
        }
        let (mut t, p) = self.find_triangle_and_point(&point);
        if p >= 0 {
            self.update_point_zm(p, &point);
            return Ok(false);
        }
        let p = self.points.len() as i32;
        self.points.push(point);
        let mut stack = vec![t];
        let mut guard = 0usize;
        while let Some(top) = stack.pop() {
            guard += 1;
            if guard > WALK_LIMIT {
                return Err(StitchTinError::NoProgress("insertion hole"));
            }
            t = top;
            self.deleted.push(t);
            self.tri_mut(t)?.mark_deleted();
            let tri = self.tris[t as usize];
            for k in 0..3 {
                if self.inside_hole(tri.at[k], &point)? {
                    stack.push(tri.at[k]);
                }
            }
        }
        self.fill_hole(p)?;
        Ok(true)
    }

    /// the native routine.
    fn fill_hole(&mut self, p: i32) -> Result<Vec<HoleEdge>, StitchTinError> {
        let mut list: Vec<HoleEdge> = Vec::new();
        // `foreach` over a.NET Stack enumerates from the top.
        for &item in self.deleted.iter().rev() {
            let tri = *self.tri(item)?;
            for k in 0..3 {
                let at = tri.at[k];
                if at == -1 || !self.tri(at)?.deleted() {
                    list.push(HoleEdge {
                        p0: tri.p[k],
                        p1: tri.p[(k + 1) % 3],
                        outside: at,
                        inside: -1,
                    });
                }
            }
        }
        // point -> (triangleRight, triangleLeft); insertion order does not matter for lookups.
        let mut fan: std::collections::HashMap<i32, (i32, i32)> = std::collections::HashMap::new();
        let mut flag2 = false;
        let mut flag3 = false;
        for i in 0..list.len() {
            let e = list[i];
            let num2 = self.add_triangle(e.p0, e.p1, p, e.outside, -1, -1);
            list[i].inside = num2;
            let mut v2 = fan.get(&e.p0).copied().unwrap_or((0, 0));
            let mut v3 = fan.get(&e.p1).copied().unwrap_or((0, 0));
            v2.0 = num2;
            v3.1 = num2;
            fan.insert(e.p0, v2);
            fan.insert(e.p1, v3);
            if e.outside >= 0 {
                let o = self.tri_mut(e.outside)?;
                if let Some(k) = (0..3).find(|&k| o.p[k] == e.p1) {
                    o.at[k] = num2;
                    flag2 = o.edge_breakline(k);
                    flag3 = o.edge_perimeter(k);
                }
                if flag2 || flag3 {
                    self.tris[num2 as usize].set_edge(0, flag3);
                }
            }
        }
        for e in &list {
            let right = fan[&e.p1].0;
            let left = fan[&e.p0].1;
            let t = &mut self.tris[e.inside as usize];
            t.at[1] = right;
            t.at[2] = left;
        }
        Ok(list)
    }

    /// The fan walk shared by edge enforcement and deletion: rotate around vertex `p` of `t`
    /// until the edge opposite `p` faces `target`. Returns `(t, e)`.
    fn walk_to(
        &self,
        mut t: i32,
        p: i32,
        target: &TinPoint,
        what: &'static str,
    ) -> Result<(i32, usize), StitchTinError> {
        let pp = self.pt(p);
        for _ in 0..WALK_LIMIT {
            let tri = *self.tri(t)?;
            let (e, ccw_next, cw_next) = if p == tri.p[0] {
                (1, tri.at[0], tri.at[2])
            } else if p == tri.p[1] {
                (2, tri.at[1], tri.at[0])
            } else {
                (0, tri.at[2], tri.at[1])
            };
            let a = self.pt(tri.p[e]);
            let b = self.pt(tri.p[(e + 1) % 3]);
            if cross(&pp, &a, target) < 0.0 {
                t = ccw_next;
                continue;
            }
            if !(cross(&pp, &b, target) > 0.0) {
                return Ok((t, e));
            }
            t = cw_next;
        }
        Err(StitchTinError::NoProgress(what))
    }

    fn edge(&self, t: i32, e: usize) -> StitchSegment {
        let tri = self.tris[t as usize];
        StitchSegment {
            a: self.pt(tri.p[e]),
            b: self.pt(tri.p[(e + 1) % 3]),
        }
    }

    /// the native routine: make `segment` a chain of constrained (breakline) edges, splitting
    /// crossed edges at their intersections.
    fn enforce_edge(
        &mut self,
        segment: StitchSegment,
        perimeter: bool,
    ) -> Result<(), StitchTinError> {
        let mut segment = segment.translate(self.offset);
        let (_, p) = self.find_triangle_and_nearest(&segment.b);
        if p < 0 {
            return Err(StitchTinError::OffTriangulation("edge end lookup"));
        }
        segment.b = self.pt(p);
        let mut t3 = 0.0f64;
        let mut t4 = 0.0f64;
        for _ in 0..WALK_LIMIT {
            let (t2, p2) = self.find_triangle_and_nearest(&segment.a);
            if p2 < 0 {
                return Err(StitchTinError::OffTriangulation("edge start lookup"));
            }
            segment.a = self.pt(p2);
            let (t2, num) = self.walk_to(t2, p2, &segment.b, "edge walk")?;
            let tri = self.tris[t2 as usize];
            if tri.p.contains(&p) {
                self.set_edge_type(t2, p2, p, perimeter)?;
                return Ok(());
            }
            let seg = self.edge(t2, num);
            segment.intersects(&seg, &mut t3, &mut t4, 0.0);
            let point = segment.point_at_fraction(t3);
            let num4 = tri.p[num];
            let num5 = tri.p[(num + 1) % 3];
            if point.close_to(&seg.a, self.tol) {
                self.set_edge_type(t2, p2, num4, perimeter)?;
                self.update_point_zm(num4, &point);
                segment.a = self.pt(num4);
                continue;
            }
            if point.close_to(&seg.b, self.tol) {
                self.set_edge_type(t2, p2, num5, perimeter)?;
                self.update_point_zm(num5, &point);
                segment.a = self.pt(num5);
                continue;
            }
            let count = self.points.len() as i32;
            self.points.push(point);
            let num6 = tri.at[num];
            let flag = tri.edge_breakline(num);
            let flag2 = tri.edge_perimeter(num);
            self.deleted.push(t2);
            self.deleted.push(num6);
            self.tri_mut(t2)?.mark_deleted();
            self.tri_mut(num6)?.mark_deleted();
            let list = self.fill_hole(count)?;
            if flag || flag2 {
                for e in &list {
                    self.set_edge_type(e.inside, count, num4, flag2)?;
                    self.set_edge_type(e.inside, count, num5, flag2)?;
                }
            }
            let t5 = self.tris.len() as i32 - 1;
            self.set_edge_type(t5, p2, count, perimeter)?;
            segment.a = point;
        }
        Err(StitchTinError::NoProgress("edge enforcement"))
    }

    /// `RotateAroundPoint_DeleteTriangles(tStart, pt)`.
    fn rotate_delete(&mut self, t_start: i32, pt: i32) -> Result<(), StitchTinError> {
        let mut cur = t_start;
        self.tri_mut(cur)?.mark_deleted();
        let mut constrained = false;
        for _ in 0..WALK_LIMIT {
            let next = match self.tri(cur)?.cw(pt) {
                Some((n, c)) => {
                    constrained = c;
                    n
                }
                None => -1,
            };
            if constrained || next == -1 || next == t_start || self.tri(next)?.is_super() {
                break;
            }
            cur = next;
            self.tri_mut(cur)?.mark_deleted();
        }
        let mut constrained2 = false;
        for _ in 0..WALK_LIMIT {
            let next = match self.tri(cur)?.ccw(pt) {
                Some((n, c)) => {
                    constrained2 = c;
                    n
                }
                None => -1,
            };
            if !constrained2 && next != -1 && next != t_start && !self.tri(next)?.is_super() {
                cur = next;
                self.tri_mut(cur)?.mark_deleted();
                continue;
            }
            break;
        }
        Ok(())
    }

    fn rotate_delete_all(&mut self, t: i32) -> Result<(), StitchTinError> {
        let p = self.tri(t)?.p;
        for v in p {
            self.rotate_delete(t, v)?;
        }
        Ok(())
    }

    /// the native routine: delete the triangles on the left of `segment` (away
    /// from the data), sweeping around each vertex up to the next constrained edge.
    fn delete_left_of(&mut self, segment: StitchSegment) -> Result<(), StitchTinError> {
        let segment = segment.translate(self.offset);
        let (mut t, mut p) = self.find_triangle_and_point(&segment.a);
        if t < 0 {
            return Err(StitchTinError::OffTriangulation("stitch deletion lookup"));
        }
        if p == -1 {
            p = self.tris[t as usize].p[1];
        }
        let mut seen = std::collections::HashSet::new();
        for _ in 0..WALK_LIMIT {
            let (tt, e) = self.walk_to(t, p, &segment.b, "stitch deletion walk")?;
            t = tt;
            if !seen.insert(t) {
                return Ok(());
            }
            let edge = self.edge(t, e);
            let d_a = segment.distance_to_point(&edge.a);
            let d_b = segment.distance_to_point(&edge.b);
            if d_a < d_b {
                p = self.tris[t as usize].p[e];
                let before = (e + 2) % 3;
                let n5 = self.tris[t as usize].at[before];
                self.tri_mut(n5)?.mark_deleted();
                self.rotate_delete_all(n5)?;
            } else {
                p = self.tris[t as usize].p[(e + 1) % 3];
                self.tris[t as usize].mark_deleted();
                self.rotate_delete_all(t)?;
            }
            if self.pt(p).close_to(&segment.b, self.tol) {
                return Ok(());
            }
        }
        Err(StitchTinError::NoProgress("stitch deletion"))
    }
}

/// An axis-aligned extent in native `Extent` field order of operations.
#[derive(Clone, Copy, Debug)]
struct Ext {
    max_x: f64,
    min_x: f64,
    max_y: f64,
    min_y: f64,
}

impl Ext {
    fn dx(&self) -> f64 {
        self.max_x - self.min_x
    }
    fn dy(&self) -> f64 {
        self.max_y - self.min_y
    }
    fn enforce_min_dimensions(self, width: f64, height: f64) -> Self {
        let mut e = self;
        if width > 0.0 && self.dx() < width {
            let cx = (self.max_x + self.min_x) * 0.5;
            e = Ext {
                max_x: cx + width / 2.0,
                min_x: cx - width / 2.0,
                ..e
            };
        }
        if height > 0.0 && self.dy() < height {
            let cy = (self.max_y + self.min_y) * 0.5;
            e = Ext {
                max_y: cy + height / 2.0,
                min_y: cy - height / 2.0,
                ..e
            };
        }
        e
    }
    /// the native routine: the native routine / the native routine of the shorter side.
    fn enforce_min_dxdy_ratio(self, ratio: f64) -> Self {
        if self.dx() > self.dy() {
            let n = self.dx() * ratio;
            if self.dy() < n {
                return self.enforce_min_dimensions(0.0, n);
            }
        } else {
            let n = self.dy() * ratio;
            if self.dx() < n {
                return self.enforce_min_dimensions(n, 0.0);
            }
        }
        self
    }
}

/// Stage 4 stitch TIN with default options, in native segment order. Returns `None`
/// for an empty segment list. Deleted triangles are removed; the remaining triangles keep their
/// native order, which decides the winner where two triangles share a pixel centre.
pub fn build_stitch_tin(
    segments: &[StitchSegment],
    tolerance: f64,
) -> Result<Option<Tin>, StitchTinError> {
    if segments.is_empty() {
        return Ok(None);
    }
    // the native routine over the stitch segments.
    let mut ext: Option<Ext> = None;
    for s in segments {
        let (sx0, sx1) = (s.a.x.min(s.b.x), s.a.x.max(s.b.x));
        let (sy0, sy1) = (s.a.y.min(s.b.y), s.a.y.max(s.b.y));
        ext = Some(match ext {
            None => Ext {
                max_x: sx1,
                min_x: sx0,
                max_y: sy1,
                min_y: sy0,
            },
            Some(e) => Ext {
                max_x: e.max_x.max(sx1),
                min_x: e.min_x.min(sx0),
                max_y: e.max_y.max(sy1),
                min_y: e.min_y.min(sy0),
            },
        });
    }
    let ext = ext
        .unwrap()
        .enforce_min_dimensions(tolerance * 10.0, tolerance * 10.0)
        .enforce_min_dxdy_ratio(0.125);
    let offset = TinPoint::new(0.0 - ext.min_x, 0.0 - ext.min_y, 0.0, 0.0);
    let mut f = Factory {
        tol: tolerance,
        points: Vec::new(),
        tris: Vec::new(),
        deleted: Vec::new(),
        offset,
        last_t: 0,
    };
    // the native routine.
    let e2 = Ext {
        max_x: ext.max_x + offset.x,
        min_x: ext.min_x + offset.x,
        max_y: ext.max_y + offset.y,
        min_y: ext.min_y + offset.y,
    };
    let num = e2.dx().max(e2.dy()) * 0.05;
    let mid_x = (e2.min_x + e2.max_x) * 0.5;
    let mid_y = (e2.max_y + e2.min_y) * 0.5;
    for (x, y) in [
        (mid_x, e2.max_y + num * 2.0),
        (e2.max_x + num, e2.max_y + num),
        (e2.max_x + num * 2.0, mid_y),
        (e2.max_x + num, e2.min_y + (0.0 - num)),
        (mid_x, e2.min_y + (0.0 - num) * 2.0),
        (e2.min_x + (0.0 - num), e2.min_y + (0.0 - num)),
        (e2.min_x + (0.0 - num) * 2.0, mid_y),
        (e2.min_x + (0.0 - num), e2.max_y + num),
    ] {
        f.points.push(TinPoint::xy(x, y));
    }
    if ext.dx() > ext.dy() {
        f.add_triangle(0, 7, 6, -1, -1, 4);
        f.add_triangle(6, 5, 4, -1, -1, 4);
        f.add_triangle(4, 3, 2, -1, -1, 5);
        f.add_triangle(2, 1, 0, -1, -1, 5);
        f.add_triangle(0, 6, 4, 0, 1, 5);
        f.add_triangle(0, 4, 2, 4, 2, 3);
    } else {
        f.add_triangle(0, 7, 6, -1, -1, 4);
        f.add_triangle(6, 5, 4, -1, -1, 5);
        f.add_triangle(4, 3, 2, -1, -1, 5);
        f.add_triangle(2, 1, 0, -1, -1, 4);
        f.add_triangle(0, 6, 2, 0, 5, 3);
        f.add_triangle(6, 4, 2, 1, 2, 4);
    }
    // the native routine.
    for s in segments {
        f.insert_point(s.a, true)?;
        f.insert_point(s.b, true)?;
    }
    for s in segments {
        f.enforce_edge(*s, false)?;
    }
    // MarkBadTrianglesAsDeleted_SinglePart (no perimeter).
    for t in f.tris.iter_mut() {
        if t.is_super() {
            t.mark_deleted();
        }
    }
    let mut max_m = 0.0f64;
    for s in segments {
        if max_m < s.a.m {
            max_m = s.a.m;
        }
    }
    max_m *= 2.0001;
    for i in 0..f.tris.len() {
        let t = f.tris[i];
        if t.deleted() {
            continue;
        }
        let (a, b, c) = (f.pt(t.p[0]), f.pt(t.p[1]), f.pt(t.p[2]));
        let long =
            |u: &TinPoint, v: &TinPoint| (u.x - v.x).abs() > max_m || (u.y - v.y).abs() > max_m;
        if long(&a, &b) || long(&b, &c) || long(&c, &a) {
            f.tris[i].mark_deleted();
        }
    }
    for s in segments {
        f.delete_left_of(*s)?;
    }
    // Translate back and drop deleted triangles.
    let back = TinPoint::new(0.0 - offset.x, 0.0 - offset.y, 0.0, 0.0);
    for p in f.points.iter_mut() {
        *p = p.translate(back);
    }
    let triangles: Vec<[i32; 3]> = f
        .tris
        .iter()
        .filter(|t| !t.deleted())
        .map(|t| t.p)
        .collect();
    Ok(Some(Tin {
        points: f.points,
        triangles,
    }))
}

/// `ValueType.GetHashCode` of a native segment type under.NET Framework 4.x: the struct holds a
/// reference field, so the runtime hashes its first field (`A`, itself a struct with a reference
/// field) through that struct's first field, `A.X`: the XOR of the two 32-bit halves of its
/// bits. `type_mix` is the runtime type identifier the CLR XORs in; it is not observable from
/// the files; Stage 4 uses `NATIVE_SEGMENT_HASH_MIX`.
pub fn native_segment_hash(s: &StitchSegment, type_mix: i32) -> i32 {
    let bits = s.a.x.to_bits();
    ((bits as u32) ^ ((bits >> 32) as u32)) as i32 ^ type_mix
}

/// Native per-source ordering: a stable sort of one source's segments by
/// [`native_segment_hash`]. Native gathers the segments of one source from parallel workers
/// and then orders them by that hash; ties keep the gathering order, which here is the
/// deterministic tile-row, tile-column, block-row, block-column, edge order.
pub fn sort_source_segments(segments: &mut [StitchSegment], type_mix: i32) {
    segments.sort_by_key(|s| native_segment_hash(s, type_mix));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seg(ax: f64, ay: f64, az: f64, bx: f64, by: f64, bz: f64, m: f64) -> StitchSegment {
        StitchSegment {
            a: TinPoint::new(ax, ay, az, m),
            b: TinPoint::new(bx, by, bz, m),
        }
    }

    /// Two data blocks facing each other across a one-block gap: the TIN spans the gap.
    #[test]
    fn gap_between_two_blocks_is_filled() {
        // Left block [0,1]x[0,1], east edge B(1,1) -> C(1,0) (clockwise, data on the right).
        // Right block [2,3]x[0,1], west edge D(2,0) -> A(2,1).
        let segs = [
            seg(1.0, 1.0, 10.0, 1.0, 0.0, 10.0, 1.0),
            seg(2.0, 0.0, 20.0, 2.0, 1.0, 20.0, 1.0),
        ];
        let tin = build_stitch_tin(&segs, STAGE4_TOLERANCE).unwrap().unwrap();
        assert!(tin.triangle_count() >= 2, "{tin:?}");
        // Every surviving triangle lies within the gap.
        for t in 0..tin.triangle_count() {
            for p in tin.triangle_points(t) {
                assert!((1.0..=2.0).contains(&p.x), "{p:?}");
            }
        }
        let g = RasterGrid::new(1, 4, 4.0, 0.0, 1.0, 0.0);
        let mut v = vec![-9999.0f32; 4];
        assert!(tin.rasterize(&g, &mut v));
        // Pixel centres x = 0.5, 1.5, 2.5, 3.5: only 1.5 lies in the gap, halfway up the ramp.
        assert_eq!(v, vec![-9999.0, 15.0, -9999.0, -9999.0]);
    }

    #[test]
    fn plane_rasterization_matches_plane() {
        let tin = Tin::from_stored(
            vec![
                TinPoint::new(0.0, 0.0, 0.0, 1.0),
                TinPoint::new(4.0, 0.0, 4.0, 1.0),
                TinPoint::new(0.0, 4.0, 8.0, 1.0),
            ],
            vec![[0, 1, 2]],
        );
        let g = RasterGrid::new(4, 4, 4.0, 0.0, 4.0, 0.0);
        let mut v = vec![-9999.0f32; 16];
        assert!(tin.rasterize(&g, &mut v));
        // Centre (0.5, 3.5) -> z = 0.5 + 7.0.
        assert_eq!(v[0], 7.5);
        // Centre (3.5, 3.5) lies outside the triangle.
        assert_eq!(v[3], -9999.0);
    }

    #[test]
    fn hash_uses_a_x_halves() {
        let s = seg(1.5, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0);
        let bits = 1.5f64.to_bits();
        assert_eq!(
            native_segment_hash(&s, 0),
            ((bits as u32) ^ ((bits >> 32) as u32)) as i32
        );
    }

    /// Stepped/horizontal regular-grid mosaic seam with masked-nodata gap pixels: two overlapping
    /// sources facing each other across co-circular 10x10 ft gap squares (issue #1 / native defect
    /// N-3). Exercises the masked-nodata fill path and Stage 4 cell-volume curve computation:
    /// different CLR type-id hash mixes (`K(9)` vs `K(175)`) fill every masked-nodata gap pixel
    /// deterministically, while yielding distinct triangulations and volume-elevation curves
    /// across the co-circular squares.
    #[test]
    fn co_circular_mosaic_seam_depends_on_type_mix_and_is_deterministic() {
        use crate::cell_volume::{
            CellScratch, CellTable, CellTableParams, NODATA, compute_cell_curve,
        };

        let k9 = 9u32.wrapping_mul(711_650_207).wrapping_add(2_506_965_631) as i32;
        let k175 = 175u32.wrapping_mul(711_650_207).wrapping_add(2_506_965_631) as i32;
        // Realistic state-plane base coordinates with a 10-ft gap between two sources.
        let x0 = 3_150_356.708_663_496f64;
        let y0 = 10_244_506.250_756_39f64;
        let z = |ix: i32, iy: i32| -> f64 {
            // Non-planar surface (saddle term ix * iy) so '/' and '\' diagonals give distinct
            // elevations at pixel centres inside every 10x10 co-circular square.
            885.0 + 0.3 * (ix as f64) + 0.2 * (iy as f64) + 0.25 * ((ix * iy) as f64)
        };
        let mut src_a = Vec::new();
        let mut src_b = Vec::new();
        // 6-column horizontal mosaic seam: north source (data above y0+10) faces south source
        // (data below y0) across six co-circular 10x10 ft gap squares [x0+10c, x0+10(c+1)] x [y0, y0+10].
        // Because K(9) and K(175) invert the relative order of adjacent a.x hashes, the insertion
        // order of each square's opposing vertices changes and flips co-circular diagonals.
        for c in 0..6i32 {
            let sx = x0 + (c as f64) * 10.0;
            // North source south edge (C -> D, data on right = north): (sx+10, y0+10) -> (sx, y0+10)
            src_a.push(seg(
                sx + 10.0,
                y0 + 10.0,
                z(c + 1, 1),
                sx,
                y0 + 10.0,
                z(c, 1),
                10.0,
            ));
            // South source north edge (A -> B, data on right = south): (sx, y0) -> (sx+10, y0)
            src_b.push(seg(sx, y0, z(c, 0), sx + 10.0, y0, z(c + 1, 0), 10.0));
        }

        // Cell sub-grid spanning the north source [y0+10..y0+20], the 10-ft NoData mosaic gap
        // [y0..y0+10], and the south source [y0-10..y0] (30x60 ft, 1 ft pixels).
        let grid = RasterGrid::new(30, 60, x0 + 60.0, x0, y0 + 20.0, y0 - 10.0);
        let mask = vec![true; grid.cell_count()];
        let mut base_vals = vec![NODATA; grid.cell_count()];
        for r in 0..grid.rows {
            let cy = grid.cell_center_y(r);
            if cy > y0 + 10.0 || cy < y0 {
                for c in 0..grid.cols {
                    base_vals[(r * grid.cols + c) as usize] = 886.0;
                }
            }
        }
        // Pre-TIN resample has masked NoData pixels strictly inside the 10-ft mosaic seam gap.
        let pre_masked_nodata = base_vals
            .iter()
            .zip(&mask)
            .filter(|&(&v, &m)| m && v == NODATA)
            .count();
        assert_eq!(pre_masked_nodata, 10 * 60);

        let table_params = CellTableParams {
            volume_tolerance: 0.01,
            min_area_fraction: 0.01,
        };
        let cell_area = 30.0 * 60.0;
        let run = |mix: i32| -> (Vec<f32>, Vec<(u32, u32)>) {
            let mut a = src_a.clone();
            let mut b = src_b.clone();
            sort_source_segments(&mut a, mix);
            sort_source_segments(&mut b, mix);
            a.extend_from_slice(&b);
            let tin = build_stitch_tin(&a, STAGE4_TOLERANCE)
                .expect("valid stitch TIN")
                .expect("non-empty stitch TIN");
            assert!(tin.triangle_count() > 0, "expected surviving gap triangles");
            let mut vals = base_vals.clone();
            assert!(tin.rasterize(&grid, &mut vals));
            // Every masked-nodata pixel in the mosaic gap is filled by the stitch TIN.
            let post_masked_nodata = vals
                .iter()
                .zip(&mask)
                .filter(|&(&v, &m)| m && v == NODATA)
                .count();
            assert_eq!(post_masked_nodata, 0);

            let mut ws = CellScratch::default();
            let mut curve = CellTable::default();
            compute_cell_curve(
                &grid,
                &vals,
                &mask,
                cell_area,
                table_params,
                &mut ws,
                &mut curve,
            );
            let curve_bits = curve
                .points
                .iter()
                .map(|p| (p.y.to_bits(), p.x.to_bits()))
                .collect();
            (vals, curve_bits)
        };

        let (v9_a, c9_a) = run(k9);
        let (v9_b, c9_b) = run(k9);
        let (v175_a, c175_a) = run(k175);
        let (v175_b, c175_b) = run(k175);
        // Same mix is 100% deterministic for both rasterized pixels and Stage 4 cell curves.
        assert_eq!(v9_a, v9_b);
        assert_eq!(c9_a, c9_b);
        assert_eq!(v175_a, v175_b);
        assert_eq!(c175_a, c175_b);
        assert!(!c9_a.is_empty() && !c175_a.is_empty());
        // K(9) and K(175) reorder the distinct a.x hashes across the co-circular seam squares,
        // changing both the gap pixels and the resulting Stage 4 volume-elevation curve.
        assert_ne!(v9_a, v175_a);
        assert_ne!(c9_a, c175_a);
    }
}
