//! Stage 1 ("Processing 2D Face Profiles (1/4)") pure geometry and profile math.
//!
//! Native Stage 1 samples the terrain along every face polyline. For each terrain source it
//! bins polyline segments by render-block tile, then, per tile, walks the segment across the
//! tile's 256×256 render blocks and records:
//!
//! - the elevation at each segment end point that lies in the tile (four-triangle interpolation);
//! - every crossing of the segment with the eight edges of each visited render block's
//!   four-triangle fan (four spokes from the block centre, four sides), elevation linear along
//!   the edge in binary64.
//!
//! Each per-tile piece is sorted by station and thinned with Douglas–Peucker; the pieces are
//! concatenated, sorted, given end stations, sorted again and thinned again. This module holds the parts that need no
//! I/O: segment geometry, the native segment rasterizer, the per-block crossing kernel, the
//! .NET sort algorithms (tie order matters for parity) and the native Douglas–Peucker filter.

use crate::dotnet::math_pow;
use crate::polygon_raster::RasterGrid;
use crate::profile::Point;

/// Native "no value" for terrain samples.
pub const NODATA: f32 = -9999.0;

/// A 2D segment with optional binary64 `z` at its ends (the native segment type with `the native point type.Z`).
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Seg {
    pub ax: f64,
    pub ay: f64,
    pub bx: f64,
    pub by: f64,
}

impl Seg {
    #[inline]
    pub const fn new(ax: f64, ay: f64, bx: f64, by: f64) -> Self {
        Self { ax, ay, bx, by }
    }

    /// the native routine: `Pow(Pow(dx, 2) + Pow(dy, 2), 0.5)`, with `Math.Pow` semantics.
    #[inline]
    pub fn length(&self) -> f64 {
        let dx = self.ax - self.bx;
        let dy = self.ay - self.by;
        math_pow(math_pow(dx, 2.0) + math_pow(dy, 2.0), 0.5)
    }

    #[inline]
    fn min_x(&self) -> f64 {
        self.ax.min(self.bx)
    }
    #[inline]
    fn max_x(&self) -> f64 {
        self.ax.max(self.bx)
    }
    #[inline]
    fn min_y(&self) -> f64 {
        self.ay.min(self.by)
    }
    #[inline]
    fn max_y(&self) -> f64 {
        self.ay.max(self.by)
    }

    /// the native routine.
    #[inline]
    pub fn mbr_overlaps(&self, min_x: f64, max_x: f64, min_y: f64, max_y: f64) -> bool {
        !(self.max_x() < min_x
            || self.min_x() > max_x
            || self.min_y() > max_y
            || self.max_y() < min_y)
    }

    /// the native routine: Liang–Barsky clipping in place. Returns `false` (segment
    /// unchanged) when it misses the extent.
    pub fn clip_to_extent(&mut self, min_x: f64, max_x: f64, min_y: f64, max_y: f64) -> bool {
        if !self.mbr_overlaps(min_x, max_x, min_y, max_y) {
            return false;
        }
        let (mut t0, mut t1) = (0.0f64, 1.0f64);
        let dx = self.bx - self.ax;
        if clip_parametric(-dx, self.ax - min_x, &mut t0, &mut t1)
            && clip_parametric(dx, max_x - self.ax, &mut t0, &mut t1)
        {
            let dy = self.by - self.ay;
            if clip_parametric(-dy, self.ay - min_y, &mut t0, &mut t1)
                && clip_parametric(dy, max_y - self.ay, &mut t0, &mut t1)
            {
                if t1 < 1.0 {
                    self.bx = self.ax + t1 * dx;
                    self.by = self.ay + t1 * dy;
                }
                if t0 > 0.0 {
                    self.ax += t0 * dx;
                    self.ay += t0 * dy;
                }
                return true;
            }
        }
        false
    }
}

#[inline]
fn clip_parametric(p: f64, q: f64, t0: &mut f64, t1: &mut f64) -> bool {
    if p < 0.0 {
        let r = q / p;
        if r > *t1 {
            return false;
        }
        if r > *t0 {
            *t0 = r;
        }
    } else if p > 0.0 {
        let r = q / p;
        if r < *t0 {
            return false;
        }
        if r < *t1 {
            *t1 = r;
        }
    } else if q < 0.0 {
        return false;
    }
    true
}

/// the native routine: the parameters
/// along `s` and `e` of their crossing. Parameters within `eps` outside `[0, 1]` are accepted
/// and clamped individually (the other parameter is not recomputed).
#[inline]
pub fn intersect(s: &Seg, e: &Seg, eps: f64) -> Option<(f64, f64)> {
    intersect_xy(s, e, eps).map(|(t1, t2, _, _)| (t1, t2))
}

/// [`intersect`] that also returns the crossing point `(x, y)`, which native computes from the
/// unclamped `t1`.
#[inline]
pub fn intersect_xy(s: &Seg, e: &Seg, eps: f64) -> Option<(f64, f64, f64, f64)> {
    // MBROverlaps(seg2, tolerance), with `s` as `this`.
    if s.max_x() + eps < e.min_x()
        || s.min_x() - eps > e.max_x()
        || s.min_y() - eps > e.max_y()
        || s.max_y() + eps < e.min_y()
    {
        return None;
    }
    let num = s.bx - s.ax;
    let num2 = s.by - s.ay;
    let num3 = e.bx - e.ax;
    let num4 = e.by - e.ay;
    let num5 = num4 * num - num3 * num2;
    if num5 == 0.0 {
        return None;
    }
    let num6 = s.ay - e.ay;
    let num7 = s.ax - e.ax;
    let mut t1 = (num3 * num6 - num4 * num7) / num5;
    let mut t2 = (num * num6 - num2 * num7) / num5;
    let x = s.ax + t1 * num;
    let y = s.ay + t1 * num2;
    if (0.0..=1.0).contains(&t1) && (0.0..=1.0).contains(&t2) {
        return Some((t1, t2, x, y));
    }
    if t1 > -eps && t1 < 1.0 + eps && t2 > -eps && t2 < 1.0 + eps {
        t1 = t1.clamp(0.0, 1.0);
        t2 = t2.clamp(0.0, 1.0);
        return Some((t1, t2, x, y));
    }
    None
}

/// the native routine.
#[inline]
pub fn roughly_contains(g: &RasterGrid, x: f64, y: f64, tol: f64) -> bool {
    !(x < g.min_x - tol || x > g.max_x + tol || y < g.min_y - tol || y > g.max_y + tol)
}

/// the native routine: every grid cell a segment
/// passes through, in walk order from `A` to `B`. The segment is clipped to the grid first
/// unless both ends lie within `tol` of it. `visit(row, col)`.
pub fn rasterize_segment(g: &RasterGrid, seg: &Seg, tol: f64, mut visit: impl FnMut(i32, i32)) {
    let mut s = *seg;
    if (!roughly_contains(g, s.ax, s.ay, tol) || !roughly_contains(g, s.bx, s.by, tol))
        && !s.clip_to_extent(g.min_x, g.max_x, g.min_y, g.max_y)
    {
        return;
    }
    let clamp = |v: i32, n: i32| {
        if v < 0 {
            0
        } else if v == n {
            n - 1
        } else {
            v
        }
    };
    let r0 = clamp(g.row(s.ay), g.rows);
    let c0 = clamp(g.col(s.ax), g.cols);
    let r1 = clamp(g.row(s.by), g.rows);
    let c1 = clamp(g.col(s.bx), g.cols);
    let dc = c1 - c0;
    let dr = r1 - r0;
    let dx = s.bx - s.ax;
    let dy = s.by - s.ay;
    if dc == 0 && dr == 0 {
        visit(r0, c0);
        return;
    }
    if dc == 0 {
        let step = dr.signum();
        let mut i = r0;
        loop {
            visit(i, c0);
            if i == r1 {
                break;
            }
            i += step;
        }
        return;
    }
    if dr == 0 {
        let step = dc.signum();
        let mut j = c0;
        loop {
            visit(r0, j);
            if j == c1 {
                break;
            }
            j += step;
        }
        return;
    }
    let (mut c, mut r) = (c0, r0);
    visit(r, c);
    match (dc > 0, dr > 0) {
        (true, true) => {
            while !(c == c1 && r == r1) {
                let ty = (g.cell_min_y(r) - s.ay) / dy;
                let tx = (g.cell_max_x(c) - s.ax) / dx;
                if (ty < tx && r < r1) || c == c1 {
                    r += 1;
                } else {
                    c += 1;
                }
                visit(r, c);
            }
        }
        (true, false) => {
            while !(c == c1 && r == r1) {
                let ty = (g.cell_max_y(r) - s.ay) / dy;
                let tx = (g.cell_max_x(c) - s.ax) / dx;
                if (ty < tx && r > r1) || c == c1 {
                    r -= 1;
                } else {
                    c += 1;
                }
                visit(r, c);
            }
        }
        (false, true) => {
            while !(c == c1 && r == r1) {
                let ty = (g.cell_min_y(r) - s.ay) / dy;
                let tx = (g.cell_min_x(c) - s.ax) / dx;
                if (ty < tx && r < r1) || c == c1 {
                    r += 1;
                } else {
                    c -= 1;
                }
                visit(r, c);
            }
        }
        (false, false) => {
            while !(c == c1 && r == r1) {
                let ty = (g.cell_max_y(r) - s.ay) / dy;
                let tx = (g.cell_min_x(c) - s.ax) / dx;
                if (ty < tx && r > r1) || c == c1 {
                    r -= 1;
                } else {
                    c -= 1;
                }
                visit(r, c);
            }
        }
    }
}

/// A render block's corner values (the native routine), binary32.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Corners {
    pub a: f32,
    pub b: f32,
    pub c: f32,
    pub d: f32,
    pub e2: f32,
}

impl Corners {
    /// the native routine: four-triangle interpolation, binary32.
    #[inline]
    pub fn interpolate(&self, xfrac: f32, yfrac: f32) -> f32 {
        let Corners { a, b, c, d, e2 } = *self;
        let ny = 1.0f32 - yfrac;
        if xfrac > yfrac {
            if xfrac < ny {
                return a + (b - a) * xfrac + (e2 - (a + b)) * yfrac;
            }
            return b + (e2 - (b + c)) * (1.0f32 - xfrac) + (c - b) * yfrac;
        }
        if xfrac > ny {
            return d + (c - d) * xfrac + (e2 - (c + d)) * ny;
        }
        a + (e2 - (d + a)) * xfrac + (d - a) * yfrac
    }
}

/// One decoded tile as Stage 1 reads it: values, `Perimeter` row and `Mask` row.
#[derive(Clone, Copy, Debug)]
pub struct TileView<'a> {
    pub tile_size: i32,
    pub values: &'a [f32],
    pub perimeter: &'a [f32],
    pub mask: &'a [u8],
}

impl TileView<'_> {
    /// the native routine: the block's corners when mask bit 0 is set.
    #[inline]
    pub fn corners(&self, rb_row: i32, rb_col: i32) -> Option<Corners> {
        let ts = self.tile_size;
        let max = ts - 1;
        let num = (rb_col + rb_row * ts) as usize;
        if self.mask[num] & 1 == 0 {
            return None;
        }
        let v = self.values;
        let p = self.perimeter;
        let tsu = ts as usize;
        let a = v[num];
        let (b, c, d);
        if rb_col == max {
            if rb_row == max {
                b = p[rb_row as usize];
                c = p[rb_col as usize + tsu + 1];
                d = p[rb_col as usize + tsu];
            } else {
                b = p[rb_row as usize];
                c = p[rb_row as usize + 1];
                d = v[num + tsu];
            }
        } else if rb_row == max {
            b = v[num + 1];
            c = p[rb_col as usize + tsu + 1];
            d = p[rb_col as usize + tsu];
        } else {
            b = v[num + 1];
            c = v[num + tsu + 1];
            d = v[num + tsu];
        }
        let e2 = (a + b + c + d) * 0.5f32;
        Some(Corners { a, b, c, d, e2 })
    }

    /// the native routine; [`NODATA`] when the block is masked.
    #[inline]
    pub fn point_elevation(&self, grid: &RasterGrid, x: f64, y: f64) -> f32 {
        let (c, xf) = grid.col_and_fraction(x);
        let (r, yf) = grid.row_and_fraction(y);
        match self.corners(r, c) {
            Some(k) => k.interpolate(xf, yf),
            None => NODATA,
        }
    }
}

/// Native per-tile piece: sample
/// `seg` (its stations start at `start_station`) on one tile whose render-block grid is
/// `grid`. Points are appended to `out` unsorted, in native order; the caller sorts.
pub fn sample_segment_on_tile(
    tile: &TileView<'_>,
    grid: &RasterGrid,
    seg: &Seg,
    seg_length: f64,
    start_station: f64,
    out: &mut Vec<Point>,
) {
    const TOL: f64 = 1e-7;
    if roughly_contains(grid, seg.ax, seg.ay, TOL) {
        let z = tile.point_elevation(grid, seg.ax, seg.ay);
        if z != NODATA {
            out.push(Point::new(start_station as f32, z));
        }
    }
    if roughly_contains(grid, seg.bx, seg.by, TOL) {
        let z = tile.point_elevation(grid, seg.bx, seg.by);
        if z != NODATA {
            out.push(Point::new((start_station + seg_length) as f32, z));
        }
    }
    rasterize_segment(grid, seg, TOL, |r, c| {
        let Some(k) = tile.corners(r, c) else {
            return;
        };
        let (x0, x1) = (grid.cell_min_x(c), grid.cell_max_x(c));
        let (y1, y0) = (grid.cell_max_y(r), grid.cell_min_y(r));
        let (xc, yc) = (grid.cell_center_x(c), grid.cell_center_y(r));
        // (x, y, z) of A (NW), B (NE), C (SE), D (SW) and the centre E.
        let pa = (x0, y1, k.a as f64);
        let pb = (x1, y1, k.b as f64);
        let pc = (x1, y0, k.c as f64);
        let pd = (x0, y0, k.d as f64);
        let pe = (xc, yc, k.e2 as f64 * 0.5);
        let edges = [
            (pe, pa),
            (pe, pb),
            (pe, pc),
            (pe, pd),
            (pa, pb),
            (pb, pc),
            (pc, pd),
            (pd, pa),
        ];
        for (p, q) in edges {
            let e = Seg::new(p.0, p.1, q.0, q.1);
            if let Some((t1, t2)) = intersect(seg, &e, 1e-6) {
                let z = (p.2 + (q.2 - p.2) * t2) as f32;
                out.push(Point::new((start_station + seg_length * t1) as f32, z));
            }
        }
    });
}

/// Which.NET `List<T>.Sort` the native host runs. The sort is unstable, so points with equal
/// stations keep a host-dependent order, which decides the stored value at a tie.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum SortAlgorithm {
    /// .NET Framework 4.5+ introspective sort: hosts that target 4.5 or later (the HEC-RAS
    /// plan compute path). Insertion sort below 17 elements, so small profiles keep input
    /// order at ties.
    #[default]
    Introsort,
    /// The pre-4.5 depth-limited quicksort, which.NET Framework keeps for hosts without a
    /// 4.5+ target (RAS Commander's pythonnet RasMapper recompute).
    LegacyQuickSort,
}

impl SortAlgorithm {
    pub fn name(self) -> &'static str {
        match self {
            Self::Introsort => "introsort",
            Self::LegacyQuickSort => "legacy-quicksort",
        }
    }
}

#[inline]
fn cmp_x(a: &Point, b: &Point) -> i32 {
    // the native routine: -1 when a.X < b.X, 0 when equal, else 1 (NaN compares as greater).
    if a.x < b.x {
        -1
    } else if a.x == b.x {
        0
    } else {
        1
    }
}

#[inline]
fn swap_if_greater(k: &mut [Point], a: usize, b: usize) {
    if a != b && cmp_x(&k[a], &k[b]) > 0 {
        k.swap(a, b);
    }
}

/// .NET Framework `IntrospectiveSortUtilities.FloorLog2` (which returns floor(log2 n) + 1).
fn floor_log2(mut n: usize) -> i32 {
    let mut r = 0;
    while n >= 1 {
        r += 1;
        n /= 2;
    }
    r
}

/// A.NET `List<T>.Sort` by x with the selected.NET algorithm. `capacity` is
/// the list's backing-array length, which sets the introsort depth limit.
pub fn sort_by_station(k: &mut [Point], capacity: usize, algo: SortAlgorithm) {
    if k.len() < 2 {
        return;
    }
    match algo {
        SortAlgorithm::Introsort => {
            let hi = k.len() - 1;
            intro_sort(k, 0, hi as isize, 2 * floor_log2(capacity.max(k.len())));
        }
        SortAlgorithm::LegacyQuickSort => {
            let hi = k.len() as isize - 1;
            depth_limited_quick_sort(k, 0, hi, 32);
        }
    }
}

fn intro_sort(k: &mut [Point], lo: isize, mut hi: isize, mut depth: i32) {
    while hi > lo {
        let size = hi - lo + 1;
        if size <= 16 {
            if size == 1 {
                return;
            }
            let (l, h) = (lo as usize, hi as usize);
            if size == 2 {
                swap_if_greater(k, l, h);
                return;
            }
            if size == 3 {
                swap_if_greater(k, l, h - 1);
                swap_if_greater(k, l, h);
                swap_if_greater(k, h - 1, h);
                return;
            }
            insertion_sort(k, l, h);
            return;
        }
        if depth == 0 {
            heapsort(k, lo as usize, hi as usize);
            return;
        }
        depth -= 1;
        let p = pick_pivot_and_partition(k, lo as usize, hi as usize) as isize;
        intro_sort(k, p + 1, hi, depth);
        hi = p - 1;
    }
}

fn pick_pivot_and_partition(k: &mut [Point], lo: usize, hi: usize) -> usize {
    let mid = lo + ((hi - lo) >> 1);
    swap_if_greater(k, lo, mid);
    swap_if_greater(k, lo, hi);
    swap_if_greater(k, mid, hi);
    let pivot = k[mid];
    k.swap(mid, hi - 1);
    let (mut left, mut right) = (lo, hi - 1);
    while left < right {
        left += 1;
        while cmp_x(&k[left], &pivot) < 0 {
            left += 1;
        }
        right -= 1;
        while cmp_x(&pivot, &k[right]) < 0 {
            right -= 1;
        }
        if left >= right {
            break;
        }
        k.swap(left, right);
    }
    k.swap(left, hi - 1);
    left
}

fn insertion_sort(k: &mut [Point], lo: usize, hi: usize) {
    for i in lo..hi {
        let t = k[i + 1];
        let mut j = i as isize;
        while j >= lo as isize && cmp_x(&t, &k[j as usize]) < 0 {
            k[j as usize + 1] = k[j as usize];
            j -= 1;
        }
        k[(j + 1) as usize] = t;
    }
}

fn heapsort(k: &mut [Point], lo: usize, hi: usize) {
    let n = hi - lo + 1;
    let mut i = n >> 1;
    while i >= 1 {
        down_heap(k, i, n, lo);
        i -= 1;
    }
    let mut i = n;
    while i > 1 {
        k.swap(lo, lo + i - 1);
        down_heap(k, 1, i - 1, lo);
        i -= 1;
    }
}

fn down_heap(k: &mut [Point], mut i: usize, n: usize, lo: usize) {
    let d = k[lo + i - 1];
    while i <= n >> 1 {
        let mut child = 2 * i;
        if child < n && cmp_x(&k[lo + child - 1], &k[lo + child]) < 0 {
            child += 1;
        }
        if !(cmp_x(&d, &k[lo + child - 1]) < 0) {
            break;
        }
        k[lo + i - 1] = k[lo + child - 1];
        i = child;
    }
    k[lo + i - 1] = d;
}

fn depth_limited_quick_sort(k: &mut [Point], mut left: isize, mut right: isize, mut depth: i32) {
    loop {
        if depth == 0 {
            heapsort(k, left as usize, right as usize);
            return;
        }
        let mut i = left;
        let mut j = right;
        let mid = i + ((j - i) >> 1);
        swap_if_greater(k, i as usize, mid as usize);
        swap_if_greater(k, i as usize, j as usize);
        swap_if_greater(k, mid as usize, j as usize);
        let x = k[mid as usize];
        loop {
            while cmp_x(&k[i as usize], &x) < 0 {
                i += 1;
            }
            while cmp_x(&x, &k[j as usize]) < 0 {
                j -= 1;
            }
            if i > j {
                break;
            }
            if i < j {
                k.swap(i as usize, j as usize);
            }
            i += 1;
            j -= 1;
            if i > j {
                break;
            }
        }
        depth -= 1;
        if j - left <= right - i {
            if left < j {
                depth_limited_quick_sort(k, left, j, depth);
            }
            left = i;
        } else {
            if i < right {
                depth_limited_quick_sort(k, i, right, depth);
            }
            right = j;
        }
        if left >= right {
            break;
        }
    }
}

/// the native routine: binary32 differences, `Pow(d, 2)` in binary64, `Math.Sqrt`, rounded.
#[inline]
fn point_distance(a: &Point, b: &Point) -> f32 {
    let dx = (b.x - a.x) as f64;
    let dy = (b.y - a.y) as f64;
    (math_pow(dx, 2.0) + math_pow(dy, 2.0)).sqrt() as f32
}

fn douglas_peucker(p: &[Point], first: usize, last: usize, tol: f32, keep: &mut Vec<usize>) {
    if last - first <= 1 {
        return;
    }
    let mut dmax = 0.0f32;
    let mut imax = 0usize;
    let (f, l) = (p[first], p[last]);
    let base = point_distance(&f, &l);
    for (i, q) in p.iter().enumerate().take(last).skip(first + 1) {
        // Twice the triangle area in the native binary32 operand order, over the base length.
        let area2 = f.x * l.y + l.x * q.y + q.x * f.y - l.x * f.y - q.x * l.y - f.x * q.y;
        let d = area2.abs() / base;
        if d > dmax {
            dmax = d;
            imax = i;
        }
    }
    if dmax > tol {
        keep.push(imax);
        douglas_peucker(p, first, imax, tol, keep);
        douglas_peucker(p, imax, last, tol, keep);
    }
}

/// the native routine: the kept indices in ascending order.
pub fn filter_keep_list(p: &[Point], tol: f32, keep: &mut Vec<usize>) {
    keep.clear();
    if p.is_empty() {
        return;
    }
    keep.push(0);
    if p.len() > 1 {
        keep.push(p.len() - 1);
    }
    douglas_peucker(p, 0, p.len() - 1, tol, keep);
    keep.sort_unstable();
}

/// Whether a native tolerance enables filtering (`!NaN && > 0`).
#[inline]
pub fn filter_enabled(tol: f32) -> bool {
    !tol.is_nan() && tol > 0.0
}

/// the native routine applied in place.
pub fn filter_profile(p: &mut Vec<Point>, tol: f32, keep: &mut Vec<usize>) {
    filter_keep_list(p, tol, keep);
    let kept: Vec<Point> = keep.iter().map(|&i| p[i]).collect();
    *p = kept;
}

/// The list capacity.NET reaches after appending `len` elements one at a time to an empty
/// `List<T>` (4, 8, 16,...). Used for the introsort depth limit.
#[inline]
pub fn grown_capacity(len: usize) -> usize {
    if len == 0 {
        return 0;
    }
    let mut c = 4usize;
    while c < len {
        c *= 2;
    }
    c
}

/// Final per-face steps after every source has been sampled (the native routine):
/// sort, add end stations (0 and the polyline length) when missing by more than 0.001, sort
/// again, and thin with `filter_tol` when it is positive.
///
/// `capacity` is the profile list's backing-array length after the merges (see
/// [`grown_capacity`]); it only sets the introsort depth limit.
pub fn finish_profile(
    p: &mut Vec<Point>,
    polyline_length: f64,
    capacity: usize,
    filter_tol: f32,
    algo: SortAlgorithm,
) {
    let cap = finish_profile_ends(p, polyline_length, capacity, algo);
    finish_profile_tail(p, cap, filter_tol, algo);
}

/// The first half of [`finish_profile`]: sort and add the missing end stations. Returns the
/// list capacity afterwards. Terrain modifications obstruct the profile between the halves.
pub fn finish_profile_ends(
    p: &mut Vec<Point>,
    polyline_length: f64,
    capacity: usize,
    algo: SortAlgorithm,
) -> usize {
    let cap = capacity.max(p.len());
    sort_by_station(p, cap, algo);
    if !p.is_empty() {
        let first = p[0];
        let last = p[p.len() - 1];
        if (last.x as f64 - polyline_length).abs() > 0.001 {
            p.push(Point::new(polyline_length as f32, last.y));
        }
        if (first.x as f64).abs() > 0.001 {
            p.push(Point::new(0.0, first.y));
        }
    }
    let mut cap = cap;
    while cap < p.len() {
        cap = if cap == 0 { 4 } else { cap * 2 };
    }
    cap
}

/// The second half of [`finish_profile`]: sort again and thin.
pub fn finish_profile_tail(
    p: &mut Vec<Point>,
    capacity: usize,
    filter_tol: f32,
    algo: SortAlgorithm,
) {
    let cap = capacity.max(p.len());
    sort_by_station(p, cap, algo);
    if filter_enabled(filter_tol) {
        let mut keep = Vec::new();
        filter_profile(p, filter_tol, &mut keep);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pts(xs: &[f32]) -> Vec<Point> {
        xs.iter()
            .enumerate()
            .map(|(i, &x)| Point::new(x, i as f32))
            .collect()
    }

    #[test]
    fn sorts_order_by_station() {
        for algo in [SortAlgorithm::Introsort, SortAlgorithm::LegacyQuickSort] {
            for n in [2usize, 3, 5, 16, 17, 40, 200] {
                let mut v: Vec<Point> = (0..n)
                    .map(|i| Point::new(((i * 7919) % n) as f32, i as f32))
                    .collect();
                sort_by_station(&mut v, grown_capacity(n), algo);
                assert!(v.windows(2).all(|w| w[0].x <= w[1].x), "{algo:?} {n}");
            }
        }
    }

    #[test]
    fn introsort_small_is_stable_legacy_is_not() {
        let mut a = pts(&[0.0, 1.0, 0.0]);
        sort_by_station(&mut a, 4, SortAlgorithm::Introsort);
        assert_eq!(a[0].y, 0.0);
        let mut b = pts(&[0.0, 1.0, 0.0]);
        sort_by_station(&mut b, 4, SortAlgorithm::LegacyQuickSort);
        assert!(b.windows(2).all(|w| w[0].x <= w[1].x));
    }

    #[test]
    fn rasterize_walks_diagonal() {
        let g = RasterGrid::new(4, 4, 4.0, 0.0, 4.0, 0.0);
        let mut cells = Vec::new();
        rasterize_segment(&g, &Seg::new(0.5, 3.5, 3.5, 0.5), 0.0, |r, c| {
            cells.push((r, c))
        });
        assert_eq!(cells.first(), Some(&(0, 0)));
        assert_eq!(cells.last(), Some(&(3, 3)));
        assert!(
            cells
                .windows(2)
                .all(|w| (w[1].0 - w[0].0) + (w[1].1 - w[0].1) == 1)
        );
    }

    #[test]
    fn clip_and_intersect() {
        let mut s = Seg::new(-1.0, 0.5, 2.0, 0.5);
        assert!(s.clip_to_extent(0.0, 1.0, 0.0, 1.0));
        assert_eq!((s.ax, s.bx), (0.0, 1.0));
        let e = Seg::new(0.5, 0.0, 0.5, 1.0);
        let (t1, t2) = intersect(&s, &e, 1e-6).unwrap();
        assert_eq!((t1, t2), (0.5, 0.5));
    }

    #[test]
    fn filter_keeps_ends() {
        let p = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(2.0, 1.0),
        ];
        let mut k = Vec::new();
        filter_keep_list(&p, 0.01, &mut k);
        assert_eq!(k, vec![0, 1, 2]);
    }
}
