//! The per-cell raster grid of native Stage 4 and the exact polygon rasterization rule.
//!
//! HEC-RAS 7.0.1 samples each cell's terrain on a small north-up grid sized from the cell
//! polygon's bounding box (at most 10,000 pixels, see [`RasterGrid::fit`]) and marks the pixels
//! whose centres the cell polygon covers with a scanline rasterizer. Volume tables are built
//! from those marked pixels only, so both the grid geometry and the inclusion rule must match
//! the native code bit for bit: one pixel more or less changes a whole elevation–volume curve.
//!
//! Everything here is binary64 arithmetic in the native operation order. Rounding to an integer
//! index uses `floor` (and the native `Math.Round` of an already integral value, which is the
//! identity).

/// A north-up grid of square pixels: `rows` × `cols` pixels of side `cell_size` whose outer
/// edges are `min_x`, `max_x`, `min_y`, `max_y`. Row 0 is the northern row.
///
/// `cell_size` is derived from the extent and counts (the larger of the two pixel sides), as the
/// native grid type does, so the eastern/southern edge need not be exactly
/// `min_x + cols * cell_size`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RasterGrid {
    pub rows: i32,
    pub cols: i32,
    pub min_x: f64,
    pub max_x: f64,
    pub min_y: f64,
    pub max_y: f64,
    pub cell_size: f64,
}

/// An inclusive row/column window of a [`RasterGrid`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RowColRange {
    pub min_row: i32,
    pub max_row: i32,
    pub min_col: i32,
    pub max_col: i32,
}

/// The native "index of the pixel containing a coordinate": the floor of the offset in pixels,
/// saturated to the `i32` range.
#[inline]
fn floor_index(offset_pixels: f64) -> i32 {
    let f = offset_pixels.floor();
    if f >= 2147483647.0 {
        i32::MAX
    } else if f <= -2147483648.0 {
        i32::MIN
    } else {
        f as i32
    }
}

impl RasterGrid {
    /// A grid with explicit counts and edges; the pixel side is the larger of the two pixel
    /// dimensions the edges imply.
    pub fn new(rows: i32, cols: i32, max_x: f64, min_x: f64, max_y: f64, min_y: f64) -> Self {
        let cell_size = ((max_x - min_x) / cols as f64).max((max_y - min_y) / rows as f64);
        Self {
            rows,
            cols,
            min_x,
            max_x,
            min_y,
            max_y,
            cell_size,
        }
    }

    /// The grid native Stage 4 samples a cell on: at most `max_cell_count` pixels of one size,
    /// centred on the bounding box and padded by 1% (the native routine).
    pub fn fit(max_cell_count: i32, max_x: f64, min_x: f64, max_y: f64, min_y: f64) -> Self {
        let (mut max_x, mut min_x, mut max_y, mut min_y) = (max_x, min_x, max_y, min_y);
        let mut max_cell_count = max_cell_count as i64;
        if max_x == min_x && max_y == min_y {
            max_cell_count = 1;
        }
        if max_x == min_x {
            if max_x == 0.0 {
                max_x += 0.01;
                min_x -= 0.01;
            } else if max_x > 0.0 {
                max_x *= 1.01;
                min_x *= 0.99;
            } else {
                max_x *= 0.99;
                min_x *= 1.01;
            }
        }
        if max_y == min_y {
            if max_y == 0.0 {
                max_y += 0.01;
                min_y -= 0.01;
            } else if max_y > 0.0 {
                max_y *= 1.01;
                min_y *= 0.99;
            } else {
                max_y *= 0.99;
                min_y *= 1.01;
            }
        }
        let width = max_x - min_x;
        let height = max_y - min_y;
        let aspect = width / height;
        let (rows, cols): (i64, i64);
        if max_cell_count <= 1 {
            rows = 1;
            cols = 1;
        } else if height == 0.0 {
            rows = 1;
            cols = max_cell_count;
        } else if width == 0.0 {
            rows = max_cell_count;
            cols = 1;
        } else {
            let s = (max_cell_count as f64 / aspect).sqrt();
            let c = (s * aspect).floor() as i64;
            let r = s.floor() as i64;
            if r == 0 {
                rows = 1;
                cols = max_cell_count;
            } else if c == 0 {
                cols = 1;
                rows = max_cell_count;
            } else {
                rows = r;
                cols = c;
            }
        }
        let size = (height / rows as f64).max(width / cols as f64) * 1.01;
        let cx = min_x + 0.5 * width;
        let cy = min_y + 0.5 * height;
        let half_w = 0.5 * cols as f64 * size;
        let half_h = 0.5 * rows as f64 * size;
        Self::new(
            rows.min(i32::MAX as i64) as i32,
            cols.min(i32::MAX as i64) as i32,
            cx + half_w,
            cx - half_w,
            cy + half_h,
            cy - half_h,
        )
    }

    #[inline]
    pub fn cell_count(&self) -> usize {
        self.rows as usize * self.cols as usize
    }

    #[inline]
    pub fn row(&self, y: f64) -> i32 {
        floor_index((self.max_y - y) / self.cell_size)
    }

    #[inline]
    pub fn col(&self, x: f64) -> i32 {
        floor_index((x - self.min_x) / self.cell_size)
    }

    #[inline]
    pub fn cell_min_x(&self, col: i32) -> f64 {
        self.min_x + self.cell_size * col as f64
    }

    #[inline]
    pub fn cell_max_x(&self, col: i32) -> f64 {
        self.min_x + self.cell_size * (col + 1) as f64
    }

    #[inline]
    pub fn cell_center_x(&self, col: i32) -> f64 {
        self.min_x + self.cell_size * (col as f64 + 0.5)
    }

    #[inline]
    pub fn cell_max_y(&self, row: i32) -> f64 {
        self.max_y - self.cell_size * row as f64
    }

    #[inline]
    pub fn cell_min_y(&self, row: i32) -> f64 {
        self.max_y - self.cell_size * (row + 1) as f64
    }

    #[inline]
    pub fn cell_center_y(&self, row: i32) -> f64 {
        self.max_y - self.cell_size * (row as f64 + 0.5)
    }

    #[inline]
    pub fn cell_index(&self, row: i32, col: i32) -> i32 {
        col + row * self.cols
    }

    /// Whether the grid's extent touches the box (edges inclusive).
    pub fn overlaps(&self, min_x: f64, max_x: f64, min_y: f64, max_y: f64) -> bool {
        !(self.max_x < min_x || self.min_x > max_x || self.min_y > max_y || self.max_y < min_y)
    }

    /// Rows whose extent a vertical span `[min_y, max_y]` can reach, clamped to the grid;
    /// `None` when the span lies wholly above or below it.
    pub fn rows_in_range(&self, min_y: f64, max_y: f64) -> Option<(i32, i32)> {
        if min_y >= self.max_y || max_y <= self.min_y {
            return None;
        }
        let min_row = self.row(max_y).max(0);
        let max_row = self.row(min_y).min(self.rows - 1);
        Some((min_row, max_row))
    }

    /// The rows and columns covering a box, clamped to the grid.
    pub fn row_col_range(&self, min_x: f64, max_x: f64, min_y: f64, max_y: f64) -> RowColRange {
        RowColRange {
            min_col: if min_x <= self.min_x {
                0
            } else {
                self.col(min_x)
            },
            max_col: if max_x >= self.max_x {
                self.cols - 1
            } else {
                self.col(max_x)
            },
            max_row: if min_y <= self.min_y {
                self.rows - 1
            } else {
                self.row(min_y)
            },
            min_row: if max_y >= self.max_y {
                0
            } else {
                self.row(max_y)
            },
        }
    }

    /// The column holding `x` and the fractional position across it, binary32 as native;
    /// clamped to the first/last column (fraction 0/1) outside the grid.
    pub fn col_and_fraction(&self, x: f64) -> (i32, f32) {
        let c = self.col(x);
        let frac = ((x - self.cell_min_x(c)) / self.cell_size) as f32;
        if c < 0 {
            (0, 0.0)
        } else if c >= self.cols {
            (self.cols - 1, 1.0)
        } else {
            (c, frac)
        }
    }

    /// The row holding `y` and the fractional position down it (from its northern edge).
    pub fn row_and_fraction(&self, y: f64) -> (i32, f32) {
        let r = self.row(y);
        let frac = ((self.cell_max_y(r) - y) / self.cell_size) as f32;
        if r < 0 {
            (0, 0.0)
        } else if r >= self.rows {
            (self.rows - 1, 1.0)
        } else {
            (r, frac)
        }
    }

    /// The `tile_size`² sub-grid exactly covering pixel `(row, col)`.
    pub fn pixel_subgrid(&self, row: i32, col: i32, tile_size: i32) -> RasterGrid {
        RasterGrid::new(
            tile_size,
            tile_size,
            self.cell_max_x(col),
            self.cell_min_x(col),
            self.cell_max_y(row),
            self.cell_min_y(row),
        )
    }
}

/// A single-part polygon ring in native vertex order, closed (the last vertex repeats the first).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Polygon {
    pub points: Vec<[f64; 2]>,
    /// Additional rings (extra outer parts or interior holes) for multipart polygons.
    pub extra_parts: Vec<Vec<[f64; 2]>>,
    pub min_x: f64,
    pub max_x: f64,
    pub min_y: f64,
    pub max_y: f64,
}

impl Polygon {
    /// Closes the ring when the last vertex differs from the first, as the native polygon type
    /// does on construction.
    pub fn new(mut points: Vec<[f64; 2]>) -> Self {
        if let (Some(&first), Some(&last)) = (points.first(), points.last())
            && first != last
        {
            points.push(first);
        }
        let mut p = Self {
            points,
            extra_parts: Vec::new(),
            ..Default::default()
        };
        p.update_extent();
        p
    }

    /// Build a single- or multi-part polygon (outer rings and interior holes).
    pub fn from_parts(mut parts: Vec<Vec<[f64; 2]>>) -> Self {
        for ring in &mut parts {
            if let (Some(&first), Some(&last)) = (ring.first(), ring.last())
                && first != last
            {
                ring.push(first);
            }
        }
        let mut iter = parts.into_iter();
        let points = iter.next().unwrap_or_default();
        let extra_parts = iter.collect();
        let mut p = Self {
            points,
            extra_parts,
            ..Default::default()
        };
        p.update_extent();
        p
    }

    /// Reuse the allocation for another ring.
    pub fn assign(&mut self, points: impl IntoIterator<Item = [f64; 2]>) {
        self.points.clear();
        self.extra_parts.clear();
        self.points.extend(points);
        if let (Some(&first), Some(&last)) = (self.points.first(), self.points.last())
            && first != last
        {
            self.points.push(first);
        }
        self.update_extent();
    }

    fn update_extent(&mut self) {
        let (mut min_x, mut max_x, mut min_y, mut max_y) = (f64::NAN, f64::NAN, f64::NAN, f64::NAN);
        let all_pts = self
            .points
            .iter()
            .chain(self.extra_parts.iter().flat_map(|r| r.iter()));
        for (i, p) in all_pts.enumerate() {
            if i == 0 {
                (min_x, max_x, min_y, max_y) = (p[0], p[0], p[1], p[1]);
                continue;
            }
            if p[0] < min_x {
                min_x = p[0];
            }
            if p[0] > max_x {
                max_x = p[0];
            }
            if p[1] < min_y {
                min_y = p[1];
            }
            if p[1] > max_y {
                max_y = p[1];
            }
        }
        self.min_x = min_x;
        self.max_x = max_x;
        self.min_y = min_y;
        self.max_y = max_y;
    }

    /// Native polygon area: trapezoids against the minimum y, summed in vertex order and halved.
    /// Positive for the clockwise rings native Stage 4 builds.
    pub fn area(&self) -> f64 {
        let mut total = 0.0;
        for ring in std::iter::once(&self.points).chain(self.extra_parts.iter()) {
            let n = ring.len();
            if n < 2 {
                continue;
            }
            let mut sum = 0.0;
            for j in 0..n - 1 {
                let a = ring[j];
                let b = ring[j + 1];
                let dx = b[0] - a[0];
                sum += ((a[1] - self.min_y) + (b[1] - self.min_y)) * dx;
            }
            total += sum * 0.5;
        }
        0.0 + total
    }

    /// Next vertex along a closed ring; past the closing vertex it wraps to vertex 1.
    #[inline]
    fn ring_next(ring: &[[f64; 2]], i: usize) -> usize {
        if i + 1 == ring.len() { 1 } else { i + 1 }
    }

    /// Previous vertex along a closed ring; before vertex 0 it wraps to the last distinct vertex.
    #[inline]
    fn ring_prev(ring: &[[f64; 2]], i: usize) -> usize {
        if i == 0 { ring.len() - 2 } else { i - 1 }
    }

    /// Whether a ring passes vertically through vertex `i` (its neighbours lie on opposite
    /// sides of its y), with the native tie rules for horizontal neighbours.
    fn ring_vertex_between(ring: &[[f64; 2]], i: usize) -> bool {
        let y = ring[i][1];
        let dn = ring[Self::ring_next(ring, i)][1] - y;
        let dp = ring[Self::ring_prev(ring, i)][1] - y;
        if dn == 0.0 && dp == 0.0 {
            return false;
        }
        if dn == 0.0 {
            return dp > 0.0;
        }
        if dp == 0.0 {
            return dn > 0.0;
        }
        (dn > 0.0) != (dp > 0.0)
    }

    /// Marks in `mask` (row-major, `grid.cell_count()` long) every pixel whose centre the
    /// polygon covers, by the native scanline rule; returns whether any pixel was marked.
    /// `mask` is not cleared first.
    pub fn rasterize(
        &self,
        grid: &RasterGrid,
        mask: &mut [bool],
        scratch: &mut RasterizeScratch,
    ) -> bool {
        if self.points.len() < 2
            || self.min_x.is_nan()
            || self.min_y.is_nan()
            || !grid.overlaps(self.min_x, self.max_x, self.min_y, self.max_y)
        {
            return false;
        }
        let rows = grid.rows.max(0) as usize;
        if scratch.rows.len() < rows {
            scratch.rows.resize_with(rows, Vec::new);
        }
        let top = grid.row(self.max_y.min(grid.max_y)).max(0);
        let bottom = grid.row(self.min_y.max(grid.min_y)).min(grid.rows - 1);
        for r in top..=bottom {
            scratch.rows[r as usize].clear();
        }
        let eps = grid.cell_size * 1e-5;
        let max_x = grid.max_x;
        let data = &mut scratch.rows;

        // Accumulate scanline intersections across all parts (outer rings and holes)
        // into the same row buffers, then sort and apply the even-odd fill rule.
        for ring in std::iter::once(&self.points).chain(self.extra_parts.iter()) {
            if ring.len() < 2 {
                continue;
            }
            for k in 0..ring.len() - 1 {
                let a = ring[k];
                let b = ring[k + 1];
                let mut dy = b[1] - a[1];
                if dy == 0.0 {
                    continue;
                }
                let (mut y1, x1, mut y2, x2, low, high);
                if dy > 0.0 {
                    (y1, x1, y2, x2) = (a[1], a[0], b[1], b[0]);
                    low = k;
                    high = Self::ring_next(ring, low);
                } else {
                    (y1, x1, y2, x2) = (b[1], b[0], a[1], a[0]);
                    dy = -dy;
                    high = k;
                    low = Self::ring_next(ring, high);
                }
                let Some((min_row, max_row)) = grid.rows_in_range(y1, y2) else {
                    continue;
                };
                let slope = (x2 - x1) / dy;
                let cy = grid.cell_center_y(min_row);
                if y2 == cy {
                    y2 -= eps;
                }
                if y1 == cy {
                    y1 -= eps;
                }
                let row = &mut data[min_row as usize];
                if y2 == cy {
                    if x2 < max_x {
                        vertex_crossing(row, x2, Self::ring_vertex_between(ring, high));
                    }
                } else if y1 == cy {
                    if x1 < max_x {
                        vertex_crossing(row, x1, Self::ring_vertex_between(ring, low));
                    }
                } else if y2 > cy && y1 < cy {
                    let x = x1 + (cy - y1) * slope;
                    if x < max_x {
                        row.push(x);
                    }
                }
                if max_row <= min_row {
                    continue;
                }
                let cy = grid.cell_center_y(max_row);
                if y1 == cy {
                    y1 -= eps;
                }
                let row = &mut data[max_row as usize];
                if y1 == cy {
                    if x1 < max_x {
                        vertex_crossing(row, x1, Self::ring_vertex_between(ring, low));
                    }
                } else if y1 < cy {
                    let x = x1 + (cy - y1) * slope;
                    if x < max_x {
                        row.push(x);
                    }
                }
                for l in min_row + 1..max_row {
                    let x = x1 + (grid.cell_center_y(l) - y1) * slope;
                    if x < max_x {
                        data[l as usize].push(x);
                    }
                }
            }
        }

        let mut any = false;
        for m in top..=bottom {
            let row = &mut data[m as usize];
            if row.is_empty() {
                continue;
            }
            row.sort_by(|a, b| a.total_cmp(b));
            if row.len() % 2 != 0 {
                row.push(max_x);
            }
            let base = (m * grid.cols) as usize;
            for pair in row.chunks_exact(2) {
                let (x0, x1) = (pair[0], pair[1]);
                if !(x1 > grid.min_x) {
                    continue;
                }
                let c0 = if x0 < grid.min_x {
                    0
                } else {
                    let c = grid.col(x0);
                    if x0 > grid.cell_center_x(c) { c + 1 } else { c }
                };
                let c1 = if x1 >= max_x {
                    grid.cols - 1
                } else {
                    let c = grid.col(x1);
                    if x1 < grid.cell_center_x(c) { c - 1 } else { c }
                };
                for c in c0..=c1 {
                    mask[base + c as usize] = true;
                    any = true;
                }
            }
        }
        any
    }
}

/// A scanline row hit exactly at a vertex: kept once when the ring passes through the vertex,
/// dropped when the vertex is a local extremum.
#[inline]
fn vertex_crossing(row: &mut Vec<f64>, x: f64, between: bool) {
    if between {
        if !row.contains(&x) {
            row.push(x);
        }
    } else if let Some(i) = row.iter().position(|v| *v == x) {
        row.remove(i);
    }
}

/// Reusable per-row crossing lists for [`Polygon::rasterize`].
#[derive(Default, Debug)]
pub struct RasterizeScratch {
    rows: Vec<Vec<f64>>,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fit_square_box_is_100_by_100() {
        let g = RasterGrid::fit(10_000, 100.0, 0.0, 100.0, 0.0);
        assert_eq!((g.rows, g.cols), (100, 100));
        assert!((g.cell_size - 1.01).abs() < 1e-12);
        assert!(g.cell_count() <= 10_000);
        // Centred on the box.
        assert!(((g.min_x + g.max_x) * 0.5 - 50.0).abs() < 1e-9);
    }

    #[test]
    fn fit_wide_box_keeps_pixels_square_and_bounded() {
        let g = RasterGrid::fit(10_000, 400.0, 0.0, 100.0, 0.0);
        assert_eq!((g.rows, g.cols), (50, 200));
        assert!(g.cell_count() <= 10_000);
    }

    #[test]
    fn clockwise_square_area_is_positive() {
        // Clockwise: up the left side, along the top, down the right side.
        let p = Polygon::new(vec![[0.0, 0.0], [0.0, 10.0], [10.0, 10.0], [10.0, 0.0]]);
        assert_eq!(p.points.len(), 5);
        assert_eq!(p.area(), 100.0);
    }

    #[test]
    fn rasterize_square_marks_covered_centres() {
        let p = Polygon::new(vec![[0.0, 0.0], [0.0, 10.0], [10.0, 10.0], [10.0, 0.0]]);
        let g = RasterGrid::fit(10_000, p.max_x, p.min_x, p.max_y, p.min_y);
        let mut mask = vec![false; g.cell_count()];
        let mut s = RasterizeScratch::default();
        assert!(p.rasterize(&g, &mut mask, &mut s));
        let mut expect = 0;
        for r in 0..g.rows {
            for c in 0..g.cols {
                let (x, y) = (g.cell_center_x(c), g.cell_center_y(r));
                if x > 0.0 && x < 10.0 && y > 0.0 && y < 10.0 {
                    expect += 1;
                    assert!(mask[g.cell_index(r, c) as usize], "({r},{c})");
                }
            }
        }
        assert_eq!(mask.iter().filter(|m| **m).count(), expect);
    }

    #[test]
    fn rasterize_triangle_matches_centre_test() {
        let p = Polygon::new(vec![[0.0, 0.0], [3.3, 9.7], [10.1, 0.4]]);
        let g = RasterGrid::fit(10_000, p.max_x, p.min_x, p.max_y, p.min_y);
        let mut mask = vec![false; g.cell_count()];
        let mut s = RasterizeScratch::default();
        p.rasterize(&g, &mut mask, &mut s);
        // Crossing-number point-in-polygon at pixel centres (no centre lies on an edge here).
        let inside = |x: f64, y: f64| {
            let mut c = false;
            for w in p.points.windows(2) {
                let (a, b) = (w[0], w[1]);
                if (a[1] > y) != (b[1] > y) {
                    let xi = a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
                    if x < xi {
                        c = !c;
                    }
                }
            }
            c
        };
        for r in 0..g.rows {
            for c in 0..g.cols {
                let want = inside(g.cell_center_x(c), g.cell_center_y(r));
                assert_eq!(mask[g.cell_index(r, c) as usize], want, "({r},{c})");
            }
        }
    }

    #[test]
    fn multipart_polygon_subtracts_hole_and_unites_disjoint_parts() {
        let with_hole = Polygon::from_parts(vec![
            vec![
                [0.0, 0.0],
                [0.0, 10.0],
                [10.0, 10.0],
                [10.0, 0.0],
                [0.0, 0.0],
            ],
            vec![[3.0, 3.0], [7.0, 3.0], [7.0, 7.0], [3.0, 7.0], [3.0, 3.0]],
        ]);
        assert!((with_hole.area() - 84.0).abs() < 1e-9);
        let g = RasterGrid::fit(
            10_000,
            with_hole.max_x,
            with_hole.min_x,
            with_hole.max_y,
            with_hole.min_y,
        );
        let mut mask = vec![false; g.cell_count()];
        let mut s = RasterizeScratch::default();
        assert!(with_hole.rasterize(&g, &mut mask, &mut s));
        for r in 0..g.rows {
            for c in 0..g.cols {
                let (x, y) = (g.cell_center_x(c), g.cell_center_y(r));
                if x > 3.1 && x < 6.9 && y > 3.1 && y < 6.9 {
                    assert!(!mask[g.cell_index(r, c) as usize], "hole center ({x},{y})");
                }
            }
        }

        let disjoint = Polygon::from_parts(vec![
            vec![[0.0, 0.0], [0.0, 4.0], [4.0, 4.0], [4.0, 0.0], [0.0, 0.0]],
            vec![[6.0, 0.0], [6.0, 4.0], [10.0, 4.0], [10.0, 0.0], [6.0, 0.0]],
        ]);
        assert!((disjoint.area() - 32.0).abs() < 1e-9);
    }
}

#[cfg(test)]
mod cell_grid_boundary_tests {
    use super::*;

    #[test]
    fn composite_grid_fits_thin_and_transposed_extents() {
        for (width, height, rows, cols) in [
            (8., 1., 35, 282),
            (1., 8., 282, 35),
            (1., 1., 100, 100),
            (1e-8, 1., 10_000, 1),
        ] {
            let grid = RasterGrid::fit(10_000, width, 0., height, 0.);
            assert_eq!((grid.rows, grid.cols), (rows, cols));
            assert!(
                grid.min_x <= 0. && grid.max_x >= width && grid.min_y <= 0. && grid.max_y >= height
            );
        }
        let half = 1.010025_f64;
        for width in [half.next_down(), half, half.next_up()] {
            let grid = RasterGrid::fit(10_000, width, 0., 1., 0.);
            assert_eq!((grid.rows, grid.cols), (99, 100));
        }
    }

    #[test]
    fn concave_horizontal_edge_uses_the_scanline_vertex_rule() {
        let grid = RasterGrid::new(4, 4, 4., 0., 4., 0.);
        let edge = 2.5_f64;
        for (y, row) in [
            (edge.next_down(), [true, true, false, false]),
            (edge, [true, true, false, false]),
            (edge.next_up(), [true; 4]),
        ] {
            let polygon = Polygon::new(vec![
                [0., 0.],
                [0., 4.],
                [2., 4.],
                [2., y],
                [4., y],
                [4., 0.],
            ]);
            let mut mask = [false; 16];
            polygon.rasterize(&grid, &mut mask, &mut RasterizeScratch::default());
            assert_eq!(&mask[0..4], &[true, true, false, false]);
            assert_eq!(&mask[4..8], &row);
            assert_eq!(&mask[8..], &[true; 8]);
        }
    }
}
