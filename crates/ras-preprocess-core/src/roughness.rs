//! `Multiple Face Mann n`: per-face Manning's n breakpoint profiles.
//!
//! For every face polyline (face point A, the face's perimeter points, face point B) the pass
//! produces a step profile `[(station, n)]`: `n` holds from `station` to the next breakpoint,
//! stations measured along the polyline from its start. Stage 3 consumes the profiles through
//! [`crate::compute_face_table_multi_n`].
//!
//! The pass has four steps, each reproduced in the native order:
//!
//! 1. **Raster pieces.** The land cover is processed per 256×256 TIFF tile. Each polyline
//!    segment is walked across the tile grid, then across the pixels of each tile it touches;
//!    every pixel contributes the station interval where the segment crosses it, with the
//!    pixel's class and base n. Per face the pieces are sorted by start station, the first
//!    start is set to 0, and runs of one class are merged.
//! 2. **Region pieces.** Each calibration region clips the polyline; overlapping regions are
//!    resolved by region index, the highest index winning.
//! 3. **Combine.** Region intervals replace the raster pieces they overlap with the region's
//!    per-class value (falling back to the base value).
//! 4. **Gaps and emission.** Uncovered stretches become NoData pieces; breakpoints are emitted
//!    where n changes and around region pieces; NoData becomes the area default n.
//!
//! Arithmetic: stations and intersections are binary64; segment lengths use the native
//! `Math.Pow(Math.Pow(dx, 2) + Math.Pow(dy, 2), 0.5)` ([`crate::dotnet::math_pow`]); stations
//! are cast to `f32` only when emitted.

use std::collections::HashMap;

use crate::dotnet::math_pow;
use crate::landcover::{ManningsTable, NO_DATA, RegionPolygon};
use crate::polygon_edges::PolygonEdges;
use crate::polygon_raster::RasterGrid;

/// Native land cover tile side in pixels.
pub const TILE_SIZE: i32 = 256;

/// Native default horizontal decimal places (gap-fill tolerance `10^-places`).
pub const DEFAULT_HORIZONTAL_DECIMAL_PLACES: i32 = 1;

#[derive(Clone, Copy, Debug, PartialEq)]
struct Seg {
    a: [f64; 2],
    b: [f64; 2],
}

impl Seg {
    #[inline]
    fn dx(&self) -> f64 {
        self.b[0] - self.a[0]
    }
    #[inline]
    fn dy(&self) -> f64 {
        self.b[1] - self.a[1]
    }
    #[inline]
    fn length(&self) -> f64 {
        math_pow(
            math_pow(self.a[0] - self.b[0], 2.0) + math_pow(self.a[1] - self.b[1], 2.0),
            0.5,
        )
    }
    fn min_x(&self) -> f64 {
        self.a[0].min(self.b[0])
    }
    fn max_x(&self) -> f64 {
        self.a[0].max(self.b[0])
    }
    fn min_y(&self) -> f64 {
        self.a[1].min(self.b[1])
    }
    fn max_y(&self) -> f64 {
        self.a[1].max(self.b[1])
    }

    /// Native segment intersection: parameter `t1` along `self` when the segments meet
    /// (with the 1e-6 parametric tolerance, clamped to `[0, 1]`).
    fn intersect(&self, other: &Seg) -> Option<f64> {
        self.intersect_raw(other).map(|(t1, ..)| t1)
    }

    /// Native the native routine (eps 1e-6): `(t1, t2)` clamped to `[0, 1]`, then the
    /// unclamped `(t1, t2)`; `t1` along `self`, `t2` along `other`.
    fn intersect_raw(&self, other: &Seg) -> Option<(f64, f64, f64, f64)> {
        let eps = 1e-6;
        if self.max_x() + eps < other.min_x()
            || self.min_x() - eps > other.max_x()
            || self.min_y() - eps > other.max_y()
            || self.max_y() + eps < other.min_y()
        {
            return None;
        }
        let (d1x, d1y, d2x, d2y) = (self.dx(), self.dy(), other.dx(), other.dy());
        let den = d2y * d1x - d2x * d1y;
        if den == 0.0 {
            return None;
        }
        let ay = self.a[1] - other.a[1];
        let ax = self.a[0] - other.a[0];
        let t1 = (d2x * ay - d2y * ax) / den;
        let t2 = (d1x * ay - d1y * ax) / den;
        if t1 > -eps && t1 < 1.0 + eps && t2 > -eps && t2 < 1.0 + eps {
            return Some((t1.clamp(0.0, 1.0), t2.clamp(0.0, 1.0), t1, t2));
        }
        None
    }
    /// Liang–Barsky clip to a box, as the native routine.
    fn clip(&mut self, min_x: f64, max_x: f64, min_y: f64, max_y: f64) -> bool {
        if self.max_x() < min_x
            || self.min_x() > max_x
            || self.min_y() > max_y
            || self.max_y() < min_y
        {
            return false;
        }
        let (mut t0, mut t1) = (0.0f64, 1.0f64);
        fn clip_p(p: f64, q: f64, t0: &mut f64, t1: &mut f64) -> bool {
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
        let dx = self.dx();
        if !(clip_p(-dx, self.a[0] - min_x, &mut t0, &mut t1)
            && clip_p(dx, max_x - self.a[0], &mut t0, &mut t1))
        {
            return false;
        }
        let dy = self.dy();
        if !(clip_p(-dy, self.a[1] - min_y, &mut t0, &mut t1)
            && clip_p(dy, max_y - self.a[1], &mut t0, &mut t1))
        {
            return false;
        }
        if t1 < 1.0 {
            self.b = [self.a[0] + t1 * dx, self.a[1] + t1 * dy];
        }
        if t0 > 0.0 {
            self.a = [self.a[0] + t0 * dx, self.a[1] + t0 * dy];
        }
        true
    }
}

#[inline]
fn roughly_contains(g: &RasterGrid, p: [f64; 2]) -> bool {
    !(p[0] < g.min_x || p[0] > g.max_x || p[1] < g.min_y || p[1] > g.max_y)
}

/// Native the native routine: the pixels a segment crosses, in walk order.
fn compute_cells(grid: &RasterGrid, segment: Seg, mut fill: impl FnMut(i32, i32)) {
    let mut s = segment;
    if (!roughly_contains(grid, s.a) || !roughly_contains(grid, s.b))
        && !s.clip(grid.min_x, grid.max_x, grid.min_y, grid.max_y)
    {
        return;
    }
    let fix = |v: i32, n: i32| {
        if v < 0 {
            0
        } else if v == n {
            n - 1
        } else {
            v
        }
    };
    let r0 = fix(grid.row(s.a[1]), grid.rows);
    let c0 = fix(grid.col(s.a[0]), grid.cols);
    let r1 = fix(grid.row(s.b[1]), grid.rows);
    let c1 = fix(grid.col(s.b[0]), grid.cols);
    let dc = c1 - c0;
    let dr = r1 - r0;
    // The walk measures boundary crossings against the (clipped) segment.
    let (dx, dy) = (s.dx(), s.dy());
    if dc == 0 && dr == 0 {
        fill(r0, c0);
        return;
    }
    if dc == 0 {
        let step = dr.signum();
        let mut r = r0;
        loop {
            fill(r, c0);
            if r == r1 {
                break;
            }
            r += step;
        }
        return;
    }
    if dr == 0 {
        let step = dc.signum();
        let mut c = c0;
        loop {
            fill(r0, c);
            if c == c1 {
                break;
            }
            c += step;
        }
        return;
    }
    let (mut c, mut r) = (c0, r0);
    fill(r, c);
    while !(c == c1 && r == r1) {
        let ty = if dr > 0 {
            (grid.cell_min_y(r) - s.a[1]) / dy
        } else {
            (grid.cell_max_y(r) - s.a[1]) / dy
        };
        let tx = if dc > 0 {
            (grid.cell_max_x(c) - s.a[0]) / dx
        } else {
            (grid.cell_min_x(c) - s.a[0]) / dx
        };
        let step_row = if dr > 0 {
            ty < tx && r < r1
        } else {
            ty < tx && r > r1
        };
        if step_row || c == c1 {
            r += dr.signum();
        } else {
            c += dc.signum();
        }
        fill(r, c);
    }
}

/// One the native routine.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Piece {
    start: f64,
    end: f64,
    lc: i32,
    n: f32,
    ovr: i32,
    deleted: bool,
}

impl Piece {
    fn new(start: f64, end: f64, lc: i32, n: f32, ovr: i32) -> Self {
        Self {
            start,
            end,
            lc,
            n,
            ovr,
            deleted: false,
        }
    }
    fn same(&self, o: &Piece) -> bool {
        self.start.to_bits() == o.start.to_bits()
            && self.end.to_bits() == o.end.to_bits()
            && self.lc == o.lc
            && self.n.to_bits() == o.n.to_bits()
            && self.ovr == o.ovr
            && self.deleted == o.deleted
    }
}

fn subtract_range(a0: f64, a1: f64, b0: f64, b1: f64) -> Vec<(f64, f64)> {
    if b1 <= a0 || b0 >= a1 {
        return vec![(a0, a1)];
    }
    let mut out = Vec::with_capacity(2);
    if a0 < b0 {
        out.push((a0, b0));
    }
    if b1 < a1 {
        out.push((b1, a1));
    }
    out
}

fn overlapping_range(a0: f64, a1: f64, b0: f64, b1: f64) -> Option<(f64, f64)> {
    let l = a0.max(b0);
    let r = a1.min(b1);
    (l <= r).then_some((l, r))
}

fn sort_by_start(v: &mut [Piece]) {
    // Stable, like LINQ OrderBy.
    v.sort_by(|a, b| {
        a.start
            .partial_cmp(&b.start)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
}

/// A calibration region as the polyline pass sees it.
#[derive(Clone, Debug)]
pub struct PolylineRegion {
    pub polygon: RegionPolygon,
    /// the native routine: the region's scalar n (used for region stretches no raster covers).
    pub scalar_n: f32,
}

/// The land cover tile grid (the native routine): one grid cell per 256×256 tile of
/// the land cover TIFF, registered to the TIFF and extended to cover `extent`
/// (`[min_x, max_x, min_y, max_y]`, the union of the raster and classification polygons).
pub fn land_cover_tile_grid(
    tiff_min_x: f64,
    tiff_max_y: f64,
    tiff_width: i32,
    tiff_height: i32,
    tiff_extent_width: f64,
    tiff_extent_height: f64,
    tile_size: i32,
    extent: [f64; 4],
) -> RasterGrid {
    let cs = (tiff_extent_width / tiff_width as f64).max(tiff_extent_height / tiff_height as f64);
    let tile = tile_size as f64 * cs;
    let wide = (tiff_width + tile_size - 1) / tile_size;
    let tall = (tiff_height + tile_size - 1) / tile_size;
    let g = RasterGrid::new(
        tall,
        wide,
        tiff_min_x + wide as f64 * tile,
        tiff_min_x,
        tiff_max_y,
        tiff_max_y - tall as f64 * tile,
    );
    // Union with the layer extent and with the extents of the tiles holding its corners.
    let (mut l, mut r, mut b, mut t) = (
        extent[0].min(g.min_x),
        extent[1].max(g.max_x),
        extent[2].min(g.min_y),
        extent[3].max(g.max_y),
    );
    let (c0, c1, r0, r1) = (g.col(l), g.col(r), g.row(t), g.row(b));
    for (row, col) in [(r0, c0), (r1, c1)] {
        l = l.min(g.cell_min_x(col));
        r = r.max(g.cell_max_x(col));
        b = b.min(g.cell_min_y(row));
        t = t.max(g.cell_max_y(row));
    }
    let add_left = ((g.min_x - l) / g.cell_size).ceil() as i32;
    let add_top = ((t - g.max_y) / g.cell_size).ceil() as i32;
    let add_right = ((r - g.max_x) / g.cell_size).ceil() as i32;
    let add_bottom = ((g.min_y - b) / g.cell_size).ceil() as i32;
    RasterGrid::new(
        g.rows + add_top + add_bottom,
        g.cols + add_right + add_left,
        g.max_x + g.cell_size * add_right as f64,
        g.min_x - g.cell_size * add_left as f64,
        g.max_y + g.cell_size * add_top as f64,
        g.min_y - g.cell_size * add_bottom as f64,
    )
}

/// Inputs of [`extract_mannings_n_polylines`].
pub struct PolylineInputs<'a> {
    /// Face polylines (A, perimeter points, B).
    pub polylines: &'a [Vec<[f64; 2]>],
    /// [`land_cover_tile_grid`].
    pub tiles: RasterGrid,
    pub table: &'a ManningsTable,
    pub regions: &'a [PolylineRegion],
    /// The area default n that replaces NoData breakpoints.
    pub replace_nodata: f32,
    pub horizontal_decimal_places: i32,
}

/// the native routine. `tile_ids(tile_row, tile_col, pixel_grid, out)` fills `out`
/// (row-major, `TILE_SIZE²`) with the classified land cover IDs of one tile's pixels.
pub fn extract_mannings_n_polylines(
    inputs: &PolylineInputs<'_>,
    mut tile_ids: impl FnMut(i32, i32, &RasterGrid, &mut Vec<i32>),
) -> Vec<Vec<[f32; 2]>> {
    let polylines = inputs.polylines;
    let lengths: Vec<Vec<f64>> = polylines
        .iter()
        .map(|p| {
            p.windows(2)
                .map(|w| Seg { a: w[0], b: w[1] }.length())
                .collect()
        })
        .collect();
    let total: Vec<f64> = lengths
        .iter()
        .map(|l| l.iter().fold(0.0, |a, b| a + b))
        .collect();
    let tol = |i: usize| (total[i] / 10000.0).max(1e-5);

    // 1a. Tiles to process, in first-touch order.
    let tiles = &inputs.tiles;
    let max_index = tiles.rows as i64 * tiles.cols as i64 - 1;
    let mut tile_order: Vec<i64> = Vec::new();
    let mut tile_work: HashMap<i64, Vec<(usize, usize, f64)>> = HashMap::new();
    for (i, poly) in polylines.iter().enumerate() {
        let mut station = 0.0f64;
        for j in 0..poly.len().saturating_sub(1) {
            let mut seg = Seg {
                a: poly[j],
                b: poly[j + 1],
            };
            if seg.clip(tiles.min_x, tiles.max_x, tiles.min_y, tiles.max_y) {
                compute_cells(tiles, seg, |r, c| {
                    let n = c as i64 + r as i64 * tiles.cols as i64;
                    if n >= 0 && n <= max_index {
                        tile_work
                            .entry(n)
                            .or_insert_with(|| {
                                tile_order.push(n);
                                Vec::new()
                            })
                            .push((i, j, station));
                    }
                });
            }
            station += lengths[i][j];
        }
    }

    // 1b. Pixel pieces per tile.
    let mut raw: HashMap<usize, Vec<Piece>> = HashMap::new();
    let mut ids = Vec::new();
    for n in &tile_order {
        let (tr, tc) = (
            (n / tiles.cols as i64) as i32,
            (n % tiles.cols as i64) as i32,
        );
        let pg = tiles.pixel_subgrid(tr, tc, TILE_SIZE);
        ids.clear();
        tile_ids(tr, tc, &pg, &mut ids);
        for &(i, j, start) in &tile_work[n] {
            let seg = Seg {
                a: polylines[i][j],
                b: polylines[i][j + 1],
            };
            let seg_len = lengths[i][j];
            compute_cells(&pg, seg, |r, c| {
                if r < 0 || r >= pg.rows || c < 0 || c >= pg.cols {
                    return;
                }
                let id = ids.get(pg.cell_index(r, c) as usize).copied().unwrap_or(0);
                let (x0, x1, y0, y1) = (
                    pg.cell_min_x(c),
                    pg.cell_max_x(c),
                    pg.cell_min_y(r),
                    pg.cell_max_y(r),
                );
                let p1 = [x0, y0];
                let p2 = [x0, y1];
                let p3 = [x1, y1];
                let p4 = [x1, y0];
                let mut hits: [f64; 4] = [0.0; 4];
                let mut nh = 0;
                for e in [
                    Seg { a: p1, b: p2 },
                    Seg { a: p2, b: p3 },
                    Seg { a: p3, b: p4 },
                    Seg { a: p4, b: p1 },
                ] {
                    if let Some(t) = seg.intersect(&e) {
                        hits[nh] = start + seg_len * t;
                        nh += 1;
                    }
                }
                let inside = |p: [f64; 2]| p[0] >= x0 && p[0] <= x1 && p[1] >= y0 && p[1] <= y1;
                let piece = if nh > 0 {
                    let v = hits[0];
                    let other = if nh > 1 {
                        hits[1]
                    } else if inside(seg.a) {
                        start
                    } else {
                        start + seg_len
                    };
                    Some((v.min(other), v.max(other)))
                } else if inside(seg.a) && inside(seg.b) {
                    Some((start, start + seg_len))
                } else {
                    None
                };
                if let Some((s, e)) = piece {
                    raw.entry(i).or_default().push(Piece::new(
                        s,
                        e,
                        id,
                        inputs.table.table_n(id, None),
                        -1,
                    ));
                }
            });
        }
    }

    // 1c. Merge runs of one class per face.
    let mut raster: Vec<Option<Vec<Piece>>> = vec![None; polylines.len()];
    for (i, slot) in raster.iter_mut().enumerate() {
        let Some(mut list) = raw.remove(&i) else {
            continue;
        };
        sort_by_start(&mut list);
        let mut first = list[0];
        first.start = 0.0;
        let mut out = vec![first];
        let last = list.len() - 1;
        for (k, item) in list.iter().enumerate() {
            let mut idx = out.len() - 1;
            if item.lc != out[idx].lc {
                out[idx].end = item.start;
                out.push(*item);
                idx = out.len() - 1;
            }
            if k == last {
                out[idx].end = item.end;
            }
        }
        *slot = Some(out);
    }

    // 2. Region pieces.
    let mut vector: Vec<Option<Vec<Piece>>> = vec![None; polylines.len()];
    if !inputs.regions.is_empty() {
        let edges: Vec<_> = inputs
            .regions
            .iter()
            .map(|region| PolygonEdges::new(region.polygon.stored_rings()))
            .collect();
        for (i, poly) in polylines.iter().enumerate() {
            let mut list: Vec<Piece> = Vec::new();
            let (pminx, pmaxx, pminy, pmaxy) = bbox(poly);
            for (r, region) in inputs.regions.iter().enumerate() {
                let g = &region.polygon;
                if g.max_x < pminx || g.min_x > pmaxx || g.max_y < pminy || g.min_y > pmaxy {
                    continue;
                }
                for (s0, s1) in clip_polyline(poly, &lengths[i], g, &edges[r]) {
                    let (a, b) = if s0 <= s1 { (s0, s1) } else { (s1, s0) };
                    list.push(Piece::new(a, b, r as i32, region.scalar_n, r as i32));
                }
            }
            if list.is_empty() {
                continue;
            }
            // Highest region index first; lower-index pieces lose the overlap.
            list.sort_by(|a, b| b.ovr.cmp(&a.ovr));
            let mut k = 0;
            while k < list.len() {
                let hi = list[k];
                if hi.deleted {
                    k += 1;
                    continue;
                }
                let mut m = k + 1;
                while m < list.len() {
                    let lo = list[m];
                    if lo.deleted {
                        m += 1;
                        continue;
                    }
                    if lo.ovr < hi.ovr {
                        let mut parts = subtract_range(lo.start, lo.end, hi.start, hi.end);
                        parts.retain(|(a, b)| (a - b).abs() >= tol(i));
                        match parts.len() {
                            0 => list[m].deleted = true,
                            1 => list[m] = Piece::new(parts[0].0, parts[0].1, lo.lc, lo.n, lo.ovr),
                            _ => {
                                list[m] = Piece::new(parts[0].0, parts[0].1, lo.lc, lo.n, lo.ovr);
                                list.insert(
                                    m + 1,
                                    Piece::new(parts[1].0, parts[1].1, lo.lc, lo.n, lo.ovr),
                                );
                            }
                        }
                    }
                    m += 1;
                }
                k += 1;
            }
            list.retain(|p| !p.deleted);
            sort_by_start(&mut list);
            vector[i] = Some(list);
        }
    }

    // 3. Combine.
    let mut all: Vec<Option<Vec<Piece>>> = Vec::with_capacity(polylines.len());
    for i in 0..polylines.len() {
        let combined = match (vector[i].take(), raster[i].take()) {
            (Some(mut vlist), Some(mut rlist)) => {
                sort_by_start(&mut rlist);
                let t = tol(i);
                let mut k = 0;
                while k < vlist.len() {
                    let mut v = vlist[k];
                    if (v.end - v.start).abs() < t {
                        k += 1;
                        continue;
                    }
                    let mut m = 0;
                    while m < rlist.len() {
                        let rp = rlist[m];
                        if (rp.end - rp.start).abs() < t {
                            m += 1;
                            continue;
                        }
                        if rp.start > v.end {
                            break;
                        }
                        if rp.deleted {
                            m += 1;
                            continue;
                        }
                        let Some((left, right)) =
                            overlapping_range(rp.start, rp.end, v.start, v.end)
                        else {
                            m += 1;
                            continue;
                        };
                        if left == right {
                            m += 1;
                            continue;
                        }
                        let rest = subtract_range(v.start, v.end, rp.start, rp.end);
                        let over = Piece::new(
                            left,
                            right,
                            v.lc,
                            inputs.table.table_n(rp.lc, Some(v.ovr as usize)),
                            v.ovr,
                        );
                        vlist[k] = over;
                        for (a, b) in rest {
                            if a >= right {
                                vlist.insert(k + 1, Piece::new(a, b, v.lc, v.n, v.ovr));
                            }
                        }
                        let rem = subtract_range(rp.start, rp.end, v.start, v.end);
                        match rem.len() {
                            0 => rlist[m].deleted = true,
                            1 => rlist[m] = Piece::new(rem[0].0, rem[0].1, rp.lc, rp.n, rp.ovr),
                            _ => {
                                rlist[m] = Piece::new(rem[0].0, rem[0].1, rp.lc, rp.n, rp.ovr);
                                rlist.insert(
                                    m + 1,
                                    Piece::new(rem[1].0, rem[1].1, rp.lc, rp.n, rp.ovr),
                                );
                            }
                        }
                        v = over;
                        m += 1;
                    }
                    k += 1;
                }
                let mut list: Vec<Piece> = vlist
                    .into_iter()
                    .chain(rlist)
                    .filter(|p| !p.deleted && p.start != p.end)
                    .collect();
                sort_by_start(&mut list);
                Some(list)
            }
            (Some(v), None) => Some(v),
            (None, Some(r)) => Some(r),
            (None, None) => None,
        };
        all.push(combined);
    }

    // 4a. NoData gaps.
    let gap = 1.0 / math_pow(10.0, inputs.horizontal_decimal_places as f64);
    for (i, slot) in all.iter_mut().enumerate() {
        let list = slot.get_or_insert_with(|| vec![Piece::new(0.0, total[i], -1, NO_DATA, -1)]);
        let mut sorted = list.clone();
        sort_by_start(&mut sorted);
        let mut last_end = 0.0f64;
        for p in &sorted {
            if p.start > last_end && p.start - last_end > gap {
                list.push(Piece::new(last_end, p.start, -1, NO_DATA, -1));
            }
            last_end = p.end;
        }
        if sorted.is_empty() || last_end < total[i] {
            list.push(Piece::new(last_end, total[i], -1, NO_DATA, -1));
        }
    }

    // 4b. Emit breakpoints.
    all.into_iter()
        .map(|slot| {
            let mut list = slot.unwrap_or_default();
            sort_by_start(&mut list);
            let Some(&first) = list.first() else {
                return Vec::new();
            };
            let mut stations = vec![first.start];
            let mut ns = vec![first.n];
            let mut prev_n = first.n;
            let mut far_end = first.end;
            let mut far_n = first.n;
            let mut in_region = first.ovr != -1;
            let mut region_end = if in_region { first.end } else { 0.0 };
            for item in &list {
                if item.same(&first) {
                    continue;
                }
                if in_region && item.start > region_end {
                    stations.push(region_end);
                    ns.push(far_n);
                }
                if item.ovr != -1 {
                    stations.push(item.start);
                    ns.push(item.n);
                    region_end = item.end;
                    in_region = true;
                } else if item.n != prev_n {
                    stations.push(item.start);
                    ns.push(item.n);
                    in_region = false;
                }
                prev_n = item.n;
                if item.end > far_end {
                    far_end = item.end;
                    far_n = item.n;
                }
            }
            stations
                .iter()
                .zip(ns)
                .map(|(s, n)| {
                    [
                        *s as f32,
                        if n == NO_DATA {
                            inputs.replace_nodata
                        } else {
                            n
                        },
                    ]
                })
                .collect()
        })
        .collect()
}

fn bbox(p: &[[f64; 2]]) -> (f64, f64, f64, f64) {
    let mut b = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for q in p {
        b.0 = b.0.min(q[0]);
        b.1 = b.1.max(q[0]);
        b.2 = b.2.min(q[1]);
        b.3 = b.3.max(q[1]);
    }
    b
}

/// Station on a polyline of its nearest point (the native routine + the native routine):
/// a full scan over the segments, the first at the smallest distance winning; on each segment
/// `t = ((p - a) · d / L) / L` clamped to `[0, 1]`, station = cumulative + `L × t`.
fn nearest_station(poly: &[[f64; 2]], seg_lengths: &[f64], p: [f64; 2]) -> f64 {
    let (mut best_d, mut best_s) = (f64::INFINITY, 0.0);
    let mut cum = 0.0f64;
    for j in 0..poly.len().saturating_sub(1) {
        let (a, b) = (poly[j], poly[j + 1]);
        let l = seg_lengths[j];
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let (px, py) = (p[0] - a[0], p[1] - a[1]);
        let t = if l > 0.0 {
            let proj = (dx * px + dy * py) / l;
            (proj / l).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let (nx, ny) = (a[0] + t * dx, a[1] + t * dy);
        let d = ((p[0] - nx) * (p[0] - nx) + (p[1] - ny) * (p[1] - ny)).sqrt();
        if d < best_d {
            best_d = d;
            best_s = cum + l * t;
        }
        cum += l;
    }
    best_s
}

fn point_segment_distance(p: [f64; 2], e: &Seg) -> f64 {
    let (dx, dy) = (e.dx(), e.dy());
    let l2 = dx * dx + dy * dy;
    let t = if l2 > 0.0 {
        (((p[0] - e.a[0]) * dx + (p[1] - e.a[1]) * dy) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (nx, ny) = (e.a[0] + t * dx, e.a[1] + t * dy);
    ((p[0] - nx) * (p[0] - nx) + (p[1] - ny) * (p[1] - ny)).sqrt()
}

/// Station intervals of a face polyline inside a calibration region: native
/// the native routine followed by the native routine
/// - The stored parts are used unthinned and unconverted. Every polygon edge (first) is
///   intersected with every face segment (second): eps 1e-6, parameters clamped for the
///   acceptance test.
/// - **The hit point is computed from the unclamped polygon parameter**, so a hit accepted just
///   past a polygon vertex lies on the face's line, not on the vertex.
/// - Hits are sorted by face segment, then by the unclamped face parameter; consecutive
///   identical points are skipped.
/// - **Start state:** if the face's first point lies within 1e-4 of the first hit's polygon
///   edge, the face starts inside only when that is the only hit and the face's last point is
///   outside. Otherwise
///   it starts inside when even-odd contains the first point.
/// - The state toggles at each hit; each inside run is a piece. Its end points (hits, or the
///   face's first and last point) are projected back onto the face for their stations, the
///   whole-face case included (its end can fall an ulp short of the face length).
fn clip_polyline(
    poly: &[[f64; 2]],
    seg_lengths: &[f64],
    region: &RegionPolygon,
    edges: &PolygonEdges,
) -> Vec<(f64, f64)> {
    let n = poly.len();
    if n < 2 {
        return Vec::new();
    }
    // (face segment, unclamped face parameter, hit point, polygon edge)
    let mut hits: Vec<(usize, f64, [f64; 2], Seg)> = Vec::new();
    let bounds = bbox(poly);
    edges.visit(bounds, 1e-6, |[a, b], _| {
        let e = Seg { a, b };
        for (j, w) in poly.windows(2).enumerate() {
            let s = Seg { a: w[0], b: w[1] };
            if let Some((_, _, t1, t2)) = e.intersect_raw(&s) {
                hits.push((j, t2, [e.a[0] + t1 * e.dx(), e.a[1] + t1 * e.dy()], e));
            }
        }
    });
    // Stable, like LINQ OrderBy(...).ThenBy(...).
    hits.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then(a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal))
    });
    hits.dedup_by(|b, a| a.2 == b.2);
    let (first, last) = (poly[0], poly[n - 1]);
    let contains = |p: [f64; 2]| edges.contains(region.bounds(), p);
    let station = |p: [f64; 2]| nearest_station(poly, seg_lengths, p);
    let mut out = Vec::new();
    if hits.is_empty() {
        if contains(first) {
            let (s0, s1) = (station(first), station(last));
            out.push((s0.min(s1), s0.max(s1)));
        }
        return out;
    }
    let mut inside = if point_segment_distance(first, &hits[0].3) <= 1e-4 {
        hits.len() == 1 && !contains(last)
    } else {
        contains(first)
    };
    let mut cur = station(first);
    for h in &hits {
        let s = station(h.2);
        if inside {
            out.push((cur.min(s), cur.max(s)));
        }
        inside = !inside;
        cur = s;
    }
    if inside {
        let s = station(last);
        out.push((cur.min(s), cur.max(s)));
    }
    out
}
/// Pack per-face profiles like the HDF `Info`/`Values` pairs.
pub fn pack_profiles(profiles: &[Vec<[f32; 2]>]) -> (Vec<[i32; 2]>, Vec<[f32; 2]>) {
    let mut info = Vec::with_capacity(profiles.len());
    let mut values = Vec::new();
    for p in profiles {
        info.push([values.len() as i32, p.len() as i32]);
        values.extend_from_slice(p);
    }
    (info, values)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::landcover::Classification;

    fn table() -> ManningsTable {
        let c = Classification::new([(0, "NoData".into()), (1, "A".into()), (2, "B".into())]);
        ManningsTable::new(c, vec![0.06, 0.03, 0.08], &[], vec![], vec![])
    }

    fn clip(face: &[[f64; 2]], region: &RegionPolygon) -> Vec<(f64, f64)> {
        let lengths: Vec<f64> = face
            .windows(2)
            .map(|w| Seg { a: w[0], b: w[1] }.length())
            .collect();
        clip_polyline(
            face,
            &lengths,
            region,
            &PolygonEdges::new(region.stored_rings()),
        )
    }

    #[test]
    fn region_clip_start_state_and_projection() {
        let sq = RegionPolygon::new(vec![vec![
            [0.0, 0.0],
            [0.0, 10.0],
            [10.0, 10.0],
            [10.0, 0.0],
            [0.0, 0.0],
        ]]);
        // Inside throughout: one piece over the whole face (projected ends).
        assert_eq!(clip(&[[2.0, 2.0], [8.0, 2.0]], &sq), vec![(0.0, 6.0)]);
        // Crossing in and out.
        assert_eq!(
            clip(&[[-5.0, 5.0], [5.0, 5.0], [15.0, 5.0]], &sq),
            vec![(5.0, 15.0)]
        );
        // Starting on the edge, going in (single hit, last point inside): starts outside.
        assert_eq!(clip(&[[0.0, 5.0], [5.0, 5.0]], &sq), vec![(0.0, 5.0)]);
        // Starting on the edge, going out (single hit, last point outside): starts inside, so the
        // only piece has zero length.
        assert_eq!(clip(&[[0.0, 5.0], [-5.0, 5.0]], &sq), vec![(0.0, 0.0)]);
        // Starting on the edge with two hits: starts outside (native states the reverse).
        assert_eq!(
            clip(&[[0.0, 5.0], [10.0, 5.0], [15.0, 5.0]], &sq),
            vec![(0.0, 10.0)]
        );
    }

    #[test]
    fn walk_visits_crossed_pixels() {
        let g = RasterGrid::new(4, 4, 4.0, 0.0, 4.0, 0.0);
        let mut v = Vec::new();
        compute_cells(
            &g,
            Seg {
                a: [0.5, 0.5],
                b: [3.5, 0.5],
            },
            |r, c| v.push((r, c)),
        );
        assert_eq!(v, vec![(3, 0), (3, 1), (3, 2), (3, 3)]);
        v.clear();
        compute_cells(
            &g,
            Seg {
                a: [0.5, 0.5],
                b: [3.5, 3.4],
            },
            |r, c| v.push((r, c)),
        );
        assert_eq!(v.first(), Some(&(3, 0)));
        assert_eq!(v.last(), Some(&(0, 3)));
        assert_eq!(v.len(), 7);
    }

    #[test]
    fn two_class_face_gets_one_breakpoint_at_the_boundary() {
        // A 1x2-tile world of 256 px tiles at 1 ft; left tile class 1, right tile class 2.
        let tiles = RasterGrid::new(1, 2, 512.0, 0.0, 256.0, 0.0);
        let t = table();
        let polylines = vec![vec![[100.0, 100.0], [400.0, 100.0]]];
        let inputs = PolylineInputs {
            polylines: &polylines,
            tiles,
            table: &t,
            regions: &[],
            replace_nodata: 0.04,
            horizontal_decimal_places: 1,
        };
        let prof = extract_mannings_n_polylines(&inputs, |_, tc, _, out| {
            out.resize(
                (TILE_SIZE * TILE_SIZE) as usize,
                if tc == 0 { 1 } else { 2 },
            );
        });
        assert_eq!(prof[0], vec![[0.0, 0.03], [156.0, 0.08]]);
    }
}

#[cfg(test)]
mod polyline_boundary_tests {
    use super::*;
    use crate::landcover::{Classification, face_chord_midpoint};

    fn profiles(polylines: &[Vec<[f64; 2]>]) -> Vec<Vec<[f32; 2]>> {
        let cls = Classification::new([(1, "Woods".into()), (2, "Soil".into())]);
        let table = ManningsTable::new(cls, vec![0.03, 0.08], &[], vec![], vec![]);
        let inputs = PolylineInputs {
            polylines,
            tiles: RasterGrid::new(1, 2, 512., 0., 256., 0.),
            table: &table,
            regions: &[],
            replace_nodata: 0.04,
            horizontal_decimal_places: 1,
        };
        extract_mannings_n_polylines(&inputs, |_, col, _, samples| {
            samples.resize((TILE_SIZE * TILE_SIZE) as usize, col + 1);
        })
    }

    #[test]
    fn perimeter_station_includes_dogleg_and_repeated_vertex_adds_no_length() {
        let faces = [
            vec![[100., 100.], [100., 180.], [400., 180.]],
            vec![[100., 100.], [100., 180.], [100., 180.], [400., 180.]],
            vec![[100., 100.], [100., 100.]],
        ];
        let midpoint = face_chord_midpoint(faces[0][0], faces[0][2]);
        assert_eq!(midpoint, [250., 140.]);
        let output = profiles(&faces);
        assert_eq!(output[0], [[0., 0.03], [236., 0.08]]);
        assert_eq!(output[1], output[0]);
        assert_eq!(output[2], [[0., 0.03]]);
    }

    #[test]
    fn partial_and_missing_raster_intervals_start_at_zero() {
        let faces = [
            vec![[-10., 100.], [-2., 100.]],
            vec![[-10., 100.], [10., 100.]],
            vec![[506., 100.], [518., 100.]],
        ];
        let output = profiles(&faces);
        assert_eq!(output[0], [[0., 0.04]]);
        assert_eq!(output[1], [[0., 0.03]]);
        assert_eq!(output[2], [[0., 0.08], [6., 0.04]]);
    }

    #[test]
    fn corner_ties_visit_the_column_neighbor_first_in_each_direction() {
        let grid = RasterGrid::new(2, 2, 2., 0., 2., 0.);
        let cells = |a, b| {
            let mut result = Vec::new();
            compute_cells(&grid, Seg { a, b }, |r, c| result.push((r, c)));
            result
        };
        let lower = [0.5, 0.5];
        let upper = [1.5, 1.5];
        assert_eq!(cells(lower, upper), [(1, 0), (1, 1), (0, 1)]);
        assert_eq!(cells(upper, lower), [(0, 1), (0, 0), (1, 0)]);
        assert_eq!(
            cells(lower, [1.5, 1.5_f64.next_up()]),
            [(1, 0), (0, 0), (0, 1)]
        );
    }

    #[test]
    fn equal_start_intervals_keep_their_input_order() {
        let first = Piece::new(2., 3., 3, 0.07, -1);
        let second = Piece::new(2., 3., 1, 0.05, -1);
        let earlier = Piece::new(1., 2., 2, 0.03, -1);
        for (a, b) in [(first, second), (second, first)] {
            let mut pieces = [a, earlier, b];
            sort_by_start(&mut pieces);
            assert_eq!(pieces, [earlier, a, b]);
        }
    }
}
