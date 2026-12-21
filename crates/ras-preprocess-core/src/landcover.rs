//! Stage 2 point sampling: classifiers, parameter tables and Manning's n resolution.
//!
//! Native HEC-RAS 7.0.1 ("Processing 2D Manning's n layer (2/4)") assigns roughness and
//! classification parameters by sampling classification rasters at points: the straight face
//! chord midpoint for faces and the cell centre for cells.
//! Everything here is I/O-free: raster pixels arrive through closures and tables are plain
//! vectors, so the same logic serves the point path, the composite pass and the polyline pass.
//!
//! Rules reproduced bit for bit:
//!
//! - A point maps to the source pixel `row = floor((max_y - y) / cs)`, `col = floor((x - min_x)
//!   / cs)` in binary64; outside the raster it reads the nodata class.
//! - Classification polygons override the raster class; the first polygon has the highest
//!   priority. Polygon class names that are not raster classes take the smallest unused
//!   positive IDs, in polygon order.
//! - Parameters are matched to classes by name, ignoring case.
//! - Manning's n: the layer value, overridden by a valid `Base Manning's n Value` from the
//!   geometry calibration table; calibration regions are tested in list order and the first
//!   containing region that defines a valid value for the class wins.

use std::collections::HashMap;
use std::sync::Arc;
use std::sync::atomic::{AtomicI32, Ordering};

#[cfg(feature = "rayon")]
use rayon::prelude::*;

use crate::delaunay::{DevTin, convert_parts};
use crate::polygon_edges::PolygonEdges;

/// The native "no value" sentinel.
pub const NO_DATA: f32 = -9999.0;

/// A value the native code treats as present: not NaN, not [`NO_DATA`], not `f32::MAX`.
#[inline]
pub fn is_valid_value(v: f32) -> bool {
    !(v.is_nan() || v == NO_DATA || v == f32::MAX)
}

/// A calibration value the native region and base-override tables accept: positive, finite
/// and not `f32::MAX`.
#[inline]
pub fn is_valid_override(v: f32) -> bool {
    !(v <= 0.0) && v != f32::MAX && !v.is_nan()
}

/// Case-insensitive key used for every class-name and parameter-name match.
#[inline]
pub fn name_key(name: &str) -> String {
    name.trim_end().to_lowercase()
}

/// North-up geometry of a classification raster (a GeoTIFF without rotation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SourceGrid {
    pub min_x: f64,
    pub max_y: f64,
    pub cell_size: f64,
    pub cols: i64,
    pub rows: i64,
}

impl SourceGrid {
    pub fn max_x(&self) -> f64 {
        self.min_x + self.cols as f64 * self.cell_size
    }

    pub fn min_y(&self) -> f64 {
        self.max_y - self.rows as f64 * self.cell_size
    }

    /// The pixel containing a point (point sampling), `None` outside the raster.
    #[inline]
    pub fn point_pixel(&self, x: f64, y: f64) -> Option<(i64, i64)> {
        let row = ((self.max_y - y) / self.cell_size).floor();
        let col = ((x - self.min_x) / self.cell_size).floor();
        if row.is_nan() || col.is_nan() {
            return None;
        }
        let (row, col) = (row as i64, col as i64);
        (row >= 0 && row < self.rows && col >= 0 && col < self.cols).then_some((row, col))
    }

    /// Tile-local pixel lookup matching the native base-level GeoTIFF sampler:
    /// bins `(x, y)` into its tile and floors row/column relative to that tile's
    /// upper-left corner.
    #[inline]
    pub fn point_pixel_tiled(
        &self,
        x: f64,
        y: f64,
        tile_cols: usize,
        tile_rows: usize,
    ) -> Option<(i64, i64)> {
        if tile_cols == 0 || tile_rows == 0 {
            return self.point_pixel(x, y);
        }
        let tile_w = tile_cols as f64 * self.cell_size;
        let tile_h = tile_rows as f64 * self.cell_size;
        let tx = ((x - self.min_x) / tile_w).floor();
        let ty = ((self.max_y - y) / tile_h).floor();
        if !(0.0 <= tx
            && tx < (self.cols as usize).div_ceil(tile_cols) as f64
            && 0.0 <= ty
            && ty < (self.rows as usize).div_ceil(tile_rows) as f64)
        {
            return None;
        }
        let (tx, ty) = (tx as i64, ty as i64);
        let tile_min_x = self.min_x + (tx as f64) * tile_w;
        let tile_max_y = self.max_y - (ty as f64) * tile_h;
        let local_col = ((x - tile_min_x) / self.cell_size).floor();
        let local_row = ((tile_max_y - y) / self.cell_size).floor();
        if local_col.is_nan() || local_row.is_nan() {
            return None;
        }
        let col = tx * (tile_cols as i64) + (local_col as i64);
        let row = ty * (tile_rows as i64) + (local_row as i64);
        (row >= 0 && row < self.rows && col >= 0 && col < self.cols).then_some((row, col))
    }

    /// Reconstruct the batch tile sub-grid over the tiles intersecting `points`, matching the
    /// native GeoTIFF batch sampler's partial-pixel tile range and shared max rounded bin scale.
    pub fn batch_tile_grid(
        &self,
        points: &[[f64; 2]],
        tile_cols: usize,
        tile_rows: usize,
    ) -> Option<BatchTileGrid> {
        if points.is_empty() || tile_cols == 0 || tile_rows == 0 || self.cols <= 0 || self.rows <= 0
        {
            return None;
        }
        let (mut bx0, mut bx1) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut by0, mut by1) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut any = false;
        for &[x, y] in points {
            if !x.is_nan() && !y.is_nan() {
                bx0 = bx0.min(x);
                bx1 = bx1.max(x);
                by0 = by0.min(y);
                by1 = by1.max(y);
                any = true;
            }
        }
        if !any {
            return None;
        }
        let blocks_x = (self.cols as usize).div_ceil(tile_cols) as i64;
        let blocks_y = (self.rows as usize).div_ceil(tile_rows) as i64;
        let tile_w = tile_cols as f64 * self.cell_size;
        let tile_h = tile_rows as f64 * self.cell_size;
        let padded_max_x = self.min_x + (blocks_x as f64) * tile_w;
        let padded_min_y = self.max_y - (blocks_y as f64) * tile_h;
        // Native RowsInRange/ColsInRange precondition: reject batches that do not strictly
        // overlap the padded tile extent (including batches touching only the top or left edge).
        if bx1 <= self.min_x || bx0 >= padded_max_x || by0 >= self.max_y || by1 <= padded_min_y {
            return None;
        }
        let range = |lo: f64, hi: f64, n: i64, eps: f64| -> Option<(i64, i64)> {
            let first = lo.floor();
            let mut last = hi.floor();
            if last > first && hi - last < eps {
                last -= 1.0;
            }
            // Intersect the extent with the raster before converting tile indices.
            let first = first.max(0.0);
            let last = last.min((n - 1) as f64);
            (first <= last).then_some((first as i64, last as i64))
        };
        let (tx_min, tx_max) = range(
            (bx0 - self.min_x) / tile_w,
            (bx1 - self.min_x) / tile_w,
            blocks_x,
            tile_w / 1e7,
        )?;
        let (ty_min, ty_max) = range(
            (self.max_y - by1) / tile_h,
            (self.max_y - by0) / tile_h,
            blocks_y,
            tile_h / 1e7,
        )?;
        // Preserve native multiplication order: world tile span first, then tile index.
        let grid_min_x = self.min_x + (tx_min as f64) * tile_w;
        let grid_max_x = self.min_x + ((tx_max + 1) as f64) * tile_w;
        let grid_max_y = self.max_y - (ty_min as f64) * tile_h;
        let grid_min_y = self.max_y - ((ty_max + 1) as f64) * tile_h;
        let bin_w = (grid_max_x - grid_min_x) / ((tx_max - tx_min + 1) as f64);
        let bin_h = (grid_max_y - grid_min_y) / ((ty_max - ty_min + 1) as f64);
        let bin_size = bin_w.max(bin_h);
        Some(BatchTileGrid {
            source: *self,
            tile_cols: tile_cols as i64,
            tile_rows: tile_rows as i64,
            tx_min,
            tx_max,
            ty_min,
            ty_max,
            grid_min_x,
            grid_max_y,
            bin_size,
        })
    }

    /// The source pixel a nearest-neighbour resample reads for a destination pixel centre:
    /// only centres inside the source extent are read; the index is clamped to the grid.
    #[inline]
    pub fn nearest_pixel(&self, x: f64, y: f64) -> Option<(i64, i64)> {
        Some((self.nearest_row(y)?, self.nearest_col(x)?))
    }

    /// The column part of [`SourceGrid::nearest_pixel`] (the rule is separable).
    #[inline]
    pub fn nearest_col(&self, x: f64) -> Option<i64> {
        if !(x >= self.min_x && x <= self.max_x()) {
            return None;
        }
        Some((((x - self.min_x) / self.cell_size).floor() as i64).clamp(0, self.cols - 1))
    }

    /// The row part of [`SourceGrid::nearest_pixel`].
    #[inline]
    pub fn nearest_row(&self, y: f64) -> Option<i64> {
        if !(y >= self.min_y() && y <= self.max_y) {
            return None;
        }
        Some((((self.max_y - y).max(0.0) / self.cell_size).floor() as i64).clamp(0, self.rows - 1))
    }
}

/// Batch tile grid over the tiles intersecting a point batch, using the shared maximum
/// rounded-world-bounds tile bin scale across both axes.
#[derive(Clone, Copy, Debug)]
pub struct BatchTileGrid {
    source: SourceGrid,
    tile_cols: i64,
    tile_rows: i64,
    tx_min: i64,
    tx_max: i64,
    ty_min: i64,
    ty_max: i64,
    grid_min_x: f64,
    grid_max_y: f64,
    bin_size: f64,
}

impl BatchTileGrid {
    #[inline]
    pub fn point_pixel(&self, x: f64, y: f64) -> Option<(i64, i64)> {
        if !x.is_finite() || !y.is_finite() {
            return None;
        }
        let rel_tx = ((x - self.grid_min_x) / self.bin_size).floor();
        let rel_ty = ((self.grid_max_y - y) / self.bin_size).floor();
        if !(0.0 <= rel_tx
            && rel_tx <= (self.tx_max - self.tx_min) as f64
            && 0.0 <= rel_ty
            && rel_ty <= (self.ty_max - self.ty_min) as f64)
        {
            return None;
        }
        let tx = self.tx_min + rel_tx as i64;
        let ty = self.ty_min + rel_ty as i64;
        let tile_w = self.tile_cols as f64 * self.source.cell_size;
        let tile_h = self.tile_rows as f64 * self.source.cell_size;
        let tile_min_x = self.source.min_x + (tx as f64) * tile_w;
        let tile_max_y = self.source.max_y - (ty as f64) * tile_h;
        let local_col = ((x - tile_min_x) / self.source.cell_size).floor();
        let local_row = ((tile_max_y - y) / self.source.cell_size).floor();
        if !local_col.is_finite() || !local_row.is_finite() {
            return None;
        }
        let local_col = local_col as i64;
        let local_row = local_row as i64;
        let tile_w_px = self.tile_cols.min(self.source.cols - tx * self.tile_cols);
        let tile_h_px = self.tile_rows.min(self.source.rows - ty * self.tile_rows);
        if local_col < 0 || local_col >= tile_w_px || local_row < 0 || local_row >= tile_h_px {
            return None;
        }
        let col = tx * self.tile_cols + local_col;
        let row = ty * self.tile_rows + local_row;
        Some((row, col))
    }
}

/// A polygon of one or more rings for point containment.
///
/// [`RegionPolygon::new`] keeps the stored rings and tests containment by the even-odd rule.
/// [`RegionPolygon::native`] reproduces native Stage 2: the parts become one
/// converted ring ([`convert_parts`]), stored here explicitly closed as the only ring (the
/// rasterizer and polyline clipping use it), and point containment is the converted ring's
/// containment TIN ([`DevTin`]), so holes and the loop the bridge edges enclose count as inside.
///
/// A point exactly on the ring is inside or outside depending on which adjacent triangle the
/// point-location walk reaches first, so on the walk's start. Both calibration regions and
/// classification polygons remember the last triangle found across sequential queries; calibration
/// regions query the containment TIN directly (using the TIN's super-polygon bounds), whereas
/// classification-polygon batch queries gate each walk on the polygon's own axis-aligned bounding
/// box via [`RegionPolygon::contains_in_bounds`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RegionPolygon {
    pub rings: Vec<Vec<[f64; 2]>>,
    pub min_x: f64,
    pub max_x: f64,
    pub min_y: f64,
    pub max_y: f64,
    /// The stored parts (`native` only; `rings` then holds the converted ring).
    pub parts: Vec<Vec<[f64; 2]>>,
    /// The containment TIN of the converted ring (`native` only).
    pub dev: Option<Arc<DevTin>>,
    /// Why the containment TIN could not be built (`native` only; native would throw).
    pub dev_error: Option<&'static str>,
    /// Whether the walk starts from the previous query's triangle (native's remembered start;
    /// for serial callers) or from triangle 0 (deterministic under parallel callers).
    pub carry_walk: bool,
    walk: WalkStart,
}

/// The remembered start of the containment walk, shared by every caller like native's field.
/// [`RegionPolygon::share_walk`] can point several polygon objects at one start.
#[derive(Debug, Default)]
struct WalkStart(Arc<AtomicI32>);

impl Clone for WalkStart {
    fn clone(&self) -> Self {
        WalkStart(Arc::new(AtomicI32::new(self.0.load(Ordering::Relaxed))))
    }
}

/// The remembered walk starts of one geometry's containment TINs (calibration regions and
/// classification polygons), by key, so the walk start carries across face/cell passes,
/// shared association layers, and multiple 2D areas.
#[derive(Debug, Default)]
pub struct WalkMemory(std::sync::Mutex<HashMap<String, Arc<AtomicI32>>>);

impl WalkMemory {
    /// The start of the TIN named `key` (created at triangle 0).
    pub fn start(&self, key: &str) -> Arc<AtomicI32> {
        self.0
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .entry(key.to_string())
            .or_default()
            .clone()
    }
}

impl PartialEq for WalkStart {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl RegionPolygon {
    pub fn new(rings: Vec<Vec<[f64; 2]>>) -> Self {
        let (mut min_x, mut max_x, mut min_y, mut max_y) = (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        );
        for p in rings.iter().flatten() {
            min_x = min_x.min(p[0]);
            max_x = max_x.max(p[0]);
            min_y = min_y.min(p[1]);
            max_y = max_y.max(p[1]);
        }
        Self {
            rings,
            min_x,
            max_x,
            min_y,
            max_y,
            ..Default::default()
        }
    }

    /// [`RegionPolygon::native`] with every walk starting at triangle 0, for callers that test
    /// points in parallel (e.g., region cell membership).
    pub fn native_unordered(parts: &[Vec<[f64; 2]>]) -> Self {
        Self {
            carry_walk: false,
            ..Self::native(parts)
        }
    }

    /// The polygon as native Stage 2 converts it (the native routine): see the type docs.
    pub fn native(parts: &[Vec<[f64; 2]>]) -> Self {
        let ring = convert_parts(parts);
        if ring.len() < 3 {
            return Self::new(parts.to_vec());
        }
        let (dev, dev_error) = match DevTin::new(&ring) {
            Ok(t) => (Some(Arc::new(t)), None),
            Err(e) => (None, Some(e.0)),
        };
        let mut closed = ring;
        closed.push(closed[0]);
        Self {
            parts: parts.to_vec(),
            dev,
            dev_error,
            carry_walk: true,
            ..Self::new(vec![closed])
        }
    }

    /// Whether the point lies inside: the containment TIN when built, else the even-odd rule
    /// (boundary points are undefined, as in the native TIN test).
    pub fn contains(&self, x: f64, y: f64) -> bool {
        if let Some(dev) = &self.dev {
            if !self.carry_walk {
                return dev.contains_from(&mut 0, x, y);
            }
            let mut start = self.walk.0.load(Ordering::Relaxed);
            let inside = dev.contains_from(&mut start, x, y);
            self.walk.0.store(start, Ordering::Relaxed);
            return inside;
        }
        self.contains_even_odd(x, y)
    }

    /// Whether `(x, y)` lies inside the polygon's half-open axis-aligned bounding box
    /// `[min_x, max_x) x (min_y, max_y]` and inside the polygon. Points outside return
    /// `false` without entering the containment TIN or updating the remembered walk start.
    #[inline]
    pub fn contains_in_bounds(&self, x: f64, y: f64) -> bool {
        if !(x >= self.min_x && x < self.max_x && y > self.min_y && y <= self.max_y) {
            return false;
        }
        self.contains(x, y)
    }

    pub(crate) fn bounds(&self) -> [f64; 4] {
        [self.min_x, self.max_x, self.min_y, self.max_y]
    }

    /// Classify independent points in parallel and return results in input order.
    /// Use the triangle-0 result for boundary ties. If the native TIN failed to build,
    /// use the same even-odd fallback as contains, with a bounds index for long rings.
    pub fn contains_many_unordered(&self, points: &[[f64; 2]]) -> Vec<bool> {
        let indexed_edges = (self.dev.is_none()
            && self.rings.iter().map(Vec::len).sum::<usize>() >= 128)
            .then(|| PolygonEdges::new(&self.rings));
        let large_tin = self.dev.as_ref().filter(|tin| tin.triangle_count() >= 256);
        let mut results = vec![false; points.len()];
        let classify = |(results, points): (&mut [bool], &[[f64; 2]])| {
            let mut start = 0;
            for (inside, &[x, y]) in results.iter_mut().zip(points) {
                *inside = if let Some(tin) = large_tin {
                    tin.contains_with_seed(&mut start, x, y)
                } else if let Some(edges) = &indexed_edges {
                    edges.contains(self.bounds(), [x, y])
                } else if let Some(tin) = &self.dev {
                    tin.contains_from(&mut 0, x, y)
                } else {
                    self.contains_even_odd(x, y)
                };
            }
        };
        #[cfg(feature = "rayon")]
        results
            .par_chunks_mut(256)
            .zip(points.par_chunks(256))
            .for_each(classify);
        #[cfg(not(feature = "rayon"))]
        results
            .chunks_mut(256)
            .zip(points.chunks(256))
            .for_each(classify);
        results
    }

    /// Use `start` as this polygon's remembered walk start (shared with other polygon objects).
    pub fn share_walk(&mut self, start: Arc<AtomicI32>) {
        self.walk = WalkStart(start);
    }

    /// The rings as stored (the parts for a `native` polygon).
    pub fn stored_rings(&self) -> &[Vec<[f64; 2]>] {
        if self.parts.is_empty() {
            &self.rings
        } else {
            &self.parts
        }
    }

    /// The even-odd test on the stored rings (the parts for a `native` polygon): the
    /// Multiple Face Mann n polyline clip.
    pub fn contains_stored(&self, x: f64, y: f64) -> bool {
        even_odd(
            self.stored_rings(),
            [self.min_x, self.max_x, self.min_y, self.max_y],
            x,
            y,
        )
    }

    /// The even-odd test on `rings` (for a `native` polygon, the converted ring).
    pub fn contains_even_odd(&self, x: f64, y: f64) -> bool {
        even_odd(
            &self.rings,
            [self.min_x, self.max_x, self.min_y, self.max_y],
            x,
            y,
        )
    }
}

fn even_odd(rings: &[Vec<[f64; 2]>], b: [f64; 4], x: f64, y: f64) -> bool {
    {
        if !(x >= b[0] && x <= b[1] && y >= b[2] && y <= b[3]) {
            return false;
        }
        let mut inside = false;
        for ring in rings {
            let n = ring.len();
            if n < 3 {
                continue;
            }
            let mut j = n - 1;
            for i in 0..n {
                let (a, b) = (ring[i], ring[j]);
                if (a[1] > y) != (b[1] > y) {
                    let xi = a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
                    if x < xi {
                        inside = !inside;
                    }
                }
                j = i;
            }
        }
        inside
    }
}

/// The native Douglas–Peucker thinning (the native routine) applied in place to one ring.
///
/// Native quirks kept: the baseline runs to the last point that differs from the first, while
/// the distance scan includes the true last point; distances are compared as
/// `|cross| / baseline length > tolerance`; the tolerance is at least `1e-12`.
pub fn filter_xy(points: &mut Vec<[f64; 2]>, tolerance: f64) {
    let n = points.len();
    if tolerance.is_nan() || n <= 2 {
        return;
    }
    let last = n - 1;
    let mut keep = vec![0usize, last];
    let mut last_unique = last;
    for j in (0..=last).rev() {
        if points[0] != points[j] {
            last_unique = j;
            break;
        }
    }
    let tol = tolerance.max(1e-12);
    fn dp(p: &[[f64; 2]], first: usize, lu: usize, tl: usize, tol: f64, keep: &mut Vec<usize>) {
        if tl <= first + 1 {
            return;
        }
        let dx = p[lu][0] - p[first][0];
        let dy = p[lu][1] - p[first][1];
        let (mut best, mut at) = (0.0f64, 0usize);
        for (i, q) in p.iter().enumerate().take(tl + 1).skip(first + 1) {
            let d = (dx * (q[1] - p[first][1]) - dy * (q[0] - p[first][0])).abs();
            if d > best {
                best = d;
                at = i;
            }
        }
        let len = (crate::dotnet::math_pow(dx, 2.0) + crate::dotnet::math_pow(dy, 2.0)).sqrt();
        if best / len > tol {
            keep.push(at);
            dp(p, first, at, at, tol, keep);
            dp(p, at, lu, tl, tol, keep);
        }
    }
    dp(points, 0, last_unique, last, tol, &mut keep);
    keep.sort_unstable();
    keep.dedup();
    if keep.len() >= n {
        return;
    }
    let kept: Vec<[f64; 2]> = keep.iter().map(|&i| points[i]).collect();
    *points = kept;
}

/// The classification polygon the native resampler uses: each ring
/// thinned with tolerance `max(width, height) / 10^5` of the whole polygon; rings left with
/// two points or fewer are dropped (multi-part polygons only).
pub fn filtered_classification_polygon(rings: &[Vec<[f64; 2]>]) -> Vec<Vec<[f64; 2]>> {
    let all = RegionPolygon::new(rings.to_vec());
    let tol =
        (all.max_x - all.min_x).max(all.max_y - all.min_y) / crate::dotnet::math_pow(10.0, 5.0);
    if rings.len() == 1 {
        let mut r = rings[0].clone();
        filter_xy(&mut r, tol);
        return vec![r];
    }
    rings
        .iter()
        .filter_map(|r| {
            let mut r = r.clone();
            filter_xy(&mut r, tol);
            (r.len() > 2).then_some(r)
        })
        .collect()
}

/// A classification: `(ID, name)` entries in classifier index order (`Raster Map` order,
/// followed by polygon-only classes).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Classification {
    pub ids: Vec<i32>,
    pub names: Vec<String>,
    index_by_id: HashMap<i32, usize>,
    index_by_name: HashMap<String, usize>,
    /// `index_by_id` as a dense table over `[dense_min, dense_min + len)` (`u32::MAX` = absent)
    /// when the ID span is small; the per-pixel lookup of the composite pass uses it.
    dense: DenseIndex,
}

/// A dense `i32 -> index` table for a small ID span; empty when the span is too large.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DenseIndex {
    min: i32,
    table: Vec<u32>,
}

impl DenseIndex {
    /// The largest ID span kept dense.
    const MAX_SPAN: i64 = 1 << 16;

    fn build<'a>(entries: impl Iterator<Item = (&'a i32, usize)> + Clone) -> Self {
        let (mut lo, mut hi) = (i64::MAX, i64::MIN);
        for (id, _) in entries.clone() {
            lo = lo.min(*id as i64);
            hi = hi.max(*id as i64);
        }
        if lo > hi || hi - lo >= Self::MAX_SPAN {
            return Self::default();
        }
        let mut table = vec![u32::MAX; (hi - lo + 1) as usize];
        for (id, i) in entries {
            table[(*id as i64 - lo) as usize] = i as u32;
        }
        Self {
            min: lo as i32,
            table,
        }
    }

    /// `Some(Some(index))`, `Some(None)` (absent), or `None` when the table is not dense.
    #[inline]
    fn get(&self, id: i32) -> Option<Option<usize>> {
        if self.table.is_empty() {
            return None;
        }
        let k = (id as i64 - self.min as i64) as u64;
        Some(
            match self.table.get(usize::try_from(k).unwrap_or(usize::MAX)) {
                Some(&i) if i != u32::MAX => Some(i as usize),
                _ => None,
            },
        )
    }
}

impl Classification {
    pub fn new(entries: impl IntoIterator<Item = (i32, String)>) -> Self {
        let mut c = Self::default();
        for (id, name) in entries {
            c.push(id, name);
        }
        c
    }

    fn push(&mut self, id: i32, name: String) {
        let i = self.ids.len();
        self.index_by_id.entry(id).or_insert(i);
        self.index_by_name.entry(name_key(&name)).or_insert(i);
        self.ids.push(id);
        self.names.push(name);
        self.dense = DenseIndex::build(self.index_by_id.iter().map(|(id, i)| (id, *i)));
    }

    pub fn len(&self) -> usize {
        self.ids.len()
    }

    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    #[inline]
    pub fn index_of_id(&self, id: i32) -> Option<usize> {
        match self.dense.get(id) {
            Some(i) => i,
            None => self.index_by_id.get(&id).copied(),
        }
    }

    pub fn index_of_name(&self, name: &str) -> Option<usize> {
        self.index_by_name.get(&name_key(name)).copied()
    }

    /// Ordinal case-insensitive lookup without trimming trailing whitespace (matches native
    /// calibration dictionary keys at the decoded string boundary).
    pub fn index_of_name_exact(&self, name: &str) -> Option<usize> {
        fn fold(c: char) -> char {
            let mut upper = c.to_uppercase();
            let first = upper.next().unwrap_or(c);
            // Ordinal comparison does not expand characters or apply Turkic casing.
            if upper.next().is_some() || matches!(c, '\u{0131}' | '\u{017f}') {
                c
            } else {
                first
            }
        }

        self.names.iter().position(|n| {
            n.eq_ignore_ascii_case(name)
                || (!n.is_ascii() || !name.is_ascii())
                    && n.chars().map(fold).eq(name.chars().map(fold))
        })
    }

    pub fn id_of_name(&self, name: &str) -> Option<i32> {
        self.index_of_name(name).map(|i| self.ids[i])
    }

    pub fn name_of_id(&self, id: i32) -> Option<&str> {
        self.index_of_id(id).map(|i| self.names[i].as_str())
    }

    /// Add a polygon-only class at the smallest unused positive ID (native
    /// the native routine); returns the class ID (the existing one when already present).
    pub fn add_available(&mut self, name: &str) -> i32 {
        if let Some(id) = self.id_of_name(name) {
            return id;
        }
        let mut id = 1;
        while self.index_by_id.contains_key(&id) {
            id += 1;
        }
        self.push(id, name.to_string());
        id
    }

    /// The index the composite mode skips: the class named `NoData`, else ID 0.
    pub fn nodata_index(&self) -> Option<usize> {
        self.index_of_name("NoData").or_else(|| self.index_of_id(0))
    }

    /// The ID the classifier returns where the raster has no value: the `NoData` class.
    pub fn nodata_id(&self) -> i32 {
        self.nodata_index().map_or(0, |i| self.ids[i])
    }
}

/// One classification layer: raster classes plus classification polygons (priority order,
/// first highest), each mapped to a class ID.
#[derive(Clone, Debug, Default)]
pub struct ClassLayer {
    pub classification: Classification,
    pub polygons: Vec<(RegionPolygon, i32)>,
}

impl ClassLayer {
    /// The class at a point given the raster ID read there.
    #[inline]
    pub fn classify(&self, raster_id: i32, x: f64, y: f64) -> i32 {
        for (poly, id) in &self.polygons {
            if poly.contains(x, y) {
                return *id;
            }
        }
        raster_id
    }

    /// Apply classification-polygon overrides to a batch of point samples in place.
    ///
    /// Polygons are evaluated from lowest to highest priority (stored feature order) so
    /// higher-priority polygons overwrite earlier matches. Each polygon walks points in input
    /// order while gating walk updates with its own axis-aligned bounding box.
    pub fn apply_polygons_batch(&self, raster_ids: &mut [i32], points: &[[f64; 2]]) {
        debug_assert_eq!(raster_ids.len(), points.len());
        for (poly, id) in self.polygons.iter().rev() {
            for (slot, &[x, y]) in raster_ids.iter_mut().zip(points) {
                if poly.contains_in_bounds(x, y) {
                    *slot = *id;
                }
            }
        }
    }
}

/// The merged classifier of a virtual-dependency layer (e.g. SCS infiltration = land cover ×
/// hydrologic soil groups): the merged ID is `index_a · |B| + index_b`, with the indices of the
/// input class names in the layer's `Dependency Classifications` lists (0 = NoData).
#[derive(Clone, Debug, Default)]
pub struct MergedClassifier {
    /// For each class index of input layer A, its index in the merged A list.
    pub a_index: HashMap<i32, i32>,
    pub b_index: HashMap<i32, i32>,
    pub b_count: i32,
    /// Dense copies of `a_index` / `b_index` (built by [`MergedClassifier::new`], with the map
    /// sizes they were built from).
    a_dense: (DenseIndex, usize),
    b_dense: (DenseIndex, usize),
}

impl MergedClassifier {
    /// Build from the input classifications and the dependency name lists.
    pub fn new(
        a: &Classification,
        b: &Classification,
        a_names: &[String],
        b_names: &[String],
    ) -> Self {
        let find = |names: &[String], n: &str| {
            let k = name_key(n);
            names
                .iter()
                .position(|x| name_key(x) == k)
                .map_or(0, |i| i as i32)
        };
        let a_index: HashMap<i32, i32> = a
            .ids
            .iter()
            .zip(&a.names)
            .map(|(id, n)| (*id, find(a_names, n)))
            .collect();
        let b_index: HashMap<i32, i32> = b
            .ids
            .iter()
            .zip(&b.names)
            .map(|(id, n)| (*id, find(b_names, n)))
            .collect();
        let dense = |m: &HashMap<i32, i32>| {
            (
                DenseIndex::build(m.iter().map(|(id, v)| (id, *v as usize))),
                m.len(),
            )
        };
        Self {
            a_dense: dense(&a_index),
            b_dense: dense(&b_index),
            a_index,
            b_index,
            b_count: b_names.len() as i32,
        }
    }

    /// A virtual layer over one dependency: the class is the dependency's own class ID
    /// (`merge(a, _) = a`; ELC's soils-only infiltration layer, native 7.0.1).
    pub fn single(a: &Classification) -> Self {
        let a_index: HashMap<i32, i32> = a.ids.iter().map(|id| (*id, *id)).collect();
        let b_index = HashMap::new();
        let dense = |m: &HashMap<i32, i32>| {
            (
                DenseIndex::build(m.iter().map(|(id, v)| (id, *v as usize))),
                m.len(),
            )
        };
        Self {
            a_dense: dense(&a_index),
            b_dense: dense(&b_index),
            a_index,
            b_index,
            b_count: 1,
        }
    }

    #[inline]
    fn lookup(dense: &(DenseIndex, usize), map: &HashMap<i32, i32>, id: i32) -> i32 {
        // The dense table mirrors the map it was built from; a classifier built field by field
        // (no table) or whose map has since changed size reads the map.
        match dense.0.get(id) {
            Some(v) if dense.1 == map.len() => v.map_or(0, |v| v as i32),
            _ => map.get(&id).copied().unwrap_or(0),
        }
    }

    #[inline]
    pub fn merge(&self, a_id: i32, b_id: i32) -> i32 {
        let a = Self::lookup(&self.a_dense, &self.a_index, a_id);
        let b = Self::lookup(&self.b_dense, &self.b_index, b_id);
        a * self.b_count + b
    }
}

/// Parameter values per class, matched by class name: `values[p][class index]`, `NaN` where
/// the layer gives no value.
#[derive(Clone, Debug, Default)]
pub struct ParameterTable {
    pub names: Vec<String>,
    pub values: Vec<Vec<f32>>,
}

impl ParameterTable {
    /// Map `Variables` rows (`(class name, values in column order)`) onto a classification.
    pub fn from_rows(
        classification: &Classification,
        names: Vec<String>,
        rows: &[(String, Vec<f32>)],
    ) -> Self {
        let mut values = vec![vec![f32::NAN; classification.len()]; names.len()];
        let by_name: HashMap<String, &Vec<f32>> =
            rows.iter().map(|(n, v)| (n.to_lowercase(), v)).collect();
        for (ci, cname) in classification.names.iter().enumerate() {
            if let Some(v) = by_name.get(&cname.to_lowercase()) {
                for (p, col) in values.iter_mut().enumerate() {
                    col[ci] = v.get(p).copied().unwrap_or(f32::NAN);
                }
            }
        }
        Self { names, values }
    }

    pub fn index_of(&self, name: &str) -> Option<usize> {
        let k = name_key(name);
        self.names.iter().position(|n| name_key(n) == k)
    }
}

/// One calibration region (`LCMann Region`): polygon, scalar region n and per-class n.
#[derive(Clone, Debug, Default)]
pub struct ManningsRegion {
    pub polygon: RegionPolygon,
    /// The region's scalar `Manning's n` (the polyline pass uses it for region pieces that no
    /// raster piece covers); `<= 0`/NaN means "use the per-class table".
    pub scalar_n: f32,
    /// Valid per-class overrides by class index (`None` = fall back to the base value).
    pub per_class: Vec<Option<f32>>,
}

/// Land cover Manning's n lookup.
#[derive(Clone, Debug, Default)]
pub struct ManningsTable {
    pub classification: Classification,
    /// Base value per class index: layer `ManningsN`, overridden by a valid calibration base.
    pub base: Vec<f32>,
    pub regions: Vec<ManningsRegion>,
}

impl ManningsTable {
    /// `layer_n` is the layer `ManningsN` per class index (NaN when absent); `calibration` holds
    /// `(name, base, per-region values)` rows of the geometry calibration table.
    pub fn new(
        classification: Classification,
        layer_n: Vec<f32>,
        calibration: &[(String, f32, Vec<f32>)],
        region_polygons: Vec<RegionPolygon>,
        region_scalar_n: Vec<f32>,
    ) -> Self {
        let mut base = layer_n;
        base.resize(classification.len(), f32::NAN);
        let mut regions: Vec<ManningsRegion> = region_polygons
            .into_iter()
            .enumerate()
            .map(|(i, polygon)| ManningsRegion {
                polygon,
                scalar_n: region_scalar_n.get(i).copied().unwrap_or(f32::NAN),
                per_class: vec![None; classification.len()],
            })
            .collect();
        // Remap raw base rows onto the classifier first (last-row-wins, exact ordinal
        // case-insensitive key without trimming, plus blank-name fallback for NoData when no
        // explicit NoData row supersedes it), then apply the face-varied override filter.
        let mut last_base: Vec<Option<f32>> = vec![None; classification.len()];
        let mut blank_nodata_base: Option<f32> = None;
        for (name, b, per_region) in calibration {
            if let Some(ci) = classification.index_of_name_exact(name) {
                last_base[ci] = Some(*b);
                for (r, v) in per_region.iter().enumerate() {
                    if let Some(region) = regions.get_mut(r) {
                        region.per_class[ci] = is_valid_override(*v).then_some(*v);
                    }
                }
            } else if name.is_empty() {
                blank_nodata_base = Some(*b);
            }
        }
        if let Some(nd_ci) = classification.nodata_index()
            && last_base[nd_ci].is_none()
        {
            last_base[nd_ci] = blank_nodata_base;
        }
        for (ci, maybe_b) in last_base.into_iter().enumerate() {
            if let Some(b) = maybe_b
                && is_valid_override(b)
            {
                base[ci] = b;
            }
        }
        Self {
            classification,
            base,
            regions,
        }
    }

    /// Build the Stage 2 single-n lookup table using the native single-n calibration
    /// filters: remap raw rows onto the classifier (last-row-wins, exact ordinal
    /// case-insensitive key without trimming, plus blank-name fallback for NoData) before
    /// stripping `NaN`, `-9999`, and `f32::MAX` (base overrides accept zero and negative
    /// non-sentinels and replace only classes with an existing layer variable entry;
    /// regional overrides also strip `0.0`).
    pub fn new_single_n(
        classification: Classification,
        layer_n: Vec<f32>,
        layer_has_entry: &[bool],
        calibration: &[(String, f32, Vec<f32>)],
        region_polygons: Vec<RegionPolygon>,
        region_scalar_n: Vec<f32>,
    ) -> Self {
        let mut base = layer_n;
        base.resize(classification.len(), f32::NAN);
        let mut regions: Vec<ManningsRegion> = region_polygons
            .into_iter()
            .enumerate()
            .map(|(i, polygon)| ManningsRegion {
                polygon,
                scalar_n: region_scalar_n.get(i).copied().unwrap_or(f32::NAN),
                per_class: vec![None; classification.len()],
            })
            .collect();
        let mut last_base: Vec<Option<f32>> = vec![None; classification.len()];
        let mut blank_nodata_base: Option<f32> = None;
        for (name, b, per_region) in calibration {
            if let Some(ci) = classification.index_of_name_exact(name) {
                last_base[ci] = Some(*b);
                for (r, v) in per_region.iter().enumerate() {
                    if let Some(region) = regions.get_mut(r) {
                        region.per_class[ci] = (is_valid_value(*v) && *v != 0.0).then_some(*v);
                    }
                }
            } else if name.is_empty() {
                blank_nodata_base = Some(*b);
            }
        }
        if let Some(nd_ci) = classification.nodata_index()
            && last_base[nd_ci].is_none()
        {
            last_base[nd_ci] = blank_nodata_base;
        }
        for (ci, maybe_b) in last_base.into_iter().enumerate() {
            if let Some(b) = maybe_b
                && layer_has_entry.get(ci).copied().unwrap_or(false)
                && is_valid_value(b)
            {
                base[ci] = b;
            }
        }
        Self {
            classification,
            base,
            regions,
        }
    }

    /// The base (no region) value for a class ID; [`NO_DATA`] when the class is unknown or
    /// has no valid value.
    #[inline]
    pub fn base_n(&self, id: i32) -> f32 {
        match self.classification.index_of_id(id) {
            Some(i) if is_valid_value(self.base[i]) => self.base[i],
            _ => NO_DATA,
        }
    }

    /// the native routine: the region's per-class value when valid, else base.
    #[inline]
    pub fn table_n(&self, id: i32, region: Option<usize>) -> f32 {
        let Some(ci) = self.classification.index_of_id(id) else {
            return NO_DATA;
        };
        if let Some(r) = region
            && let Some(Some(v)) = self.regions.get(r).map(|g| g.per_class[ci])
        {
            return v;
        }
        let b = self.base[ci];
        if is_valid_value(b) { b } else { NO_DATA }
    }

    /// Point-sampled n at `(x, y)` for class `id`: regions in list order, then base;
    /// [`NO_DATA`] when neither applies.
    pub fn point_n(&self, id: i32, x: f64, y: f64) -> f32 {
        let ci = self.classification.index_of_id(id);
        if let Some(ci) = ci {
            for region in &self.regions {
                if let Some(v) = region.per_class[ci]
                    && region.polygon.contains(x, y)
                {
                    return v;
                }
            }
            let b = self.base[ci];
            if is_valid_value(b) {
                return b;
            }
        }
        NO_DATA
    }
}

/// Midpoint of the straight face chord, `a + 0.5 * (b - a)` (native segment midpoint form).
#[inline]
pub fn face_chord_midpoint(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] + 0.5 * (b[0] - a[0]), a[1] + 0.5 * (b[1] - a[1])]
}

/// Face single-n and cell-center n of the native routine.
///
/// `class_at(x, y)` returns the classified land cover ID (raster plus classification
/// polygons). With `composite_lc` only the virtual cells (`cells_real..`) are sampled; real
/// cells keep `n0` until the composite pass.
pub fn sample_mannings_n(
    table: &ManningsTable,
    n0: f32,
    face_midpoints: &[[f64; 2]],
    cell_centers: &[[f64; 2]],
    cells_real: usize,
    composite_lc: bool,
    mut class_at: impl FnMut(f64, f64) -> i32,
) -> (Vec<f32>, Vec<f32>) {
    let mut sample = |p: [f64; 2]| {
        let v = table.point_n(class_at(p[0], p[1]), p[0], p[1]);
        if is_valid_value(v) { v } else { n0 }
    };
    let face_n = face_midpoints.iter().map(|&p| sample(p)).collect();
    let cell_n = cell_centers
        .iter()
        .enumerate()
        .map(|(c, &p)| {
            if composite_lc && c < cells_real {
                n0
            } else {
                sample(p)
            }
        })
        .collect();
    (face_n, cell_n)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square(x0: f64, y0: f64, s: f64) -> RegionPolygon {
        RegionPolygon::new(vec![vec![
            [x0, y0],
            [x0, y0 + s],
            [x0 + s, y0 + s],
            [x0 + s, y0],
            [x0, y0],
        ]])
    }

    #[test]
    fn point_pixel_floors_and_rejects_outside() {
        let g = SourceGrid {
            min_x: 0.0,
            max_y: 100.0,
            cell_size: 10.0,
            cols: 10,
            rows: 10,
        };
        assert_eq!(g.point_pixel(5.0, 95.0), Some((0, 0)));
        assert_eq!(g.point_pixel(99.9, 0.1), Some((9, 9)));
        assert_eq!(g.point_pixel(100.0, 50.0), None);
        assert_eq!(g.point_pixel(-0.1, 50.0), None);
    }

    #[test]
    fn dense_and_sparse_id_lookups_agree() {
        let dense = Classification::new([
            (0, "NoData".into()),
            (11, "A".into()),
            (95, "B".into()),
            (11, "dup".into()),
        ]);
        let sparse = Classification::new([(-5, "x".into()), (1 << 20, "y".into())]);
        assert_eq!(dense.index_of_id(11), Some(0 + 1));
        assert_eq!(dense.index_of_id(95), Some(2));
        assert_eq!(dense.index_of_id(12), None);
        assert_eq!(dense.index_of_id(-1), None);
        assert_eq!(dense.index_of_id(i32::MAX), None);
        assert_eq!(sparse.index_of_id(1 << 20), Some(1));
        assert_eq!(sparse.index_of_id(-5), Some(0));
        let m = MergedClassifier::new(
            &dense,
            &sparse,
            &["NoData".into(), "B".into()],
            &["NoData".into(), "y".into()],
        );
        assert_eq!(m.merge(95, 1 << 20), 2 + 1);
        assert_eq!(m.merge(11, -5), 0);
        assert_eq!(m.merge(7, 7), 0);
    }

    /// One virtual dependency (ELC soils-only infiltration): the class is the dependency's ID.
    #[test]
    fn single_dependency_merge_is_the_dependency_id() {
        let soils = Classification::new([
            (0, "NoData".into()),
            (2, "MUCK".into()),
            (1, "(none)".into()),
            (4, "C".into()),
        ]);
        let m = MergedClassifier::single(&soils);
        assert_eq!(m.merge(2, 0), 2);
        assert_eq!(m.merge(1, 7), 1);
        assert_eq!(m.merge(4, 0), 4);
        assert_eq!(m.merge(9, 0), 0);
    }

    #[test]
    fn polygon_classes_take_available_ids() {
        let mut c = Classification::new([(0, "NoData".into()), (11, "Open Water".into())]);
        assert_eq!(c.add_available("Main Channel"), 1);
        assert_eq!(c.add_available("Other"), 2);
        assert_eq!(c.add_available("open water"), 11);
        assert_eq!(c.nodata_id(), 0);
    }

    #[test]
    fn region_override_then_base() {
        let c = Classification::new([
            (0, "NoData".into()),
            (41, "Forest".into()),
            (52, "Shrub".into()),
        ]);
        let t = ManningsTable::new(
            c,
            vec![0.035, 0.1, 0.05],
            &[
                ("Forest".into(), 0.12, vec![0.04]),
                ("Shrub".into(), f32::NAN, vec![f32::NAN]),
            ],
            vec![square(0.0, 0.0, 10.0)],
            vec![0.0],
        );
        assert_eq!(t.point_n(41, 5.0, 5.0), 0.04);
        assert_eq!(t.point_n(41, 50.0, 5.0), 0.12);
        assert_eq!(t.point_n(52, 5.0, 5.0), 0.05);
        assert_eq!(t.point_n(99, 5.0, 5.0), NO_DATA);
        assert_eq!(t.table_n(52, Some(0)), 0.05);
    }

    #[test]
    fn classification_batch_respects_mbr_gate_and_lowest_to_highest_priority() {
        let lower = RegionPolygon::native(&[vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 0.0],
        ]]);
        let higher = RegionPolygon::native(&[vec![
            [2.0, 2.0],
            [8.0, 2.0],
            [8.0, 8.0],
            [2.0, 8.0],
            [2.0, 2.0],
        ]]);
        let start_before = lower.walk.0.load(Ordering::Relaxed);
        // Outside half-open MBR [0, 10) x (0, 10]: must return false without moving walk start.
        assert!(!lower.contains_in_bounds(12.0, 5.0));
        assert!(!lower.contains_in_bounds(10.0, 5.0));
        assert!(!lower.contains_in_bounds(5.0, 0.0));
        assert_eq!(lower.walk.0.load(Ordering::Relaxed), start_before);

        // ClassLayer stores highest-priority first; batch evaluation iterates in reverse
        // (lowest to highest) so higher overwrites lower in the overlap region.
        let layer = ClassLayer {
            classification: Classification::new([
                (0, "NoData".into()),
                (1, "Lower".into()),
                (2, "Higher".into()),
            ]),
            polygons: vec![(higher, 2), (lower, 1)],
        };
        let pts = [[12.0, 5.0], [1.0, 5.0], [5.0, 5.0]];
        let mut ids = vec![0, 0, 0];
        layer.apply_polygons_batch(&mut ids, &pts);
        assert_eq!(ids, vec![0, 1, 2]);
    }

    #[test]
    fn point_pixel_tiled_floors_relative_to_tile_origin() {
        let g = SourceGrid {
            min_x: 1_000_000.0,
            max_y: 100.0,
            cell_size: 0.1,
            cols: 1000,
            rows: 1000,
        };
        assert_eq!(g.point_pixel(1_000_026.1, 99.95), Some((0, 260)));
        assert_eq!(
            g.point_pixel_tiled(1_000_026.1, 99.95, 256, 256),
            Some((0, 261))
        );

        // Batch tile grid uses rounded world bounds of the intersecting tiles:
        // at easting 1,000,025.6 across a 2-tile batch, selects col 256 (vs single-point 255).
        let seam = SourceGrid {
            min_x: 1_000_000.0,
            max_y: 1_000_000.0,
            cell_size: 0.1,
            cols: 512,
            rows: 256,
        };
        let pts = [
            [1_000_001.0, 999_999.0],
            [1_000_025.6, 999_999.0],
            [1_000_030.0, 999_999.0],
        ];
        assert_eq!(
            seam.point_pixel_tiled(pts[1][0], pts[1][1], 256, 256),
            Some((10, 255))
        );
        let batch = seam.batch_tile_grid(&pts, 256, 256).unwrap();
        assert_eq!(batch.point_pixel(pts[1][0], pts[1][1]), Some((10, 256)));

        // Finding 1a: partial-pixel epsilon drops tile 1 when fractional coverage < tile_w / 1e7.
        let eps_grid = SourceGrid {
            min_x: 0.0,
            max_y: 256.0,
            cell_size: 1.0,
            cols: 512,
            rows: 256,
        };
        let eps_pts = [[1.0, 255.0], [256.001, 255.0]];
        let eps_batch = eps_grid.batch_tile_grid(&eps_pts, 256, 256).unwrap();
        assert_eq!(eps_batch.point_pixel(256.001, 255.0), None);

        // Finding 1b: full point union includes padded tile 1 beyond valid raster width (cols=257).
        let pad_grid = SourceGrid {
            min_x: 1_000_000.0,
            max_y: 1_000_000.0,
            cell_size: 0.1,
            cols: 257,
            rows: 256,
        };
        let pad_batch = pad_grid.batch_tile_grid(&pts, 256, 256).unwrap();
        assert_eq!(pad_batch.point_pixel(pts[1][0], pts[1][1]), Some((10, 256)));

        // Finding 2: shared max(bin_w, bin_h) scale selects col 255 when max_y = 0.0.
        let shared_grid = SourceGrid {
            min_x: 1_000_000.0,
            max_y: 0.0,
            cell_size: 0.1,
            cols: 512,
            rows: 256,
        };
        let shared_pts = [
            [1_000_001.0, -1.0],
            [1_000_025.6, -1.0],
            [1_000_030.0, -1.0],
        ];
        let shared_batch = shared_grid.batch_tile_grid(&shared_pts, 256, 256).unwrap();
        assert_eq!(shared_batch.point_pixel(1_000_025.6, -1.0), Some((10, 255)));

        // Finding 3: out-of-range local_col = 256 inside tile 5 yields None (no spill to tile 6).
        let local_grid = SourceGrid {
            min_x: 1_000_000.0,
            max_y: 1_000_000.0,
            cell_size: 0.123,
            cols: 1792,
            rows: 256,
        };
        let local_pts = [
            [1_000_007.872, 999_999.0],
            [1_000_188.928, 999_999.0],
            [1_000_212.544, 999_999.0],
        ];
        let local_batch = local_grid.batch_tile_grid(&local_pts, 256, 256).unwrap();
        assert_eq!(local_batch.point_pixel(1_000_188.928, 999_999.0), None);
        // Non-finite query coordinates return None safely without integer overflow.
        assert_eq!(local_batch.point_pixel(f64::INFINITY, 999_999.0), None);

        // Recheck #4 Finding 1: batches touching only the top or left border return None;
        // mixed interior+border batches still overlap and sample.
        let border_grid = SourceGrid {
            min_x: 0.0,
            max_y: 256.0,
            cell_size: 1.0,
            cols: 256,
            rows: 256,
        };
        assert!(
            border_grid
                .batch_tile_grid(&[[10.0, 256.0]], 256, 256)
                .is_none()
        );
        assert!(
            border_grid
                .batch_tile_grid(&[[0.0, 250.0]], 256, 256)
                .is_none()
        );
        let mixed = border_grid
            .batch_tile_grid(&[[0.0, 250.0], [10.0, 250.0]], 256, 256)
            .unwrap();
        assert_eq!(mixed.point_pixel(0.0, 250.0), Some((6, 0)));

        // Recheck #4 Finding 2: world tile span multiplied by tile index selects col 144.
        let origin_grid = SourceGrid {
            min_x: 0.0,
            max_y: 100.0,
            cell_size: 0.1,
            cols: 192,
            rows: 48,
        };
        let pt = [14.500000000000002, 98.95];
        let origin_batch = origin_grid.batch_tile_grid(&[pt], 48, 48).unwrap();
        assert_eq!(origin_batch.point_pixel(pt[0], pt[1]), Some((10, 144)));
    }

    #[test]
    fn duplicate_calibration_rows_last_wins_before_filtering() {
        let c = Classification::new([(0, "NoData".into()), (1, "Channel".into())]);
        let cal = [
            ("Channel".into(), 0.06, vec![0.09]),
            ("Channel".into(), NO_DATA, vec![NO_DATA]),
        ];
        let single = ManningsTable::new_single_n(
            c.clone(),
            vec![0.035, 0.04],
            &[true, true],
            &cal,
            vec![square(0.0, 0.0, 10.0)],
            vec![f32::NAN],
        );
        assert_eq!(single.point_n(1, 5.0, 5.0), 0.04);

        // Recheck #4 Finding 6: face-varied also remaps duplicates last-row-wins before
        // filtering, so a trailing sentinel (NO_DATA or f32::MAX) clears an earlier base row.
        let face_varied = ManningsTable::new(
            c.clone(),
            vec![0.035, 0.04],
            &[
                ("Channel".into(), 0.08, vec![0.09]),
                ("Channel".into(), f32::MAX, vec![NO_DATA]),
            ],
            vec![square(0.0, 0.0, 10.0)],
            vec![f32::NAN],
        );
        assert_eq!(face_varied.point_n(1, 5.0, 5.0), 0.04);

        // Recheck #4 Finding 6: blank row name falls back to NoData unless explicit NoData wins.
        let blank_nd = ManningsTable::new(
            c.clone(),
            vec![0.04, 0.05],
            &[("".into(), 0.06, vec![])],
            vec![],
            vec![],
        );
        assert_eq!(blank_nd.base_n(0), 0.06);
        let explicit_nd = ManningsTable::new(
            c.clone(),
            vec![0.04, 0.05],
            &[("".into(), 0.06, vec![]), ("NoData".into(), 0.07, vec![])],
            vec![],
            vec![],
        );
        assert_eq!(explicit_nd.base_n(0), 0.07);

        // Recheck #4 Finding 7: trailing whitespace in decoded calibration names stays distinct.
        let spaced = ManningsTable::new_single_n(
            c,
            vec![0.035, 0.04],
            &[true, true],
            &[("Channel ".into(), 0.08, vec![0.07])],
            vec![square(0.0, 0.0, 10.0)],
            vec![f32::NAN],
        );
        assert_eq!(spaced.point_n(1, 5.0, 5.0), 0.04);
    }

    #[test]
    fn single_n_calibration_filters_match_native_sentinels() {
        let c = Classification::new([
            (0, "NoData".into()),
            (1, "Channel".into()),
            (2, "MissingLayer".into()),
        ]);
        let t = ManningsTable::new_single_n(
            c,
            vec![0.035, 0.04, f32::NAN],
            &[true, true, false],
            &[
                ("Channel".into(), 0.0, vec![-0.02, 0.05]),
                ("MissingLayer".into(), 0.08, vec![0.0, 0.09]),
            ],
            vec![square(0.0, 0.0, 10.0), square(0.0, 0.0, 10.0)],
            vec![f32::NAN, f32::NAN],
        );
        // Zero base override replaces existing layer entry in single-n mode.
        assert_eq!(t.point_n(1, 50.0, 5.0), 0.0);
        // Missing layer variable entry is not inserted by a base override.
        assert_eq!(t.point_n(2, 50.0, 5.0), NO_DATA);
        // Non-zero negative regional override wins at the first containing region.
        assert_eq!(t.point_n(1, 5.0, 5.0), -0.02);
        // Zero regional override is skipped so the second containing region applies.
        assert_eq!(t.point_n(2, 5.0, 5.0), 0.09);
    }
}

#[cfg(test)]
mod classification_boundary_tests {
    use super::*;

    const GRID: SourceGrid = SourceGrid {
        min_x: 0.,
        max_y: 64.,
        cell_size: 1.,
        cols: 64,
        rows: 64,
    };

    #[test]
    fn infinite_batch_extent_keeps_boundary_tiles_and_nan_pairs_are_ignored() {
        let seam = [[8., 56.], [16., 56.]];
        let finite = GRID.batch_tile_grid(&seam, 16, 16).unwrap();
        assert_eq!(finite.point_pixel(16., 56.), None);
        let nan = GRID
            .batch_tile_grid(&[seam[0], seam[1], [f64::INFINITY, f64::NAN]], 16, 16)
            .unwrap();
        assert_eq!(nan.point_pixel(16., 56.), None);
        let extended = GRID
            .batch_tile_grid(&[seam[0], seam[1], [f64::INFINITY, 56.]], 16, 16)
            .unwrap();
        assert_eq!(extended.point_pixel(16., 56.), Some((8, 16)));
        assert_eq!(extended.point_pixel(f64::INFINITY, 56.), None);
        assert_eq!(GRID.point_pixel_tiled(f64::INFINITY, 56., 16, 16), None);
        assert_eq!(GRID.point_pixel_tiled(f64::MAX, 56., 16, 16), None);
    }

    #[test]
    fn infinite_extent_clips_on_each_axis() {
        let points = [
            [40., 24.],
            [f64::NEG_INFINITY, 24.],
            [40., f64::INFINITY],
            [40., f64::NEG_INFINITY],
        ];
        let batch = GRID.batch_tile_grid(&points, 16, 16).unwrap();
        assert_eq!(
            (batch.tx_min, batch.tx_max, batch.ty_min, batch.ty_max),
            (0, 2, 0, 3)
        );
        assert_eq!(batch.point_pixel(40., 24.), Some((40, 40)));
        for [x, y] in &points[1..] {
            assert_eq!(batch.point_pixel(*x, *y), None);
        }
        let all_infinite = [
            [f64::NEG_INFINITY, f64::INFINITY],
            [f64::INFINITY, f64::NEG_INFINITY],
        ];
        let batch = GRID.batch_tile_grid(&all_infinite, 16, 16).unwrap();
        assert_eq!(
            (batch.tx_min, batch.tx_max, batch.ty_min, batch.ty_max),
            (0, 3, 0, 3)
        );
        assert!(
            all_infinite
                .iter()
                .all(|p| batch.point_pixel(p[0], p[1]).is_none())
        );
    }

    #[test]
    fn batch_fringe_and_domain_clipping() {
        let grid = SourceGrid {
            min_x: 0.,
            max_y: 0.,
            cell_size: 1.,
            cols: 64,
            rows: 64,
        };
        for (edge, inner) in [
            ([64., -8.], [64_f64.next_down(), -8.]),
            ([8., -64.], [8., (-64_f64).next_up()]),
        ] {
            assert!(grid.batch_tile_grid(&[edge], 16, 16).is_none());
            assert!(
                grid.batch_tile_grid(&[inner], 16, 16)
                    .unwrap()
                    .point_pixel(inner[0], inner[1])
                    .is_some()
            );
        }
        let points = [[-1., 56.], [8., 56.], [63., 56.], [65., 56.]];
        let batch = GRID.batch_tile_grid(&points, 16, 16).unwrap();
        assert_eq!((batch.tx_min, batch.tx_max), (0, 3));
        assert_eq!(
            points.map(|p| batch.point_pixel(p[0], p[1])),
            [None, Some((8, 8)), Some((8, 63)), None],
        );
        let fringe = SourceGrid {
            cols: 17,
            rows: 17,
            ..GRID
        };
        let batch = fringe
            .batch_tile_grid(&[[16.5, 47.5], [16.5, 46.5], [17.5, 47.5]], 16, 16)
            .unwrap();
        assert_eq!(batch.point_pixel(16.5, 47.5), Some((16, 16)));
        assert_eq!(batch.point_pixel(16.5, 46.5), None);
        assert_eq!(batch.point_pixel(17.5, 47.5), None);
    }

    #[test]
    fn batch_partial_pixel_cutoff_and_singleton_seam() {
        let grid = SourceGrid { max_y: 0., ..GRID };
        let cutoff = 16. * (1. + 16. / 1e7);
        for (far, last) in [
            (f64::next_down(cutoff), 0),
            (cutoff, 1),
            (f64::next_up(cutoff), 1),
        ] {
            let east = grid
                .batch_tile_grid(&[[8., -8.], [far, -8.]], 16, 16)
                .unwrap();
            assert_eq!(east.tx_max, last);
            let south = grid
                .batch_tile_grid(&[[8., -8.], [8., -far]], 16, 16)
                .unwrap();
            assert_eq!(south.ty_max, last);
        }
        let point = [16., 56.];
        let singleton = GRID.batch_tile_grid(&[point], 16, 16).unwrap();
        assert_eq!(singleton.point_pixel(point[0], point[1]), Some((8, 16)));
        let batch = GRID.batch_tile_grid(&[[8., 56.], point], 16, 16).unwrap();
        assert_eq!(batch.point_pixel(point[0], point[1]), None);
    }

    #[test]
    fn point_pixels_respect_pixel_edges_and_tile_local_bounds() {
        let batch = GRID
            .batch_tile_grid(&[[8., 56.], [48., 24.]], 16, 16)
            .unwrap();
        assert_eq!(
            batch.point_pixel(9_f64.next_down(), 55_f64.next_up()),
            Some((8, 8))
        );
        assert_eq!(batch.point_pixel(9., 55.), Some((9, 9)));
        assert_eq!(
            batch.point_pixel(9_f64.next_up(), 55_f64.next_down()),
            Some((9, 9))
        );
        let small_bins = BatchTileGrid {
            bin_size: 15.,
            ..batch
        };
        let large_bins = BatchTileGrid {
            bin_size: 17.,
            ..batch
        };
        assert_eq!(small_bins.point_pixel(15., 56.), None);
        assert_eq!(small_bins.point_pixel(8., 49.), None);
        assert_eq!(large_bins.point_pixel(16., 56.), None);
        assert_eq!(large_bins.point_pixel(8., 48.), None);
        assert_eq!(batch.point_pixel(16., 48.), Some((16, 16)));
    }

    #[test]
    fn nearest_pixel_includes_source_edges_and_excludes_outer_neighbors() {
        let grid = SourceGrid {
            min_x: 1.,
            max_y: 65.,
            ..GRID
        };
        assert_eq!(grid.nearest_pixel(1., 65.), Some((0, 0)));
        assert_eq!(grid.nearest_pixel(65., 1.), Some((63, 63)));
        assert_eq!(grid.nearest_col(1_f64.next_down()), None);
        assert_eq!(grid.nearest_col(65_f64.next_up()), None);
        assert_eq!(grid.nearest_row(65_f64.next_up()), None);
        assert_eq!(grid.nearest_row(1_f64.next_down()), None);
    }

    fn square() -> RegionPolygon {
        RegionPolygon::native(&[vec![[0., 0.], [10., 0.], [10., 10.], [0., 10.], [0., 0.]]])
    }

    #[test]
    fn calibration_joins_ordinal_unicode_and_ascii_class_keys() {
        let cls = Classification::new([(1, "É".into()), (2, "Case".into()), (3, "ss".into())]);
        let table = ManningsTable::new_single_n(
            cls,
            vec![0.04; 3],
            &[true; 3],
            &[
                ("é".into(), 0.08, vec![]),
                ("CASE".into(), 0.09, vec![]),
                ("ß".into(), 0.1, vec![]),
            ],
            vec![],
            vec![],
        );
        assert_eq!(table.base, [0.08, 0.09, 0.04]);
    }

    #[test]
    fn variables_join_preserves_decoded_trailing_whitespace() {
        let cls = Classification::new([(1, "Forest".into())]);
        let columns = vec!["ManningsN".into()];
        let space =
            ParameterTable::from_rows(&cls, columns.clone(), &[("Forest ".into(), vec![0.08])]);
        assert!(space.values[0][0].is_nan());
        let exact = ParameterTable::from_rows(&cls, columns, &[("forest".into(), vec![0.08])]);
        assert_eq!(exact.values[0][0], 0.08);
    }

    #[test]
    fn blank_calibration_row_aliases_nodata_base_only() {
        let cls = Classification::new([(0, "NoData".into())]);
        for (key, inside) in [("", 0.02), ("NoData", 0.08)] {
            let table = ManningsTable::new_single_n(
                cls.clone(),
                vec![0.04],
                &[true],
                &[(key.into(), 0.02, vec![0.08])],
                vec![square()],
                vec![f32::NAN],
            );
            assert_eq!(table.point_n(0, 5., 5.), inside);
            assert_eq!(table.point_n(0, 20., 20.), 0.02);
        }
    }

    #[test]
    fn varied_calibration_can_supply_a_missing_layer_class_and_unknown_ids_stay_missing() {
        for zero_class in [false, true] {
            let mut classes = vec![(5, "Woods".into()), (7, "Bog".into())];
            let mut layer = vec![0.04, f32::NAN];
            if zero_class {
                classes.push((0, "NoData".into()));
                layer.push(0.03);
            }
            let cls = Classification::new(classes);
            let overrides = [("Bog".into(), 0.08, vec![])];
            let varied = ManningsTable::new(cls.clone(), layer.clone(), &overrides, vec![], vec![]);
            let single = ManningsTable::new_single_n(
                cls,
                layer,
                &[true, false, true],
                &overrides,
                vec![],
                vec![],
            );
            assert_eq!(varied.point_n(7, 0., 0.), 0.08);
            assert_eq!(single.point_n(7, 0., 0.), NO_DATA);
            assert_eq!(varied.point_n(i32::MIN, 0., 0.), NO_DATA);
            assert_eq!(
                varied.point_n(0, 0., 0.),
                if zero_class { 0.03 } else { NO_DATA }
            );
        }
    }

    #[test]
    fn ineligible_region_does_not_advance_its_walk_or_block_an_eligible_region() {
        let cls = Classification::new([(1, "Woods".into()), (2, "Soil".into())]);
        let mut priority = square();
        let seed = Arc::new(AtomicI32::new(-1));
        priority.share_walk(seed.clone());
        let table = ManningsTable::new_single_n(
            cls,
            vec![0.04; 2],
            &[true; 2],
            &[
                ("Woods".into(), 0.04, vec![0.06, 0.09]),
                ("Soil".into(), 0.04, vec![0., 0.08]),
            ],
            vec![priority, square()],
            vec![f32::NAN; 2],
        );
        assert_eq!(table.point_n(2, 5., 5.), 0.08);
        assert_eq!(seed.load(Ordering::Relaxed), -1);
        assert_eq!(table.point_n(1, 5., 5.), 0.06);
        assert_ne!(seed.load(Ordering::Relaxed), -1);
    }
}
