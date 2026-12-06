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

/// A polygon of one or more rings for point containment.
///
/// [`RegionPolygon::new`] keeps the stored rings and tests containment by the even-odd rule.
/// [`RegionPolygon::native`] reproduces native Stage 2: the parts become one
/// converted ring ([`convert_parts`]), stored here explicitly closed as the only ring (the
/// rasterizer and polyline clipping use it), and point containment is the converted ring's
/// containment TIN ([`DevTin`]), so holes and the loop the bridge edges enclose count as inside.
///
/// A point exactly on the ring is inside or outside depending on which adjacent triangle the
/// point-location walk reaches first, so on the walk's start. Native remembers the last triangle
/// found; regions (tested by serial kernels) do the same, in Rust's sampling order, and match
/// native on 4 of the 5 informative Bald Eagle g03 faces that lie on the `Main Channel n` ring
/// (a start at triangle 0 matches 3).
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

/// The remembered walk starts of one geometry's calibration-region TINs, by key. Native caches
/// each family's resampler, and with it every region's containment TIN and its remembered
/// start, on the geometry, so the start carries from one 2D area to the next.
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
    /// points in parallel (land-cover classification polygons).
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
    /// (`merge(a, _) = a`; LWI ELC's soils-only infiltration layer, native 7.0.1).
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
            rows.iter().map(|(n, v)| (name_key(n), v)).collect();
        for (ci, cname) in classification.names.iter().enumerate() {
            if let Some(v) = by_name.get(&name_key(cname)) {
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
        for (name, b, per_region) in calibration {
            let Some(ci) = classification.index_of_name(name) else {
                continue;
            };
            if is_valid_override(*b) {
                base[ci] = *b;
            }
            for (r, v) in per_region.iter().enumerate() {
                if let Some(region) = regions.get_mut(r)
                    && is_valid_override(*v)
                {
                    region.per_class[ci] = Some(*v);
                }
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

/// Midpoint of the straight face chord (the native routine.MidPoint()`).
#[inline]
pub fn face_chord_midpoint(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [(a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5]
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

    /// One virtual dependency (LWI ELC soils-only infiltration): the class is the dependency's ID.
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
}
