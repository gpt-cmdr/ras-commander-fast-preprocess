//! Native HEC-RAS 7.0.1 Stage 1 ("Processing 2D Face Profiles (1/4)"): terrain profiles along
//! every face polyline, written as `Faces Profile Info/Values`, plus `FacePoints Elevation`.
//!
//! Native order (the native routine → the native routine):
//!
//! 1. For each terrain source in resample order, at level 0:
//!    a. walk every face segment (clipped to the render-block tile grid) over that grid and
//!       record `(face, segment, start station)` for every tile with data; the tiles are then
//!       taken in release-specific order, each with its entries in face order;
//!    b. per tile, sample each recorded segment on the tile's render blocks
//!       ([`sample_segment_on_tile`]), sort the piece by station and thin it with the face
//!       profile tolerance;
//!    c. append the pieces to their face profiles.
//! 2. Add the stored stitch TIN's profile points (multi-source terrains), [`StoredStitchTin`].
//! 3. Per face: sort, add missing end stations, sort, thin ([`finish_profile`]).
//!
//! Rust runs step 1b in parallel over tiles and step 3 in parallel over faces. The pieces are
//! appended in the order a single native thread would append them (release-specific tile order,
//! then segment order), so the output does not depend on the thread count. Native merges
//! per-thread piece lists in thread order, so with several native workers a tie between equal
//! stations can resolve differently there.

use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use ras_commander_fast_preprocess_core::dotnet::math_pow;
use ras_commander_fast_preprocess_core::face_profile::{
    NODATA, Seg, SortAlgorithm, TileView, filter_enabled, filter_keep_list, finish_profile_ends,
    finish_profile_tail, grown_capacity, intersect_xy, rasterize_segment, sample_segment_on_tile,
    sort_by_station,
};
use ras_commander_fast_preprocess_core::polygon_raster::RasterGrid;
use ras_commander_fast_preprocess_core::profile::Point;
use ras_commander_fast_preprocess_hdf::Area2D;
use rayon::prelude::*;
use serde::Serialize;

use crate::terrain::{Terrain, TerrainError};

#[derive(Debug, thiserror::Error)]
pub enum Stage1Error {
    #[error(transparent)]
    Terrain(#[from] TerrainError),
    #[error("{0}")]
    Input(String),
}

/// Stage 1 settings.
#[derive(Debug, Clone, Copy)]
pub struct Stage1Params {
    /// `Face Profile Tolerance` attribute; thinning is off when NaN or <= 0.
    pub filter_tol: f32,
    /// .NET sort used at ties ([`SortAlgorithm`]).
    pub sort: SortAlgorithm,
    /// Apply the stored stitch TIN when the terrain has one.
    pub stitch_tin: bool,
    /// Decode level-0 tiles directly with the `tiff` crate ([`FastTileDecoder`]); otherwise
    /// through the terrain's terrio reader and shared tile cache. Both give the same values.
    pub fast_decode: bool,
}

/// Per-face flags.
pub mod flags {
    /// The stored stitch TIN contributed points to this face.
    pub const STITCH_TIN: u8 = 1;
    /// No terrain under the face (empty profile).
    pub const EMPTY: u8 = 2;
    /// The face polyline touches more than one terrain tile (pieces are merged; native tie
    /// order between pieces can depend on its thread scheduling).
    pub const MULTI_TILE: u8 = 4;
    /// More than one terrain source contributed.
    pub const MULTI_SOURCE: u8 = 8;
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct SourceReport {
    pub name: String,
    pub tiles_touched: usize,
    pub tile_segment_entries: usize,
    pub bin_seconds: f64,
    pub sample_seconds: f64,
    pub fast_decoded_tiles: usize,
    pub terrio_decoded_tiles: usize,
    /// Summed over worker threads.
    pub decode_thread_seconds: f64,
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct Stage1Report {
    pub faces: usize,
    pub threads: usize,
    pub filter_tol: f32,
    pub sort: &'static str,
    pub seconds: f64,
    pub polyline_seconds: f64,
    pub merge_seconds: f64,
    pub stitch_tin_seconds: f64,
    pub finish_seconds: f64,
    pub sources: Vec<SourceReport>,
    pub stitch_tin_triangles: usize,
    pub stitch_tin_faces: usize,
    /// Faces whose profile a terrain modification changed (Stage 1 obstruction).
    pub obstructed_faces: usize,
    /// Faces whose contained intervals an opt-in correction of a native defect changed
    /// (today W-1, rotated-ellipse face crossings), and the modification layers involved, in
    /// layer application order. Empty under the default native rules.
    pub corrected_faces: usize,
    pub corrected_layers: Vec<String>,
    pub modification_seconds: f64,
    pub empty_faces: usize,
    pub multi_tile_faces: usize,
    pub profile_points: usize,
    /// FNV-1a 64 over `Faces Profile Info`, `Faces Profile Values` and `FacePoints Elevation`
    /// bits (thread-count invariance check).
    pub output_hash: String,
    pub cache: serde_json::Value,
}

/// FNV-1a 64 over the Stage 1 outputs' bits.
pub fn output_hash(info: &[[i32; 2]], values: &[[f32; 2]], fp: &[f32]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |b: [u8; 4]| {
        for x in b {
            h ^= x as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    };
    for r in info {
        eat(r[0].to_le_bytes());
        eat(r[1].to_le_bytes());
    }
    for r in values {
        eat(r[0].to_bits().to_le_bytes());
        eat(r[1].to_bits().to_le_bytes());
    }
    for v in fp {
        eat(v.to_bits().to_le_bytes());
    }
    h
}

/// Stage 1 products of one area, in HDF layout.
#[derive(Debug, Clone, Default)]
pub struct AreaStage1 {
    pub area: String,
    /// `Faces Profile Info` (`[start, count]`).
    pub profile_info: Vec<[i32; 2]>,
    /// `Faces Profile Values` (`[Station, Elevation]`).
    pub profile_values: Vec<[f32; 2]>,
    /// `FacePoints Elevation` as Stage 1 leaves it (-9999 where no face profile ends).
    pub facepoints_elevation: Vec<f32>,
    pub face_flags: Vec<u8>,
    pub report: Stage1Report,
}

/// Face polylines (the native routine): face point A, the interior perimeter points, face
/// point B.
pub struct FacePolylines {
    pub offsets: Vec<usize>,
    pub points: Vec<[f64; 2]>,
}

impl FacePolylines {
    pub fn from_area(area: &Area2D) -> Result<Self, Stage1Error> {
        let n = area.faces_facepoint_indexes.len();
        let fp = &area.facepoints_coordinate;
        let mut offsets = Vec::with_capacity(n + 1);
        let mut points = Vec::with_capacity(n * 2);
        let get = |i: i32| -> Result<[f64; 2], Stage1Error> {
            usize::try_from(i)
                .ok()
                .and_then(|i| fp.get(i).copied())
                .ok_or_else(|| {
                    Stage1Error::Input(format!("{}: face point {i} out of range", area.name))
                })
        };
        for f in 0..n {
            offsets.push(points.len());
            let [a, b] = area.faces_facepoint_indexes[f];
            points.push(get(a)?);
            if let Some(per) = &area.faces_perimeter
                && let Some(row) = per.row(f)
            {
                points.extend_from_slice(row);
            }
            points.push(get(b)?);
        }
        offsets.push(points.len());
        Ok(Self { offsets, points })
    }

    pub fn len(&self) -> usize {
        self.offsets.len() - 1
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn points(&self, f: usize) -> &[[f64; 2]] {
        &self.points[self.offsets[f]..self.offsets[f + 1]]
    }

    #[inline]
    pub fn segment(&self, f: usize, i: usize) -> Seg {
        let p = self.points(f);
        Seg::new(p[i][0], p[i][1], p[i + 1][0], p[i + 1][1])
    }

    pub fn segment_count(&self, f: usize) -> usize {
        self.points(f).len().saturating_sub(1)
    }
}

/// The triangulation `Terrain.hdf` stores for multi-source terrains (`Stitch TIN Points`
/// `[x, y, z, m]`, `Stitch TIN Triangles` `[p0, p1, p2]`), with its native spatial index.
pub struct StoredStitchTin {
    points: Vec<[f64; 4]>,
    triangles: Vec<[i32; 3]>,
    extent: [f64; 4],
    index_grid: RasterGrid,
    bins: Vec<Vec<u32>>,
    /// Triangle bounding boxes `[min_x, max_x, min_y, max_y]`, widened by [`TIN_BOX_MARGIN`].
    boxes: Vec<[f64; 4]>,
}

/// Margin of the triangle prefilter. A triangle can only add a profile point when a segment end
/// lies in it (barycentric test, rounding far below this margin) or when the segment crosses one
/// of its edges (which needs the bounding boxes to overlap within 1e-6). Skipping triangles
/// whose widened box misses the segment's box therefore never changes the output.
const TIN_BOX_MARGIN: f64 = 1e-3;

impl StoredStitchTin {
    /// Read the stored TIN; `None` when the terrain has none or it is empty.
    pub fn read(terrain_hdf: &std::path::Path) -> Result<Option<Self>, Stage1Error> {
        let label = terrain_hdf.display().to_string();
        let h5 = |e: hdf5_reader::error::Error| Stage1Error::Input(format!("{label}: {e}"));
        let data = crate::terrain::terrain_data_hdf(terrain_hdf)?;
        let file = hdf5_reader::Hdf5File::open(&data).map_err(h5)?;
        let (Ok(pds), Ok(tds)) = (
            file.dataset("Terrain/Stitch TIN Points"),
            file.dataset("Terrain/Stitch TIN Triangles"),
        ) else {
            return Ok(None);
        };
        if pds.shape().iter().product::<u64>() == 0 || tds.shape().iter().product::<u64>() == 0 {
            return Ok(None);
        }
        let pv: Vec<f64> = pds
            .read_array::<f64>()
            .map_err(h5)?
            .iter()
            .copied()
            .collect();
        let tv: Vec<i32> = tds
            .read_array::<i32>()
            .map_err(h5)?
            .iter()
            .copied()
            .collect();
        let points: Vec<[f64; 4]> = pv
            .chunks_exact(4)
            .map(|c| [c[0], c[1], c[2], c[3]])
            .collect();
        let triangles: Vec<[i32; 3]> = tv.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();
        if triangles.is_empty() {
            return Ok(None);
        }
        for t in &triangles {
            if t.iter().any(|&i| i < 0 || i as usize >= points.len()) {
                return Err(Stage1Error::Input(format!(
                    "{label}: stitch TIN triangle index out of range"
                )));
            }
        }
        Ok(Some(Self::new(points, triangles)))
    }

    fn new(points: Vec<[f64; 4]>, triangles: Vec<[i32; 3]>) -> Self {
        // MultiPoint extent over every stored point.
        let mut e = [f64::MAX, f64::MIN, f64::MAX, f64::MIN];
        for p in &points {
            e[0] = e[0].min(p[0]);
            e[1] = e[1].max(p[0]);
            e[2] = e[2].min(p[1]);
            e[3] = e[3].max(p[1]);
        }
        // the native routine(extent, the native routine) → the native routine.
        let bin_count =
            ((triangles.len() as f64 / 32.0).round_ties_even() as i64).clamp(1, 4096) as i32;
        let index_grid = RasterGrid::fit(bin_count, e[1], e[0], e[3], e[2]);
        let mut bins = vec![Vec::new(); index_grid.cell_count()];
        let mut boxes = Vec::with_capacity(triangles.len());
        for (t, tri) in triangles.iter().enumerate() {
            let [x0, x1, x2] = tri.map(|i| points[i as usize][0]);
            let [y0, y1, y2] = tri.map(|i| points[i as usize][1]);
            let (mnx, mxx) = (x0.min(x1).min(x2), x0.max(x1).max(x2));
            let (mny, mxy) = (y0.min(y1).min(y2), y0.max(y1).max(y2));
            boxes.push([
                mnx - TIN_BOX_MARGIN,
                mxx + TIN_BOX_MARGIN,
                mny - TIN_BOX_MARGIN,
                mxy + TIN_BOX_MARGIN,
            ]);
            let r = index_grid.row_col_range(mnx, mxx, mny, mxy);
            for row in r.min_row..=r.max_row {
                for col in r.min_col..=r.max_col {
                    bins[index_grid.cell_index(row, col) as usize].push(t as u32);
                }
            }
        }
        Self {
            points,
            triangles,
            extent: e,
            index_grid,
            bins,
            boxes,
        }
    }

    pub fn triangle_count(&self) -> usize {
        self.triangles.len()
    }

    /// the native routine: barycentric `z` when the triangle contains the point.
    fn compute_z(&self, t: usize, x: f64, y: f64) -> Option<f64> {
        let [p0, p1, p2] = self.triangles[t].map(|i| self.points[i as usize]);
        let (l0, l1, l2) = barycentric(p0, p1, p2, x, y)?;
        Some(p0[2] * l0 + p1[2] * l1 + p2[2] * l2)
    }

    /// the native routine for one polyline (tolerance 0): the TIN's points along the face,
    /// sorted and thinned; empty when the face misses the TIN.
    fn face_profile(&self, poly: &FacePolylines, f: usize, algo: SortAlgorithm) -> Vec<Point> {
        self.polyline_profile(poly.points(f), algo)
    }

    /// The elevation of the first triangle (index order through the bins) that contains the
    /// point (the native routine), when one does.
    pub fn point_z(&self, x: f64, y: f64) -> Option<f64> {
        let [emnx, emxx, emny, emxy] = self.extent;
        if x < emnx || x > emxx || y < emny || y > emxy {
            return None;
        }
        let r = self.index_grid.row(y).clamp(0, self.index_grid.rows - 1);
        let c = self.index_grid.col(x).clamp(0, self.index_grid.cols - 1);
        for &t in &self.bins[self.index_grid.cell_index(r, c) as usize] {
            if let Some(z) = self.compute_z(t as usize, x, y) {
                return Some(z);
            }
        }
        None
    }

    /// the native routine for one polyline (tolerance 0).
    pub fn polyline_profile(&self, pts: &[[f64; 2]], algo: SortAlgorithm) -> Vec<Point> {
        let [emnx, emxx, emny, emxy] = self.extent;
        // the native routine on the polyline's extent.
        let (mut mnx, mut mxx, mut mny, mut mxy) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
        for p in pts {
            mnx = mnx.min(p[0]);
            mxx = mxx.max(p[0]);
            mny = mny.min(p[1]);
            mxy = mxy.max(p[1]);
        }
        if pts.len() < 2 || mxx < emnx || mnx > emxx || mny > emxy || mxy < emny {
            return Vec::new();
        }
        let mut prof: Vec<Point> = Vec::new();
        let mut start = 0.0f64;
        for w in pts.windows(2) {
            let seg = Seg::new(w[0][0], w[0][1], w[1][0], w[1][1]);
            let len = seg.length();
            if seg.mbr_overlaps(emnx, emxx, emny, emxy) {
                rasterize_segment(&self.index_grid, &seg, 0.0, |r, c| {
                    let bin = &self.bins[self.index_grid.cell_index(r, c) as usize];
                    for &t in bin {
                        let t = t as usize;
                        let b = &self.boxes[t];
                        if !seg.mbr_overlaps(b[0], b[1], b[2], b[3]) {
                            continue;
                        }
                        if let Some(z) = self.compute_z(t, seg.ax, seg.ay) {
                            prof.push(Point::new(start as f32, z as f32));
                        }
                        if let Some(z) = self.compute_z(t, seg.bx, seg.by) {
                            prof.push(Point::new((start + len) as f32, z as f32));
                        }
                        let tri = self.triangles[t];
                        for e in 0..3 {
                            let (i0, i1) = edge_points(tri, e);
                            let (p, q) = (self.points[i0], self.points[i1]);
                            let es = Seg::new(p[0], p[1], q[0], q[1]);
                            if let Some((_, t2, x, y)) = intersect_xy(&seg, &es, 1e-6) {
                                // the native routine uses Math.Sqrt, not Pow(.., 0.5).
                                let d =
                                    (math_pow(seg.ax - x, 2.0) + math_pow(seg.ay - y, 2.0)).sqrt();
                                let z = p[2] + t2 * (q[2] - p[2]);
                                prof.push(Point::new((start + d) as f32, z as f32));
                            }
                        }
                    }
                });
            }
            start += len;
        }
        if prof.is_empty() {
            return prof;
        }
        let cap = grown_capacity(prof.len());
        sort_by_station(&mut prof, cap, algo);
        // Filter((float)0.0): Douglas-Peucker with tolerance 0.
        let mut keep = Vec::new();
        filter_keep_list(&prof, 0.0, &mut keep);
        keep.iter().map(|&i| prof[i]).collect()
    }
}

/// `the native routine/1`: edge 0 is p0-p1, edge 1 p1-p2, edge 2 p2-p0.
#[inline]
fn edge_points(t: [i32; 3], e: usize) -> (usize, usize) {
    let (a, b) = match e {
        0 => (t[0], t[1]),
        1 => (t[1], t[2]),
        _ => (t[2], t[0]),
    };
    (a as usize, b as usize)
}

/// the native routine with the zero tolerance of the
/// `default` that the native routine returns.
#[inline]
fn barycentric(
    p0: [f64; 4],
    p1: [f64; 4],
    p2: [f64; 4],
    x: f64,
    y: f64,
) -> Option<(f64, f64, f64)> {
    let n1 = p1[1] - p2[1];
    let n2 = p0[0] - p2[0];
    let n3 = p2[0] - p1[0];
    let n4 = p0[1] - p2[1];
    let n5 = n1 * n2 + n3 * n4;
    let n6 = x - p2[0];
    let n7 = y - p2[1];
    let l0 = (n1 * n6 + n3 * n7) / n5;
    let l1 = (n2 * n7 - n4 * n6) / n5;
    let l2 = 1.0 - l0 - l1;
    (l0 >= 0.0 && l1 >= 0.0 && l2 >= 0.0 && l0 <= 1.0 && l1 <= 1.0 && l2 <= 1.0)
        .then_some((l0, l1, l2))
}

/// One `(face, segment, start station)` record of a tile.
#[derive(Clone, Copy)]
struct Entry {
    face: u32,
    seg: u32,
    start: f64,
}

/// .NET `List<T>.EnsureCapacity` after appending `count` items to a list holding `size` items.
#[inline]
fn add_range_capacity(cap: usize, size: usize, count: usize) -> usize {
    let min = size + count;
    if count == 0 || cap >= min {
        return cap;
    }
    let mut n = if cap == 0 { 4 } else { cap * 2 };
    if n < min {
        n = min;
    }
    n
}

/// The segments binned to one source's level-0 tiles (native step 1a).
pub struct SourceBins {
    /// Touched tile indices in merge order. Position = slot.
    order: Vec<usize>,
    /// Per slot: the `(face, segment, start station)` entries in binning order.
    lists: Vec<Vec<Entry>>,
    bin_seconds: f64,
    entries: usize,
}

impl SourceBins {
    /// Number of touched tiles (slots).
    pub fn len(&self) -> usize {
        self.order.len()
    }

    pub fn is_empty(&self) -> bool {
        self.order.is_empty()
    }

    /// The level-0 tile index of `slot`.
    pub fn tile(&self, slot: usize) -> usize {
        self.order[slot]
    }

    /// Number of segment entries of `slot`.
    pub fn entries(&self, slot: usize) -> usize {
        self.lists[slot].len()
    }
}

/// One tile's sampled pieces, `(face, piece)` in the tile's entry order.
pub type TilePieces = Vec<(u32, Vec<Point>)>;

/// The order of the render blocks matters when an endpoint and a fan edge
/// have the same station. The final unstable sort can retain either elevation.
/// A stack of first-touched tiles reproduces the 6.6 multi-tile ties. Keep
/// the 7.x order by tile index, independent of the worker completion order.
fn tile_permutation(order: &[usize], legacy_66: bool) -> Vec<usize> {
    let mut perm: Vec<usize> = (0..order.len()).collect();
    if legacy_66 {
        perm.reverse();
    } else {
        perm.sort_unstable_by_key(|&k| order[k]);
    }
    perm
}

#[test]
fn legacy_66_reverses_first_touch_before_merging_tile_profiles() {
    let tiles = [3, 5, 1, 7];
    assert_eq!(tile_permutation(&tiles, true), [3, 2, 1, 0]);
    assert_eq!(tile_permutation(&tiles, false), [2, 0, 1, 3]);
    assert!(tile_permutation(&[], true).is_empty());
}

/// Stage 1 of one area split into its phases, so that the per-tile sampling can be scheduled
/// by the caller ([`run_area_stage1`] runs it source by source; `ras-preprocess all`
/// interleaves it with the Stage 4 cell loop on the same resident tiles).
///
/// 1. [`Stage1Plan::new`]: polylines, lengths and the per-source tile bins (step 1a);
/// 2. [`Stage1Plan::sample_tile`]: one tile of one source (step 1b), independent of every other
///    tile, so any order or thread gives the same pieces;
/// 3. [`Stage1Plan::finish`]: the merge in single-thread native order (step 1c), the stored
///    stitch TIN and the per-face finish (steps 2-3).
pub struct Stage1Plan<'a> {
    area: &'a Area2D,
    params: Stage1Params,
    poly: FacePolylines,
    seg_len: Vec<Vec<f64>>,
    poly_len: Vec<f64>,
    /// Per terrain source, in resample order.
    pub sources: Vec<SourceBins>,
    polyline_seconds: f64,
    started: Instant,
}

/// Sampling statistics of one source, for the report.
#[derive(Debug, Clone, Copy, Default)]
pub struct SampleStats {
    pub sample_seconds: f64,
    pub fast_decoded_tiles: usize,
    pub terrio_decoded_tiles: usize,
    pub decode_thread_seconds: f64,
}

impl<'a> Stage1Plan<'a> {
    pub fn new(
        area: &'a Area2D,
        terrain: &Terrain,
        params: Stage1Params,
    ) -> Result<Self, Stage1Error> {
        let started = Instant::now();
        let poly = FacePolylines::from_area(area)?;
        let nf = poly.len();
        // Segment lengths (Pow-based distance) and polyline lengths (sum in segment order).
        let seg_len: Vec<Vec<f64>> = (0..nf)
            .into_par_iter()
            .map(|f| {
                (0..poly.segment_count(f))
                    .map(|i| poly.segment(f, i).length())
                    .collect()
            })
            .collect();
        let poly_len: Vec<f64> = seg_len
            .iter()
            .map(|v| {
                let mut s = 0.0;
                for l in v {
                    s += *l;
                }
                s
            })
            .collect();
        let polyline_seconds = started.elapsed().as_secs_f64();

        // 1a. Bin segments by tile, per source (gathered in first-touch order, then sorted).
        let mut sources = Vec::with_capacity(terrain.sources.len());
        for src in &terrain.sources {
            let t_bin = Instant::now();
            let lv = &src.levels[0];
            let tiles = &lv.render_block_tiles;
            let mut tile_slot: Vec<u32> = vec![u32::MAX; tiles.cell_count()];
            let mut order: Vec<usize> = Vec::new();
            let mut lists: Vec<Vec<Entry>> = Vec::new();
            let max_index = tiles.cell_count() as i64 - 1;
            for f in 0..nf {
                let mut start = 0.0f64;
                for i in 0..poly.segment_count(f) {
                    let mut seg = poly.segment(f, i);
                    if seg.clip_to_extent(tiles.min_x, tiles.max_x, tiles.min_y, tiles.max_y) {
                        rasterize_segment(tiles, &seg, 0.0, |r, c| {
                            let n = tiles.cell_index(r, c) as i64;
                            if n < 0 || n > max_index || !lv.tile_has_data[n as usize] {
                                return;
                            }
                            let n = n as usize;
                            if tile_slot[n] == u32::MAX {
                                tile_slot[n] = lists.len() as u32;
                                order.push(n);
                                lists.push(Vec::new());
                            }
                            lists[tile_slot[n] as usize].push(Entry {
                                face: f as u32,
                                seg: i as u32,
                                start,
                            });
                        });
                    }
                    start += seg_len[f][i];
                }
            }
            // Native 7.x appends the tiles' pieces in ascending tile index, not in first-touch order
            // (workstream M): Upper Guadalupe face 567582 spans tiles 22244 then 22083 and is
            // bitwise only with 22083 first; the order decides the final sort's tie between a
            // segment end point and a fan-edge crossing at the same station. Within a tile the
            // entries keep face and segment order.
            let perm = tile_permutation(&order, terrain.options.legacy_66);
            let mut taken: Vec<Option<Vec<Entry>>> = lists.into_iter().map(Some).collect();
            let lists: Vec<Vec<Entry>> = perm
                .iter()
                .map(|&k| taken[k].take().unwrap_or_default())
                .collect();
            let order: Vec<usize> = perm.iter().map(|&k| order[k]).collect();
            let entries = lists.iter().map(Vec::len).sum();
            sources.push(SourceBins {
                order,
                lists,
                bin_seconds: t_bin.elapsed().as_secs_f64(),
                entries,
            });
        }
        Ok(Self {
            area,
            params,
            poly,
            seg_len,
            poly_len,
            sources,
            polyline_seconds,
            started,
        })
    }

    /// The centre of `slot`'s level-0 tile of source `si` (its render-block tile pixel), for
    /// scheduling.
    pub fn tile_center(&self, terrain: &Terrain, si: usize, slot: usize) -> [f64; 2] {
        let tiles = &terrain.sources[si].levels[0].render_block_tiles;
        let tile = self.sources[si].order[slot] as i32;
        [
            tiles.cell_center_x(tile % tiles.cols),
            tiles.cell_center_y(tile / tiles.cols),
        ]
    }

    /// 1b. Sample every segment binned to `slot` of source `si`: each piece is sorted by
    /// station and thinned. `decode_ns` accumulates the tile fetch time.
    pub fn sample_tile(
        &self,
        terrain: &Terrain,
        si: usize,
        slot: usize,
        decode_ns: &AtomicU64,
    ) -> Result<TilePieces, Stage1Error> {
        let src = &terrain.sources[si];
        let lv = &src.levels[0];
        let tiles = &lv.render_block_tiles;
        let ts = lv.tile_size;
        let bins = &self.sources[si];
        let (tile, list) = (bins.order[slot], &bins.lists[slot]);
        let params = self.params;
        let filter = filter_enabled(params.filter_tol);
        let t_dec = Instant::now();
        // Through the terrain's shared tile cache (fast decoder where possible), so a later
        // stage in the same process reuses the decoded tile; or, for the reference path,
        // terrio directly and uncached.
        let (cached, direct);
        let (values, perimeter, mask): (&[f32], &[f32], &[u8]) = if params.fast_decode {
            cached = terrain.tile(si, 0, tile)?;
            (&cached.values, &cached.perimeter, &cached.mask)
        } else {
            let v = src.load_values_terrio_isolated(0, tile)?;
            let (p, m) = src.tile_rows(0, tile)?;
            direct = (v, p, m);
            (&direct.0, &direct.1, &direct.2)
        };
        decode_ns.fetch_add(t_dec.elapsed().as_nanos() as u64, Ordering::Relaxed);
        let row = tile as i32 / tiles.cols;
        let col = tile as i32 % tiles.cols;
        let grid = tiles.pixel_subgrid(row, col, ts);
        let view = TileView {
            tile_size: ts,
            values,
            perimeter,
            mask,
        };
        let mut keep = Vec::new();
        let mut out = Vec::with_capacity(list.len());
        for e in list {
            let (f, i) = (e.face as usize, e.seg as usize);
            let seg = self.poly.segment(f, i);
            let mut piece = Vec::new();
            sample_segment_on_tile(&view, &grid, &seg, self.seg_len[f][i], e.start, &mut piece);
            let cap = grown_capacity(piece.len());
            sort_by_station(&mut piece, cap, params.sort);
            if filter && !piece.is_empty() {
                filter_keep_list(&piece, params.filter_tol, &mut keep);
                piece = keep.iter().map(|&k| piece[k]).collect();
            }
            out.push((e.face, piece));
        }
        Ok(out)
    }

    /// Steps 1c, 2 and 3. `pieces[si][slot]` holds [`Stage1Plan::sample_tile`]'s result for
    /// every slot of every source; `stats[si]` goes into the report.
    pub fn finish(
        self,
        terrain: &Terrain,
        stitch: Option<&StoredStitchTin>,
        pieces: Vec<Vec<TilePieces>>,
        stats: &[SampleStats],
    ) -> Result<AreaStage1, Stage1Error> {
        let Self {
            area,
            params,
            poly,
            seg_len,
            poly_len,
            sources,
            polyline_seconds,
            started,
            ..
        } = self;
        let nf = poly.len();
        if pieces.len() != sources.len()
            || pieces.iter().zip(&sources).any(|(p, b)| p.len() != b.len())
        {
            return Err(Stage1Error::Input(
                "stage 1: sampled pieces do not match the tile bins".into(),
            ));
        }
        let mut profiles: Vec<Vec<Point>> = vec![Vec::new(); nf];
        let mut caps: Vec<usize> = vec![0; nf];
        let mut face_flags = vec![0u8; nf];
        let mut face_source = vec![u16::MAX; nf];
        let mut face_tile = vec![u32::MAX; nf];
        let mut report = Stage1Report {
            faces: nf,
            threads: rayon::current_num_threads(),
            filter_tol: params.filter_tol,
            sort: params.sort.name(),
            polyline_seconds,
            ..Default::default()
        };

        for (si, (src_pieces, bins)) in pieces.into_iter().zip(&sources).enumerate() {
            // 1c. Append in single-thread native order: one AddRange per face per source.
            let t_merge = Instant::now();
            let mut per_face: Vec<Vec<Point>> = vec![Vec::new(); nf];
            for (k, tile_pieces) in src_pieces.into_iter().enumerate() {
                for (f, piece) in tile_pieces {
                    let f = f as usize;
                    if piece.is_empty() {
                        continue;
                    }
                    if face_tile[f] != u32::MAX && face_tile[f] != bins.order[k] as u32 {
                        face_flags[f] |= flags::MULTI_TILE;
                    }
                    face_tile[f] = bins.order[k] as u32;
                    per_face[f].extend_from_slice(&piece);
                }
            }
            for f in 0..nf {
                let add = std::mem::take(&mut per_face[f]);
                if add.is_empty() {
                    continue;
                }
                if face_source[f] != u16::MAX && face_source[f] != si as u16 {
                    face_flags[f] |= flags::MULTI_SOURCE;
                }
                face_source[f] = si as u16;
                caps[f] = add_range_capacity(caps[f], profiles[f].len(), add.len());
                profiles[f].extend_from_slice(&add);
            }
            report.merge_seconds += t_merge.elapsed().as_secs_f64();
            let st = stats.get(si).copied().unwrap_or_default();
            report.sources.push(SourceReport {
                name: terrain.sources[si].name.clone(),
                tiles_touched: bins.order.len(),
                tile_segment_entries: bins.entries,
                bin_seconds: bins.bin_seconds,
                sample_seconds: st.sample_seconds,
                fast_decoded_tiles: st.fast_decoded_tiles,
                terrio_decoded_tiles: st.terrio_decoded_tiles,
                decode_thread_seconds: st.decode_thread_seconds,
            });
        }
        drop(sources);

        // 2. Stored stitch TIN.
        let t_tin = Instant::now();
        if params.stitch_tin
            && let Some(tin) = stitch
        {
            report.stitch_tin_triangles = tin.triangle_count();
            let tin_profiles: Vec<Vec<Point>> = (0..nf)
                .into_par_iter()
                .map(|f| tin.face_profile(&poly, f, params.sort))
                .collect();
            for (f, add) in tin_profiles.into_iter().enumerate() {
                if add.is_empty() {
                    continue;
                }
                face_flags[f] |= flags::STITCH_TIN;
                // Every Stage 1 face profile is already initialized, so stitch-TIN points
                // are always appended and re-sorted in place.
                caps[f] = add_range_capacity(caps[f], profiles[f].len(), add.len());
                profiles[f].extend_from_slice(&add);
                let cap = caps[f];
                sort_by_station(&mut profiles[f], cap, params.sort);
            }
        }
        report.stitch_tin_seconds = t_tin.elapsed().as_secs_f64();

        // 3. Finish every face.
        let t_fin = Instant::now();
        let ends: Vec<usize> = profiles
            .par_iter_mut()
            .zip(poly_len.par_iter())
            .zip(caps.par_iter())
            .map(|((p, &len), &cap)| finish_profile_ends(p, len, cap, params.sort))
            .collect();
        if let Some(path) = std::env::var_os("RAS_PREPROCESS_DUMP_RAW_PROFILES") {
            dump_raw_profiles(std::path::Path::new(&path), &area.name, &profiles);
        }
        // Terrain modifications obstruct the profiles here (the native routine, after the end
        // stations and before the final sort and thinning).
        let mut ends = ends;
        if let Some(m) = terrain.modifications.as_deref() {
            let t_mod = Instant::now();
            let ext = m.extent();
            let orders = m.stage1_orders(|f| poly.points(f), nf);
            let hits: Vec<crate::mods::model::FaceObstruction> = profiles
                .par_iter_mut()
                .zip(ends.par_iter_mut())
                .enumerate()
                .map(|(f, (p, cap))| {
                    let pts = poly.points(f);
                    if let Some(e) = ext {
                        let (mut mnx, mut mxx, mut mny, mut mxy) =
                            (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
                        for q in pts {
                            mnx = mnx.min(q[0]);
                            mxx = mxx.max(q[0]);
                            mny = mny.min(q[1]);
                            mxy = mxy.max(q[1]);
                        }
                        if mxx < e[0] || mnx > e[2] || mxy < e[1] || mny > e[3] {
                            return Ok(Default::default());
                        }
                    }
                    let mut fp = crate::mods::splice::FaceProfile::new(std::mem::take(p), *cap);
                    let hit = m.obstruct_face(
                        f,
                        pts,
                        &seg_len[f],
                        poly_len[f],
                        &mut fp,
                        params.sort,
                        &orders,
                    );
                    *cap = fp.cap;
                    *p = fp.pts;
                    hit
                })
                .collect::<Result<_, TerrainError>>()?;
            report.obstructed_faces = hits.iter().filter(|h| h.hit).count();
            report.corrected_faces = hits
                .iter()
                .filter(|h| !h.corrected_layers.is_empty())
                .count();
            let mut used = vec![false; m.layers.len()];
            for h in &hits {
                for &l in &h.corrected_layers {
                    used[l] = true;
                }
            }
            report.corrected_layers = m
                .layers
                .iter()
                .zip(&used)
                .filter(|(_, u)| **u)
                .map(|(l, _)| l.name.clone())
                .collect();
            report.modification_seconds = t_mod.elapsed().as_secs_f64();
        }
        profiles
            .par_iter_mut()
            .zip(ends.par_iter())
            .for_each(|(p, &cap)| finish_profile_tail(p, cap, params.filter_tol, params.sort));
        report.finish_seconds = t_fin.elapsed().as_secs_f64();

        let mut out = AreaStage1 {
            area: area.name.clone(),
            profile_info: Vec::with_capacity(nf),
            profile_values: Vec::new(),
            facepoints_elevation: vec![NODATA; area.facepoints_coordinate.len()],
            face_flags,
            report,
        };
        for (f, p) in profiles.iter().enumerate() {
            out.profile_info
                .push([out.profile_values.len() as i32, p.len() as i32]);
            out.profile_values.extend(p.iter().map(|q| [q.x, q.y]));
            if p.is_empty() {
                out.face_flags[f] |= flags::EMPTY;
                continue;
            }
            let [a, b] = area.faces_facepoint_indexes[f];
            out.facepoints_elevation[a as usize] = p[0].y;
            out.facepoints_elevation[b as usize] = p[p.len() - 1].y;
        }
        let r = &mut out.report;
        r.profile_points = out.profile_values.len();
        r.empty_faces = out
            .face_flags
            .iter()
            .filter(|&&x| x & flags::EMPTY != 0)
            .count();
        r.multi_tile_faces = out
            .face_flags
            .iter()
            .filter(|&&x| x & flags::MULTI_TILE != 0)
            .count();
        r.stitch_tin_faces = out
            .face_flags
            .iter()
            .filter(|&&x| x & flags::STITCH_TIN != 0)
            .count();
        r.output_hash = format!(
            "{:016x}",
            output_hash(
                &out.profile_info,
                &out.profile_values,
                &out.facepoints_elevation
            )
        );
        r.cache = serde_json::from_str(&terrain.cache_stats().to_json()).unwrap_or_default();
        r.seconds = started.elapsed().as_secs_f64();
        Ok(out)
    }
}

/// Debug aid: the profiles as they stand before the terrain modifications obstruct them (after
/// the end stations), as `<dir>/<area>.info.i32` (`[start, count]` per face) and
/// `<dir>/<area>.values.f32` (`[station, elevation]` per point), little-endian.
fn dump_raw_profiles(dir: &std::path::Path, area: &str, profiles: &[Vec<Point>]) {
    let mut info = Vec::with_capacity(profiles.len() * 8);
    let mut values = Vec::new();
    let mut n = 0i32;
    for p in profiles {
        info.extend_from_slice(&n.to_le_bytes());
        info.extend_from_slice(&(p.len() as i32).to_le_bytes());
        n += p.len() as i32;
        for q in p {
            values.extend_from_slice(&q.x.to_le_bytes());
            values.extend_from_slice(&q.y.to_le_bytes());
        }
    }
    let _ = std::fs::create_dir_all(dir);
    let _ = std::fs::write(dir.join(format!("{area}.info.i32")), info);
    let _ = std::fs::write(dir.join(format!("{area}.values.f32")), values);
}

/// Run native Stage 1 on one area: every source's tiles in parallel, one source after another.
pub fn run_area_stage1(
    area: &Area2D,
    terrain: &Terrain,
    stitch: Option<&StoredStitchTin>,
    params: Stage1Params,
) -> Result<AreaStage1, Stage1Error> {
    let plan = Stage1Plan::new(area, terrain, params)?;
    let mut pieces = Vec::with_capacity(plan.sources.len());
    let mut stats = Vec::with_capacity(plan.sources.len());
    for (si, src) in terrain.sources.iter().enumerate() {
        // 1b. Sample every tile's segments, in parallel; results stay in tile order.
        let t_sample = Instant::now();
        let before = src.stats();
        let decode_ns = AtomicU64::new(0);
        let p: Vec<TilePieces> = (0..plan.sources[si].len())
            .into_par_iter()
            .map(|slot| plan.sample_tile(terrain, si, slot, &decode_ns))
            .collect::<Result<_, _>>()?;
        let after = src.stats();
        stats.push(SampleStats {
            sample_seconds: t_sample.elapsed().as_secs_f64(),
            fast_decoded_tiles: (after.fast_tiles - before.fast_tiles) as usize,
            terrio_decoded_tiles: (after.terrio_tiles - before.terrio_tiles) as usize,
            decode_thread_seconds: decode_ns.into_inner() as f64 * 1e-9,
        });
        pieces.push(p);
    }
    plan.finish(terrain, stitch, pieces, &stats)
}

pub use crate::terrain::FastTileDecoder;

/// The unmodified terrain as the modification builder samples it: point elevations
/// and polyline profiles
/// from the level-0 render blocks of every source
/// in resample order and the stored stitch TIN.
pub struct UnmodifiedSampler<'a> {
    terrain: &'a Terrain,
    stitch: Option<StoredStitchTin>,
    algo: SortAlgorithm,
}

impl<'a> UnmodifiedSampler<'a> {
    pub fn new(terrain: &'a Terrain) -> Result<Self, Stage1Error> {
        let stitch = StoredStitchTin::read(&terrain.hdf_path)?;
        Ok(Self {
            terrain,
            stitch,
            algo: SortAlgorithm::Introsort,
        })
    }

    /// Sample the level-zero terrain and fall back to the stored stitch TIN.
    pub fn sample_point(&self, x: f64, y: f64) -> Result<f64, Stage1Error> {
        for (si, src) in self.terrain.sources.iter().enumerate() {
            let lv = &src.levels[0];
            let tiles = &lv.render_block_tiles;
            if !ras_commander_fast_preprocess_core::face_profile::roughly_contains(tiles, x, y, 0.0)
            {
                continue;
            }
            let (r, c) = (
                tiles.row(y).clamp(0, tiles.rows - 1),
                tiles.col(x).clamp(0, tiles.cols - 1),
            );
            let tile = tiles.cell_index(r, c) as usize;
            if !lv.tile_has_data[tile] {
                continue;
            }
            let data = self.terrain.tile(si, 0, tile)?;
            let grid = tiles.pixel_subgrid(r, c, lv.tile_size);
            let view = TileView {
                tile_size: lv.tile_size,
                values: &data.values,
                perimeter: &data.perimeter,
                mask: &data.mask,
            };
            let z = view.point_elevation(&grid, x, y);
            if z != NODATA {
                return Ok(f64::from(z));
            }
        }
        if let Some(t) = &self.stitch
            && let Some(z) = t.point_z(x, y)
        {
            return Ok(z);
        }
        Ok(f64::from(NODATA))
    }

    /// Trace a polyline through the unmodified level-zero terrain and stitch TIN.
    pub fn sample_profile(
        &self,
        pts: &[[f64; 2]],
        filter_tol: f32,
    ) -> Result<Vec<Point>, Stage1Error> {
        let (mut profile, capacity, _, _) = self.trace_profile(pts, filter_tol)?;
        finish_profile_tail(&mut profile, capacity, filter_tol, self.algo);
        Ok(profile)
    }

    fn trace_profile(
        &self,
        pts: &[[f64; 2]],
        filter_tol: f32,
    ) -> Result<(Vec<Point>, usize, Vec<f64>, f64), Stage1Error> {
        let filter = filter_enabled(filter_tol);
        let seg_len: Vec<f64> = pts
            .windows(2)
            .map(|w| Seg::new(w[0][0], w[0][1], w[1][0], w[1][1]).length())
            .collect();
        let mut total = 0.0;
        for l in &seg_len {
            total += *l;
        }
        let mut prof: Vec<Point> = Vec::new();
        let mut cap = 0usize;
        let mut keep = Vec::new();
        for (si, src) in self.terrain.sources.iter().enumerate() {
            let lv = &src.levels[0];
            let tiles = &lv.render_block_tiles;
            let max_index = tiles.cell_count() as i64 - 1;
            let mut order: Vec<usize> = Vec::new();
            let mut lists: Vec<Vec<(usize, f64)>> = Vec::new();
            let mut start = 0.0;
            for (i, w) in pts.windows(2).enumerate() {
                let mut seg = Seg::new(w[0][0], w[0][1], w[1][0], w[1][1]);
                if seg.clip_to_extent(tiles.min_x, tiles.max_x, tiles.min_y, tiles.max_y) {
                    rasterize_segment(tiles, &seg, 0.0, |r, c| {
                        let n = tiles.cell_index(r, c) as i64;
                        if n < 0 || n > max_index || !lv.tile_has_data[n as usize] {
                            return;
                        }
                        let n = n as usize;
                        let k = match order.iter().position(|&o| o == n) {
                            Some(k) => k,
                            None => {
                                order.push(n);
                                lists.push(Vec::new());
                                order.len() - 1
                            }
                        };
                        lists[k].push((i, start));
                    });
                }
                start += seg_len[i];
            }
            let ks = tile_permutation(&order, self.terrain.options.legacy_66);
            let mut add: Vec<Point> = Vec::new();
            for k in ks {
                let tile = order[k];
                let data = self.terrain.tile(si, 0, tile)?;
                let row = tile as i32 / tiles.cols;
                let col = tile as i32 % tiles.cols;
                let grid = tiles.pixel_subgrid(row, col, lv.tile_size);
                let view = TileView {
                    tile_size: lv.tile_size,
                    values: &data.values,
                    perimeter: &data.perimeter,
                    mask: &data.mask,
                };
                for &(i, st) in &lists[k] {
                    let w = &pts[i..i + 2];
                    let seg = Seg::new(w[0][0], w[0][1], w[1][0], w[1][1]);
                    let mut piece = Vec::new();
                    sample_segment_on_tile(&view, &grid, &seg, seg_len[i], st, &mut piece);
                    let pc = grown_capacity(piece.len());
                    sort_by_station(&mut piece, pc, self.algo);
                    if filter && !piece.is_empty() {
                        filter_keep_list(&piece, filter_tol, &mut keep);
                        piece = keep.iter().map(|&q| piece[q]).collect();
                    }
                    add.extend_from_slice(&piece);
                }
            }
            if !add.is_empty() {
                cap = add_range_capacity(cap, prof.len(), add.len());
                prof.extend_from_slice(&add);
            }
        }
        if let Some(t) = &self.stitch {
            let add = t.polyline_profile(pts, self.algo);
            if !add.is_empty() {
                cap = add_range_capacity(cap, prof.len(), add.len());
                prof.extend_from_slice(&add);
                sort_by_station(&mut prof, cap, self.algo);
            }
        }
        let cap = finish_profile_ends(&mut prof, total, cap, self.algo);
        Ok((prof, cap, seg_len, total))
    }
}

/// Trace authored polylines and apply the terrain's obstructions before final filtering.
pub fn sample_terrain_profiles(
    terrain: &Terrain,
    lines: &[&[[f64; 2]]],
    filter_tol: f32,
) -> Result<Vec<Vec<Point>>, Stage1Error> {
    let sampler = UnmodifiedSampler::new(terrain)?;
    let Some(mods) = terrain.modifications.as_deref() else {
        return lines
            .iter()
            .map(|pts| sampler.sample_profile(pts, filter_tol))
            .collect();
    };
    let orders = mods.stage1_orders(|i| lines[i], lines.len());
    lines
        .iter()
        .enumerate()
        .map(|(i, pts)| {
            let (profile, cap, seg_len, total) = sampler.trace_profile(pts, filter_tol)?;
            let mut profile = crate::mods::splice::FaceProfile::new(profile, cap);
            mods.obstruct_face(i, pts, &seg_len, total, &mut profile, sampler.algo, &orders)?;
            finish_profile_tail(&mut profile.pts, profile.cap, filter_tol, sampler.algo);
            Ok(profile.pts)
        })
        .collect()
}

impl crate::mods::TerrainSampler for UnmodifiedSampler<'_> {
    fn point_elevation(&self, x: f64, y: f64) -> f32 {
        self.sample_point(x, y).map(|z| z as f32).unwrap_or(NODATA)
    }

    fn polyline_profile(&self, pts: &[[f64; 2]], filter_tol: f32) -> Vec<Point> {
        self.sample_profile(pts, filter_tol).unwrap_or_default()
    }
}
