//! Native Stage 2 ("Processing 2D Manning's n layer (2/4)") for one 2D flow area, plus the
//! `Composite LC` cell-average tail that native runs inside Stage 4.
//!
//! This module wires the geometry HDF, the classification layer HDFs and their GeoTIFFs to
//! the pure kernels of `ras_commander_fast_preprocess_core::{landcover, roughness, classification}`. It
//! produces, in memory, every Stage 2 product the geometry HDF stores or Stage 3 consumes:
//!
//! - face single-n (`faceN`, Stage 3 input) and `Cells Center Manning's n`;
//! - with `Multiple Face Mann n`, the per-face breakpoint profiles for
//!   `compute_face_table_multi_n`;
//! - per association family, the parameter datasets and `Cell/Face Center Classifications`.

use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::Instant;

use rayon::prelude::*;

use ras_commander_fast_preprocess_core::cell_polygon::MeshTopology;
use ras_commander_fast_preprocess_core::classification::{
    CellComposite, CompositeScratch, Family, FamilyOutput, FamilyTable, LayerType, PaintScratch,
    RasterPolygon, composite_cell, paint_polygons, paint_polygons_if, resample_nearest,
    sample_family_points, write_family,
};
use ras_commander_fast_preprocess_core::landcover::{
    ClassLayer, Classification, ManningsTable, MergedClassifier, ParameterTable, RegionPolygon,
    WalkMemory, face_chord_midpoint, filtered_classification_polygon, is_valid_value, name_key,
    sample_mannings_n,
};
use ras_commander_fast_preprocess_core::polygon_raster::{Polygon, RasterGrid, RasterizeScratch};
use ras_commander_fast_preprocess_core::roughness::{
    DEFAULT_HORIZONTAL_DECIMAL_PLACES, PolylineInputs, TILE_SIZE, extract_mannings_n_polylines,
    land_cover_tile_grid,
};
use ras_commander_fast_preprocess_hdf::landcover::{
    ClassificationLayerFile, LandCoverCalibration, MemberNameCulture, resolve_relative,
};
use ras_commander_fast_preprocess_hdf::{AttrValue, GeometryHdf};

use crate::classification_raster::ClassRaster;

/// A Stage 2 failure (input missing or inconsistent, or a native-equivalent rejection).
#[derive(Debug)]
pub struct Stage2Error(pub String);

impl std::fmt::Display for Stage2Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for Stage2Error {}

fn err(e: impl std::fmt::Display) -> Stage2Error {
    Stage2Error(e.to_string())
}

pub type Stage2Result<T> = std::result::Result<T, Stage2Error>;

/// Classification rasters opened once per `(file, nodata class)` and shared by every layer
/// that reads them (the land cover GeoTIFF typically serves the n-value layer, the infiltration
/// merge and percent impervious), so each block decodes once.
#[derive(Default)]
pub struct RasterRegistry {
    rasters: Mutex<Vec<(PathBuf, i32, Arc<ClassRaster>)>>,
}

/// The identity of a file for sharing: its canonical path when it resolves.
fn file_key(path: &Path) -> PathBuf {
    std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf())
}

impl RasterRegistry {
    /// The shared raster for `path` read with `nodata_id`, opened on first use.
    pub fn open(&self, path: &Path, nodata_id: i32) -> Stage2Result<Arc<ClassRaster>> {
        let key = file_key(path);
        if let Some((_, _, r)) = self
            .rasters
            .lock()
            .unwrap()
            .iter()
            .find(|(p, nd, _)| *p == key && *nd == nodata_id)
        {
            return Ok(r.clone());
        }
        let r = Arc::new(ClassRaster::open(path, nodata_id).map_err(err)?);
        let mut list = self.rasters.lock().unwrap();
        if let Some((_, _, existing)) = list.iter().find(|(p, nd, _)| *p == key && *nd == nodata_id)
        {
            return Ok(existing.clone());
        }
        list.push((key, nodata_id, r.clone()));
        Ok(r)
    }

    /// Every raster opened so far.
    pub fn rasters(&self) -> Vec<Arc<ClassRaster>> {
        self.rasters
            .lock()
            .unwrap()
            .iter()
            .map(|(_, _, r)| r.clone())
            .collect()
    }

    /// Decode, in parallel, every block holding a point-sampled pixel of `points`.
    pub fn prefetch_points(&self, points: &[[f64; 2]]) -> Stage2Result<()> {
        for r in self.rasters() {
            r.prefetch(&r.blocks_at(points)).map_err(err)?;
        }
        Ok(())
    }
}

/// A single (non-merged) classification layer with its raster and polygons.
pub struct PlainLayer {
    pub file: ClassificationLayerFile,
    /// The layer GeoTIFF; `None` for a polygon-only layer (e.g. sediment bed material). Shared
    /// with other layers reading the same file (see [`RasterRegistry`]).
    pub raster: Option<Arc<ClassRaster>>,
    pub layer: ClassLayer,
    raster_polygons: Vec<RasterPolygon>,
}

fn valid_polygon_class(name: &str) -> bool {
    !(name.trim().is_empty()
        || name.contains('/')
        || name.contains('\\')
        || name.trim().eq_ignore_ascii_case("NoData"))
}

fn open_layer_raster(
    file: &ClassificationLayerFile,
    rasters: &RasterRegistry,
    nodata: i32,
) -> Stage2Result<Option<Arc<ClassRaster>>> {
    let tiff = file.tiff_path();
    if tiff.is_file() {
        rasters.open(&tiff, nodata).map(Some)
    } else if file.has_raster_map {
        Err(Stage2Error(format!(
            "required classification TIFF is missing or unreadable: {}",
            tiff.display()
        )))
    } else {
        Ok(None)
    }
}

impl PlainLayer {
    pub fn open(path: &Path) -> Stage2Result<Self> {
        Self::open_shared(path, &RasterRegistry::default())
    }

    /// Open with the raster taken from (or added to) `rasters`.
    pub fn open_shared(path: &Path, rasters: &RasterRegistry) -> Stage2Result<Self> {
        Self::open_shared_with_walk(path, rasters, None)
    }

    /// Open with the raster taken from (or added to) `rasters` and optional shared walk memory
    /// for the layer's classification polygons.
    pub fn open_shared_with_walk(
        path: &Path,
        rasters: &RasterRegistry,
        walk_memory: Option<&WalkMemory>,
    ) -> Stage2Result<Self> {
        let file = ClassificationLayerFile::open(path).map_err(err)?;
        let mut classification = Classification::new(file.raster_map.iter().cloned());
        let mut polygons = Vec::new();
        let layer_key = file_key(path);
        for (name, _) in &file.classification_polygons {
            if valid_polygon_class(name) {
                classification.add_available(name);
            }
        }
        for (stored_idx, (name, rings)) in file.classification_polygons.iter().enumerate() {
            if !valid_polygon_class(name) {
                continue;
            }
            if let Some(id) = classification.id_of_name(name)
                && id > 0
            {
                let mut poly = RegionPolygon::native(&filtered_classification_polygon(rings));
                if let Some(memory) = walk_memory {
                    poly.share_walk(
                        memory.start(&format!("ClassLayer/{}/{stored_idx}", layer_key.display())),
                    );
                }
                polygons.push((poly, id));
            }
        }
        // Priority: the *last* stored classification polygon wins where polygons overlap
        // (workstream J, Chippewa_2D sediment layer: `Channel` and `Island` lie inside `Banks`;
        // native gives last-wins on 350 of 354 cells, first-wins on 91). Every consumer treats
        // index 0 as the highest priority, so the list is reversed once here. Fixtures with a
        // single polygon (Bald Eagle `Main Channel`) are unaffected.
        polygons.reverse();
        let raster = open_layer_raster(&file, rasters, classification.nodata_id())?;
        let raster_polygons = polygons
            .iter()
            .map(|(p, _)| RasterPolygon::from_region(p))
            .collect();
        Ok(Self {
            file,
            raster,
            layer: ClassLayer {
                classification,
                polygons,
            },
            raster_polygons,
        })
    }

    pub fn classify(&self, x: f64, y: f64) -> Stage2Result<i32> {
        let id = match &self.raster {
            Some(r) => r.id_at(x, y).map_err(err)?,
            None => self.layer.classification.nodata_id(),
        };
        Ok(self.layer.classify(id, x, y))
    }

    /// Classify a batch of points: sample the raster in parallel, then overlay classification
    /// polygons sequentially from lowest to highest priority with bounding-box gating.
    pub fn classify_points(&self, points: &[[f64; 2]]) -> Stage2Result<Vec<i32>> {
        if points.is_empty() {
            return Ok(Vec::new());
        }
        let nodata = self.layer.classification.nodata_id();
        let mut ids: Vec<i32> = match &self.raster {
            Some(r) => r.ids_at_batch(points).map_err(err)?,
            None => vec![nodata; points.len()],
        };
        self.layer.apply_polygons_batch(&mut ids, points);
        Ok(ids)
    }

    /// Union of the raster extent and the classification polygons' extent.
    pub fn extent(&self) -> [f64; 4] {
        let mut e = self.raster.as_ref().map_or(
            [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ],
            |r| r.extent(),
        );
        for (p, _) in &self.layer.polygons {
            e[0] = e[0].min(p.min_x);
            e[1] = e[1].max(p.max_x);
            e[2] = e[2].min(p.min_y);
            e[3] = e[3].max(p.max_y);
        }
        e
    }

    /// Nearest resample onto `grid`, classification polygons painted. Under
    /// [`TiffTileRule::Native`] the GeoTIFF tiles native's tile list drops (D-8,
    /// [`native_tile_range`]) read as the nodata class. Returns the number of `grid` pixels
    /// whose source pixel lies in such a tile (the pixels on which the two rules differ).
    pub fn resample(
        &self,
        grid: &RasterGrid,
        window: &mut Vec<i32>,
        scratch: &mut PaintScratch,
        out: &mut Vec<i32>,
        rule: TiffTileRule,
    ) -> Stage2Result<u64> {
        let polys = &self.layer.polygons;
        let Some(raster) = &self.raster else {
            out.clear();
            out.resize(grid.cell_count(), self.layer.classification.nodata_id());
            paint_polygons(grid, &self.raster_polygons, |k| polys[k].1, out, scratch);
            return Ok(0);
        };
        let src = raster.grid();
        let nd = raster.nodata_id();
        // D-8: the tile rows and columns native reads (`None`: every tile).
        let (bw, bh) = raster.block_size();
        let kept = native_tile_range(&src, bw, bh, raster.width(), raster.height(), grid);
        let mut dropped = 0u64;
        let mut in_kept = |r: i64, c: i64| match kept {
            Some([c0, c1, r0, r1]) => {
                let (tc, tr) = (c / bw as i64, r / bh as i64);
                let k = tc >= c0 && tc <= c1 && tr >= r0 && tr <= r1;
                if !k {
                    dropped += 1;
                }
                k || rule == TiffTileRule::Corrected
            }
            None => true,
        };
        // Source window spanned by the pixel centres (monotone in row and column).
        let corners = [
            src.nearest_pixel(grid.cell_center_x(0), grid.cell_center_y(0)),
            src.nearest_pixel(
                grid.cell_center_x(grid.cols - 1),
                grid.cell_center_y(grid.rows - 1),
            ),
        ];
        let (mut r0, mut c0, mut r1, mut c1) = (i64::MAX, i64::MAX, i64::MIN, i64::MIN);
        for (r, c) in corners.into_iter().flatten() {
            r0 = r0.min(r);
            r1 = r1.max(r);
            c0 = c0.min(c);
            c1 = c1.max(c);
        }
        if r0 > r1 {
            // The grid lies outside the source: every pixel keeps the nodata class.
            resample_nearest(
                grid,
                &src,
                nd,
                |r, c| {
                    if in_kept(r, c) {
                        raster.id(r, c).unwrap_or(nd)
                    } else {
                        nd
                    }
                },
                out,
            );
            paint_polygons(grid, &self.raster_polygons, |k| polys[k].1, out, scratch);
            return Ok(dropped);
        }
        let (rows, cols) = ((r1 - r0 + 1) as usize, (c1 - c0 + 1) as usize);
        let full = rows * cols > 4 * grid.cell_count().max(1) + 4096;
        if full {
            resample_nearest(
                grid,
                &src,
                nd,
                |r, c| {
                    if in_kept(r, c) {
                        raster.id(r, c).unwrap_or(nd)
                    } else {
                        nd
                    }
                },
                out,
            );
        } else {
            raster.window(r0, c0, rows, cols, window).map_err(err)?;
            resample_nearest(
                grid,
                &src,
                nd,
                |r, c| {
                    if !in_kept(r, c) {
                        nd
                    } else if r < r0 || r > r1 || c < c0 || c > c1 {
                        raster.id(r, c).unwrap_or(nd)
                    } else {
                        window[(r - r0) as usize * cols + (c - c0) as usize]
                    }
                },
                out,
            );
        }
        paint_polygons(grid, &self.raster_polygons, |k| polys[k].1, out, scratch);
        Ok(dropped)
    }
}

/// How a query raster reads a tiled classification GeoTIFF (defect D-8).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TiffTileRule {
    /// Native (default): drop the tiles native's tile list misses ([`native_tile_range`]).
    #[default]
    Native,
    /// Corrected (`--correct-tiff-tile-drop`): read every tile the query overlaps.
    Corrected,
}

/// D-8: the GeoTIFF tile columns and
/// rows `[c0, c1, r0, r1]` native's tiled nearest resampler reads for query raster `grid`;
/// `None` when it reads every tile (untiled or non-square blocks).
///
/// The tile list is the partial-pixel-covered range of the query extent on the tile grid (origin
/// at the raster's upper left, cell = tile size x source cell size). The range helper drops the
/// last column (row) when the query reaches into it by a pixel fraction below its epsilon,
/// `cell / 10^7`, a length in map units compared with a unitless fraction. On the tile grid of a
/// 120 ft raster with 256-pixel tiles (30,720 ft) a query reaching less than 94.4 ft into the
/// next tile column or row loses that whole tile; its pixels stay class 0 (`NoData`) and are
/// averaged. Only the last column or row is ever dropped.
pub fn native_tile_range(
    src: &ras_commander_fast_preprocess_core::landcover::SourceGrid,
    block_w: usize,
    block_h: usize,
    width: usize,
    height: usize,
    grid: &RasterGrid,
) -> Option<[i64; 4]> {
    if block_w != block_h || block_w == 0 || block_w >= width.max(height) {
        return None;
    }
    let t = block_w as f64 * src.cell_size;
    let eps = t / 1e7;
    let (ncols, nrows) = (
        width.div_ceil(block_w) as i64,
        height.div_ceil(block_h) as i64,
    );
    let range = |lo: f64, hi: f64, n: i64| -> (i64, i64) {
        let a = lo.floor() as i64;
        let mut b = hi.floor() as i64;
        if b > a && hi - hi.floor() < eps {
            b -= 1;
        }
        (a.clamp(0, n - 1), b.clamp(0, n - 1))
    };
    let (c0, c1) = range(
        (grid.min_x - src.min_x) / t,
        (grid.max_x - src.min_x) / t,
        ncols,
    );
    let (r0, r1) = range(
        (src.max_y - grid.max_y) / t,
        (src.max_y - grid.min_y) / t,
        nrows,
    );
    Some([c0, c1, r0, r1])
}

/// An association layer: plain, or virtual over one or two plain dependencies.
pub enum AssociationLayer {
    Plain(PlainLayer),
    /// A virtual layer. With two dependencies (land cover x soils) the class is the merged pair;
    /// with one (`b` is `None`, e.g. ELC's `InfiltrationDeficitConstantLoss` layer over its
    /// soils only) the class is the dependency class's position in its `Dependency
    /// Classifications` list, whose rows the `Variables` follow.
    Merged {
        file: ClassificationLayerFile,
        a: Box<PlainLayer>,
        b: Option<Box<PlainLayer>>,
        merged: MergedClassifier,
        classification: Classification,
    },
}

impl AssociationLayer {
    pub fn open(path: &Path) -> Stage2Result<Self> {
        Self::open_shared(path, &RasterRegistry::default())
    }

    /// Open with the rasters taken from (or added to) `rasters`.
    pub fn open_shared(path: &Path, rasters: &RasterRegistry) -> Stage2Result<Self> {
        Self::open_shared_with_walk(path, rasters, None)
    }

    /// Open with the rasters taken from (or added to) `rasters` and optional shared walk memory
    /// for classification polygons.
    pub fn open_shared_with_walk(
        path: &Path,
        rasters: &RasterRegistry,
        walk_memory: Option<&WalkMemory>,
    ) -> Stage2Result<Self> {
        let file = ClassificationLayerFile::open(path).map_err(err)?;
        if !file.is_virtual() {
            return Ok(Self::Plain(PlainLayer::open_shared_with_walk(
                path,
                rasters,
                walk_memory,
            )?));
        }
        let deps = file.virtual_dependencies.len();
        if deps != 1 && deps != 2 {
            return Err(Stage2Error(format!(
                "{}: expected 1 or 2 virtual dependencies, found {deps}",
                path.display(),
            )));
        }
        let lists = &file.dependency_classifications;
        if lists.len() != deps {
            return Err(Stage2Error(format!(
                "{}: {deps} virtual dependencies but {} Dependency Classifications columns",
                path.display(),
                lists.len()
            )));
        }
        let a = PlainLayer::open_shared_with_walk(
            &file.virtual_dependencies[0].0,
            rasters,
            walk_memory,
        )?;
        let b = match deps {
            2 => Some(PlainLayer::open_shared_with_walk(
                &file.virtual_dependencies[1].0,
                rasters,
                walk_memory,
            )?),
            _ => None,
        };
        let names = |i: usize| lists.get(i).map(|(_, v)| v.clone()).unwrap_or_default();
        let merged = match &b {
            Some(b) => MergedClassifier::new(
                &a.layer.classification,
                &b.layer.classification,
                &names(0),
                &names(1),
            ),
            None => MergedClassifier::single(&a.layer.classification),
        };
        // Two dependencies: the merged index. One: the dependency's ID of the class of the same
        // name (the `Variables` rows follow `Dependency Classifications`), the index otherwise.
        let dep = &a.layer.classification;
        let classification =
            Classification::new(file.variables.iter().enumerate().map(|(i, (n, _))| {
                let id = match &b {
                    Some(_) => i as i32,
                    None => dep.index_of_name(n).map_or(i as i32, |k| dep.ids[k]),
                };
                (id, n.clone())
            }));
        Ok(Self::Merged {
            file,
            a: Box::new(a),
            b: b.map(Box::new),
            merged,
            classification,
        })
    }

    pub fn file(&self) -> &ClassificationLayerFile {
        match self {
            Self::Plain(p) => &p.file,
            Self::Merged { file, .. } => file,
        }
    }

    pub fn classification(&self) -> &Classification {
        match self {
            Self::Plain(p) => &p.layer.classification,
            Self::Merged { classification, .. } => classification,
        }
    }

    pub fn classify(&self, x: f64, y: f64) -> Stage2Result<i32> {
        match self {
            Self::Plain(p) => p.classify(x, y),
            Self::Merged { a, b, merged, .. } => {
                let bid = match b {
                    Some(b) => b.classify(x, y)?,
                    None => 0,
                };
                Ok(merged.merge(a.classify(x, y)?, bid))
            }
        }
    }

    /// Classify a batch of points, evaluating each dependency layer in batch order before merging.
    pub fn classify_points(&self, points: &[[f64; 2]]) -> Stage2Result<Vec<i32>> {
        match self {
            Self::Plain(p) => p.classify_points(points),
            Self::Merged { a, b, merged, .. } => {
                let a_ids = a.classify_points(points)?;
                match b {
                    Some(b) => {
                        let b_ids = b.classify_points(points)?;
                        Ok(a_ids
                            .into_iter()
                            .zip(b_ids)
                            .map(|(aid, bid)| merged.merge(aid, bid))
                            .collect())
                    }
                    None => Ok(a_ids.into_iter().map(|aid| merged.merge(aid, 0)).collect()),
                }
            }
        }
    }
}

#[derive(Default)]
struct CellBuffers {
    ring: Vec<[f64; 2]>,
    polygon: Polygon,
    mask: Vec<bool>,
    raster: RasterizeScratch,
    window: Vec<i32>,
    paint: PaintScratch,
    ids: Vec<i32>,
    /// The sub-grid IDs of each distinct plain layer of the composite pass.
    plain_ids: Vec<Vec<i32>>,
    regions: Vec<i16>,
    composite: CompositeScratch,
    out: CellComposite,
}

/// One family's products and metadata.
#[derive(Debug, Clone)]
pub struct FamilyProducts {
    pub family: Family,
    pub layer_path: PathBuf,
    pub output: FamilyOutput,
    pub properties: Vec<(String, f32)>,
}

/// Wall-clock seconds of the main steps.
#[derive(Debug, Clone, Default)]
pub struct Stage2Timings {
    pub load_s: f64,
    pub points_s: f64,
    pub polylines_s: f64,
    pub composite_s: f64,
}

/// Diagnostic environment variable overriding the Stage 2 Composite LC partition schedule (D-4).
pub const D4_SCHEDULE_ENV: &str = "RAS_PREPROCESS_D4_SCHEDULE";

/// Every Stage 2 product of one area.
#[derive(Debug, Clone)]
pub struct Stage2Products {
    pub area: String,
    /// The area default n.
    pub n0: f32,
    /// Effective flags.
    pub multiple_face_mann_n: bool,
    /// Whether the MFN area has a different number of calibration rows and land-cover classes.
    pub mfn_calibration_rows_mismatch: bool,
    pub composite_lc: bool,
    /// Active `RAS_PREPROCESS_D4_SCHEDULE` value when it overrode the Composite LC partition schedule.
    pub d4_schedule_override: Option<String>,
    /// Face single-n (Stage 3 input), one per face.
    pub face_n: Vec<f32>,
    /// `Cells Center Manning's n`, one per cell (real then virtual).
    pub cell_n: Vec<f32>,
    /// Per-face breakpoint profiles when `multiple_face_mann_n`.
    pub mfn_profiles: Option<Vec<Vec<[f32; 2]>>>,
    pub families: Vec<FamilyProducts>,
    /// Whether the D-2 correction changed the result (native would have failed here).
    pub green_ampt_optional_corrected: bool,
    /// D-8: Composite LC query pixels whose source pixel lies in a GeoTIFF tile native's tile
    /// list drops (under the native rule they read the nodata class; under the correction, the
    /// pixel). Zero means the two rules read identical pixels.
    pub tiff_tile_drop_pixels: u64,
    pub timings: Stage2Timings,
}

/// How the `Composite LC` pass builds each cell's pixel mask.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CompositeMask {
    /// Native 7.0.1 and 7.0.2 (defect D-4, the default): the mask is a reused thread-local
    /// 10,000-entry array that is never cleared, so a cell's mask also holds the pixels of every
    /// earlier cell processed by the same thread.
    ///
    /// Which thread processes which cells follows the.NET Framework `Parallel.For` range
    /// partitioning over 1,000-cell blocks ([`dotnet_parallel_for_schedule`]): `workers` is the
    /// RAS Mapper worker-thread limit (the pool threads; the calling thread is one more worker)
    /// and `processors` the processor count of the HEC-RAS host (`Environment.ProcessorCount`,
    /// which sizes the ranges). Fitted on Bald Eagle `clc` (worker limits 1 to 8, 12 and 16, 7.0.1
    /// and 7.0.2) and confirmed on g01 and g02 with Composite LC on one 8-CPU host
    /// (2026-12-01, workstream R2).
    ///
    /// The result is computed in parallel and equals the sequential one: the mask only gains
    /// pixels, so a block of cells starts from the union of the rasters of the earlier cells of
    /// its thread.
    NativeStale { workers: usize, processors: usize },
    /// Partition studies only: a fresh mask every `chunk` real cells, carried through the cells
    /// of each partition in index order (`usize::MAX`: one mask for every cell).
    Partitioned { chunk: usize },
    /// The correction (`--correct-composite-mask`): every cell starts from an empty mask, so
    /// the result is independent of cell order and worker count.
    Fresh,
}

/// Which base table the `Multiple Face Mann n` polyline pass uses (native defect D-5).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MfnBaseOverrides {
    /// Approximate RAS Mapper on a network share (D-5): when the geometry calibration row count
    /// differs from the land-cover class count, use the raw layer Manning's n for the polyline
    /// base table. Region values still apply.
    NetworkShareDropWhenMismatched,
    /// Local-disk HEC-RAS behaviour and the engine default. Use the same name-matched base
    /// table (layer values plus `LCMann Table` overrides) in the polyline, point and composite paths.
    Applied,
}

impl MfnBaseOverrides {
    /// Former name of the network-share approximation.
    #[deprecated(note = "use NetworkShareDropWhenMismatched")]
    #[allow(non_upper_case_globals)]
    pub const NativeDropWhenMismatched: Self = Self::NetworkShareDropWhenMismatched;
}

/// One mask for every real cell.
pub const NATIVE_PARTITION_ONE_MASK: usize = usize::MAX;

/// The largest RAS Mapper worker-thread limit accepted for the native D-4 rule. Every limit up
/// to it is modelled; 1 to 8, 12 and 16 were measured.
pub const NATIVE_PARTITION_MAX_WORKERS: usize = 1024;

/// The worker limit assumed by default: RAS Commander's native recompute uses one worker, and
/// every Composite LC oracle was made that way.
pub const DEFAULT_HECRAS_WORKERS: usize = 1;

/// The HEC-RAS host processor count assumed by default: every Composite LC oracle was made on
/// an 8-logical-CPU host (a CLB host).
pub const DEFAULT_HECRAS_PROCESSORS: usize = 8;

/// The cell block of native's Composite LC loop (the native routine blocks), measured on Bald
/// Eagle `clc` (D-4, workstream R2).
pub const NATIVE_PARALLEL_BLOCK: usize = 1000;

impl CompositeMask {
    /// The native mask rule reproducing RAS Mapper run with `workers` worker threads on a host
    /// with [`DEFAULT_HECRAS_PROCESSORS`] processors.
    pub fn native(workers: usize) -> Self {
        Self::NativeStale {
            workers,
            processors: DEFAULT_HECRAS_PROCESSORS,
        }
    }

    /// The native mask rule for `workers` worker threads on a host with `processors` processors.
    pub fn native_on(workers: usize, processors: usize) -> Self {
        Self::NativeStale {
            workers,
            processors,
        }
    }
}

/// The per-thread order in which.NET Framework's `Parallel.For` hands `n` cells, in blocks of
/// `block`, to `workers + 1` threads (the RAS Mapper pool limit plus the calling thread) on a
/// host with `processors` processors (defect D-4).
///
/// The block range is cut into ranges of `blocks / processors` blocks (`processors` 1 counts as
/// 2; the last range takes the remainder). Worker `k` starts in range `k mod ranges`. Each
/// request takes the next unclaimed blocks of its current range, 1 block first and twice as many
/// on each later request, up to 16; when its range is used up it moves to the next range, in
/// order, wrapping around. Requests are served in time order, a block taking as long as its
/// cells, with ties going to the lower worker. Returns `(first cell, end cell, thread)` in each
/// thread's processing order.
pub fn dotnet_parallel_for_schedule(
    n: usize,
    block: usize,
    workers: usize,
    processors: usize,
) -> Vec<(usize, usize, usize)> {
    use std::cmp::Reverse;
    use std::collections::BinaryHeap;
    if n == 0 {
        return Vec::new();
    }
    let block = block.max(1);
    let nb = n.div_ceil(block);
    let expected = if processors <= 1 { 2 } else { processors };
    let rs = (nb / expected).max(1);
    let nr = nb.div_ceil(rs);
    // (from, to, shared offset, finished)
    let mut ranges: Vec<(usize, usize, usize, bool)> = (0..nr)
        .map(|i| (i * rs, ((i + 1) * rs).min(nb), 0, false))
        .collect();
    let threads = workers + 1;
    let mut state: Vec<(usize, usize)> = (0..threads).map(|k| (k % nr, 1)).collect();
    let mut queue: BinaryHeap<Reverse<(usize, usize)>> =
        (0..threads).map(|k| Reverse((0usize, k))).collect();
    let mut out = Vec::new();
    while let Some(Reverse((t, k))) = queue.pop() {
        let (mut r, inc) = state[k];
        let mut got = None;
        for _ in 0..nr {
            let rg = &mut ranges[r];
            if !rg.3 {
                let off = rg.2;
                rg.2 += inc;
                if rg.1 - rg.0 > off {
                    let f = rg.0 + off;
                    got = Some((f, (f + inc).min(rg.1)));
                    break;
                }
                rg.3 = true;
            }
            r = (r + 1) % nr;
        }
        let Some((f, to)) = got else { continue };
        state[k] = (r, (inc * 2).min(16));
        let (a, b) = (f * block, (to * block).min(n));
        out.push((a, b, k));
        queue.push(Reverse((t + (b - a), k)));
    }
    out
}

/// Options of [`compute_stage2`].
#[derive(Debug, Clone)]
pub struct Stage2Options {
    /// Composite LC mask rule (default: native, [`CompositeMask::NativeStale`] for
    /// [`DEFAULT_HECRAS_WORKERS`] on [`DEFAULT_HECRAS_PROCESSORS`]; standing rule 2026-11-29:
    /// unfixed defects are copied).
    pub composite_mask: CompositeMask,
    /// MFN polyline base-table rule (default: [`MfnBaseOverrides::Applied`]).
    pub mfn_base_overrides: MfnBaseOverrides,
    /// horizontal decimal places of the gap fill in the polyline pass.
    pub horizontal_decimal_places: i32,
    /// Families to process (in native order by default).
    pub families: Vec<Family>,
    /// The calibration-region walk starts shared by the 2D areas of one geometry. A caller computing every area of a
    /// geometry in index order passes one memory for all of them; `None` starts every area's
    /// region TINs at triangle 0.
    pub walk_memory: Option<Arc<WalkMemory>>,
    /// Correct defect D-2 (`--correct-green-ampt-optional`): Green-Ampt's two optional variables
    /// may lack values, as SCS's optional parameter may (missing values are written as -9999).
    /// Off by default: native 7.0.1 and 7.0.2 then fail and write no tables.
    pub correct_green_ampt_optional: bool,
    /// D-8: how the Composite LC pass reads tiled classification GeoTIFFs (default
    /// [`TiffTileRule::Native`]; `--correct-tiff-tile-drop` selects the correction).
    pub tiff_tile_rule: TiffTileRule,
}

impl Default for Stage2Options {
    fn default() -> Self {
        Self {
            composite_mask: CompositeMask::native(DEFAULT_HECRAS_WORKERS),
            mfn_base_overrides: MfnBaseOverrides::Applied,
            horizontal_decimal_places: DEFAULT_HORIZONTAL_DECIMAL_PLACES,
            families: vec![
                Family::Infiltration,
                Family::PercentImpervious,
                Family::SedimentBedMaterial,
                Family::Porosity,
                Family::SpiralIntensity,
            ],
            walk_memory: None,
            correct_green_ampt_optional: false,
            tiff_tile_rule: TiffTileRule::Native,
        }
    }
}

impl Stage2Options {
    /// These options with a fresh [`WalkMemory`], for one pass over a geometry's 2D areas.
    pub fn for_geometry(mut self) -> Self {
        self.walk_memory = Some(Arc::new(WalkMemory::default()));
        self
    }
}

impl Stage2Options {
    /// Alias for [`Stage2Options::default`], which follows local-disk HEC-RAS.
    pub fn native_compatible() -> Self {
        Self::default()
    }

    /// Correct the Composite LC mask (D-4) and use the local-disk MFN base table.
    pub fn corrected() -> Self {
        Self {
            composite_mask: CompositeMask::Fresh,
            ..Self::default()
        }
    }
}

/// Applies a family's geometry calibration (`Geometry/<Family>`) to its table: valid `Base
/// Overrides` replace the layer's class values, and each region of the geometry (any `2D Area
/// Name`) overrides, per parameter and class, where its `Variables` value is valid.
/// Validity is the family rule ([`is_valid_value`]: not NaN, `-9999` or `f32::MAX`), so a 0
/// percent impervious override applies (Vermilion `VE_CoupledInflows`). Regions are kept in
/// stored order; the first containing region with a valid value wins at a point.
fn apply_family_calibration(
    table: &mut FamilyTable,
    cal: &ras_commander_fast_preprocess_hdf::landcover::FamilyCalibration,
    walk: Option<(&WalkMemory, &str)>,
) {
    let param_index = |name: &str| {
        table
            .params
            .names
            .iter()
            .position(|n| name_key(n) == name_key(name))
    };
    for (class, vals) in &cal.base_overrides {
        let Some(ci) = table.classification.index_of_name(class) else {
            continue;
        };
        for (bp, v) in cal.base_parameters.iter().zip(vals) {
            if let Some(p) = param_index(bp)
                && is_valid_value(*v)
            {
                table.params.values[p][ci] = *v;
            }
        }
    }
    let n_params = table.params.names.len();
    let n_classes = table.classification.len();
    // Every region of the geometry, whatever its `2D Area Name`: native's infiltration and
    // percent-impervious resamplers are cached on the geometry and read no area column.
    for r in 0..cal.regions.len() {
        let Some(rings) = cal.region_polygons.get(r) else {
            continue;
        };
        let mut vals = vec![vec![None; n_classes]; n_params];
        for (pname, columns, rows) in &cal.region_values {
            let Some(p) = param_index(pname) else {
                continue;
            };
            let Some(row) = rows.get(r) else { continue };
            for (c, v) in columns.iter().zip(row) {
                if let Some(ci) = table.classification.index_of_name(c)
                    && is_valid_value(*v)
                {
                    vals[p][ci] = Some(*v);
                }
            }
        }
        let mut polygon = RegionPolygon::native(rings);
        if let Some((memory, family)) = walk {
            polygon.share_walk(memory.start(&format!("{family}/{r}")));
        }
        table.regions.push((polygon, vals));
    }
}

fn text_attr(map: &std::collections::BTreeMap<String, AttrValue>, key: &str) -> Option<String> {
    map.get(key)
        .and_then(AttrValue::as_str)
        .map(str::to_string)
        .filter(|s| !s.trim().is_empty())
}

/// Native 7.0.1's lookup of a geometry layer association (workstream P, Chippewa_2D, 11
/// controlled native runs): the reference resolved against the geometry HDF's folder; when that
/// file cannot be read, the file of the same name in `External Dependencies` beside the geometry
/// HDF. Native looks nowhere else: not in the `.rasmap` (a land cover layer removed from it, or
/// pointing at a moved or renamed file, changes nothing), nor in the project folder or `Land
/// Classification`; it then writes no tables. When both exist, the referenced path wins. The
/// returned path may be unavailable when neither candidate can be read.
pub fn resolve_association(dir: &Path, reference: &str) -> PathBuf {
    let p = layer_hdf_of(resolve_relative(dir, reference));
    let readable = |path: &Path| path.is_file() && File::open(path).is_ok();
    if readable(&p) {
        return p;
    }
    let name = reference
        .rsplit(['\\', '/'])
        .next()
        .unwrap_or(reference)
        .trim();
    if !name.is_empty() {
        let q = layer_hdf_of(dir.join("External Dependencies").join(name));
        if readable(&q) {
            return q;
        }
    }
    p
}

/// Normalize a geometry layer association path to its layer HDF path. References that already end
/// in `.hdf` or `.h5` (case-insensitive) are preserved; extensionless references and raster
/// references (`.tif`, `.tiff`, `.img`, `.vrt`, etc.) resolve to the `.hdf` sibling of the same
/// stem.
pub fn layer_hdf_of(path: std::path::PathBuf) -> std::path::PathBuf {
    if path.as_os_str().is_empty() || path.file_name().is_none() {
        return path;
    }
    let is_hdf = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| matches!(e.to_ascii_lowercase().as_str(), "hdf" | "h5"));
    if is_hdf {
        path
    } else {
        path.with_extension("hdf")
    }
}

/// Compute Stage 2 for one area of a geometry HDF whose associations (`/Geometry` attributes
/// `<Association> Filename`, relative to the HDF) point at existing layer files.
pub fn compute_stage2(
    geometry_hdf: &Path,
    area: Option<&str>,
    options: &Stage2Options,
) -> Stage2Result<Stage2Products> {
    let t0 = Instant::now();
    let g = GeometryHdf::open(geometry_hdf).map_err(err)?;
    // Stage 2 needs the mesh only, not the stored native result tables.
    let a = g
        .read_area_parts(area, ras_commander_fast_preprocess_hdf::AreaParts::TOPOLOGY)
        .map_err(err)?;
    compute_stage2_timed(&g, &a, options, t0)
}

/// [`compute_stage2`] on an area the caller has already read (any [`ras_commander_fast_preprocess_hdf::AreaParts`]),
/// so a combined Stage 1-4 run reads the geometry once. `load_s` then covers the layer opens only.
pub fn compute_stage2_area(
    g: &GeometryHdf,
    a: &ras_commander_fast_preprocess_hdf::Area2D,
    options: &Stage2Options,
) -> Stage2Result<Stage2Products> {
    compute_stage2_timed(g, a, options, Instant::now())
}

fn compute_stage2_timed(
    g: &GeometryHdf,
    a: &ras_commander_fast_preprocess_hdf::Area2D,
    options: &Stage2Options,
    t0: Instant,
) -> Stage2Result<Stage2Products> {
    let geometry_hdf = g.path();
    let dir = geometry_hdf
        .parent()
        .map(Path::to_path_buf)
        .unwrap_or_default();
    let geom_attrs = g
        .file()
        .group("Geometry")
        .ok()
        .and_then(|gr| gr.attributes().ok())
        .map(|at| ras_commander_fast_preprocess_hdf::attrs::decode_attributes(&at))
        .unwrap_or_default();
    let assoc = |name: &str| {
        let key = format!("{name} Filename");
        text_attr(&geom_attrs, &key)
            .or_else(|| text_attr(&a.attributes.raw, &key))
            .map(|r| resolve_association(&dir, &r))
    };

    let record = a.record.clone();
    let n0 = a
        .record
        .as_ref()
        .and_then(|r| r.mann)
        .or(a.attributes.mannings_n)
        .ok_or_else(|| Stage2Error("no area Manning's n".into()))?;
    let cells_total = a.cells_center_coordinate.len();
    let cells_real = record
        .as_ref()
        .and_then(|r| r.cell_count)
        .map(|c| c as usize)
        .or_else(|| a.infer_real_cell_count())
        .unwrap_or(cells_total);
    let faces = a.faces_facepoint_indexes.len();
    let fp = &a.facepoints_coordinate;
    let midpoints: Vec<[f64; 2]> = a
        .faces_facepoint_indexes
        .iter()
        .map(|f| face_chord_midpoint(fp[f[0] as usize], fp[f[1] as usize]))
        .collect();
    let centers = &a.cells_center_coordinate;

    // Land cover (n-value) association. Layers reading the same GeoTIFF share its blocks.
    let rasters = RasterRegistry::default();
    // A referenced layer that does not exist is an error, not "no layer": native resolves such
    // a layer some other way or stops, and silently using the default n gives wrong tables
    // (workstream J, Chippewa_2D: `..\Chippewa\Mannings_n.hdf` is stale; the project's layer is
    // `.\External Dependencies\Mannings_n.hdf`).
    let existing = |name: &str, p: Option<PathBuf>| -> Stage2Result<Option<PathBuf>> {
        match p {
            Some(p) if !p.is_file() => Err(Stage2Error(format!(
                "{name} Filename resolves to {}, which does not exist, and no file of that name is in \
                 the geometry's External Dependencies folder; native 7.0.1 writes no tables then. \
                 Point the geometry's {name} association at the layer file",
                p.display()
            ))),
            p => Ok(p),
        }
    };
    let walk = options.walk_memory.as_deref();
    let lc_layer = match existing("Land Cover", assoc("Land Cover"))? {
        Some(p) => Some(PlainLayer::open_shared_with_walk(&p, &rasters, walk)?),
        None => None,
    };
    let mannings = lc_layer.as_ref().map(|lc| -> Stage2Result<ManningsInputs> {
        let cls = lc.layer.classification.clone();
        let var_n =
            ParameterTable::from_rows(&cls, lc.file.parameter_names.clone(), &lc.file.variables);
        let point_profile = require_mannings_var(&var_n)?;
        let layer_n = &var_n.values[point_profile];
        let var_names: std::collections::HashSet<String> = lc
            .file
            .variables
            .iter()
            .map(|(n, _)| n.to_lowercase())
            .collect();
        let layer_has_entry: Vec<bool> = cls
            .names
            .iter()
            .map(|n| var_names.contains(&n.to_lowercase()))
            .collect();
        let culture = MemberNameCulture::current();
        let cal = g
            .land_cover_calibration_with_culture(culture)
            .map_err(err)?
            .unwrap_or_default();
        // Every calibration region of the geometry, in stored order. `2D Area Name` is not a
        // filter: native single-n and Multiple Face Mann n extraction hold all valid regions
        // of the geometry and apply one wherever it contains the point, in any 2D area.
        let mut polys = Vec::new();
        let mut cols: Vec<Option<usize>> = Vec::new();
        for (i, (name, _)) in cal.regions.iter().enumerate() {
            if let Some(rings) = cal.region_polygons.get(i) {
                let mut polygon = RegionPolygon::native(rings);
                let col = bind_calibration_region(&cal, culture, name, &polygon)?;
                if let Some(m) = &options.walk_memory {
                    polygon.share_walk(m.start(&format!("Land Cover/{i}")));
                }
                polys.push(polygon);
                cols.push(col);
            }
        }
        let rows: Vec<(String, f32, Vec<f32>)> = cal
            .rows
            .iter()
            .map(|(n, b, v)| {
                (
                    n.clone(),
                    *b,
                    cols.iter()
                        .map(|c| c.and_then(|idx| v.get(idx).copied()).unwrap_or(f32::NAN))
                        .collect(),
                )
            })
            .collect();
        let scalar = vec![f32::NAN; polys.len()];
        let rows_mismatch = cal.rows.len() != cls.len();
        // Keep the geometry-shared WalkMemory on single_n so walk state persists across
        // multiple 2D areas; give face_varied an isolated clone.
        let mfn_polys = polys.clone();
        let single_n = ManningsTable::new_single_n(
            cls.clone(),
            layer_n.clone(),
            &layer_has_entry,
            &rows,
            polys,
            scalar.clone(),
        );
        let composite = record
            .as_ref()
            .and_then(|r| r.composite_lc)
            .unwrap_or(false)
            .then(|| {
                let profile = var_n
                    .names
                    .iter()
                    .position(|name| name == "ManningsN")
                    .unwrap_or(point_profile);
                let by_profile;
                let source = if profile == point_profile {
                    &single_n
                } else {
                    by_profile = ManningsTable::new_single_n(
                        cls.clone(),
                        var_n.values[profile].clone(),
                        &layer_has_entry,
                        &rows,
                        mfn_polys.clone(),
                        scalar.clone(),
                    );
                    &by_profile
                };
                let mut table = FamilyTable::from_mannings(source);
                table.params.names[0].clone_from(&var_n.names[profile]);
                table
            });
        let face_varied = ManningsTable::new(cls, layer_n.clone(), &rows, mfn_polys, scalar);
        Ok(ManningsInputs {
            single_n,
            face_varied,
            composite,
            layer_n: layer_n.clone(),
            rows_mismatch,
        })
    });
    let mannings = mannings.transpose()?;
    let mfn_calibration_rows_mismatch = mannings.as_ref().is_some_and(|m| m.rows_mismatch);

    let mut layers: Vec<(Family, AssociationLayer)> = Vec::new();
    for fam in &options.families {
        if let Some(p) = existing(fam.association_name(), assoc(fam.association_name()))? {
            layers.push((
                *fam,
                AssociationLayer::open_shared_with_walk(&p, &rasters, walk)?,
            ));
        }
    }
    let mfn = record
        .as_ref()
        .and_then(|r| r.multiple_face_mann_n)
        .unwrap_or(false)
        && lc_layer.is_some();
    let clc = record
        .as_ref()
        .and_then(|r| r.composite_lc)
        .unwrap_or(false)
        && (lc_layer.is_some() || !layers.is_empty());
    let mut timings = Stage2Timings {
        load_s: t0.elapsed().as_secs_f64(),
        ..Default::default()
    };

    // Point sampling: face single-n and cell-centre n. The sampled blocks are decoded first in
    // parallel; each layer then samples the raster in parallel, overlays its classification
    // polygons in sequential batch order, and feeds the resulting IDs to the serial kernels.
    let t1 = Instant::now();
    rasters.prefetch_points(&midpoints)?;
    rasters.prefetch_points(centers)?;
    let replay = |ids: Vec<i32>| {
        let mut it = ids.into_iter();
        move |_: f64, _: f64| it.next().expect("one class per sampled point")
    };
    let (face_n, mut cell_n) = match (&lc_layer, &mannings) {
        (Some(lc), Some(mannings)) => {
            // `sample_mannings_n` samples every face, then the cells it does not leave to the
            // composite pass (with Composite LC, the virtual cells only).
            let first_cell = if clc { cells_real.min(cells_total) } else { 0 };
            let mut ids = lc.classify_points(&midpoints)?;
            ids.extend(lc.classify_points(&centers[first_cell..])?);
            sample_mannings_n(
                &mannings.single_n,
                n0,
                &midpoints,
                centers,
                cells_real,
                clc,
                replay(ids),
            )
        }
        _ => (vec![n0; faces], vec![n0; cells_total]),
    };

    // Family tables and point products.
    let mut tables: Vec<FamilyTable> = Vec::new();
    let mut point_products = Vec::new();
    for (fam, layer) in &layers {
        let cls = layer.classification().clone();
        let file = layer.file();
        let params = ParameterTable::from_rows(&cls, file.parameter_names.clone(), &file.variables);
        let mut table = FamilyTable {
            classification: cls,
            params,
            regions: Vec::new(),
        };
        let cal = g.family_calibration(fam.association_name()).map_err(err)?;
        if let Some(cal) = &cal {
            let walk = options
                .walk_memory
                .as_deref()
                .map(|m| (m, fam.association_name()));
            apply_family_calibration(&mut table, cal, walk);
        }
        let real_centers = &centers[..cells_real];
        let cell_points = if clc { &[] } else { real_centers };
        let mut ids = layer.classify_points(&midpoints)?;
        ids.extend(layer.classify_points(cell_points)?);
        let (values, cell_ids, face_ids) =
            sample_family_points(&table, &midpoints, cell_points, replay(ids));
        tables.push(table);
        point_products.push((values, cell_ids, face_ids));
    }
    timings.points_s = t1.elapsed().as_secs_f64();

    // Multiple Face Mann n polylines.
    let t2 = Instant::now();
    let mfn_profiles = if mfn {
        let lc = lc_layer.as_ref().unwrap();
        let mannings = mannings.as_ref().unwrap();
        let table = &mannings.face_varied;
        // D-5 opt-in approximation of the observed Mapper results on the network share.
        let raw_table;
        let table = if mfn_calibration_rows_mismatch
            && options.mfn_base_overrides == MfnBaseOverrides::NetworkShareDropWhenMismatched
        {
            let mut t = table.clone();
            t.base.clone_from(&mannings.layer_n);
            t.base.resize(t.classification.len(), f32::NAN);
            raw_table = t;
            &raw_table
        } else {
            table
        };
        let perim = a.faces_perimeter.as_ref();
        let polylines: Vec<Vec<[f64; 2]>> = (0..faces)
            .map(|f| {
                let [pa, pb] = a.faces_facepoint_indexes[f];
                let mut v = vec![fp[pa as usize]];
                if let Some(t) = perim
                    && let Some(row) = t.row(f)
                {
                    v.extend_from_slice(row);
                }
                v.push(fp[pb as usize]);
                v
            })
            .collect();
        let Some(lc_raster) = &lc.raster else {
            return Err(Stage2Error(
                "Multiple Face Mann n without a land cover raster is not supported".into(),
            ));
        };
        let (ew, eh) = lc_raster.extent_size();
        let src = lc_raster.grid();
        let tiles = land_cover_tile_grid(
            src.min_x,
            src.max_y,
            lc_raster.width() as i32,
            lc_raster.height() as i32,
            ew,
            eh,
            TILE_SIZE,
            lc.extent(),
        );
        let regions: Vec<_> = table
            .regions
            .iter()
            .map(
                |r| ras_commander_fast_preprocess_core::roughness::PolylineRegion {
                    polygon: r.polygon.clone(),
                    scalar_n: r.scalar_n,
                },
            )
            .collect();
        let inputs = PolylineInputs {
            polylines: &polylines,
            tiles,
            table,
            regions: &regions,
            replace_nodata: n0,
            horizontal_decimal_places: options.horizontal_decimal_places,
        };
        let mut window = Vec::new();
        let mut paint = PaintScratch::default();
        let mut failure = None;
        let profiles = extract_mannings_n_polylines(&inputs, |_, _, pg, out| {
            // D-8 is applied to the Composite LC pass only: no fixture's MFN polyline query
            // reaches a tile native's tile list would drop (23 oracles, R2-3 round), so the
            // qualified read-every-tile path is kept here.
            if let Err(e) = lc.resample(pg, &mut window, &mut paint, out, TiffTileRule::Corrected) {
                failure.get_or_insert(e);
            }
        });
        if let Some(e) = failure {
            return Err(e);
        }
        Some(profiles)
    } else {
        None
    };
    timings.polylines_s = t2.elapsed().as_secs_f64();

    // Composite LC cell averages (native: after the Stage 4 cell loop).
    let t3 = Instant::now();
    let mut composite_values: Vec<Vec<Vec<f32>>> = tables
        .iter()
        .map(|t| vec![Vec::new(); t.params.names.len()])
        .collect();
    let mut composite_ids: Vec<Vec<i32>> = vec![Vec::new(); tables.len()];
    let tile_drop_pixels = std::sync::atomic::AtomicU64::new(0);
    let mut d4_schedule_override: Option<String> = None;
    if clc {
        let topo = MeshTopology {
            cell_face_info: &a.cells_face_and_orientation.info,
            cell_face_values: &a.cells_face_and_orientation.values,
            face_facepoints: &a.faces_facepoint_indexes,
            face_cells: a
                .faces_cell_indexes
                .as_deref()
                .ok_or_else(|| Stage2Error("no Faces Cell Indexes".into()))?,
            facepoint_xy: fp,
            face_perimeter_info: a.faces_perimeter.as_ref().map(|t| t.info.as_slice()),
            face_perimeter_values: a.faces_perimeter.as_ref().map(|t| t.values.as_slice()),
        };
        let mann_family = mannings.as_ref().and_then(|m| m.composite.as_ref());
        let region_polys: Vec<RasterPolygon> = mannings
            .as_ref()
            .map(|m| {
                m.single_n
                    .regions
                    .iter()
                    .map(|r| RasterPolygon::from_region(&r.polygon))
                    .collect()
            })
            .unwrap_or_default();
        let lc_ref = lc_layer.as_ref();
        let family_region_polys: Vec<Vec<RasterPolygon>> = tables
            .iter()
            .map(|t| {
                t.regions
                    .iter()
                    .map(|(p, _)| RasterPolygon::from_region(p))
                    .collect()
            })
            .collect();
        // The plain layers the pass resamples, each file once per cell: the land cover layer
        // usually also feeds the infiltration merge and percent impervious.
        enum Source<'l> {
            Plain(usize),
            Merged(usize, Option<usize>, &'l MergedClassifier),
        }
        fn intern<'l>(distinct: &mut Vec<(PathBuf, &'l PlainLayer)>, p: &'l PlainLayer) -> usize {
            let key = file_key(&p.file.path);
            distinct
                .iter()
                .position(|(k, _)| *k == key)
                .unwrap_or_else(|| {
                    distinct.push((key, p));
                    distinct.len() - 1
                })
        }
        let mut distinct: Vec<(PathBuf, &PlainLayer)> = Vec::new();
        let lc_source = lc_ref.map(|p| intern(&mut distinct, p));
        let sources: Vec<Source> = layers
            .iter()
            .map(|(_, l)| match l {
                AssociationLayer::Plain(p) => Source::Plain(intern(&mut distinct, p)),
                AssociationLayer::Merged { a, b, merged, .. } => {
                    let ia = intern(&mut distinct, a);
                    Source::Merged(ia, b.as_deref().map(|b| intern(&mut distinct, b)), merged)
                }
            })
            .collect();
        let distinct: Vec<&PlainLayer> = distinct.into_iter().map(|(_, p)| p).collect();
        type CellResult = (Option<f32>, Vec<(Vec<f32>, i32)>);
        let one_cell =
            |s: &mut CellBuffers, c: usize, fresh_mask: bool| -> Stage2Result<CellResult> {
                topo.cell_ring(c, &mut s.ring).map_err(err)?;
                s.polygon.assign(s.ring.iter().copied());
                let p = &s.polygon;
                let grid = RasterGrid::fit(10_000, p.max_x, p.min_x, p.max_y, p.min_y);
                prepare_composite_mask(&mut s.mask, grid.cell_count(), fresh_mask);
                let polygon = std::mem::take(&mut s.polygon);
                polygon.rasterize(&grid, &mut s.mask, &mut s.raster);
                s.polygon = polygon;
                let n_px = grid.cell_count();
                let mask = std::mem::take(&mut s.mask);
                let mut plain_ids = std::mem::take(&mut s.plain_ids);
                plain_ids.resize_with(distinct.len(), Vec::new);
                for (p, ids) in distinct.iter().zip(plain_ids.iter_mut()) {
                    let d = p.resample(
                        &grid,
                        &mut s.window,
                        &mut s.paint,
                        ids,
                        options.tiff_tile_rule,
                    )?;
                    if d > 0 {
                        tile_drop_pixels.fetch_add(d, std::sync::atomic::Ordering::Relaxed);
                    }
                }
                let missing_class = |id| {
                    Stage2Error(format!(
                        "{}: Composite LC cell {c} has unlisted class ID {id}",
                        a.name
                    ))
                };
                let mut fams = Vec::with_capacity(layers.len());
                for (k, source) in sources.iter().enumerate() {
                    let ids: &[i32] = match source {
                        Source::Plain(i) => &plain_ids[*i],
                        Source::Merged(ia, ib, merged) => {
                            s.ids.clear();
                            // Neighbouring pixels mostly repeat both IDs: the last merge is reused.
                            let mut last = (i32::MIN, i32::MIN, 0);
                            let mut put = |x: i32, y: i32| {
                                if (x, y) != (last.0, last.1) {
                                    last = (x, y, merged.merge(x, y));
                                }
                                last.2
                            };
                            match ib {
                                Some(ib) => s.ids.extend(
                                    plain_ids[*ia]
                                        .iter()
                                        .zip(&plain_ids[*ib])
                                        .map(|(&x, &y)| put(x, y)),
                                ),
                                None => s.ids.extend(plain_ids[*ia].iter().map(|&x| put(x, 0))),
                            }
                            &s.ids
                        }
                    };
                    if family_region_polys[k].is_empty() {
                        composite_cell(
                            &tables[k],
                            &mask[..n_px],
                            ids,
                            None,
                            &mut s.composite,
                            &mut s.out,
                        )
                        .map_err(missing_class)?;
                    } else {
                        s.regions.clear();
                        s.regions.resize(n_px, -1);
                        let mut regions = std::mem::take(&mut s.regions);
                        paint_polygons(
                            &grid,
                            &family_region_polys[k],
                            |r| r as i16,
                            &mut regions,
                            &mut s.paint,
                        );
                        composite_cell(
                            &tables[k],
                            &mask[..n_px],
                            ids,
                            Some(&regions),
                            &mut s.composite,
                            &mut s.out,
                        )
                        .map_err(missing_class)?;
                        s.regions = regions;
                    }
                    fams.push((s.out.values.clone(), s.out.class_id));
                }
                let n = match (lc_source, mann_family) {
                    (Some(lc), Some(mf)) => {
                        let ids = &plain_ids[lc];
                        s.regions.clear();
                        s.regions.resize(n_px, -1);
                        let mut regions = std::mem::take(&mut s.regions);
                        paint_polygons_if(
                            &grid,
                            &region_polys,
                            |k| k as i16,
                            |k, px| mf.has_region_value(k, 0, ids[px]),
                            &mut regions,
                            &mut s.paint,
                        );
                        composite_cell(
                            mf,
                            &mask[..n_px],
                            ids,
                            Some(&regions),
                            &mut s.composite,
                            &mut s.out,
                        )
                        .map_err(missing_class)?;
                        s.regions = regions;
                        composite_mannings_mean(&mf.params.names, &s.out.values)
                    }
                    _ => None,
                };
                s.plain_ids = plain_ids;
                s.mask = mask;
                Ok((n, fams))
            };
        let results: Vec<Stage2Result<CellResult>> = match options.composite_mask {
            CompositeMask::Fresh => (0..cells_real)
                .into_par_iter()
                .with_min_len(256)
                .map_init(CellBuffers::default, |s, c| one_cell(s, c, true))
                .collect(),
            mask @ (CompositeMask::NativeStale { .. } | CompositeMask::Partitioned { .. }) => {
                if let CompositeMask::NativeStale {
                    workers,
                    processors,
                } = mask
                    && (workers == 0
                        || workers > NATIVE_PARTITION_MAX_WORKERS
                        || processors == 0
                        || processors > NATIVE_PARTITION_MAX_WORKERS)
                {
                    return Err(Stage2Error(format!(
                        "Composite LC with {workers} HEC-RAS worker threads on {processors} processors: both must be 1 to {NATIVE_PARTITION_MAX_WORKERS} (defect D-4)"
                    )));
                }
                // Each block's starting mask is the union of the rasters of the earlier cells of
                // its thread (the mask only gains pixels), so blocks run in parallel and give the
                // sequential result.
                // Segments in each thread's processing order: (first cell, end, thread).
                let segments: Vec<(usize, usize, usize)> = match std::env::var(D4_SCHEDULE_ENV) {
                    // Partition-study diagnostic (D-4): `<a>-<b>@<thread>;...`, each thread's
                    // segments in its processing order; a thread's mask carries across its segments.
                    Ok(v) => {
                        d4_schedule_override = Some(v.clone());
                        v.split(';')
                            .filter_map(|s| {
                                let (r, t) = s.trim().split_once('@')?;
                                let (a, b) = r.split_once('-')?;
                                Some((
                                    a.parse().ok()?,
                                    b.parse::<usize>().ok()?.min(cells_real),
                                    t.parse().ok()?,
                                ))
                            })
                            .collect()
                    }
                    Err(_) => match mask {
                        CompositeMask::NativeStale {
                            workers,
                            processors,
                        } => dotnet_parallel_for_schedule(
                            cells_real,
                            NATIVE_PARALLEL_BLOCK,
                            workers,
                            processors,
                        ),
                        CompositeMask::Partitioned { chunk } => {
                            let chunk = chunk.max(1);
                            let mut v = Vec::new();
                            let mut a = 0;
                            while a < cells_real {
                                let b = a.saturating_add(chunk).min(cells_real);
                                v.push((a, b, v.len()));
                                a = b;
                            }
                            v
                        }
                        CompositeMask::Fresh => unreachable!(),
                    },
                };
                const BLOCK: usize = 512;
                // (b0, b1, thread, segment)
                let mut blocks: Vec<(usize, usize, usize, usize)> = Vec::new();
                for (si, &(a, b, t)) in segments.iter().enumerate() {
                    let mut b0 = a;
                    while b0 < b {
                        let b1 = (b0 + BLOCK).min(b);
                        blocks.push((b0, b1, t, si));
                        b0 = b1;
                    }
                }
                let unions: Vec<Stage2Result<Vec<bool>>> = blocks
                    .par_iter()
                    .map_init(CellBuffers::default, |s, &(b0, b1, _, _)| {
                        let mut acc = vec![false; 10_000];
                        for c in b0..b1 {
                            topo.cell_ring(c, &mut s.ring).map_err(err)?;
                            s.polygon.assign(s.ring.iter().copied());
                            let p = &s.polygon;
                            let grid = RasterGrid::fit(10_000, p.max_x, p.min_x, p.max_y, p.min_y);
                            let len = acc.len().max(grid.cell_count());
                            acc.resize(len, false);
                            s.polygon.rasterize(&grid, &mut acc, &mut s.raster);
                        }
                        Ok(acc)
                    })
                    .collect();
                // Each block starts from its thread's running mask (blocks are listed in each
                // thread's processing order).
                let mut starts: Vec<Vec<bool>> = Vec::with_capacity(blocks.len());
                let mut running: std::collections::HashMap<usize, Vec<bool>> =
                    std::collections::HashMap::new();
                for (&(_, _, t, _), u) in blocks.iter().zip(unions) {
                    let running = running.entry(t).or_default();
                    starts.push(running.clone());
                    let u = u?;
                    if running.len() < u.len() {
                        running.resize(u.len(), false);
                    }
                    for (r, &x) in running.iter_mut().zip(&u) {
                        *r |= x;
                    }
                }
                let per_block: Vec<(usize, Vec<Stage2Result<CellResult>>)> = blocks
                    .par_iter()
                    .zip(starts)
                    .map(|(&(b0, b1, _, _), start)| {
                        let mut s = CellBuffers {
                            mask: start,
                            ..CellBuffers::default()
                        };
                        (b0, (b0..b1).map(|c| one_cell(&mut s, c, false)).collect())
                    })
                    .collect();
                let mut per_block = per_block;
                per_block.sort_by_key(|b| b.0);
                let out: Vec<Stage2Result<CellResult>> =
                    per_block.into_iter().flat_map(|b| b.1).collect();
                if out.len() != cells_real {
                    return Err(Stage2Error(format!(
                        "D-4 schedule covers {} of {cells_real} real cells",
                        out.len()
                    )));
                }
                out
            }
        };
        for (c, r) in results.into_iter().enumerate() {
            let (n, fams) = r?;
            if let Some(n) = n
                && is_valid_value(n)
            {
                cell_n[c] = n;
            }
            for (k, (vals, id)) in fams.into_iter().enumerate() {
                for (p, v) in vals.into_iter().enumerate() {
                    composite_values[k][p].push(v);
                }
                composite_ids[k].push(id);
            }
        }
    }
    timings.composite_s = t3.elapsed().as_secs_f64();

    // Writer.
    let mut families = Vec::new();
    let mut green_ampt_optional_corrected = false;
    for (k, ((fam, layer), (values, cell_ids, face_ids))) in
        layers.iter().zip(point_products).enumerate()
    {
        let file = layer.file();
        let (values, cell_ids) = if clc {
            (
                std::mem::take(&mut composite_values[k]),
                std::mem::take(&mut composite_ids[k]),
            )
        } else {
            (values, cell_ids)
        };
        let lt = LayerType::from_lc_type(&file.lc_type);
        let optional = if options.correct_green_ampt_optional {
            lt.intended_optional_parameters()
        } else {
            lt.optional_parameters()
        };
        let output = write_family(&tables[k].params.names, values, cell_ids, face_ids, fam.parameter_filter(), optional)
            .map_err(|e| Stage2Error(format!("{}: {e} (defect D-2 when the layer is Green-Ampt: see --correct-green-ampt-optional)", fam.association_name())))?;
        // D-2 changed the result when a corrected-optional parameter lacks a value: native fails.
        if options.correct_green_ampt_optional && optional != lt.optional_parameters() {
            let native_optional = lt.optional_parameters();
            green_ampt_optional_corrected |= output.parameters.iter().any(|(n, v)| {
                optional.iter().any(|o| o.eq_ignore_ascii_case(n.trim()))
                    && !native_optional
                        .iter()
                        .any(|o| o.eq_ignore_ascii_case(n.trim()))
                    && v.contains(&ras_commander_fast_preprocess_core::landcover::NO_DATA)
            });
        }
        families.push(FamilyProducts {
            family: *fam,
            layer_path: file.path.clone(),
            output,
            properties: file.properties.clone(),
        });
    }
    let _ = name_key;
    Ok(Stage2Products {
        area: a.name.clone(),
        n0,
        multiple_face_mann_n: mfn,
        mfn_calibration_rows_mismatch: mfn && mfn_calibration_rows_mismatch,
        composite_lc: clc,
        d4_schedule_override,
        face_n,
        cell_n,
        mfn_profiles,
        families,
        green_ampt_optional_corrected,
        tiff_tile_drop_pixels: tile_drop_pixels.into_inner(),
        timings,
    })
}

/// Require the `ManningsN` variable on an associated Land Cover layer using exact ordinal
/// case-insensitive matching (no whitespace trimming), rather than substituting zero defaults.
fn require_mannings_var(var_n: &ParameterTable) -> Stage2Result<usize> {
    var_n
        .names
        .iter()
        .position(|n| n.eq_ignore_ascii_case("ManningsN"))
        .ok_or_else(|| {
            Stage2Error("associated Land Cover layer is missing the ManningsN variable".into())
        })
}

struct ManningsInputs {
    single_n: ManningsTable,
    face_varied: ManningsTable,
    composite: Option<FamilyTable>,
    layer_n: Vec<f32>,
    rows_mismatch: bool,
}

fn bind_calibration_region(
    calibration: &LandCoverCalibration,
    culture: MemberNameCulture,
    name: &str,
    polygon: &RegionPolygon,
) -> Stage2Result<Option<usize>> {
    let col = calibration.region_column(name, culture);
    if polygon.dev.is_some() {
        if !calibration.has_calibration_table || calibration.calibration_row_count == 0 {
            return Err(Stage2Error(format!(
                "Land Cover calibration region '{name}' requires a populated Calibration Table"
            )));
        }
        if col.is_none() {
            return Err(Stage2Error(format!(
                "Land Cover calibration region '{name}' has no matching Float32 column in Calibration Table"
            )));
        }
    }
    Ok(col)
}

fn prepare_composite_mask(mask: &mut Vec<bool>, active: usize, fresh: bool) {
    if fresh {
        mask.clear();
    }
    mask.resize(mask.len().max(active).max(10_000), false);
}

fn composite_mannings_mean(names: &[String], means: &[f32]) -> Option<f32> {
    names
        .iter()
        .zip(means)
        .find(|(n, _)| n.as_str() == "ManningsN")
        .map(|(_, &mean)| mean)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ras_commander_fast_preprocess_hdf::landcover::FamilyCalibration;

    /// The D-4 schedule on Bald Eagle `clc` (18,066 real cells, 8 processors): the first cell of
    /// each thread, and which thread takes the cells that discriminate the native runs.
    #[test]
    fn dotnet_parallel_for_schedule_on_clc() {
        let firsts = |w: usize| {
            let s = dotnet_parallel_for_schedule(18_066, NATIVE_PARALLEL_BLOCK, w, 8);
            let mut f: Vec<(usize, usize)> = Vec::new();
            for &(a, _, t) in &s {
                if !f.iter().any(|x| x.1 == t) {
                    f.push((a, t));
                }
            }
            let mut v: Vec<usize> = f.into_iter().map(|x| x.0).collect();
            v.sort_unstable();
            (v, s)
        };
        // Every cell exactly once.
        for w in [1, 4, 5, 8, 12, 16] {
            let (_, s) = firsts(w);
            let mut c: Vec<(usize, usize)> = s.iter().map(|x| (x.0, x.1)).collect();
            c.sort_unstable();
            assert_eq!(c.iter().map(|x| x.1 - x.0).sum::<usize>(), 18_066);
            assert!(c.windows(2).all(|p| p[0].1 == p[1].0));
        }
        assert_eq!(firsts(4).0, vec![0, 2000, 4000, 6000, 8000]);
        assert_eq!(firsts(5).0, vec![0, 2000, 4000, 6000, 8000, 10000]);
        assert!(!firsts(8).0.contains(&18000));
        assert!(firsts(12).0.contains(&18000) && !firsts(12).0.contains(&7000));
        assert!(firsts(16).0.contains(&7000));
        // At 12 and 16 workers the thread that took the 66-cell tail block takes the next free
        // block: 7,000 (12 workers) and 15,000 (16 workers), with the tail's mask.
        for (w, cell) in [(12, 7000), (16, 15000)] {
            let (_, s) = firsts(w);
            let tail = s.iter().find(|x| x.0 == 18000).unwrap().2;
            let next = s.iter().filter(|x| x.2 == tail).nth(1).unwrap();
            assert_eq!(next.0, cell);
        }
    }

    /// Vermilion `Geometry/Infiltration`: -9999 means no override; 1000 and a 0 percent
    /// impervious value apply inside the region; a region named for another 2D area also applies
    /// after the earlier region, where the earlier one has no valid value.
    #[test]
    fn family_calibration_overrides_and_regions() {
        let cls =
            Classification::new([(0, "NoData".into()), (1, "Loam".into()), (2, "Clay".into())]);
        let mut t = FamilyTable {
            params: ParameterTable {
                names: vec!["Initial Deficit".into(), "Percent Impervious".into()],
                values: vec![vec![0.5, 1.0, 2.0], vec![5.0, 10.0, 20.0]],
            },
            classification: cls,
            regions: Vec::new(),
        };
        let sq = vec![vec![
            [0.0, 0.0],
            [0.0, 10.0],
            [10.0, 10.0],
            [10.0, 0.0],
            [0.0, 0.0],
        ]];
        let cal = FamilyCalibration {
            regions: vec![
                ("R".into(), String::new()),
                ("Other".into(), "Elsewhere".into()),
            ],
            region_polygons: vec![sq.clone(), sq],
            base_parameters: vec!["Initial Deficit".into()],
            base_overrides: vec![("Clay".into(), vec![3.0]), ("Loam".into(), vec![-9999.0])],
            region_values: vec![
                (
                    "Initial Deficit".into(),
                    vec!["Loam".into(), "Clay".into()],
                    vec![vec![1000.0, -9999.0], vec![7.0, 7.0]],
                ),
                (
                    "Percent Impervious".into(),
                    vec!["Loam".into(), "Clay".into()],
                    vec![vec![0.0, 0.0], vec![7.0, 7.0]],
                ),
            ],
        };
        apply_family_calibration(&mut t, &cal, None);
        assert_eq!(t.params.values[0], vec![0.5, 1.0, 3.0]);
        assert_eq!(t.regions.len(), 2);
        assert_eq!(t.point_value(0, 1, 5.0, 5.0), 1000.0);
        // `R` has no valid Clay value, so `Other` (named for another area) supplies it.
        assert_eq!(t.point_value(0, 2, 5.0, 5.0), 7.0);
        assert_eq!(t.point_value(1, 2, 5.0, 5.0), 0.0);
        assert_eq!(t.point_value(0, 1, 50.0, 5.0), 1.0);
    }

    /// The association lookup: the referenced path, else `External Dependencies\<name>`.
    #[test]
    fn association_falls_back_to_external_dependencies() {
        let d = std::env::temp_dir().join(format!("ras-pp-assoc-{}", std::process::id()));
        std::fs::create_dir_all(d.join("External Dependencies")).unwrap();
        std::fs::write(d.join("External Dependencies").join("LC.hdf"), b"x").unwrap();
        let got = resolve_association(&d, "..\\Elsewhere\\LC.hdf");
        assert_eq!(got, d.join("External Dependencies").join("LC.hdf"));
        std::fs::write(d.join("LC.hdf"), b"x").unwrap();
        assert_eq!(
            resolve_association(&d, ".\\LC.hdf"),
            resolve_relative(&d, ".\\LC.hdf")
        );
        assert!(!resolve_association(&d, "..\\Elsewhere\\Missing.hdf").is_file());
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn active_calibration_region_requires_an_available_populated_map() {
        let en = MemberNameCulture::default();
        let square = vec![vec![[0., 0.], [10., 0.], [10., 10.], [0., 10.], [0., 0.]]];
        let active = RegionPolygon::native(&square);
        let inactive = RegionPolygon::native(&[]);
        let collapsed = RegionPolygon::native(&[vec![[0., 0.], [0., 0.], [0., 0.]]]);
        assert!(active.dev.is_some());
        let absent = LandCoverCalibration::default();
        assert!(bind_calibration_region(&absent, en, "North", &active).is_err());
        assert_eq!(
            bind_calibration_region(&absent, en, "North", &inactive).unwrap(),
            None
        );
        assert_eq!(
            bind_calibration_region(&absent, en, "North", &collapsed).unwrap(),
            None
        );
        let mut present = LandCoverCalibration {
            has_calibration_table: true,
            calibration_members: vec!["north".into()],
            region_columns: vec!["north".into()],
            ..Default::default()
        };
        assert!(bind_calibration_region(&present, en, "North", &active).is_err());
        present.calibration_row_count = 1;
        assert_eq!(
            bind_calibration_region(&present, en, "North", &active).unwrap(),
            Some(0)
        );
        assert!(bind_calibration_region(&present, en, "East", &active).is_err());
        assert_eq!(
            bind_calibration_region(&present, en, "East", &collapsed).unwrap(),
            None
        );
        assert_eq!(
            bind_calibration_region(&present, en, "NORTH", &active).unwrap(),
            Some(0)
        );
    }

    #[test]
    fn composite_mask_retains_inactive_tail_until_a_fresh_reset() {
        let mut mask = Vec::new();
        prepare_composite_mask(&mut mask, 10_000, false);
        mask[9_900..].fill(true);
        prepare_composite_mask(&mut mask, 9_900, false);
        assert_eq!(mask.len(), 10_000);
        assert!(mask[..9_900].iter().all(|&enabled| !enabled));
        prepare_composite_mask(&mut mask, 10_000, false);
        assert!(mask[9_900..].iter().all(|&enabled| enabled));
        prepare_composite_mask(&mut mask, 10_000, true);
        assert!(mask.iter().all(|&enabled| !enabled));
    }

    #[test]
    fn composite_mannings_uses_exact_profile_spelling() {
        for names in [vec!["MANNINGSN".into()], vec!["ManningsN".into()]] {
            let point = ParameterTable {
                names,
                values: vec![vec![0.04]],
            };
            let index = require_mannings_var(&point).unwrap();
            assert_eq!(point.values[index][0], 0.04);
            let mean = composite_mannings_mean(&point.names, &[0.04]).unwrap_or(0.02);
            assert_eq!(
                mean,
                if point.names[0] == "ManningsN" {
                    0.04
                } else {
                    0.02
                }
            );
        }
        assert_eq!(
            composite_mannings_mean(&["MANNINGSN".into(), "ManningsN".into()], &[0.08, 0.04]),
            Some(0.04)
        );
        assert_eq!(
            composite_mannings_mean(&["ManningsN".into(), "MANNINGSN".into()], &[0.04, 0.08]),
            Some(0.04)
        );
    }

    #[test]
    fn missing_mannings_variable_fails_instead_of_zero_default() {
        let cls = Classification::new([(0, "NoData".into()), (1, "Forest".into())]);
        let missing = ParameterTable::from_rows(
            &cls,
            vec!["Percent Impervious".into()],
            &[("Forest".into(), vec![25.0])],
        );
        assert!(require_mannings_var(&missing).is_err());

        let trailing_space = ParameterTable::from_rows(
            &cls,
            vec!["ManningsN ".into()],
            &[("Forest".into(), vec![0.08])],
        );
        assert!(require_mannings_var(&trailing_space).is_err());

        let present = ParameterTable::from_rows(
            &cls,
            vec!["ManningsN".into()],
            &[("Forest".into(), vec![0.08])],
        );
        let vals = &present.values[require_mannings_var(&present).unwrap()];
        assert_eq!(vals.len(), 2);
        assert!(vals[0].is_nan());
        assert_eq!(vals[1], 0.08);
    }

    #[test]
    fn shared_walk_memory_persists_on_single_n_across_areas() {
        use std::sync::atomic::Ordering;

        let ring = vec![vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 0.0],
        ]];
        let mem = WalkMemory::default();
        let slot = mem.start("Land Cover/0");
        let mut p1 = RegionPolygon::native(&ring);
        p1.share_walk(slot.clone());
        let isolated = p1.clone();
        assert!(p1.contains(5.0, 5.0));
        let seed_after_area1 = slot.load(Ordering::Relaxed);
        // An isolated clone has its own walk state and does not overwrite geometry WalkMemory.
        slot.store(999, Ordering::Relaxed);
        assert!(isolated.contains(5.0, 5.0));
        assert_eq!(slot.load(Ordering::Relaxed), 999);
        // Area 2 bound to the same geometry slot reads and updates the shared WalkMemory.
        let mut p2 = RegionPolygon::native(&ring);
        p2.share_walk(slot.clone());
        assert!(p2.contains(5.0, 5.0));
        assert_eq!(slot.load(Ordering::Relaxed), seed_after_area1);
    }
}

#[cfg(test)]
mod association_boundary_tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    struct TestDir(PathBuf);

    impl TestDir {
        fn new() -> Self {
            static SERIAL: AtomicUsize = AtomicUsize::new(0);
            let path = std::env::temp_dir().join(format!(
                "layer-association-{}-{}",
                std::process::id(),
                SERIAL.fetch_add(1, Ordering::Relaxed),
            ));
            std::fs::create_dir_all(path.join("External Dependencies")).unwrap();
            Self(path)
        }
    }

    #[test]
    fn raster_map_requires_readable_sibling_but_polygon_only_does_not() {
        let dir = TestDir::new();
        let mut file = ClassificationLayerFile {
            path: dir.0.join("layer.hdf"),
            classification_polygons: vec![("Grass".into(), vec![])],
            ..Default::default()
        };
        let rasters = RasterRegistry::default();
        assert!(open_layer_raster(&file, &rasters, 0).unwrap().is_none());

        file.has_raster_map = true;
        let tiff = crate::classification_raster::sample_tests::fixture(
            (16, 16),
            (16, 16),
            8,
            1,
            None,
            |_, _| 7,
        );
        std::fs::copy(&tiff.0, file.tiff_path()).unwrap();
        assert!(open_layer_raster(&file, &rasters, 0).unwrap().is_some());

        std::fs::remove_file(file.tiff_path()).unwrap();
        assert!(open_layer_raster(&file, &rasters, 0).is_err());
        std::fs::write(file.tiff_path(), b"invalid TIFF").unwrap();
        assert!(open_layer_raster(&file, &RasterRegistry::default(), 0).is_err());
    }

    impl Drop for TestDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    #[cfg(unix)]
    #[test]
    fn unreadable_direct_layer_uses_readable_fallback() {
        use std::os::unix::fs::PermissionsExt;
        let dir = TestDir::new();
        let direct = dir.0.join("LC.hdf");
        let fallback = dir.0.join("External Dependencies/LC.hdf");
        std::fs::write(&direct, b"direct").unwrap();
        std::fs::write(&fallback, b"fallback").unwrap();
        assert_eq!(resolve_association(&dir.0, "LC.hdf"), direct);
        std::fs::set_permissions(&direct, std::fs::Permissions::from_mode(0o000)).unwrap();
        assert!(direct.is_file());
        // Root can read mode-000 files. A regular user exercises the permission boundary.
        if File::open(&direct).is_err() {
            assert_eq!(resolve_association(&dir.0, "LC.hdf"), fallback);
        }
    }

    #[test]
    fn raster_reference_normalizes_before_fallback_resolution() {
        let dir = TestDir::new();
        let fallback = dir.0.join("External Dependencies/LC.hdf");
        std::fs::write(&fallback, b"layer").unwrap();
        assert_eq!(resolve_association(&dir.0, "missing\\LC.tif"), fallback);
        let tif = fallback.with_extension("tif");
        std::fs::write(tif, b"raster").unwrap();
        assert_eq!(resolve_association(&dir.0, "missing\\LC.tif"), fallback);
        std::fs::create_dir(dir.0.join("Data")).unwrap();
        let direct = dir.0.join("Data/LC.hdf");
        std::fs::write(&direct, b"primary").unwrap();
        assert_eq!(
            resolve_association(&dir.0, ".\\Data/../Data\\LC.tif"),
            direct
        );
    }

    #[test]
    fn extensionless_reference_normalizes_to_hdf() {
        let dir = TestDir::new();
        let direct = dir.0.join("LandCover.hdf");
        std::fs::write(&direct, b"layer").unwrap();
        std::fs::write(dir.0.join("LandCover.tif"), b"raster").unwrap();
        assert_eq!(resolve_association(&dir.0, ".\\LandCover"), direct);
        assert_eq!(resolve_association(&dir.0, "./LandCover"), direct);
        let h5 = dir.0.join("Alt.H5");
        std::fs::write(&h5, b"layer").unwrap();
        assert_eq!(resolve_association(&dir.0, ".\\Alt.H5"), h5);
    }

    #[test]
    fn classification_polygon_labels_preserve_reserved_and_invalid_classes() {
        for rejected in ["", "  ", "nOdAtA", "A/B", "A\\B"] {
            assert!(!valid_polygon_class(rejected));
        }
        assert!(valid_polygon_class("Wooded Area"));
        let mut classification = Classification::new([(0, "NoData".into()), (5, "Open".into())]);
        let added = classification.add_available("Wooded Area");
        let polygon =
            RegionPolygon::native(&[vec![[0., 0.], [10., 0.], [10., 10.], [0., 10.], [0., 0.]]]);
        let layer = ClassLayer {
            classification,
            polygons: vec![(polygon, added)],
        };
        assert_eq!(added, 1);
        assert_eq!(layer.classify(0, 5., 5.), 1);
        assert_eq!(layer.classify(5, 15., 5.), 5);
        assert_eq!(layer.classify(0, 15., 5.), 0);
    }
}
