//! A registered RAS Mapper terrain (`Terrain.hdf` + source GeoTIFFs) as native Stage 1 and
//! Stage 4 read it.
//!
//! Each source contributes, per pyramid level, a tile grid, a *render-block* grid (the tile
//! grid shifted half a pixel south-east, so a render block spans four pixel centres), the
//! TIFF tile values, and two per-tile rows from `Terrain.hdf`: `Perimeter` (the pixel column
//! east of the tile and the pixel row south of it) and `Mask` (bit 0: the render block has
//! four valid corners; bits 1-4: stitch edges). Tiles are decoded on demand through a shared
//! byte-bounded [`BlockCache`] keyed by `(source, level, tile)`; one [`Terrain`] serves every
//! stage run in a process.
//!
//! **Opening is lazy** (workstream H). `open` reads each level's `Min-Max` (one value triple per
//! tile) and the dataset headers only. The `Mask` and `Perimeter` rows of a tile are read when
//! the tile is first decoded, through hdf5-reader's chunk cache, so a model reads only the rows
//! of the tiles its faces and cells touch. Reading every level's whole `Mask` eagerly costs
//! `tile_size²` bytes per tile: 11.5 GB for a 1 m terrain of 174,888 tiles. The eager mode is
//! kept for comparison ([`RowsMode::Eager`]).
//!
//! **Tile decoding** uses [`FastTileDecoder`] (the `tiff` crate, one TIFF tile per terrain tile)
//! where the level's image is a plain tiled binary32 TIFF image; otherwise terrio's window
//! reader. The first tile each fast decoder returns is compared bit for bit with terrio's, and
//! a mismatch disables the fast decoder for that level.
//!
//!.md` for the
//! measurements behind the I/O design.

use std::io::{BufReader, Cursor, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Instant;

use hdf5_reader::{Dataset, Hdf5File, OpenOptions};
use ras_commander_fast_preprocess_core::polygon_raster::RasterGrid;
use ras_commander_fast_preprocess_hdf::attrs::{AttrValue, decode_attributes};
use ras_commander_fast_preprocess_terrain::cache::{BlockCache, CacheStats};
use serde::Serialize;
use terrio::{FloatReadOptions, LazyRaster, Window};

use crate::chunk_rows::ChunkRows;
use crate::ioprof::{Phase, PhaseTimer};

#[derive(Debug, thiserror::Error)]
pub enum TerrainError {
    #[error("{0}: {1}")]
    Hdf5(String, String),
    #[error("{0}: {1}")]
    Tiff(String, String),
    #[error("{0}")]
    Unsupported(String),
    #[error("{0}")]
    UnsupportedModification(String),
    #[error("{0}")]
    Invalid(String),
}

pub type Result<T> = std::result::Result<T, TerrainError>;

/// Cache key: source index, pyramid level, tile index.
pub type TileKey = (u16, u8, u32);

/// How `Mask`/`Perimeter` rows are read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum RowsMode {
    /// Per tile, on first use (default).
    Lazy,
    /// Every level's whole arrays at open (the pre-workstream-H behaviour).
    Eager,
}

/// How TIFF tile values are decoded.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum DecoderMode {
    /// [`FastTileDecoder`] where possible, else terrio (default).
    Fast,
    /// terrio's window reader only.
    Terrio,
}

/// How the fast decoder reads the TIFF file.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum TiffIo {
    /// Positional reads through a `BufReader` of the given capacity.
    Buffered(usize),
    /// A read-only memory map of the whole file.
    Mmap,
}

/// Terrain open settings.
#[derive(Debug, Clone, Serialize)]
pub struct TerrainOptions {
    /// Decoded-tile cache budget.
    pub cache_bytes: u64,
    pub rows: RowsMode,
    pub decoder: DecoderMode,
    pub tiff_io: TiffIo,
    /// hdf5-reader chunk cache for the `Mask`/`Perimeter` chunks (lazy mode).
    pub hdf_chunk_cache_bytes: usize,
    /// Stage 1 face crossings of rotated non-circular ellipse modifications: native HEC-RAS
    /// (default) or corrected (defect W-1, `docs/native-defects.md`).
    pub ellipse_crossings: crate::mods::EllipseCrossingRule,
    /// Use 6.6 channel interpolation for an explicitly qualified legacy geometry.
    pub legacy_66: bool,
}

impl TerrainOptions {
    pub fn with_legacy_66(mut self, enabled: bool) -> Self {
        self.legacy_66 = enabled;
        self
    }

    pub fn new(cache_bytes: u64) -> Self {
        Self {
            cache_bytes,
            rows: RowsMode::Lazy,
            decoder: DecoderMode::Fast,
            tiff_io: TiffIo::Buffered(256 << 10),
            hdf_chunk_cache_bytes: 256 << 20,
            ellipse_crossings: crate::mods::EllipseCrossingRule::Native,
            legacy_66: false,
        }
    }

    /// [`TerrainOptions::new`] with overrides from `RAS_PREPROCESS_TERRAIN_ROWS` (`lazy`|`eager`),
    /// `RAS_PREPROCESS_TILE_DECODER` (`fast`|`terrio`), `RAS_PREPROCESS_TIFF_IO`
    /// (`buffered[:KiB]`|`mmap`) and `RAS_PREPROCESS_HDF_CHUNK_CACHE_MIB`, for A/B measurements.
    pub fn from_env(cache_bytes: u64) -> Self {
        let mut o = Self::new(cache_bytes);
        let var = |k: &str| std::env::var(k).ok().map(|v| v.trim().to_ascii_lowercase());
        match var("RAS_PREPROCESS_TERRAIN_ROWS").as_deref() {
            Some("eager") => o.rows = RowsMode::Eager,
            Some("lazy") | None => {}
            Some(v) => eprintln!("ras-preprocess: ignoring RAS_PREPROCESS_TERRAIN_ROWS={v}"),
        }
        match var("RAS_PREPROCESS_TILE_DECODER").as_deref() {
            Some("terrio") => o.decoder = DecoderMode::Terrio,
            Some("fast") | None => {}
            Some(v) => eprintln!("ras-preprocess: ignoring RAS_PREPROCESS_TILE_DECODER={v}"),
        }
        if let Some(v) = var("RAS_PREPROCESS_TIFF_IO") {
            if v == "mmap" {
                o.tiff_io = TiffIo::Mmap;
            } else if let Some(k) = v.strip_prefix("buffered") {
                let kib = k.trim_start_matches(':').parse::<usize>().unwrap_or(256);
                o.tiff_io = TiffIo::Buffered(kib.max(1) << 10);
            }
        }
        if let Some(m) =
            var("RAS_PREPROCESS_HDF_CHUNK_CACHE_MIB").and_then(|v| v.parse::<usize>().ok())
        {
            o.hdf_chunk_cache_bytes = m << 20;
        }
        o
    }
}

/// One decoded terrain tile with its `Terrain.hdf` companions.
#[derive(Debug)]
pub struct TileData {
    /// `tile_size²` raw TIFF values, row-major (nodata as stored; padding outside the image is
    /// the nodata value).
    pub values: Box<[f32]>,
    /// `2 * tile_size + 1` values: east column (rows 0..ts), then south row (cols 0..=ts).
    pub perimeter: Box<[f32]>,
    /// `tile_size²` render-block flags.
    pub mask: Box<[u8]>,
}

impl TileData {
    fn bytes(&self) -> u64 {
        (self.values.len() * 4 + self.perimeter.len() * 4 + self.mask.len()) as u64
    }
}

/// One pyramid level of a source (the native routine per-level fields).
#[derive(Debug, Clone)]
pub struct Level {
    pub cell_size: f64,
    pub tile_size: i32,
    pub image_width: usize,
    pub image_height: usize,
    /// Tile grid: one pixel per TIFF tile.
    pub tile_grid: RasterGrid,
    /// The tile grid shifted half a level pixel east and south.
    pub render_block_tiles: RasterGrid,
    /// `Min-Max[t, 2] != 1`.
    pub tile_has_data: Vec<bool>,
}

/// The `Mask` and `Perimeter` datasets of one level.
struct LevelRows {
    mask: Dataset,
    perimeter: Dataset,
    /// Column indices `0..width` of each dataset (the row-read selection).
    mask_cols: Vec<u64>,
    perimeter_cols: Vec<u64>,
    /// Whole arrays, in [`RowsMode::Eager`].
    eager: Option<(Arc<[u8]>, Arc<[f32]>)>,
    /// Direct row readers (`Mask`, `Perimeter`), built on first use; `None` = hdf5-reader.
    direct: OnceLock<Option<(ChunkRows, ChunkRows)>>,
}

/// Decode counters of one source (monotone).
#[derive(Debug, Default)]
struct SourceCounters {
    fast_tiles: AtomicU64,
    terrio_tiles: AtomicU64,
    decode_ns: AtomicU64,
    row_reads: AtomicU64,
    row_ns: AtomicU64,
}

/// A snapshot of a source's decode counters.
#[derive(Debug, Clone, Default, Serialize)]
pub struct SourceStats {
    pub name: String,
    pub fast_tiles: u64,
    pub terrio_tiles: u64,
    /// Summed over threads.
    pub decode_seconds: f64,
    pub row_reads: u64,
    /// Summed over threads.
    pub row_seconds: f64,
    /// Levels whose fast decoder was disabled (unsupported layout or cross-check mismatch).
    pub fast_disabled_levels: Vec<(usize, String)>,
}

/// One registered raster source in native resample order.
pub struct Source {
    pub name: String,
    pub path: PathBuf,
    pub priority: Option<i32>,
    /// GDAL full native extent: `min_x, max_x, min_y, max_y`.
    pub extent: [f64; 4],
    pub levels: Vec<Level>,
    nodata: f32,
    rows: Vec<LevelRows>,
    readers: Mutex<Vec<LazyRaster>>,
    template: Mutex<LazyRaster>,
    decoder: DecoderMode,
    tiff_io: TiffIo,
    /// Per level: the fast decoder, opened and cross-checked on first use; `None` = terrio.
    fast: Vec<OnceLock<Option<FastTileDecoder>>>,
    fast_disabled: Mutex<Vec<(usize, String)>>,
    counters: SourceCounters,
    /// The `Terrain.hdf` handle (shared; for the direct row readers).
    file: Hdf5File,
    row_cache_bytes: u64,
}

impl Source {
    /// the native routine: the first level whose pixel is at least the desired size
    /// (within 1e-5), else the coarsest.
    pub fn compute_level(&self, desired_cell_size: f64) -> usize {
        for (i, l) in self.levels.iter().enumerate() {
            if (l.cell_size - desired_cell_size).abs() < 1e-5 || l.cell_size > desired_cell_size {
                return i;
            }
        }
        self.levels.len() - 1
    }

    pub fn nodata(&self) -> f32 {
        self.nodata
    }

    /// The `Perimeter` and `Mask` rows of one tile, without decoding its TIFF values.
    pub fn tile_rows(&self, level: usize, tile: usize) -> Result<(Box<[f32]>, Box<[u8]>)> {
        let t0 = Instant::now();
        let lv = self
            .levels
            .get(level)
            .ok_or_else(|| TerrainError::Invalid(format!("{}: no level {level}", self.name)))?;
        let ts = lv.tile_size as usize;
        let (pw, mw) = (2 * ts + 1, ts * ts);
        let label = || format!("Terrain/{}/{level}", self.name);
        let rows = &self.rows[level];
        let out = if let Some((m, p)) = &rows.eager {
            match (
                p.get(tile * pw..(tile + 1) * pw),
                m.get(tile * mw..(tile + 1) * mw),
            ) {
                (Some(p), Some(m)) => (p.into(), m.into()),
                _ => {
                    return Err(TerrainError::Invalid(format!(
                        "{}: tile {tile} is outside the Perimeter/Mask rows for tile size {ts}",
                        label()
                    )));
                }
            }
        } else if let Some((dm, dp)) = self.direct_rows(level) {
            let ctx = |e: String| TerrainError::Hdf5(label(), e);
            let m: Box<[u8]> = dm.row(tile as u64).map_err(ctx)?.into_boxed_slice();
            let pb = dp.row(tile as u64).map_err(ctx)?;
            let p: Box<[f32]> = pb
                .chunks_exact(4)
                .map(|b| f32::from_le_bytes([b[0], b[1], b[2], b[3]]))
                .collect();
            if m.len() != mw || p.len() != pw {
                return Err(TerrainError::Invalid(format!(
                    "{}: tile {tile} rows have {}/{} values, expected {mw}/{pw}",
                    label(),
                    m.len(),
                    p.len()
                )));
            }
            (p, m)
        } else {
            // `read_rows_columns_chunked` descends the chunk B-tree only into the nodes that can
            // hold the row (a bounded `read_slice` walks every leaf: 19-40 ms per row on the
            // 61k/175k-chunk BLE terrains) and decodes each chunk once through the file's
            // chunk cache.
            let h5 = |e: hdf5_reader::error::Error| TerrainError::Hdf5(label(), e.to_string());
            let row = (tile as u64, tile as u64 + 1, 1);
            let none = || {
                TerrainError::Invalid(format!(
                    "{}: Mask/Perimeter are not 2-D chunked datasets",
                    label()
                ))
            };
            let m: Box<[u8]> = rows
                .mask
                .read_rows_columns_chunked::<MaskByte>(row, &rows.mask_cols)
                .map_err(h5)?
                .ok_or_else(none)?
                .iter()
                .map(|b| b.0)
                .collect();
            let p: Box<[f32]> = rows
                .perimeter
                .read_rows_columns_chunked::<f32>(row, &rows.perimeter_cols)
                .map_err(h5)?
                .ok_or_else(none)?
                .iter()
                .copied()
                .collect();
            if m.len() != mw || p.len() != pw {
                return Err(TerrainError::Invalid(format!(
                    "{}: tile {tile} rows have {}/{} values, expected {mw}/{pw}",
                    label(),
                    m.len(),
                    p.len()
                )));
            }
            (p, m)
        };
        self.counters.row_reads.fetch_add(1, Ordering::Relaxed);
        self.counters
            .row_ns
            .fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
        Ok(out)
    }

    /// The level's direct row readers, built and checked against hdf5-reader on first use.
    fn direct_rows(&self, level: usize) -> Option<&(ChunkRows, ChunkRows)> {
        let rows = &self.rows[level];
        rows.direct
            .get_or_init(|| {
                let disable = |why: String| {
                    self.fast_disabled
                        .lock()
                        .unwrap_or_else(|p| p.into_inner())
                        .push((level, format!("rows: {why}")));
                    None
                };
                let little_f32 = matches!(
                    rows.perimeter.dtype(),
                    hdf5_reader::Datatype::FloatingPoint {
                        size: 4,
                        byte_order: hdf5_reader::ByteOrder::LittleEndian,
                        ..
                    }
                );
                if !little_f32 {
                    return disable(format!("Perimeter dtype {:?}", rows.perimeter.dtype()));
                }
                let budget = self.row_cache_bytes;
                let dm = match ChunkRows::new(&self.file, &rows.mask, 1, budget) {
                    Ok(d) => d,
                    Err(e) => return disable(format!("Mask: {e}")),
                };
                let dp = match ChunkRows::new(&self.file, &rows.perimeter, 4, budget / 8) {
                    Ok(d) => d,
                    Err(e) => return disable(format!("Perimeter: {e}")),
                };
                // Cross-check the first tile with data against hdf5-reader's own decode.
                let lv = &self.levels[level];
                let t = lv.tile_has_data.iter().position(|&d| d).unwrap_or(0) as u64;
                let reference_m = rows
                    .mask
                    .read_rows_columns_chunked::<MaskByte>((t, t + 1, 1), &rows.mask_cols);
                let reference_p = rows
                    .perimeter
                    .read_rows_columns_chunked::<f32>((t, t + 1, 1), &rows.perimeter_cols);
                let ok = match (reference_m, reference_p, dm.row(t), dp.row(t)) {
                    (Ok(Some(rm)), Ok(Some(rp)), Ok(m), Ok(p)) => {
                        rm.iter().map(|b| b.0).eq(m.iter().copied())
                            && rp.iter().map(|v| v.to_bits()).eq(p
                                .chunks_exact(4)
                                .map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]])))
                    }
                    _ => false,
                };
                if ok {
                    Some((dm, dp))
                } else {
                    disable(format!("tile {t}: direct rows differ from hdf5-reader"))
                }
            })
            .as_ref()
    }

    fn take_reader(&self) -> Result<LazyRaster> {
        if let Some(r) = self.readers.lock().unwrap_or_else(|p| p.into_inner()).pop() {
            return Ok(r);
        }
        let mut t = self.template.lock().unwrap_or_else(|p| p.into_inner());
        Ok(t.shared())
    }

    fn put_reader(&self, r: LazyRaster) {
        self.readers
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .push(r);
    }

    /// Tile values through terrio's window reader (padding = nodata, NaN = nodata).
    pub fn load_values_terrio(&self, level: usize, tile: usize) -> Result<Box<[f32]>> {
        let lv = &self.levels[level];
        let ts = lv.tile_size as usize;
        let tiles_wide = lv.tile_grid.cols as usize;
        let (tx, ty) = (tile % tiles_wide, tile / tiles_wide);
        let (x0, y0) = (tx * ts, ty * ts);
        let mut values = vec![self.nodata; ts * ts].into_boxed_slice();
        if x0 < lv.image_width && y0 < lv.image_height {
            let w = ts.min(lv.image_width - x0);
            let h = ts.min(lv.image_height - y0);
            let mut reader = self.take_reader()?;
            let opts = FloatReadOptions {
                bands: vec![1],
                overview: (level > 0).then(|| level - 1),
                ..Default::default()
            };
            let read = reader.read_window_f32(Window::new(x0, y0, w, h), &opts);
            self.put_reader(reader);
            let win = read
                .map_err(|e| TerrainError::Tiff(self.path.display().to_string(), e.to_string()))?;
            for r in 0..h {
                for c in 0..w {
                    let v = win[r * w + c];
                    // terrio reports nodata as NaN; restore the stored sentinel.
                    values[r * ts + c] = if v.is_nan() { self.nodata } else { v };
                }
            }
        }
        Ok(values)
    }

    /// terrio decoding on a plain OS thread when called from a Rayon worker: terrio
    /// parallelizes internally on the Rayon pool, and a worker of the caller's pool that waits
    /// on that work can steal a task that needs this decoder state (a deadlock, observed on
    /// Ether Hollow). A scoped thread's join blocks without stealing.
    pub fn load_values_terrio_isolated(&self, level: usize, tile: usize) -> Result<Box<[f32]>> {
        if rayon::current_thread_index().is_some() {
            std::thread::scope(|s| s.spawn(|| self.load_values_terrio(level, tile)).join())
                .map_err(|_| {
                    TerrainError::Invalid(format!("{}: tile {tile}: decoder panicked", self.name))
                })?
        } else {
            self.load_values_terrio(level, tile)
        }
    }

    /// The level's fast decoder, opened and checked against terrio on first use.
    fn fast_decoder(&self, level: usize) -> Option<&FastTileDecoder> {
        if self.decoder != DecoderMode::Fast {
            return None;
        }
        self.fast[level]
            .get_or_init(|| {
                let disable = |why: String| {
                    self.fast_disabled
                        .lock()
                        .unwrap_or_else(|p| p.into_inner())
                        .push((level, why));
                    None
                };
                let dec = match FastTileDecoder::open(
                    &self.path,
                    &self.levels[level],
                    self.nodata,
                    self.tiff_io,
                ) {
                    Ok(d) => d,
                    Err(why) => return disable(why),
                };
                // Cross-check one tile with data (the first) against terrio, bit for bit.
                let lv = &self.levels[level];
                let probe = lv.tile_has_data.iter().position(|&d| d).unwrap_or(0);
                let fast = dec.decode(probe);
                let reference = self.load_values_terrio_isolated(level, probe);
                match (fast, reference) {
                    (Some(a), Ok(b))
                        if a.len() == b.len()
                            && a.iter()
                                .zip(b.iter())
                                .all(|(x, y)| x.to_bits() == y.to_bits()) =>
                    {
                        Some(dec)
                    }
                    (None, _) => disable(format!("tile {probe}: fast decoder declined")),
                    (_, Err(e)) => disable(format!("tile {probe}: terrio reference failed: {e}")),
                    _ => disable(format!("tile {probe}: fast decoder differs from terrio")),
                }
            })
            .as_ref()
    }

    /// Tile values: fast decoder when available, else terrio.
    pub fn load_values(&self, level: usize, tile: usize) -> Result<Box<[f32]>> {
        let t0 = Instant::now();
        let out = match self.fast_decoder(level).and_then(|d| d.decode(tile)) {
            Some(v) => {
                self.counters.fast_tiles.fetch_add(1, Ordering::Relaxed);
                v
            }
            None => {
                let v = self.load_values_terrio_isolated(level, tile)?;
                self.counters.terrio_tiles.fetch_add(1, Ordering::Relaxed);
                v
            }
        };
        self.counters
            .decode_ns
            .fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
        Ok(out)
    }

    /// Decode tile `tile` of `level` (TIFF values, perimeter and mask rows), uncached.
    pub fn load_tile(&self, level: usize, tile: usize) -> Result<TileData> {
        let values = self.load_values(level, tile)?;
        let (perimeter, mask) = self.tile_rows(level, tile)?;
        Ok(TileData {
            values,
            perimeter,
            mask,
        })
    }

    pub fn stats(&self) -> SourceStats {
        let c = &self.counters;
        SourceStats {
            name: self.name.clone(),
            fast_tiles: c.fast_tiles.load(Ordering::Relaxed),
            terrio_tiles: c.terrio_tiles.load(Ordering::Relaxed),
            decode_seconds: c.decode_ns.load(Ordering::Relaxed) as f64 * 1e-9,
            row_reads: c.row_reads.load(Ordering::Relaxed),
            row_seconds: c.row_ns.load(Ordering::Relaxed) as f64 * 1e-9,
            fast_disabled_levels: self
                .fast_disabled
                .lock()
                .unwrap_or_else(|p| p.into_inner())
                .clone(),
        }
    }
}

/// One byte of a `Mask` row. RAS Mapper stores the masks as an 8-bit HDF5 bitfield, which
/// `hdf5-reader` does not convert to `u8` itself.
#[derive(Debug, Clone, Copy)]
struct MaskByte(u8);

impl hdf5_reader::H5Type for MaskByte {
    fn hdf5_type() -> hdf5_reader::Datatype {
        hdf5_reader::Datatype::Bitfield {
            size: 1,
            byte_order: hdf5_reader::error::ByteOrder::LittleEndian,
        }
    }

    fn from_bytes(bytes: &[u8], dtype: &hdf5_reader::Datatype) -> hdf5_reader::error::Result<Self> {
        match dtype {
            hdf5_reader::Datatype::Bitfield { size: 1, .. }
            | hdf5_reader::Datatype::FixedPoint { size: 1, .. } => Ok(Self(bytes[0])),
            other => Err(hdf5_reader::error::Error::InvalidData(format!(
                "expected an 8-bit mask, got {other:?}"
            ))),
        }
    }

    fn element_size(_dtype: &hdf5_reader::Datatype) -> usize {
        1
    }
}

/// Refuse a terrain whose root `/Modifications` group holds any layer.
///
/// HEC-RAS stores vector terrain modifications (channels, high ground, levees, elevation
/// rectangles, culvert burns, …) in the terrain HDF's root `/Modifications` group and applies them
/// to every terrain sample. The Rust preprocessor samples the raster sources only, so it refuses
/// such a terrain instead of producing tables without the modifications. The earlier check looked
/// only at `/Terrain` children and missed this group (workstream J).
pub fn refuse_modifications(file: &Hdf5File, label: &str) -> Result<()> {
    let Ok(group) = file.group("Modifications") else {
        return Ok(());
    };
    let (groups, datasets) = group
        .member_names()
        .map_err(|e| TerrainError::Hdf5(label.to_string(), e.to_string()))?;
    let mut layers: Vec<String> = groups.into_iter().chain(datasets).collect();
    if layers.is_empty() {
        return Ok(());
    }
    layers.sort();
    Err(TerrainError::Unsupported(format!(
        "{label}: terrain modifications are not supported by the Rust preprocessor; /Modifications \
         holds {} layer(s): {}",
        layers.len(),
        layers.join(", ")
    )))
}

/// Follows HDF5 external links (recursively) and records every file it opens.
struct ChainResolver {
    base: PathBuf,
    opened: Arc<Mutex<Vec<PathBuf>>>,
}

impl hdf5_reader::ExternalLinkResolver for ChainResolver {
    fn resolve_external_link(
        &self,
        filename: &str,
    ) -> hdf5_reader::error::Result<Option<Hdf5File>> {
        let path = self.base.join(filename.replace('\\', "/"));
        if !path.is_file() {
            return Ok(None);
        }
        let base = path
            .parent()
            .map(Path::to_path_buf)
            .unwrap_or_else(|| self.base.clone());
        let next = Arc::new(ChainResolver {
            base,
            opened: self.opened.clone(),
        });
        let file = Hdf5File::open_with_options(
            &path,
            OpenOptions::default().with_external_link_resolver(next),
        )?;
        self.opened.lock().unwrap().push(path);
        Ok(Some(file))
    }
}

/// The file that holds a terrain's `/Terrain` group: `terrain_hdf` itself, or for a clone
/// terrain (`/Terrain` an HDF5 external link) the last file of its link chain.
pub fn terrain_data_hdf(terrain_hdf: &Path) -> Result<PathBuf> {
    let label = terrain_hdf.display().to_string();
    let opened = Arc::new(Mutex::new(Vec::new()));
    let base = terrain_hdf
        .parent()
        .map(Path::to_path_buf)
        .unwrap_or_else(|| PathBuf::from("."));
    let resolver = Arc::new(ChainResolver {
        base,
        opened: opened.clone(),
    });
    let file = Hdf5File::open_with_options(
        terrain_hdf,
        OpenOptions::default().with_external_link_resolver(resolver),
    )
    .map_err(|e| TerrainError::Hdf5(label.clone(), e.to_string()))?;
    let found = file.group("Terrain").is_ok();
    let chain = opened.lock().unwrap().clone();
    // Files are opened lazily, outermost first, so the last one opened holds /Terrain.
    match chain.last() {
        Some(last) if found => Ok(last.clone()),
        _ if found => Ok(terrain_hdf.to_path_buf()),
        _ => Err(TerrainError::Unsupported(format!(
            "{label}: no readable /Terrain group; a clone terrain links it from another file, and the \
             link (or a file of its chain) does not resolve{}",
            if chain.is_empty() {
                String::new()
            } else {
                format!(
                    " (opened: {})",
                    chain
                        .iter()
                        .map(|p| p.display().to_string())
                        .collect::<Vec<_>>()
                        .join(", ")
                )
            }
        ))),
    }
}

/// A registered terrain with its shared tile cache.
pub struct Terrain {
    pub hdf_path: PathBuf,
    /// The file holding `/Terrain` (the end of a clone terrain's external-link chain, or
    /// `hdf_path`).
    pub data_hdf_path: PathBuf,
    pub sources: Vec<Source>,
    pub options: TerrainOptions,
    /// Wall time and process reads per open phase.
    pub open_profile: Vec<Phase>,
    /// The terrain's modification layers (`/Modifications`), when it has any, built with the
    /// native per-type rules ([`crate::mods`]). A form that is not established is refused at open.
    pub modifications: Option<Arc<crate::mods::Modifications>>,
    cache: BlockCache<TileKey, TileData>,
    _file: Hdf5File,
}

impl Terrain {
    /// Open with default options (lazy rows, fast decoder; see [`TerrainOptions::from_env`] for
    /// the environment overrides).
    pub fn open(terrain_hdf: &Path, cache_bytes: u64) -> Result<Self> {
        Self::open_with(terrain_hdf, TerrainOptions::from_env(cache_bytes))
    }

    /// Open `Terrain.hdf` and every source it lists, ordered as native: by `Priority` when every
    /// source has one, otherwise in the HDF group-name order (ascending names).
    pub fn open_with(terrain_hdf: &Path, options: TerrainOptions) -> Result<Self> {
        let label = terrain_hdf.display().to_string();
        let h5 = |e: hdf5_reader::error::Error| TerrainError::Hdf5(label.clone(), e.to_string());
        let mut profile = Vec::new();
        let ph = PhaseTimer::start("hdf_open");
        let file = Hdf5File::open_with_options(
            terrain_hdf,
            OpenOptions {
                chunk_cache_bytes: options.hdf_chunk_cache_bytes,
                chunk_cache_slots: (options.hdf_chunk_cache_bytes >> 16).clamp(521, 1 << 16),
                ..OpenOptions::default()
            },
        )
        .map_err(h5)?;
        // The modifications are the clone's own; a clone terrain links its /Terrain group from
        // another terrain file (HDF5 external link, possibly a chain), whose sources and stitch
        // TIN are read from that file directly.
        let raw_mods = crate::mods::RawModifications::read_from_terrain(
            &file,
            &label,
            None,
            Some(terrain_hdf),
        )?;
        let data_hdf = terrain_data_hdf(terrain_hdf)?;
        let file = if data_hdf != terrain_hdf {
            Hdf5File::open_with_options(
                &data_hdf,
                OpenOptions {
                    chunk_cache_bytes: options.hdf_chunk_cache_bytes,
                    chunk_cache_slots: (options.hdf_chunk_cache_bytes >> 16).clamp(521, 1 << 16),
                    ..OpenOptions::default()
                },
            )
            .map_err(|e| TerrainError::Hdf5(data_hdf.display().to_string(), e.to_string()))?
        } else {
            file
        };
        let root = file.group("Terrain").map_err(|e| {
            TerrainError::Unsupported(format!("{label}: no readable /Terrain group ({e})"))
        })?;
        let (subgroups, _) = root.member_names().map_err(h5)?;
        profile.push(ph.finish(None));
        let mut names: Vec<String> = subgroups;
        names.sort();
        // A `Terrain/<name>` group without a `File` attribute that is named like a modification
        // layer is refused too (older layouts); a raster source whose name merely contains
        // "modification" (West Fork: `…WF_Terrain_Modifications`) is an ordinary source.
        for n in names
            .iter()
            .filter(|n| n.to_ascii_lowercase().contains("modification"))
        {
            let g = file.group(&format!("Terrain/{n}")).map_err(h5)?;
            if !decode_attributes(&g.attributes().map_err(h5)?).contains_key("File") {
                return Err(TerrainError::UnsupportedModification(format!(
                    "{label}: terrain modifications (Terrain/{n}) are not supported by the Rust preprocessor"
                )));
            }
        }
        let base = data_hdf.parent().unwrap_or(Path::new("."));
        let mut sources = Vec::new();
        for name in names {
            let g = file.group(&format!("Terrain/{name}")).map_err(h5)?;
            let attrs = decode_attributes(&g.attributes().map_err(h5)?);
            let Some(file_attr) = attrs.get("File").and_then(AttrValue::as_str) else {
                continue;
            };
            let priority = attrs
                .get("Priority")
                .and_then(AttrValue::as_i64)
                .map(|p| p as i32);
            let path = ras_commander_fast_preprocess_hdf::resolve_reference(base, file_attr)
                .map_err(|e| TerrainError::Invalid(e.to_string()))?;
            sources.push(Self::open_source(
                &file,
                &name,
                path,
                priority,
                &options,
                &mut profile,
            )?);
        }
        if sources.is_empty() {
            return Err(TerrainError::Invalid(format!("{label}: no raster sources")));
        }
        if sources.iter().all(|s| s.priority.is_some()) {
            sources.sort_by_key(|s| s.priority.unwrap());
        }
        let mut terrain = Self {
            hdf_path: terrain_hdf.to_path_buf(),
            data_hdf_path: data_hdf.clone(),
            sources,
            cache: BlockCache::new(options.cache_bytes),
            options,
            open_profile: profile,
            modifications: None,
            _file: file,
        };
        if let Some(raw) = raw_mods {
            let ph = PhaseTimer::start("modifications");
            let built = if raw.needs_terrain() {
                let sampler = crate::stage1::UnmodifiedSampler::new(&terrain).map_err(|e| {
                    TerrainError::Invalid(format!(
                        "{label}: terrain sampler for modifications: {e}"
                    ))
                })?;
                raw.build_for_release(Some(&sampler), terrain.options.legacy_66)?
            } else {
                raw.build_for_release(None, terrain.options.legacy_66)?
            };
            let mut built = built;
            built.ellipse_crossings = terrain.options.ellipse_crossings;
            terrain.modifications = Some(Arc::new(built));
            terrain.open_profile.push(ph.finish(None));
        }
        Ok(terrain)
    }

    fn open_source(
        file: &Hdf5File,
        name: &str,
        path: PathBuf,
        priority: Option<i32>,
        options: &TerrainOptions,
        profile: &mut Vec<Phase>,
    ) -> Result<Source> {
        let plabel = path.display().to_string();
        let tiff = |e: String| TerrainError::Tiff(plabel.clone(), e);
        let s = path.to_str().ok_or_else(|| tiff("non-UTF-8 path".into()))?;
        let ph = PhaseTimer::start(format!("{name}/tiff_open"));
        let raster = LazyRaster::open_tiff(s)
            .map_err(|e| tiff(e.to_string()))?
            .ok_or_else(|| tiff("not a GeoTIFF".into()))?;
        profile.push(ph.finish(None));
        let gt = raster.geo_transform();
        if gt[2] != 0.0 || gt[4] != 0.0 || gt[1] <= 0.0 || gt[5] >= 0.0 {
            return Err(TerrainError::Unsupported(format!(
                "{plabel}: not a north-up raster"
            )));
        }
        let (w0, h0) = (raster.width(), raster.height());
        let left = gt[0];
        let top = gt[3];
        let right = gt[0] + gt[1] * w0 as f64;
        let bottom = gt[3] + gt[5] * h0 as f64;
        let extent = [left, right, bottom, top];
        let (bw, bh) = raster.block_size().ok_or_else(|| {
            TerrainError::Unsupported(format!("{plabel}: terrain TIFF is not tiled"))
        })?;
        if bw != bh {
            return Err(TerrainError::Unsupported(format!(
                "{plabel}: non-square tiles {bw}x{bh}"
            )));
        }
        let mut dims = vec![(w0, h0)];
        dims.extend(raster.overviews());
        let nodata = raster.nodata().unwrap_or(-9999.0) as f32;

        let hlabel = format!("Terrain/{name}");
        let h5 = |e: hdf5_reader::error::Error| TerrainError::Hdf5(hlabel.clone(), e.to_string());
        let mut levels = Vec::new();
        let mut rows = Vec::new();
        let mut cell = 0.0f64;
        for (i, &(w, h)) in dims.iter().enumerate() {
            let ph = PhaseTimer::start(format!("{name}/{i}/min_max"));
            let Ok(minmax) = file.dataset(&format!("{hlabel}/{i}/Min-Max")) else {
                break;
            };
            cell = if i == 0 {
                ((right - left) / w as f64).max((top - bottom) / h as f64)
            } else {
                cell * 2.0
            };
            let ts = bw;
            let tiles_wide = w.div_ceil(ts);
            let tiles_tall = h.div_ceil(ts);
            let span = ts as f64 * cell;
            let tile_grid = RasterGrid::new(
                tiles_tall as i32,
                tiles_wide as i32,
                left + tiles_wide as f64 * span,
                left,
                top,
                top - tiles_tall as f64 * span,
            );
            let (x, y) = (left + cell * 0.5, top - cell * 0.5);
            let render_block_tiles = RasterGrid::new(
                tiles_tall as i32,
                tiles_wide as i32,
                x + tiles_wide as f64 * span,
                x,
                y,
                y - tiles_tall as f64 * span,
            );
            let mm: Vec<f32> = minmax
                .read_array::<f32>()
                .map_err(h5)?
                .iter()
                .copied()
                .collect();
            let ntiles = tiles_wide * tiles_tall;
            if mm.len() != ntiles * 3 {
                return Err(TerrainError::Invalid(format!(
                    "{hlabel}/{i}/Min-Max: {} values for {tiles_wide}x{tiles_tall} tiles",
                    mm.len()
                )));
            }
            let tile_has_data = mm.chunks_exact(3).map(|r| r[2] != 1.0).collect();
            profile.push(ph.finish(Some(mm.len() as u64 * 4)));

            let mask_ds: Dataset = file.dataset(&format!("{hlabel}/{i}/Mask")).map_err(h5)?;
            let per_ds: Dataset = file
                .dataset(&format!("{hlabel}/{i}/Perimeter"))
                .map_err(h5)?;
            let (ms, ps) = (mask_ds.shape().to_vec(), per_ds.shape().to_vec());
            let mask_ok = ms.iter().product::<u64>() == (ntiles * ts * ts) as u64
                && ms.first() == Some(&(ntiles as u64));
            let per_ok = ps.iter().product::<u64>() == (ntiles * (2 * ts + 1)) as u64
                && ps.first() == Some(&(ntiles as u64));
            if !mask_ok || !per_ok {
                return Err(TerrainError::Invalid(format!(
                    "{hlabel}/{i}: Mask/Perimeter shapes {ms:?}/{ps:?} do not match {ntiles} tiles of {ts}"
                )));
            }
            let eager = if options.rows == RowsMode::Eager {
                let ph = PhaseTimer::start(format!("{name}/{i}/mask"));
                let mask: Vec<u8> = mask_ds
                    .read_array::<MaskByte>()
                    .map_err(h5)?
                    .iter()
                    .map(|m| m.0)
                    .collect();
                profile.push(ph.finish(Some(mask.len() as u64)));
                let ph = PhaseTimer::start(format!("{name}/{i}/perimeter"));
                let per: Vec<f32> = per_ds
                    .read_array::<f32>()
                    .map_err(h5)?
                    .iter()
                    .copied()
                    .collect();
                profile.push(ph.finish(Some(per.len() as u64 * 4)));
                Some((mask.into(), per.into()))
            } else {
                None
            };
            rows.push(LevelRows {
                mask_cols: (0..(ts * ts) as u64).collect(),
                perimeter_cols: (0..(2 * ts + 1) as u64).collect(),
                mask: mask_ds,
                perimeter: per_ds,
                eager,
                direct: OnceLock::new(),
            });
            levels.push(Level {
                cell_size: cell,
                tile_size: ts as i32,
                image_width: w,
                image_height: h,
                tile_grid,
                render_block_tiles,
                tile_has_data,
            });
        }
        if levels.is_empty() {
            return Err(TerrainError::Invalid(format!(
                "{hlabel}: no pyramid levels"
            )));
        }
        let fast = (0..levels.len()).map(|_| OnceLock::new()).collect();
        Ok(Source {
            name: name.to_string(),
            path,
            priority,
            extent,
            levels,
            nodata,
            rows,
            readers: Mutex::new(Vec::new()),
            template: Mutex::new(raster),
            decoder: options.decoder,
            tiff_io: options.tiff_io,
            fast,
            fast_disabled: Mutex::new(Vec::new()),
            counters: SourceCounters::default(),
            file: file.clone(),
            row_cache_bytes: options.hdf_chunk_cache_bytes as u64,
        })
    }

    /// The cached tile, decoding it on first use.
    pub fn tile(&self, source: usize, level: usize, tile: usize) -> Result<Arc<TileData>> {
        let key: TileKey = (source as u16, level as u8, tile as u32);
        self.cache
            .get_or_load(&key, || {
                let t = self.sources[source].load_tile(level, tile)?;
                let b = t.bytes();
                Ok::<_, TerrainError>((Arc::new(t), b))
            })
            .map_err(TerrainError::Invalid)
    }

    /// Drop the decoded tiles from the cache (see [`BlockCache::clear`]).
    pub fn clear_cache(&self) {
        self.cache.clear();
    }

    pub fn cache_stats(&self) -> CacheStats {
        self.cache.stats()
    }

    /// Decode counters of every source.
    pub fn source_stats(&self) -> Vec<SourceStats> {
        self.sources.iter().map(Source::stats).collect()
    }

    /// JSON summary of the open profile, cache and decoders (for reports).
    pub fn io_report(&self) -> serde_json::Value {
        let open_s: f64 = self.open_profile.iter().map(|p| p.seconds).sum();
        serde_json::json!({
            "options": self.options,
            "open_seconds_phases": open_s,
            "open_profile": self.open_profile,
            "cache": serde_json::from_str::<serde_json::Value>(&self.cache_stats().to_json()).unwrap_or_default(),
            "sources": self.source_stats(),
        })
    }
}

// ---------------------------------------------------------------------------------------------
// Fast tile decoding
// ---------------------------------------------------------------------------------------------

/// A memory-mapped file shared by decoders.
#[derive(Clone)]
struct MapBytes(Arc<memmap2::Mmap>);

impl AsRef<[u8]> for MapBytes {
    fn as_ref(&self) -> &[u8] {
        &self.0
    }
}

/// The byte source of a fast decoder.
enum TiffReader {
    Buffered(BufReader<std::fs::File>),
    Map(Cursor<MapBytes>),
}

impl Read for TiffReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        match self {
            Self::Buffered(r) => r.read(buf),
            Self::Map(r) => r.read(buf),
        }
    }
}

impl Seek for TiffReader {
    fn seek(&mut self, pos: SeekFrom) -> std::io::Result<u64> {
        match self {
            Self::Buffered(r) => r.seek(pos),
            Self::Map(r) => r.seek(pos),
        }
    }
}

type TiffDecoder = tiff::decoder::Decoder<TiffReader>;

/// Direct TIFF tile decoding with the `tiff` crate (one decoder per worker, pooled) for one
/// pyramid level of a source.
///
/// terrio's general window reader costs 2–200 ms per 256² tile on the fixtures, far more than
/// the sampling itself (workstreams D, E). A terrain tile is one TIFF tile, so it can be decoded
/// directly. Edge tiles are padded with the source's nodata value, and NaN becomes the nodata
/// value, exactly as [`Source::load_values_terrio`]. Overview levels use the TIFF's internal
/// reduced-resolution image of the level's size. Sparse tiles and sample formats other than
/// binary32 decline, and the caller falls back to terrio.
pub struct FastTileDecoder {
    path: PathBuf,
    /// Image index in the TIFF's IFD chain.
    ifd: usize,
    tile_size: usize,
    width: usize,
    height: usize,
    tiles_wide: usize,
    nodata: f32,
    io: TiffIo,
    map: Option<MapBytes>,
    pool: Mutex<Vec<TiffDecoder>>,
}

impl FastTileDecoder {
    fn reader(path: &Path, io: TiffIo, map: Option<&MapBytes>) -> Option<TiffReader> {
        Some(match (io, map) {
            (TiffIo::Mmap, Some(m)) => TiffReader::Map(Cursor::new(m.clone())),
            (TiffIo::Buffered(cap), _) => TiffReader::Buffered(BufReader::with_capacity(
                cap.max(8 << 10),
                std::fs::File::open(path).ok()?,
            )),
            (TiffIo::Mmap, None) => {
                TiffReader::Buffered(BufReader::new(std::fs::File::open(path).ok()?))
            }
        })
    }

    fn new_decoder(&self) -> Option<TiffDecoder> {
        let mut d =
            tiff::decoder::Decoder::new(Self::reader(&self.path, self.io, self.map.as_ref())?)
                .ok()?;
        if self.ifd > 0 {
            d.seek_to_image(self.ifd).ok()?;
        }
        Some(d)
    }

    /// The decoder for `level`, or why it cannot be used. The level's image is the first IFD
    /// that is not a transparency mask (`NewSubfileType` bit 2) and has the level's size and
    /// tile size.
    pub fn open(
        path: &Path,
        level: &Level,
        nodata: f32,
        io: TiffIo,
    ) -> std::result::Result<Self, String> {
        let map = if io == TiffIo::Mmap {
            let f = std::fs::File::open(path).map_err(|e| e.to_string())?;
            // SAFETY: read-only map of a terrain the preprocessor never writes; a concurrent
            // external writer would be a usage error, as for every other reader.
            Some(MapBytes(Arc::new(
                unsafe { memmap2::Mmap::map(&f) }.map_err(|e| e.to_string())?,
            )))
        } else {
            None
        };
        let reader = Self::reader(path, io, map.as_ref()).ok_or("cannot open the TIFF")?;
        let mut dec = tiff::decoder::Decoder::new(reader).map_err(|e| e.to_string())?;
        let ts = level.tile_size as u32;
        let mut ifd = 0usize;
        loop {
            let subfile = dec
                .get_tag_u32(tiff::tags::Tag::NewSubfileType)
                .unwrap_or(0);
            let dims = dec.dimensions().map_err(|e| e.to_string())?;
            let tiled = dec.get_chunk_type() == tiff::decoder::ChunkType::Tile
                && dec.chunk_dimensions() == (ts, ts);
            if subfile & 4 == 0 && dims == (level.image_width as u32, level.image_height as u32) {
                if !tiled {
                    return Err(format!("IFD {ifd}: not tiled {ts}x{ts}"));
                }
                break;
            }
            if !dec.more_images() {
                return Err(format!(
                    "no IFD of {}x{}",
                    level.image_width, level.image_height
                ));
            }
            dec.next_image().map_err(|e| e.to_string())?;
            ifd += 1;
        }
        let ts = ts as usize;
        Ok(Self {
            path: path.to_path_buf(),
            ifd,
            tile_size: ts,
            width: level.image_width,
            height: level.image_height,
            tiles_wide: level.image_width.div_ceil(ts),
            nodata,
            io,
            map,
            pool: Mutex::new(vec![dec]),
        })
    }

    /// The `tile_size²` values of terrain tile `tile`, or `None` to use the terrio path.
    pub fn decode(&self, tile: usize) -> Option<Box<[f32]>> {
        let ts = self.tile_size;
        let (tx, ty) = (tile % self.tiles_wide, tile / self.tiles_wide);
        let (x0, y0) = (tx * ts, ty * ts);
        if x0 >= self.width || y0 >= self.height {
            return Some(vec![self.nodata; ts * ts].into_boxed_slice());
        }
        let (w, h) = (ts.min(self.width - x0), ts.min(self.height - y0));
        let pooled = self.pool.lock().unwrap_or_else(|p| p.into_inner()).pop();
        let mut dec = match pooled {
            Some(d) => d,
            None => self.new_decoder()?,
        };
        let idx = tile as u32;
        let read = if dec.chunk_data_dimensions(idx) == (w as u32, h as u32) {
            dec.read_chunk(idx).ok()
        } else {
            None
        };
        self.pool
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .push(dec);
        let tiff::decoder::DecodingResult::F32(v) = read? else {
            return None;
        };
        if v.len() != w * h {
            return None;
        }
        let mut out = vec![self.nodata; ts * ts].into_boxed_slice();
        for r in 0..h {
            out[r * ts..r * ts + w].copy_from_slice(&v[r * w..(r + 1) * w]);
        }
        // terrio reports nodata pixels as NaN and the terrio path writes the sentinel back; a
        // stored NaN therefore also becomes the sentinel.
        for x in out.iter_mut() {
            if x.is_nan() {
                *x = self.nodata;
            }
        }
        Some(out)
    }
}
