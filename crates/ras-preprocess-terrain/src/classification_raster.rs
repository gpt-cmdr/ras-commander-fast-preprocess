//! Integer classification rasters (land cover, hydrologic soil groups,...) for Stage 2.
//!
//! The GeoTIFF is read lazily one internal block (tile or strip) at a time; decoded blocks are
//! kept as `i32` class IDs in a byte-bounded, thread-safe cache with lock-free reads. Pixels
//! that are invalid (nodata or masked) read as the layer's nodata class.
//!
//! Two decoders produce identical IDs:
//!
//! - the fast path decodes a block with the `tiff` crate directly and applies terrio's nodata
//!   rule itself. It is used only for single-band integer GeoTIFFs of at most 32 bits without
//!   a dataset mask, where that rule is simple (a sample is invalid when it equals the band
//!   nodata value converted to the sample type, and the value is in the type's range). Each
//!   raster's first fast block is checked against terrio, and any disagreement switches the
//!   raster to terrio for good. terrio's the native routine window read costs several milliseconds
//!   per call in fixed overhead, while one 256 x 256 Deflate tile decodes in about 0.2 ms.
//! - the terrio path (the native routine::read_window_f64`) handles everything else: masks, float
//!   samples, sparse blocks, multi-band files.
//!
//! Decoders come from pools rather than one locked reader: terrio may decode on the Rayon
//! pool, and a worker that steals another cell while waiting inside a decode must not block on
//! a lock its own stack already holds. No lock is held while a block decodes.

use std::fs::File;
use std::io::BufReader;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU8, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

use ras_commander_fast_preprocess_core::landcover::SourceGrid;
use terrio::{FloatReadOptions, LazyRaster, Window};

use crate::{Error, Result};

type TiffDecoder = tiff::decoder::Decoder<BufReader<File>>;

/// Fast-path state: not yet verified, verified, or disabled (terrio only).
const FAST_UNVERIFIED: u8 = 0;
const FAST_VERIFIED: u8 = 1;
const FAST_OFF: u8 = 2;

/// A lazily decoded classification GeoTIFF.
pub struct ClassRaster {
    path: PathBuf,
    readers: Mutex<Vec<LazyRaster>>,
    tiff_readers: Mutex<Vec<TiffDecoder>>,
    grid: SourceGrid,
    block: (usize, usize),
    blocks_x: usize,
    width: usize,
    height: usize,
    nodata_id: i32,
    /// The band 1 nodata value as terrio reads it (TIFF tag or PAM metadata).
    nodata: Option<f64>,
    fast: AtomicU8,
    /// Per block, whether the file stores bytes for it (a sparse block reads through terrio).
    stored: Vec<bool>,
    budget_bytes: usize,
    cached_bytes: AtomicUsize,
    over_budget: AtomicBool,
    cache: Vec<OnceLock<Arc<Vec<i32>>>>,
}

/// Samples converted to class IDs by terrio's rule for integer bands (`read_window_f64`, then
/// `round() as i32`): invalid where the sample equals the in-range nodata value.
fn to_ids<S: Copy + PartialEq + Into<f64>>(
    v: &[S],
    nodata: Option<S>,
    nd_id: i32,
    out: &mut Vec<i32>,
) {
    out.clear();
    out.reserve(v.len());
    match nodata {
        Some(nd) => out.extend(v.iter().map(|x| {
            if *x == nd {
                nd_id
            } else {
                (*x).into().round() as i32
            }
        })),
        None => out.extend(v.iter().map(|x| (*x).into().round() as i32)),
    }
}

/// `nd as S` when `nd` is within the range of `S` (GDAL's the native routine), else no nodata.
macro_rules! in_range {
    ($nd:expr, $t:ty) => {
        $nd.filter(|n| *n >= <$t>::MIN as f64 && *n <= <$t>::MAX as f64)
            .map(|n| n as $t)
    };
}

impl ClassRaster {
    /// Open a north-up GeoTIFF. `nodata_id` is returned for invalid pixels.
    pub fn open(path: impl AsRef<Path>, nodata_id: i32) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let s = path.to_str().ok_or_else(|| Error::Path(path.clone()))?;
        let raster = LazyRaster::open_tiff(s)
            .map_err(|source| Error::Terrio {
                path: path.clone(),
                source,
            })?
            .ok_or_else(|| Error::NotGeoTiff(path.clone()))?;
        let gt = raster.geo_transform();
        let (width, height) = (raster.width(), raster.height());
        // Native: the cell size is the larger of extent width / columns and height / rows.
        let ext_w = (gt[0] + width as f64 * gt[1]) - gt[0];
        let ext_h = gt[3] - (gt[3] + height as f64 * gt[5]);
        let cell_size = (ext_w / width as f64).max(ext_h / height as f64);
        let block = raster.block_size().unwrap_or((256, 256));
        let block = (block.0.max(1), block.1.max(1));
        let blocks_x = width.div_ceil(block.0);
        let blocks = blocks_x * height.div_ceil(block.1);
        let nodata = raster.band_nodata(1);
        // The fast path: one integer band, no mask, and the tiff crate's chunk grid equal to
        // terrio's block grid.
        let mut fast = FAST_OFF;
        let mut tiff_readers = Vec::new();
        let mut stored = Vec::new();
        if raster.band_count() == 1
            && !raster.is_complex()
            && !raster.has_mask()
            && matches!(raster.sample_bits(), Some(8 | 16 | 32))
            && let Ok(mut dec) = open_tiff_decoder(&path)
            && dec.chunk_dimensions() == (block.0 as u32, block.1 as u32)
            && dec.dimensions().ok() == Some((width as u32, height as u32))
            && matches!(dec.colortype(), Ok(tiff::ColorType::Gray(8 | 16 | 32)))
            && let Some(counts) = chunk_byte_counts(&mut dec)
            && counts.len() == blocks
        {
            fast = FAST_UNVERIFIED;
            stored = counts.iter().map(|c| *c > 0).collect();
            tiff_readers.push(dec);
        }
        Ok(Self {
            grid: SourceGrid {
                min_x: gt[0],
                max_y: gt[3],
                cell_size,
                cols: width as i64,
                rows: height as i64,
            },
            readers: Mutex::new(vec![raster]),
            tiff_readers: Mutex::new(tiff_readers),
            path,
            block,
            blocks_x,
            width,
            height,
            nodata_id,
            nodata,
            fast: AtomicU8::new(fast),
            stored,
            budget_bytes: 1 << 30,
            cached_bytes: AtomicUsize::new(0),
            over_budget: AtomicBool::new(false),
            cache: (0..blocks).map(|_| OnceLock::new()).collect(),
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn grid(&self) -> SourceGrid {
        self.grid
    }

    pub fn nodata_id(&self) -> i32 {
        self.nodata_id
    }

    pub fn width(&self) -> usize {
        self.width
    }

    pub fn height(&self) -> usize {
        self.height
    }

    /// The internal block size `(columns, rows)`.
    pub fn block_size(&self) -> (usize, usize) {
        self.block
    }

    /// Whether blocks are decoded by the `tiff` crate directly (diagnostics).
    pub fn uses_fast_decoder(&self) -> bool {
        self.fast.load(Ordering::Relaxed) != FAST_OFF
    }

    /// The pixel extent of the raster (`[min_x, max_x, min_y, max_y]`).
    pub fn extent(&self) -> [f64; 4] {
        [
            self.grid.min_x,
            self.grid.max_x(),
            self.grid.min_y(),
            self.grid.max_y,
        ]
    }

    /// The `(width, height)` of the extent in map units, as the native tile raster uses it.
    pub fn extent_size(&self) -> (f64, f64) {
        (
            self.grid.max_x() - self.grid.min_x,
            self.grid.max_y - self.grid.min_y(),
        )
    }

    fn open_reader(&self) -> Result<LazyRaster> {
        let s = self
            .path
            .to_str()
            .ok_or_else(|| Error::Path(self.path.clone()))?;
        LazyRaster::open_tiff(s)
            .map_err(|source| Error::Terrio {
                path: self.path.clone(),
                source,
            })?
            .ok_or_else(|| Error::NotGeoTiff(self.path.clone()))
    }

    /// The `(x, y, w, h)` pixel window of block `(bx, by)`.
    fn block_window(&self, bx: usize, by: usize) -> (usize, usize, usize, usize) {
        let (bw, bh) = self.block;
        let (x, y) = (bx * bw, by * bh);
        (x, y, bw.min(self.width - x), bh.min(self.height - y))
    }

    /// Decode a block through terrio.
    fn decode_terrio(&self, bx: usize, by: usize) -> Result<Vec<i32>> {
        let (x, y, w, h) = self.block_window(bx, by);
        let pooled = self.readers.lock().unwrap().pop();
        let mut r = match pooled {
            Some(r) => r,
            None => self.open_reader()?,
        };
        let read = r.read_window_f64(
            Window::new(x, y, w, h),
            &FloatReadOptions {
                bands: vec![1],
                ..Default::default()
            },
        );
        self.readers.lock().unwrap().push(r);
        let values = read.map_err(|source| Error::Terrio {
            path: self.path.clone(),
            source,
        })?;
        let nd = self.nodata_id;
        Ok(values
            .iter()
            .map(|v| if v.is_nan() { nd } else { v.round() as i32 })
            .collect())
    }

    /// Decode a block with the `tiff` crate; `None` when the fast path does not apply to it.
    fn decode_fast(&self, bx: usize, by: usize) -> Option<Vec<i32>> {
        let (_, _, w, h) = self.block_window(bx, by);
        let idx = (by * self.blocks_x + bx) as u32;
        // A sparse block (no stored bytes) reads as terrio fills it: left to terrio.
        if !self.stored.get(idx as usize).copied().unwrap_or(false) {
            return None;
        }
        let pooled = self.tiff_readers.lock().unwrap().pop();
        let mut dec = match pooled {
            Some(d) => d,
            None => open_tiff_decoder(&self.path).ok()?,
        };
        let read = if dec.chunk_data_dimensions(idx) != (w as u32, h as u32) {
            None
        } else {
            dec.read_chunk(idx).ok()
        };
        self.tiff_readers.lock().unwrap().push(dec);
        use tiff::decoder::DecodingResult as D;
        let (nd, n) = (self.nodata, w * h);
        let mut out = Vec::new();
        match read? {
            D::U8(v) if v.len() == n => to_ids(&v, in_range!(nd, u8), self.nodata_id, &mut out),
            D::I8(v) if v.len() == n => to_ids(&v, in_range!(nd, i8), self.nodata_id, &mut out),
            D::U16(v) if v.len() == n => to_ids(&v, in_range!(nd, u16), self.nodata_id, &mut out),
            D::I16(v) if v.len() == n => to_ids(&v, in_range!(nd, i16), self.nodata_id, &mut out),
            D::U32(v) if v.len() == n => to_ids(&v, in_range!(nd, u32), self.nodata_id, &mut out),
            D::I32(v) if v.len() == n => to_ids(&v, in_range!(nd, i32), self.nodata_id, &mut out),
            // Float samples (or an unexpected layout): terrio for every block.
            _ => {
                self.fast.store(FAST_OFF, Ordering::Release);
                return None;
            }
        }
        Some(out)
    }

    fn decode(&self, bx: usize, by: usize) -> Result<Vec<i32>> {
        match self.fast.load(Ordering::Acquire) {
            FAST_VERIFIED => {
                if let Some(ids) = self.decode_fast(bx, by) {
                    return Ok(ids);
                }
            }
            FAST_UNVERIFIED => {
                if let Some(ids) = self.decode_fast(bx, by) {
                    let reference = self.decode_terrio(bx, by)?;
                    let state = if reference == ids {
                        FAST_VERIFIED
                    } else {
                        FAST_OFF
                    };
                    let _ = self.fast.compare_exchange(
                        FAST_UNVERIFIED,
                        state,
                        Ordering::AcqRel,
                        Ordering::Acquire,
                    );
                    return Ok(reference);
                }
            }
            _ => {}
        }
        self.decode_terrio(bx, by)
    }

    fn block_ids(&self, bx: usize, by: usize) -> Result<Arc<Vec<i32>>> {
        let slot = &self.cache[by * self.blocks_x + bx];
        if let Some(b) = slot.get() {
            return Ok(b.clone());
        }
        // Decoded outside any lock: two threads may decode the same block; both get the same IDs.
        let ids = Arc::new(self.decode(bx, by)?);
        let bytes = ids.len() * 4;
        if self.over_budget.load(Ordering::Relaxed) {
            return Ok(ids);
        }
        if self.cached_bytes.fetch_add(bytes, Ordering::Relaxed) + bytes > self.budget_bytes {
            self.over_budget.store(true, Ordering::Relaxed);
            return Ok(ids);
        }
        Ok(slot.get_or_init(|| ids).clone())
    }

    /// The block `(bx, by)` holding pixel `(row, col)` (inside the raster).
    #[inline]
    pub fn block_of(&self, row: usize, col: usize) -> (usize, usize) {
        (col / self.block.0, row / self.block.1)
    }

    /// Decode the given blocks in parallel (each once), so later reads hit the cache. Blocks
    /// outside the raster are ignored. A no-op once the cache budget is exhausted.
    pub fn prefetch(&self, blocks: &[(usize, usize)]) -> Result<()> {
        let by_max = self.height.div_ceil(self.block.1);
        let mut todo: Vec<(usize, usize)> = blocks
            .iter()
            .copied()
            .filter(|&(bx, by)| {
                bx < self.blocks_x
                    && by < by_max
                    && self.cache[by * self.blocks_x + bx].get().is_none()
            })
            .collect();
        todo.sort_unstable();
        todo.dedup();
        if todo.is_empty() || self.over_budget.load(Ordering::Relaxed) {
            return Ok(());
        }
        // The first block alone: it settles the fast-path check before the others decode.
        self.block_ids(todo[0].0, todo[0].1)?;
        on_threads(&todo[1..], |&(bx, by)| self.block_ids(bx, by).map(|_| ()))
    }

    /// The blocks holding the point-sampled pixels of `points` (see [`ClassRaster::id_at`]).
    pub fn blocks_at(&self, points: &[[f64; 2]]) -> Vec<(usize, usize)> {
        let mut seen = vec![false; self.cache.len()];
        let mut out = Vec::new();
        for p in points {
            if let Some((r, c)) = self.grid.point_pixel(p[0], p[1]) {
                let (bx, by) = self.block_of(r as usize, c as usize);
                let k = by * self.blocks_x + bx;
                if !seen[k] {
                    seen[k] = true;
                    out.push((bx, by));
                }
            }
        }
        out
    }

    /// The class ID of pixel `(row, col)`; the nodata class outside the raster.
    pub fn id(&self, row: i64, col: i64) -> Result<i32> {
        if row < 0 || col < 0 || row as usize >= self.height || col as usize >= self.width {
            return Ok(self.nodata_id);
        }
        let (r, c) = (row as usize, col as usize);
        let (bw, bh) = self.block;
        let b = self.block_ids(c / bw, r / bh)?;
        let w = bw.min(self.width - (c / bw) * bw);
        Ok(b[(r % bh) * w + (c % bw)])
    }

    /// The class ID at a point (point-sampling rule), the nodata class outside the raster.
    pub fn id_at(&self, x: f64, y: f64) -> Result<i32> {
        match self.grid.point_pixel(x, y) {
            Some((r, c)) => self.id(r, c),
            None => Ok(self.nodata_id),
        }
    }

    /// A window of IDs (pixels outside the raster are the nodata class), row-major.
    pub fn window(
        &self,
        row0: i64,
        col0: i64,
        rows: usize,
        cols: usize,
        out: &mut Vec<i32>,
    ) -> Result<()> {
        out.clear();
        out.resize(rows * cols, self.nodata_id);
        let (bw, bh) = self.block;
        let r_lo = row0.max(0);
        let r_hi = (row0 + rows as i64).min(self.height as i64);
        let c_lo = col0.max(0);
        let c_hi = (col0 + cols as i64).min(self.width as i64);
        if r_lo >= r_hi || c_lo >= c_hi {
            return Ok(());
        }
        let (r_lo, r_hi, c_lo, c_hi) = (r_lo as usize, r_hi as usize, c_lo as usize, c_hi as usize);
        for by in r_lo / bh..=(r_hi - 1) / bh {
            for bx in c_lo / bw..=(c_hi - 1) / bw {
                let b = self.block_ids(bx, by)?;
                let w = bw.min(self.width - bx * bw);
                let (ys, ye) = ((by * bh).max(r_lo), ((by + 1) * bh).min(r_hi));
                let (xs, xe) = ((bx * bw).max(c_lo), ((bx + 1) * bw).min(c_hi));
                for r in ys..ye {
                    let src =
                        &b[(r - by * bh) * w + (xs - bx * bw)..(r - by * bh) * w + (xe - bx * bw)];
                    let dst0 = (r as i64 - row0) as usize * cols + (xs as i64 - col0) as usize;
                    out[dst0..dst0 + (xe - xs)].copy_from_slice(src);
                }
            }
        }
        Ok(())
    }

    /// Decode every block with both decoders and report the first block that differs
    /// (diagnostics and tests; `None` when the fast path does not apply or all blocks agree).
    pub fn cross_check_all_blocks(&self) -> Result<Option<(usize, usize)>> {
        if self.fast.load(Ordering::Relaxed) == FAST_OFF {
            return Ok(None);
        }
        let by_max = self.height.div_ceil(self.block.1);
        let blocks: Vec<(usize, usize)> = (0..by_max)
            .flat_map(|by| (0..self.blocks_x).map(move |bx| (bx, by)))
            .collect();
        let bad = Mutex::new(None::<(usize, usize)>);
        on_threads(&blocks, |&(bx, by)| {
            if let Some(fast) = self.decode_fast(bx, by)
                && fast != self.decode_terrio(bx, by)?
            {
                let mut b = bad.lock().unwrap();
                *b = Some(b.map_or((bx, by), |o| o.min((bx, by))));
            }
            Ok(())
        })?;
        Ok(bad.into_inner().unwrap())
    }
}

/// Run `f` on every item on plain scoped threads, as many as the current Rayon pool has.
///
/// Not on the Rayon pool itself: terrio decodes on that pool, and a worker waiting inside one
/// decode would steal further items, nesting decodes until the stack overflows. Plain threads
/// only block while terrio works.
fn on_threads<T: Sync>(items: &[T], f: impl Fn(&T) -> Result<()> + Sync) -> Result<()> {
    let threads = rayon::current_num_threads().clamp(1, items.len().max(1));
    if threads == 1 {
        return items.iter().try_for_each(f);
    }
    let next = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let first_error = Mutex::new(None);
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                while !failed.load(Ordering::Relaxed) {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(item) = items.get(i) else { break };
                    if let Err(e) = f(item) {
                        failed.store(true, Ordering::Relaxed);
                        first_error.lock().unwrap().get_or_insert(e);
                    }
                }
            });
        }
    });
    match first_error.into_inner().unwrap() {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

/// The stored byte count of every chunk (tile or strip) of the first image.
fn chunk_byte_counts(dec: &mut TiffDecoder) -> Option<Vec<u64>> {
    use tiff::tags::Tag;
    let tag = match dec.get_chunk_type() {
        tiff::decoder::ChunkType::Tile => Tag::TileByteCounts,
        tiff::decoder::ChunkType::Strip => Tag::StripByteCounts,
    };
    dec.get_tag_u64_vec(tag).ok()
}

fn open_tiff_decoder(path: &Path) -> std::result::Result<TiffDecoder, tiff::TiffError> {
    let f = File::open(path).map_err(tiff::TiffError::IoError)?;
    tiff::decoder::Decoder::new(BufReader::new(f))
}
