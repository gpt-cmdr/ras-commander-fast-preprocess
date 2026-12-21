//! Integer classification rasters (land cover, hydrologic soil groups,...) for Stage 2.
//!
//! The GeoTIFF is read lazily one internal block (tile or strip) at a time; decoded blocks are
//! kept as i32 class IDs in a byte-bounded, thread-safe cache with lock-free reads.
//! In-image samples keep their stored class IDs, including samples equal to a NoData tag.
//!
//! The fast path handles single-band integer GeoTIFFs up to 32 bits without a dataset mask.
//! Each raster's first fast block is checked against terrio and any disagreement switches the
//! raster to terrio for good. The terrio path also handles sparse blocks and multi-band files.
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
use rayon::prelude::*;
use terrio::raster::RasterData;
use terrio::{DataType, LazyRaster, Window, WindowOptions};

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
    fast: AtomicU8,
    /// Per block, whether the file stores bytes for it (a sparse block reads through terrio).
    stored: Vec<bool>,
    budget_bytes: usize,
    cached_bytes: AtomicUsize,
    over_budget: AtomicBool,
    cache: Vec<OnceLock<Arc<Vec<i32>>>>,
}

impl ClassRaster {
    /// Open a north-up GeoTIFF. `nodata_id` is returned for out-of-image point samples.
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
        // Native base-level cell size comes from the GeoTIFF X pixel scale.
        let cell_size = gt[1].abs();
        let block = raster.block_size().unwrap_or((256, 256));
        let block = (block.0.max(1), block.1.max(1));
        let decoder = open_tiff_decoder(&path).ok();
        let tiled = block.0 != width
            || decoder
                .as_ref()
                .is_some_and(|dec| matches!(dec.get_chunk_type(), tiff::decoder::ChunkType::Tile));
        if tiled && block.0 != block.1 {
            return Err(Error::ClassificationRaster {
                path,
                reason: "classification TIFF tiles must be square",
            });
        }
        match (raster.sample_bits(), raster.data_type()) {
            (Some(8), DataType::U8 | DataType::I8)
            | (Some(16), DataType::U16 | DataType::I16)
            | (Some(32), DataType::U32 | DataType::I32)
                if !raster.is_complex() => {}
            _ => {
                return Err(Error::ClassificationRaster {
                    path,
                    reason: "classification TIFF samples must be 8-, 16-, or 32-bit integers",
                });
            }
        };
        let blocks_x = width.div_ceil(block.0);
        let blocks = blocks_x * height.div_ceil(block.1);
        // The fast path: one integer band, no mask, and the tiff crate's chunk grid equal to
        // terrio's block grid.
        let mut fast = FAST_OFF;
        let mut tiff_readers = Vec::new();
        let mut stored = Vec::new();
        if raster.band_count() == 1
            && !raster.has_mask()
            && let Some(mut dec) = decoder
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
        let read = r.read_window(
            Window::new(x, y, w, h),
            &WindowOptions {
                bands: vec![1],
                overview: None,
            },
        );
        self.readers.lock().unwrap().push(r);
        let values = read.map_err(|source| Error::Terrio {
            path: self.path.clone(),
            source,
        })?;
        Ok(match values.raster.data {
            RasterData::U8(v) => v.into_iter().map(i32::from).collect(),
            RasterData::I8(v) => v.into_iter().map(|x| i32::from(x as u8)).collect(),
            RasterData::U16(v) => v.into_iter().map(|x| i32::from(x as i16)).collect(),
            RasterData::I16(v) => v.into_iter().map(i32::from).collect(),
            RasterData::U32(v) => v.into_iter().map(|x| x as i32).collect(),
            RasterData::I32(v) => v,
            _ => {
                return Err(Error::ClassificationRaster {
                    path: self.path.clone(),
                    reason: "classification TIFF block did not decode as integers",
                });
            }
        })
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
        let n = w * h;
        Some(match read? {
            D::U8(v) if v.len() == n => v.into_iter().map(i32::from).collect(),
            D::I8(v) if v.len() == n => v.into_iter().map(|x| i32::from(x as u8)).collect(),
            D::U16(v) if v.len() == n => v.into_iter().map(|x| i32::from(x as i16)).collect(),
            D::I16(v) if v.len() == n => v.into_iter().map(i32::from).collect(),
            D::U32(v) if v.len() == n => v.into_iter().map(|x| x as i32).collect(),
            D::I32(v) if v.len() == n => v,
            _ => {
                self.fast.store(FAST_OFF, Ordering::Release);
                return None;
            }
        })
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

    /// Tile-local pixel lookup for `(x, y)` on this raster's block grid.
    #[inline]
    fn point_pixel(&self, x: f64, y: f64) -> Option<(i64, i64)> {
        self.grid
            .point_pixel_tiled(x, y, self.block.0, self.block.1)
    }

    /// The blocks holding the point-sampled pixels of `points` (see [`ClassRaster::ids_at_batch`]).
    pub fn blocks_at(&self, points: &[[f64; 2]]) -> Vec<(usize, usize)> {
        let Some(batch) = self
            .grid
            .batch_tile_grid(points, self.block.0, self.block.1)
        else {
            return Vec::new();
        };
        let mut seen = vec![false; self.cache.len()];
        let mut out = Vec::new();
        for p in points {
            if let Some((r, c)) = batch.point_pixel(p[0], p[1]) {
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

    /// Class IDs for a point batch using the batch tile grid over intersecting tiles.
    pub fn ids_at_batch(&self, points: &[[f64; 2]]) -> Result<Vec<i32>> {
        if points.is_empty() {
            return Ok(Vec::new());
        }
        let Some(batch) = self
            .grid
            .batch_tile_grid(points, self.block.0, self.block.1)
        else {
            return Ok(vec![self.nodata_id; points.len()]);
        };
        points
            .par_iter()
            .with_min_len(1024)
            .map(|p| match batch.point_pixel(p[0], p[1]) {
                Some((r, c)) => self.id(r, c),
                None => Ok(self.nodata_id),
            })
            .collect()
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
        match self.point_pixel(x, y) {
            Some((r, c)) => self.id(r, c),
            None => Ok(self.nodata_id),
        }
    }

    /// A row-major window of IDs with zero padding outside the image.
    pub fn window(
        &self,
        row0: i64,
        col0: i64,
        rows: usize,
        cols: usize,
        out: &mut Vec<i32>,
    ) -> Result<()> {
        out.clear();
        out.resize(rows * cols, 0);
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

#[cfg(test)]
pub(crate) mod sample_tests {
    use super::*;
    use std::io::Write;

    pub(crate) struct TestTiff(pub(crate) PathBuf);

    impl Drop for TestTiff {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    pub(crate) fn fixture(
        size: (u32, u32),
        tile: (u32, u32),
        bits: u16,
        format: u16,
        nodata: Option<&str>,
        sample: impl Fn(u32, u32) -> u64,
    ) -> TestTiff {
        static SERIAL: AtomicUsize = AtomicUsize::new(0);
        let path = std::env::temp_dir().join(format!(
            "classification-{}-{}.tif",
            std::process::id(),
            SERIAL.fetch_add(1, Ordering::Relaxed),
        ));
        let mut tiff = b"II*\0\0\0\0\0".to_vec();
        let count = size.0.div_ceil(tile.0) * size.1.div_ceil(tile.1);
        let tile_bytes = (tile.0 * u32::from(bits)).div_ceil(8) * tile.1;
        let mut offsets = Vec::new();
        for tile_index in 0..count {
            offsets.extend((tiff.len() as u32).to_le_bytes());
            if bits < 8 {
                tiff.resize(tiff.len() + tile_bytes as usize, 0);
            } else {
                for pixel in 0..tile.0 * tile.1 {
                    tiff.extend(&sample(tile_index, pixel).to_le_bytes()[..usize::from(bits / 8)]);
                }
            }
        }
        let long = |tag, value: u32| (tag, 4_u16, 1_u32, value.to_le_bytes().to_vec());
        let short = |tag, value: u16| (tag, 3_u16, 1_u32, value.to_le_bytes().to_vec());
        let doubles = |tag, values: &[f64]| {
            (
                tag,
                12_u16,
                values.len() as u32,
                values.iter().flat_map(|x| x.to_le_bytes()).collect(),
            )
        };
        let key_dir: [u16; 16] = [1, 1, 0, 3, 1024, 0, 1, 1, 1025, 0, 1, 1, 3072, 0, 1, 2277];
        let mut fields: Vec<(u16, u16, u32, Vec<u8>)> = vec![
            long(256, size.0),
            long(257, size.1),
            short(258, bits),
            short(259, 1),
            short(262, 1),
            short(277, 1),
            short(284, 1),
            long(322, tile.0),
            long(323, tile.1),
            (324, 4, count, offsets),
            (
                325,
                4,
                count,
                (0..count).flat_map(|_| tile_bytes.to_le_bytes()).collect(),
            ),
            short(339, format),
            doubles(33550, &[1., 1., 0.]),
            doubles(33922, &[0., 0., 0., 0., f64::from(size.1), 0.]),
            (
                34735,
                3,
                key_dir.len() as u32,
                key_dir.into_iter().flat_map(u16::to_le_bytes).collect(),
            ),
        ];
        if let Some(nodata) = nodata {
            let mut text = nodata.as_bytes().to_vec();
            text.push(0);
            fields.push((42113, 2, text.len() as u32, text));
        }
        let mut ifd = (fields.len() as u16).to_le_bytes().to_vec();
        for (tag, ty, count, mut value) in fields {
            ifd.extend(tag.to_le_bytes());
            ifd.extend(ty.to_le_bytes());
            ifd.extend(count.to_le_bytes());
            if value.len() > 4 {
                ifd.extend((tiff.len() as u32).to_le_bytes());
                tiff.append(&mut value);
            } else {
                value.resize(4, 0);
                ifd.extend(value);
            }
        }
        ifd.extend(0_u32.to_le_bytes());
        let offset = tiff.len() as u32;
        tiff[4..8].copy_from_slice(&offset.to_le_bytes());
        tiff.extend(ifd);
        File::create(&path).unwrap().write_all(&tiff).unwrap();
        TestTiff(path)
    }

    fn sample_pair(bits: u16, formats: &[u16], values: [u64; 3], ids: [i32; 3]) {
        for &format in formats {
            let tiff = fixture((32, 32), (16, 16), bits, format, None, |_, p| {
                values[p as usize % 3]
            });
            let raster = ClassRaster::open(&tiff.0, 0).unwrap();
            assert_eq!(&raster.decode_terrio(0, 0).unwrap()[..3], &ids);
            assert_eq!(&raster.decode_fast(0, 0).unwrap()[..3], &ids);
            for (col, id) in ids.into_iter().enumerate() {
                assert_eq!(raster.id(0, col as i64).unwrap(), id);
            }
        }
    }

    #[test]
    fn rejects_rectangular_tiles_at_open() {
        let rectangular = fixture((32, 32), (16, 32), 8, 1, None, |_, _| 7);
        assert!(matches!(
            ClassRaster::open(&rectangular.0, 0),
            Err(Error::ClassificationRaster {
                reason: "classification TIFF tiles must be square",
                ..
            })
        ));
        let square = fixture((32, 32), (16, 16), 8, 1, None, |_, _| 7);
        assert_eq!(
            ClassRaster::open(&square.0, 0).unwrap().id(0, 0).unwrap(),
            7
        );
    }

    #[test]
    fn signed_and_unsigned_byte_samples_widen_as_unsigned() {
        sample_pair(8, &[2, 1], [127, 128, 255], [127, 128, 255]);
    }

    #[test]
    fn unsigned_and_signed_short_samples_widen_as_signed() {
        sample_pair(16, &[1, 2], [32767, 32768, 65535], [32767, -32768, -1]);
    }

    #[test]
    fn unsigned_and_signed_long_samples_preserve_the_signed_bit_pattern() {
        sample_pair(
            32,
            &[1, 2],
            [2147483647, 2147483648, 4294967295],
            [i32::MAX, i32::MIN, -1],
        );
    }

    #[test]
    fn rejects_float_sample_formats_before_reading_pixels() {
        for (bits, one) in [(32, u64::from(1_f32.to_bits())), (64, 1_f64.to_bits())] {
            let raster = fixture((32, 32), (16, 16), bits, 3, None, |_, _| one);
            assert!(matches!(
                ClassRaster::open(&raster.0, 0),
                Err(Error::ClassificationRaster { .. })
            ));
        }
        let mask = fixture((32, 32), (16, 16), 32, 1, None, |_, _| 1);
        assert_eq!(ClassRaster::open(&mask.0, 0).unwrap().id(0, 0).unwrap(), 1);
    }

    #[test]
    fn unsupported_integer_widths_fail_at_open() {
        for bits in [1, 4, 64] {
            let tiff = fixture((32, 32), (16, 16), bits, 1, None, |_, _| 0);
            assert!(ClassRaster::open(&tiff.0, 0).is_err());
        }
    }

    #[test]
    fn tiff_nodata_tag_preserves_in_image_class_and_zero_pads_edge() {
        use ras_commander_fast_preprocess_core::landcover::Classification;

        let tiff = fixture((17, 17), (16, 16), 8, 1, Some("255"), |_, _| 255);
        let reader = LazyRaster::open_tiff(tiff.0.to_str().unwrap())
            .unwrap()
            .unwrap();
        assert_eq!(reader.band_nodata(1), Some(255.0));

        let raster = ClassRaster::open(&tiff.0, 0).unwrap();
        assert_eq!(raster.decode_terrio(1, 1).unwrap(), [255]);
        assert_eq!(raster.decode_fast(1, 1).unwrap(), [255]);
        let classification = Classification::new([(255, "Class".into())]);
        assert_eq!(
            classification.name_of_id(raster.id(16, 16).unwrap()),
            Some("Class")
        );
        assert!(raster.uses_fast_decoder());
        let mut ids = Vec::new();
        raster.window(16, 16, 1, 2, &mut ids).unwrap();
        assert_eq!(ids, [255, 0]);
    }

    #[test]
    fn point_batches_keep_input_order_after_prefetch_and_fill_skipped_tiles() {
        let tiff = fixture((64, 64), (16, 16), 8, 1, None, |t, _| {
            if t == 2 { 0 } else { u64::from(t + 1) }
        });
        let raster = ClassRaster::open(&tiff.0, 0).unwrap();
        let points = [
            [24., 56.],
            [8., 56.],
            [8., 56.],
            [65., 56.],
            [40., 56.],
            [62., 56.],
        ];
        let expected = [2, 1, 1, 0, 0, 4];
        assert_eq!(raster.ids_at_batch(&points).unwrap(), expected);
        let warmed = ClassRaster::open(&tiff.0, 0).unwrap();
        warmed.prefetch(&warmed.blocks_at(&points)).unwrap();
        assert_eq!(warmed.ids_at_batch(&points).unwrap(), expected);
        for (batch, expected) in [
            ([[-1., 56.], [8., 56.], [16., 56.]], [0, 1, 0]),
            ([[16., 56.], [8., 56.], [-1., 56.]], [0, 1, 0]),
        ] {
            assert_eq!(warmed.ids_at_batch(&batch).unwrap(), expected);
        }
    }
}
