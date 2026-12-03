//! Single-row reads of large row-chunked HDF5 datasets (`Terrain.hdf` `Mask` / `Perimeter`).
//!
//! RAS Mapper stores one row per terrain tile, chunked by rows (`(1, 65536)` or
//! `(64, 65536)` for `Mask`, `(1, 513)` for `Perimeter`) with deflate. hdf5-reader's general
//! slice reads are slow for this access pattern: a bounded `read_slice` walks every leaf of the
//! chunk B-tree on each call (19 ms per row on a 61,320-chunk terrain, 40 ms on 174,888), and
//! `read_rows_columns_chunked` is ~1.5 ms per row from per-element bookkeeping over 65,536
//! columns. [`ChunkRows`] walks the chunk B-tree once, then serves a row with one positional
//! read and one zlib inflate of its chunk (multi-row chunks are kept in a small byte-bounded
//! cache), about 0.05-0.2 ms per row.
//!
//! Only version 1 B-tree chunk indexes with a deflate-only (or empty) filter pipeline and
//! full-width chunks are handled; [`ChunkRows::new`] reports anything else and the caller falls
//! back to hdf5-reader.

use std::io::Read;
use std::sync::Arc;

use hdf5_reader::btree_v1::{BTreeV1Key, collect_btree_v1_leaves_storage};
use hdf5_reader::messages::HdfMessage;
use hdf5_reader::messages::layout::DataLayout;
use hdf5_reader::{Dataset, Hdf5File};
use ras_commander_fast_preprocess_terrain::cache::BlockCache;

struct Entry {
    address: u64,
    size: u64,
    filter_mask: u32,
}

/// Row reader over one dataset.
pub struct ChunkRows {
    file: Hdf5File,
    /// By row chunk index.
    entries: Vec<Option<Entry>>,
    chunk_rows: u64,
    rows: u64,
    row_bytes: usize,
    deflate: bool,
    /// Inflated multi-row chunks.
    cache: BlockCache<u64, Vec<u8>>,
}

impl ChunkRows {
    /// Index `ds` (a 2-D, row-chunked, full-width dataset of `elem_size`-byte elements).
    pub fn new(
        file: &Hdf5File,
        ds: &Dataset,
        elem_size: usize,
        cache_bytes: u64,
    ) -> Result<Self, String> {
        let shape = ds.shape();
        if shape.len() != 2 {
            return Err("not 2-D".into());
        }
        let header = file
            .get_or_parse_header(ds.address())
            .map_err(|e| e.to_string())?;
        let mut layout = None;
        let mut deflate = false;
        for m in &header.messages {
            match m {
                HdfMessage::DataLayout(l) => layout = Some(l.layout.clone()),
                HdfMessage::FilterPipeline(p) => {
                    let ids: Vec<u16> = p.filters.iter().map(|f| f.id).collect();
                    match ids.as_slice() {
                        [] => {}
                        [1] => deflate = true,
                        other => return Err(format!("filter pipeline {other:?}")),
                    }
                }
                _ => {}
            }
        }
        let Some(DataLayout::Chunked {
            address,
            dims,
            chunk_indexing,
            ..
        }) = layout
        else {
            return Err("not chunked".into());
        };
        if chunk_indexing.is_some() {
            return Err(format!("chunk index {chunk_indexing:?} (only v1 B-trees)"));
        }
        if dims.len() < 2 || u64::from(dims[1]) != shape[1] {
            return Err(format!(
                "chunks {dims:?} are not full-width for shape {shape:?}"
            ));
        }
        let sb = file.superblock();
        let leaves = collect_btree_v1_leaves_storage(
            file.storage(),
            address,
            sb.offset_size,
            sb.length_size,
            Some(2),
            &dims[..2],
            None,
        )
        .map_err(|e| e.to_string())?;
        let chunk_rows = u64::from(dims[0]).max(1);
        let n_chunks = shape[0].div_ceil(chunk_rows) as usize;
        let mut entries: Vec<Option<Entry>> = (0..n_chunks).map(|_| None).collect();
        for (key, addr) in leaves {
            let BTreeV1Key::RawData {
                chunk_size,
                filter_mask,
                offsets,
            } = key
            else {
                return Err("non-chunk key in chunk B-tree".into());
            };
            if offsets.len() < 2 || offsets[1] != 0 || offsets[0] % chunk_rows != 0 {
                return Err(format!("unexpected chunk offsets {offsets:?}"));
            }
            let c = (offsets[0] / chunk_rows) as usize;
            if c < n_chunks {
                entries[c] = Some(Entry {
                    address: addr,
                    size: u64::from(chunk_size),
                    filter_mask,
                });
            }
        }
        if entries.iter().any(Option::is_none) {
            return Err("unallocated chunks".into());
        }
        Ok(Self {
            file: file.clone(),
            entries,
            chunk_rows,
            rows: shape[0],
            row_bytes: shape[1] as usize * elem_size,
            deflate,
            cache: BlockCache::new(cache_bytes),
        })
    }

    fn inflate_chunk(&self, c: usize) -> Result<Vec<u8>, String> {
        let e = self.entries[c].as_ref().ok_or("unallocated chunk")?;
        let raw = self
            .file
            .storage()
            .read_range(e.address, e.size as usize)
            .map_err(|err| err.to_string())?;
        let full = self.chunk_rows as usize * self.row_bytes;
        if !self.deflate || e.filter_mask & 1 != 0 {
            if raw.len() < full {
                return Err(format!("chunk {c}: {} bytes, expected {full}", raw.len()));
            }
            return Ok(raw[..full].to_vec());
        }
        let mut out = Vec::with_capacity(full);
        flate2::read::ZlibDecoder::new(&raw[..])
            .read_to_end(&mut out)
            .map_err(|err| format!("chunk {c}: inflate: {err}"))?;
        if out.len() < full {
            return Err(format!(
                "chunk {c}: inflated {} bytes, expected {full}",
                out.len()
            ));
        }
        out.truncate(full);
        Ok(out)
    }

    /// The raw bytes of row `r`.
    pub fn row(&self, r: u64) -> Result<Vec<u8>, String> {
        if r >= self.rows {
            return Err(format!("row {r} of {}", self.rows));
        }
        let c = (r / self.chunk_rows) as usize;
        let at = (r % self.chunk_rows) as usize * self.row_bytes;
        if self.chunk_rows == 1 {
            return self.inflate_chunk(c);
        }
        let chunk: Arc<Vec<u8>> = self.cache.get_or_load(&(c as u64), || {
            let v = self.inflate_chunk(c)?;
            let b = v.len() as u64;
            Ok::<_, String>((Arc::new(v), b))
        })?;
        Ok(chunk[at..at + self.row_bytes].to_vec())
    }
}
