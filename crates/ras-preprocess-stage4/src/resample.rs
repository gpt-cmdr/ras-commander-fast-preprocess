//! Native the native routine onto a cell sub-grid (the overload Stage 4 calls).
//!
//! For each source in resample order whose extent the grid overlaps:
//!
//! 1. pick the pyramid level from the grid's pixel size;
//! 2. map every grid column centre to a render-block tile column and, within that tile, to a
//!    render-block column and a binary32 fraction; the same for rows (gaps between consecutive
//!    render blocks are filled with empty blocks, and two buffer blocks are added at each end);
//! 3. for every (tile row, tile column) with data, visit every (render-block row, render-block
//!    column); a block whose mask bit 0 is set yields its four corners and any stitch edges, and
//!    every still-unset grid pixel it owns gets the four-triangle interpolation (binary32).
//!
//! A higher-priority source wins because pixels are only written while they hold `-9999`.
//! Native then builds a Delaunay TIN from all stitch edges gathered (when more than one) and
//! rasterizes it over the grid, overwriting every pixel whose centre a TIN triangle covers
//! ([`ras_commander_fast_preprocess_core::stitch_tin`]). Each source's edges are ordered as native orders them
//! (a stable sort by the.NET struct hash of the edge).

use ras_commander_fast_preprocess_core::cell_volume::NODATA;
use ras_commander_fast_preprocess_core::polygon_raster::RasterGrid;
use ras_commander_fast_preprocess_core::stitch_tin::{
    STAGE4_TOLERANCE, StitchSegment, StitchTinError, TinPoint, build_stitch_tin, compute_cells_z,
    sort_source_segments,
};

use crate::terrain::{Result, Terrain, TileData};

#[derive(Debug, Default, Clone)]
struct Block {
    index: i32,
    /// Range into the shared raster entries.
    start: usize,
    end: usize,
}

#[derive(Debug, Default, Clone)]
struct TileLine {
    index: i32,
    blocks: Vec<Block>,
}

/// Reusable working storage for [`resample`].
#[derive(Debug, Default)]
pub struct ResampleScratch {
    cols: Vec<TileLine>,
    rows: Vec<TileLine>,
    col_entries: Vec<(i32, f32)>,
    row_entries: Vec<(i32, f32)>,
    /// All sources' stitch edges, in native order.
    stitches: Vec<StitchSegment>,
    /// The current source's edges before the native hash ordering.
    source_stitches: Vec<StitchSegment>,
}

impl ResampleScratch {
    /// The stitch edges the last resample gathered, in the order the TIN consumed them.
    pub fn stitches(&self) -> &[StitchSegment] {
        &self.stitches
    }
}

/// Resample switches. The default is native behaviour.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ResampleOptions {
    /// Build and rasterize the stitch TIN (native: yes). Off reproduces the pre-port engine.
    pub stitch_tin: bool,
    /// The runtime type identifier.NET mixes into the struct hash that orders each source's
    /// stitch edges ([`ras_commander_fast_preprocess_core::stitch_tin::native_segment_hash`]).
    pub segment_hash_mix: i32,
}

/// Default fitted CLR runtime type id `t` for [`NATIVE_SEGMENT_HASH_MIX`] (defect N-3).
pub const NATIVE_SEGMENT_HASH_TYPE_ID: u32 = 9;

/// The constant the CLR XORs into `ValueType.GetHashCode` of a the native segment type, which orders each
/// source's stitch edges: K(t) = t·711650207 + 2506965631 (mod 2^32) for the runtime type id t
/// the CLR assigns to the native segment type. t is assigned per process at first use, so
/// this is a fitted value of an environment-dependent number, not a property of the algorithm.
///
/// t = 9 is the smallest t with which every order-sensitive stitch-TIN cell of every native
/// 7.0.1 preprocessor oracle is bitwise (workstream Q): Scott AFB cell 7808 (t in 0–15, 32–47,
/// …) and LWI Vermilion cells 106323, 142576, 149088, 269708, 272827, 272989 (t in 9, 10, 15,
/// 27, 28, 40, …). The earlier K(7), fast-map's measurement in a RAS Mapper *export* process,
/// fits Scott AFB but leaves Vermilion's cells 106323, 149088, 269708 and 272827 off by up to
/// 10.5 ft³. Below 4,096 the two oracles admit 257 values of t; 9, 10 and 15 are the ones
/// below 16, and no oracle tells them apart.
pub const NATIVE_SEGMENT_HASH_MIX: i32 = segment_hash_type_constant(NATIVE_SEGMENT_HASH_TYPE_ID);

/// K(t) = t·711650207 + 2506965631 (mod 2^32), as a signed 32-bit value.
pub const fn segment_hash_type_constant(t: u32) -> i32 {
    t.wrapping_mul(711_650_207).wrapping_add(2_506_965_631) as i32
}

impl ResampleOptions {
    /// Native stitch-TIN resampling using CLR runtime type id `t` (`K(t)`).
    pub const fn with_stitch_type_id(t: u32) -> Self {
        Self {
            stitch_tin: true,
            segment_hash_mix: segment_hash_type_constant(t),
        }
    }
}

impl Default for ResampleOptions {
    fn default() -> Self {
        Self::with_stitch_type_id(NATIVE_SEGMENT_HASH_TYPE_ID)
    }
}

/// What a resample did, for diagnostics.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct ResampleOutcome {
    /// Stitch edges the visited render blocks contributed (native builds a TIN when > 1).
    pub stitch_segments: u32,
    /// Highest pyramid level used by any source.
    pub max_level: u8,
    /// Sources whose extent the grid overlapped.
    pub sources_used: u8,
    /// Triangles of the stitch TIN that was rasterized (0 when none was built).
    pub tin_triangles: u32,
    /// Grid pixels the stitch TIN wrote (counting a pixel once per covering triangle).
    pub tin_pixels: u32,
    /// Native would have thrown while building the TIN (the grid keeps the source values).
    pub tin_error: Option<StitchTinError>,
}

impl ResampleOutcome {
    /// Native would rasterize a stitch TIN over this grid.
    pub fn needs_stitch_tin(&self) -> bool {
        self.stitch_segments > 1
    }
}

/// Native render-block four-triangle interpolation, binary32 throughout.
#[derive(Debug, Clone, Copy)]
struct Corners {
    a: f32,
    b: f32,
    c: f32,
    d: f32,
    e2: f32,
}

impl Corners {
    #[inline]
    fn interpolate(&self, xfrac: f32, yfrac: f32) -> f32 {
        let Corners { a, b, c, d, e2 } = *self;
        let ny = 1.0f32 - yfrac;
        if xfrac > yfrac {
            if xfrac < ny {
                let n2 = b - a;
                let n3 = e2 - (a + b);
                return a + n2 * xfrac + n3 * yfrac;
            }
            let n4 = e2 - (b + c);
            let n5 = c - b;
            return b + n4 * (1.0f32 - xfrac) + n5 * yfrac;
        }
        if xfrac > ny {
            let n6 = c - d;
            let n7 = e2 - (c + d);
            return d + n6 * xfrac + n7 * ny;
        }
        let n8 = e2 - (d + a);
        let n9 = d - a;
        a + n8 * xfrac + n9 * yfrac
    }
}

/// the native routine: the block's corners when its mask bit 0 is set, plus the number of
/// stitch edges it adds.
#[inline]
fn block_corners(t: &TileData, ts: i32, rb_row: i32, rb_col: i32) -> (Option<Corners>, u32) {
    let max = ts - 1;
    let num = (rb_col + rb_row * ts) as usize;
    let m = t.mask[num];
    if m & 1 == 0 {
        return (None, 0);
    }
    let v = &t.values;
    let p = &t.perimeter;
    let ts_u = ts as usize;
    let a = v[num];
    let (b, c, d);
    if rb_col == max {
        if rb_row == max {
            b = p[rb_row as usize];
            c = p[rb_col as usize + ts_u + 1];
            d = p[rb_col as usize + ts_u];
        } else {
            b = p[rb_row as usize];
            c = p[rb_row as usize + 1];
            d = v[num + ts_u];
        }
    } else if rb_row == max {
        b = v[num + 1];
        c = p[rb_col as usize + ts_u + 1];
        d = p[rb_col as usize + ts_u];
    } else {
        b = v[num + 1];
        c = v[num + ts_u + 1];
        d = v[num + ts_u];
    }
    let e2 = (a + b + c + d) * 0.5f32;
    let stitches = ((m >> 1) & 0x0f).count_ones();
    (Some(Corners { a, b, c, d, e2 }), stitches)
}

/// Native column/row bucketing, shared by both axes.
///
/// `centre(i)` is the grid pixel centre on this axis, `tile_of` maps it to a tile index on the
/// render-block tile grid (or `None` outside), `sub(tile)` returns the 256² sub-grid's
/// index-and-fraction function.
fn bucket(
    range: (i32, i32),
    centre: impl Fn(i32) -> f64,
    tile_of: impl Fn(f64) -> Option<i32>,
    index_and_fraction: impl Fn(i32, f64) -> (i32, f32),
    lines: &mut Vec<TileLine>,
    entries: &mut Vec<(i32, f32)>,
) {
    lines.clear();
    entries.clear();
    let mut have_block = false;
    let mut prev: i32 = -1;
    for i in range.0..=range.1 {
        let x = centre(i);
        let Some(t) = tile_of(x) else {
            continue;
        };
        if lines.last().is_none_or(|l| l.index != t) {
            lines.push(TileLine {
                index: t,
                blocks: Vec::new(),
            });
            have_block = false;
        }
        let (c, frac) = index_and_fraction(t, x);
        let line = lines.last_mut().unwrap();
        if prev != -1 && c != prev + 1 {
            let gap = c - prev - 1;
            for j in prev + 1..=prev + gap {
                line.blocks.push(Block {
                    index: j,
                    start: entries.len(),
                    end: entries.len(),
                });
                have_block = true;
            }
        }
        if !have_block || line.blocks.last().unwrap().index != c {
            line.blocks.push(Block {
                index: c,
                start: entries.len(),
                end: entries.len(),
            });
            have_block = true;
        }
        entries.push((i, frac));
        line.blocks.last_mut().unwrap().end = entries.len();
        prev = c;
    }
}

/// the native routine: add `radius` empty blocks before the first and after the last block,
/// stepping into the neighbouring tile at a tile edge (never past the tile grid).
fn buffer(lines: &mut Vec<TileLine>, tile_count: i32, ts: i32, radius: i32) {
    let empty = |index| Block {
        index,
        start: 0,
        end: 0,
    };
    for _ in 0..radius {
        let first = &mut lines[0];
        let Some(rb) = first.blocks.first() else {
            break;
        };
        if rb.index == 0 {
            let n = first.index - 1;
            if n < 0 {
                break;
            }
            lines.insert(
                0,
                TileLine {
                    index: n,
                    blocks: vec![empty(ts - 1)],
                },
            );
        } else {
            let idx = rb.index - 1;
            first.blocks.insert(0, empty(idx));
        }
    }
    for _ in 0..radius {
        let last = lines.last_mut().unwrap();
        let Some(rb) = last.blocks.last() else {
            break;
        };
        if rb.index == ts - 1 {
            let n = last.index + 1;
            if n >= tile_count {
                break;
            }
            lines.push(TileLine {
                index: n,
                blocks: vec![empty(0)],
            });
        } else {
            let idx = rb.index + 1;
            last.blocks.push(empty(idx));
        }
    }
}

/// the native routine stitch edges: west (mask 8, D to A), north (16, A to B), east (4,
/// B to C), south (2, C to D), clockwise around the block so the data lies on the right. Points
/// carry the corner elevation and the render-block size.
fn push_block_stitches(
    out: &mut Vec<StitchSegment>,
    tile: &RasterGrid,
    mask: u8,
    k: &Corners,
    r: i32,
    c: i32,
) {
    let m = tile.cell_size;
    let a = TinPoint::new(tile.cell_min_x(c), tile.cell_max_y(r), k.a as f64, m);
    let b = TinPoint::new(tile.cell_max_x(c), tile.cell_max_y(r), k.b as f64, m);
    let cc = TinPoint::new(tile.cell_max_x(c), tile.cell_min_y(r), k.c as f64, m);
    let d = TinPoint::new(tile.cell_min_x(c), tile.cell_min_y(r), k.d as f64, m);
    if mask & 8 != 0 {
        out.push(StitchSegment { a: d, b: a });
    }
    if mask & 0x10 != 0 {
        out.push(StitchSegment { a, b });
    }
    if mask & 4 != 0 {
        out.push(StitchSegment { a: b, b: cc });
    }
    if mask & 2 != 0 {
        out.push(StitchSegment { a: cc, b: d });
    }
}

/// Resample `terrain` onto `grid`: `values[..grid.cell_count()]` is overwritten (`-9999` where
/// no source answers), with native behaviour ([`ResampleOptions::default`]).
pub fn resample(
    terrain: &Terrain,
    grid: &RasterGrid,
    values: &mut [f32],
    scratch: &mut ResampleScratch,
) -> Result<ResampleOutcome> {
    resample_with(terrain, grid, values, scratch, ResampleOptions::default())
}

/// [`resample`] with explicit options.
pub fn resample_with(
    terrain: &Terrain,
    grid: &RasterGrid,
    values: &mut [f32],
    scratch: &mut ResampleScratch,
    options: ResampleOptions,
) -> Result<ResampleOutcome> {
    let n = grid.cell_count();
    let values = &mut values[..n];
    values.fill(NODATA);
    scratch.stitches.clear();
    let mut out = ResampleOutcome::default();
    for (si, src) in terrain.sources.iter().enumerate() {
        let [min_x, max_x, min_y, max_y] = src.extent;
        if !grid.overlaps(min_x, max_x, min_y, max_y) {
            continue;
        }
        out.sources_used += 1;
        let level = src.compute_level(grid.cell_size);
        out.max_level = out.max_level.max(level as u8);
        let lv = &src.levels[level];
        let trg = lv.render_block_tiles;
        let ts = lv.tile_size;
        let range = grid.row_col_range(min_x, max_x, min_y, max_y);

        bucket(
            (range.min_col, range.max_col),
            |i| grid.cell_center_x(i),
            |x| {
                let c = trg.col(x);
                (c >= 0 && c < trg.cols).then_some(c)
            },
            |t, x| trg.pixel_subgrid(0, t, ts).col_and_fraction(x),
            &mut scratch.cols,
            &mut scratch.col_entries,
        );
        bucket(
            (range.min_row, range.max_row),
            |i| grid.cell_center_y(i),
            |y| {
                let r = trg.row(y);
                (r >= 0 && r < trg.rows).then_some(r)
            },
            |t, y| trg.pixel_subgrid(t, 0, ts).row_and_fraction(y),
            &mut scratch.rows,
            &mut scratch.row_entries,
        );
        if scratch.rows.is_empty() || scratch.cols.is_empty() {
            continue;
        }
        buffer(&mut scratch.cols, trg.cols, ts, 2);
        buffer(&mut scratch.rows, trg.rows, ts, 2);

        let gcols = grid.cols as usize;
        scratch.source_stitches.clear();
        for trow in &scratch.rows {
            for tcol in &scratch.cols {
                let tile = trg.cell_index(trow.index, tcol.index) as usize;
                if !lv.tile_has_data[tile] {
                    continue;
                }
                let data = terrain.tile(si, level, tile)?;
                let tile_grid = trg.pixel_subgrid(trow.index, tcol.index, ts);
                for br in &trow.blocks {
                    for bc in &tcol.blocks {
                        let (corners, stitches) = block_corners(&data, ts, br.index, bc.index);
                        let Some(k) = corners else {
                            continue;
                        };
                        out.stitch_segments += stitches;
                        if stitches > 0 && options.stitch_tin {
                            let m = data.mask[(bc.index + br.index * ts) as usize];
                            push_block_stitches(
                                &mut scratch.source_stitches,
                                &tile_grid,
                                m,
                                &k,
                                br.index,
                                bc.index,
                            );
                        }
                        for &(gr, fy) in &scratch.row_entries[br.start..br.end] {
                            let base = gr as usize * gcols;
                            for &(gc, fx) in &scratch.col_entries[bc.start..bc.end] {
                                let v = &mut values[base + gc as usize];
                                if *v == NODATA {
                                    *v = k.interpolate(fx, fy);
                                }
                            }
                        }
                    }
                }
            }
        }
        sort_source_segments(&mut scratch.source_stitches, options.segment_hash_mix);
        scratch.stitches.extend_from_slice(&scratch.source_stitches);
    }
    if options.stitch_tin && scratch.stitches.len() > 1 {
        match build_stitch_tin(&scratch.stitches, STAGE4_TOLERANCE) {
            Ok(Some(tin)) => {
                out.tin_triangles = tin.triangle_count() as u32;
                if tin.rasterize(grid, values) {
                    let mut written = 0u32;
                    for t in 0..tin.triangle_count() {
                        let [p0, p1, p2] = tin.triangle_points(t);
                        compute_cells_z(grid, p0, p1, p2, |_, _| written += 1);
                    }
                    out.tin_pixels = written;
                }
            }
            Ok(None) => {}
            Err(e) => out.tin_error = Some(e),
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn segment_hash_constant_is_k9() {
        assert_eq!(NATIVE_SEGMENT_HASH_TYPE_ID, 9);
        assert_eq!(
            ResampleOptions::with_stitch_type_id(NATIVE_SEGMENT_HASH_TYPE_ID),
            ResampleOptions::default()
        );
        assert_eq!(NATIVE_SEGMENT_HASH_MIX as u32, 0x132F_8B16);
        assert_eq!(NATIVE_SEGMENT_HASH_MIX, 321_882_902);
        // K(7), fast-map's export-process value, kept for reference.
        assert_eq!(segment_hash_type_constant(7) as u32, 0xBE59_B3D8);
        // K(175), fitted on the FEMA eBFE San Gabriel LBSG_505 g06 3-TIFF mosaic (issue #1).
        assert_eq!(segment_hash_type_constant(175) as u32, 0x9484_5430);
        assert_eq!(
            ResampleOptions::with_stitch_type_id(175).segment_hash_mix,
            segment_hash_type_constant(175)
        );
        // Bit 4 is set for t = 0..15 and clear for t = 16..23 (workstream M saw only bit 4).
        assert!((0..16).all(|t| segment_hash_type_constant(t) & 16 != 0));
        assert!((16..24).all(|t| segment_hash_type_constant(t) & 16 == 0));
    }

    #[test]
    fn interpolate_hits_corners_and_centre() {
        let k = Corners {
            a: 1.0,
            b: 2.0,
            c: 4.0,
            d: 3.0,
            e2: (1.0 + 2.0 + 4.0 + 3.0) * 0.5,
        };
        assert_eq!(k.interpolate(0.0, 0.0), 1.0);
        assert_eq!(k.interpolate(1.0, 0.0), 2.0);
        assert_eq!(k.interpolate(1.0, 1.0), 4.0);
        assert_eq!(k.interpolate(0.0, 1.0), 3.0);
        assert_eq!(k.interpolate(0.5, 0.5), 2.5);
    }

    #[test]
    fn bucket_fills_gaps_and_buffers() {
        // Grid pixels twice the render block size: every other block is a gap block.
        let mut lines = Vec::new();
        let mut entries = Vec::new();
        bucket(
            (0, 3),
            |i| 2.0 * i as f64 + 0.5,
            |_| Some(0),
            |_, x| (x.floor() as i32, (x - x.floor()) as f32),
            &mut lines,
            &mut entries,
        );
        let idx: Vec<i32> = lines[0].blocks.iter().map(|b| b.index).collect();
        assert_eq!(idx, vec![0, 1, 2, 3, 4, 5, 6]);
        buffer(&mut lines, 1, 256, 2);
        let idx: Vec<i32> = lines[0].blocks.iter().map(|b| b.index).collect();
        assert_eq!(idx, vec![0, 1, 2, 3, 4, 5, 6, 7, 8]);
        assert_eq!(entries.len(), 4);
    }
}
