//! Stage 1 face sampling and the Stage 4 cell loop in one terrain sweep (workstream I).
//!
//! Stage 1 samples every face segment on the level-0 tiles it crosses, and Stage 4 resamples
//! every cell onto a sub-grid from the same tiles (or a coarser level). Run one after the other,
//! each stage walks the whole terrain, and the second walk finds almost none of its tiles in
//! the byte-bounded cache: on Cummins 1 m the 1 GiB cache holds 3,256 of the 88k tiles the
//! model touches, so Stage 4 decoded about 94k tiles that Stage 1 had already decoded.
//!
//! Stage 4 depends on Stage 3 only through the base clamp, which lowers each cell's first curve
//! elevation to its lowest face minimum ([`clamp_to_face_minimum`]). Everything before that
//! (resample, mask, histogram, curve, both tolerances) needs only the mesh and the terrain. So
//! the sweep computes the unclamped Stage 4 curves together with Stage 1's per-tile pieces, and
//! the caller applies the clamp ([`AreaStage4::apply_face_clamp`]) once Stage 3 has run.
//!
//! **Schedule.** Every Stage 1 tile (per source) and every Stage 4 cell is one work item, keyed
//! by the position of its centre on a Hilbert curve over the union of their extents, and the
//! items run in that order on the Rayon pool in chunks of 64. Rayon gives each worker a
//! contiguous run of the order, so a worker meets a tile's Stage 1 item among the cells that
//! use the same tile, and the working set of every worker stays a small, moving window of
//! tiles. The cache budget is unchanged, so memory stays bounded.
//!
//! **Determinism.** Each Stage 1 item yields the pieces of one tile and each Stage 4 item the
//! curve of one cell, each from private scratch and read-only shared inputs. Results are stored
//! by `(source, slot)` and by cell id, and Stage 1's merge then runs in single-thread native
//! order ([`Stage1Plan::finish`]). The schedule therefore changes only how often a tile is
//! decoded, never a value, and the outputs are the same for every thread count and equal to
//! the separate stages'.
//!
//! [`clamp_to_face_minimum`]: ras_commander_fast_preprocess_core::cell_volume::clamp_to_face_minimum

use std::sync::atomic::AtomicU64;
use std::time::Instant;

use ras_commander_fast_preprocess_hdf::Area2D;
use rayon::prelude::*;
use serde::Serialize;

use crate::pipeline::{
    AreaMesh, AreaStage4, CellResult, Stage4Error, Worker, compute_cell_unclamped, hilbert_index,
    pack_results, params_of,
};
use crate::resample::ResampleOptions;
use crate::stage1::{
    AreaStage1, SampleStats, Stage1Error, Stage1Params, Stage1Plan, StoredStitchTin, TilePieces,
};
use crate::terrain::Terrain;

#[derive(Debug, thiserror::Error)]
pub enum SweepError {
    #[error(transparent)]
    Stage1(#[from] Stage1Error),
    #[error(transparent)]
    Stage4(#[from] Stage4Error),
}

/// What the sweep did, for the report.
#[derive(Debug, Clone, Default, Serialize)]
pub struct SweepReport {
    pub stage1_tile_items: usize,
    pub stage4_cell_items: usize,
    pub threads: usize,
    /// Planning: Stage 1 polylines and tile bins, plus the schedule.
    pub plan_seconds: f64,
    /// The interleaved Stage 1 sampling and Stage 4 cell loop.
    pub sweep_seconds: f64,
    /// Packing the unclamped Stage 4 results.
    pub pack_seconds: f64,
    /// Tile decodes during the sweep, summed over sources and levels.
    pub tile_decodes: u64,
    /// Stage 1 tile fetch time (decode or cache hit), summed over threads.
    pub stage1_fetch_thread_seconds: f64,
    pub cache: serde_json::Value,
}

/// The sweep's products: Stage 1 finished, Stage 4 packed but not yet clamped.
pub struct SweepOutput {
    pub stage1: AreaStage1,
    /// Apply [`AreaStage4::apply_face_clamp`] with Stage 3's face minima before use.
    pub stage4_unclamped: AreaStage4,
    pub report: SweepReport,
}

#[derive(Clone, Copy)]
enum Item {
    Tile { source: u16, slot: u32 },
    Cell(u32),
}

enum Done {
    Tile {
        source: u16,
        slot: u32,
        pieces: Result<TilePieces, Stage1Error>,
    },
    Cell(u32, Result<CellResult, Stage4Error>),
}

/// Run Stage 1 (finished) and Stage 4 (without the base clamp) over one area in one sweep.
///
/// With `release_tiles`, the terrain's tile cache is emptied as soon as the sweep has read its
/// last tile, before Stage 1's merge builds the face profiles, so the decoded tiles and the
/// profiles are never resident together. Pass it when nothing later reads this terrain.
pub fn run_area_stages_1_and_4(
    area: &Area2D,
    terrain: &Terrain,
    stitch: Option<&StoredStitchTin>,
    s1_params: Stage1Params,
    release_tiles: bool,
) -> Result<SweepOutput, SweepError> {
    run_area_stages_1_and_4_with(
        area,
        terrain,
        stitch,
        s1_params,
        ResampleOptions::default(),
        release_tiles,
    )
}

/// [`run_area_stages_1_and_4`] with explicit Stage 4 terrain-resampling options (e.g.
/// [`ResampleOptions::with_stitch_type_id`]).
pub fn run_area_stages_1_and_4_with(
    area: &Area2D,
    terrain: &Terrain,
    stitch: Option<&StoredStitchTin>,
    s1_params: Stage1Params,
    resample: ResampleOptions,
    release_tiles: bool,
) -> Result<SweepOutput, SweepError> {
    let t_plan = Instant::now();
    let mesh = AreaMesh::topology_only(area)?;
    let mut s4_params = params_of(area)?;
    s4_params.resample = resample;
    let plan = Stage1Plan::new(area, terrain, s1_params)?;
    let n_cells = mesh.topology.cell_count();
    let items = schedule(area, terrain, &plan, n_cells);
    let plan_seconds = t_plan.elapsed().as_secs_f64();

    let decodes = |t: &Terrain| {
        t.source_stats()
            .iter()
            .map(|s| s.fast_tiles + s.terrio_tiles)
            .sum::<u64>()
    };
    let decodes_before = decodes(terrain);
    let fetch_ns = AtomicU64::new(0);
    let t_sweep = Instant::now();
    const CHUNK: usize = 64;
    let done: Vec<Done> = items
        .into_par_iter()
        .with_min_len(CHUNK)
        .map_init(Worker::default, |w, item| match item {
            Item::Tile { source, slot } => Done::Tile {
                source,
                slot,
                pieces: plan.sample_tile(terrain, source as usize, slot as usize, &fetch_ns),
            },
            Item::Cell(c) => Done::Cell(
                c,
                compute_cell_unclamped(&mesh, terrain, s4_params, c as usize, w).map(|(r, _)| r),
            ),
        })
        .collect();
    let sweep_seconds = t_sweep.elapsed().as_secs_f64();
    let tile_decodes = decodes(terrain) - decodes_before;
    let cache = serde_json::from_str(&terrain.cache_stats().to_json()).unwrap_or_default();
    if release_tiles {
        terrain.clear_cache();
    }

    let t_pack = Instant::now();
    let mut pieces: Vec<Vec<TilePieces>> = plan
        .sources
        .iter()
        .map(|b| vec![Vec::new(); b.len()])
        .collect();
    let mut cells: Vec<Result<CellResult, Stage4Error>> =
        (0..n_cells).map(|_| Ok(CellResult::default())).collect();
    for d in done {
        match d {
            Done::Tile {
                source,
                slot,
                pieces: p,
            } => pieces[source as usize][slot as usize] = p?,
            Done::Cell(c, r) => cells[c as usize] = r,
        }
    }
    let mut stage4 = pack_results(area, &mesh.topology, cells)?;
    let pack_seconds = t_pack.elapsed().as_secs_f64();
    stage4.report.seconds = sweep_seconds;
    stage4.report.cache = serde_json::Value::clone(&cache);

    let stats: Vec<SampleStats> = plan
        .sources
        .iter()
        .map(|_| SampleStats {
            sample_seconds: sweep_seconds,
            ..Default::default()
        })
        .collect();
    let report = SweepReport {
        stage1_tile_items: plan.sources.iter().map(|b| b.len()).sum(),
        stage4_cell_items: n_cells,
        threads: rayon::current_num_threads(),
        plan_seconds,
        sweep_seconds,
        pack_seconds,
        tile_decodes,
        stage1_fetch_thread_seconds: fetch_ns.into_inner() as f64 * 1e-9,
        cache,
    };
    let stage1 = plan.finish(terrain, stitch, pieces, &stats)?;
    Ok(SweepOutput {
        stage1,
        stage4_unclamped: stage4,
        report,
    })
}

/// Every Stage 1 tile and Stage 4 cell, ordered along a Hilbert curve over their centres
/// (`RAS_PREPROCESS_CELL_ORDER=id` puts the Stage 1 tiles first, then the cells in id order,
/// which is the separate stages' work order).
fn schedule(area: &Area2D, terrain: &Terrain, plan: &Stage1Plan<'_>, n_cells: usize) -> Vec<Item> {
    let mut items: Vec<(Item, [f64; 2])> = Vec::new();
    for (si, bins) in plan.sources.iter().enumerate() {
        for slot in 0..bins.len() {
            items.push((
                Item::Tile {
                    source: si as u16,
                    slot: slot as u32,
                },
                plan.tile_center(terrain, si, slot),
            ));
        }
    }
    let centers = &area.cells_center_coordinate;
    for c in 0..n_cells {
        items.push((
            Item::Cell(c as u32),
            centers.get(c).copied().unwrap_or([f64::NAN; 2]),
        ));
    }
    let id_order = std::env::var("RAS_PREPROCESS_CELL_ORDER")
        .is_ok_and(|v| v.trim().eq_ignore_ascii_case("id"));
    let (mut x0, mut y0, mut x1, mut y1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
    for (_, c) in &items {
        if c[0].is_finite() && c[1].is_finite() {
            x0 = x0.min(c[0]);
            y0 = y0.min(c[1]);
            x1 = x1.max(c[0]);
            y1 = y1.max(c[1]);
        }
    }
    let span = (x1 - x0).max(y1 - y0);
    if id_order || !(span > 0.0) {
        return items.into_iter().map(|(i, _)| i).collect();
    }
    const SIDE: u32 = 1 << 16;
    let scale = (SIDE - 1) as f64 / span;
    let q = |v: f64, o: f64| {
        if v.is_finite() {
            ((v - o) * scale).clamp(0.0, (SIDE - 1) as f64) as u32
        } else {
            0
        }
    };
    // Stable sort by key: equal keys keep the tile-then-cell order, so the schedule is
    // deterministic (it would not change a value either way).
    let mut keyed: Vec<(u64, Item)> = items
        .into_iter()
        .map(|(i, c)| (hilbert_index(SIDE, q(c[0], x0), q(c[1], y0)), i))
        .collect();
    keyed.sort_by_key(|(k, _)| *k);
    keyed.into_iter().map(|(_, i)| i).collect()
}
