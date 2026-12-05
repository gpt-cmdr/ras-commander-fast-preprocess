//! The Stage 4 cell loop for one 2D flow area, Rayon-parallel and deterministic.
//!
//! Every cell is computed independently (its own sub-grid, resample, mask, histogram and curve)
//! and the results are collected in cell order, so the output does not depend on the thread
//! count or scheduling. The shared state is the read-only mesh and terrain plus the tile cache,
//! whose contents never change a value (only whether a tile is decoded again).

use std::time::Instant;

use ras_commander_fast_preprocess_core::cell_polygon::MeshTopology;
use ras_commander_fast_preprocess_core::cell_volume::{
    CellScratch, CellTable, CellTableParams, clamp_to_face_minimum, compute_cell_curve,
};
use ras_commander_fast_preprocess_core::polygon_raster::{Polygon, RasterGrid, RasterizeScratch};
use ras_commander_fast_preprocess_core::profile::Point;
use ras_commander_fast_preprocess_hdf::Area2D;
use rayon::prelude::*;
use serde::Serialize;

use crate::resample::{ResampleOptions, ResampleOutcome, ResampleScratch, resample_with};
use crate::terrain::{Terrain, TerrainError};

/// .NET `float.NaN`, which native stores for ghost cells.
pub const DOTNET_NAN: f32 = f32::from_bits(0xFFC0_0000);

/// Native sub-grid pixel budget (the native routine).
pub const MAX_SUBGRID_PIXELS: i32 = 10_000;

#[derive(Debug, thiserror::Error)]
pub enum Stage4Error {
    #[error(transparent)]
    Terrain(#[from] TerrainError),
    #[error("{0}")]
    Input(String),
}

/// Per-cell diagnostic flags.
pub mod flags {
    /// Native rasterizes a stitch TIN over this cell's sub-grid (ported, see `stitch_tin`).
    pub const STITCH_TIN: u8 = 1;
    /// The stitch TIN for this cell could not be built (native would have thrown); the cell
    /// keeps its source values.
    pub const TIN_ERROR: u8 = 2;
    /// A coarser pyramid level than level 0 was resampled.
    pub const PYRAMID_LEVEL: u8 = 4;
    /// No terrain value inside the cell polygon.
    pub const NO_DATA: u8 = 8;
    /// Some pixel inside the polygon has no terrain value after the source resample, before the
    /// stitch TIN (native fills such pixels only through the TIN).
    pub const MASKED_NODATA: u8 = 16;
}

/// One cell's Stage 4 products.
#[derive(Debug, Clone, Default)]
pub struct CellResult {
    /// `(volume, elevation)` points, written as `[Elevation, Volume]` rows.
    pub curve: CellTable,
    pub minimum_elevation: f32,
    pub surface_area: f32,
    pub flags: u8,
    pub stitch_segments: u32,
    pub level: u8,
}

/// Inputs Stage 4 takes from the geometry besides the mesh.
#[derive(Debug, Clone, Copy)]
pub struct Stage4Params {
    pub table: CellTableParams,
    /// Resample switches (native behaviour by default).
    pub resample: ResampleOptions,
}

/// Stage 4 products of one area, in HDF layout.
#[derive(Debug, Clone, Default)]
pub struct AreaStage4 {
    pub area: String,
    /// `Cells Volume Elevation Info` (`[start, count]`).
    pub volume_info: Vec<[i32; 2]>,
    /// `Cells Volume Elevation Values` (`[Elevation, Volume]`).
    pub volume_values: Vec<[f32; 2]>,
    pub surface_area: Vec<f32>,
    pub minimum_elevation: Vec<f32>,
    /// Final `FacePoints Elevation` (from the stored face profiles).
    pub facepoints_elevation: Option<Vec<f32>>,
    pub cell_flags: Vec<u8>,
    pub report: RunReport,
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct RunReport {
    pub cells: usize,
    pub real_cells: usize,
    pub threads: usize,
    pub seconds: f64,
    pub stitch_tin_cells: usize,
    pub stitch_tin_cell_ids: Vec<usize>,
    pub pyramid_level_cells: usize,
    pub no_data_cells: usize,
    /// Stitch-TIN cells with masked no-data pixels: the cells whose values depend on the TIN.
    pub stitch_tin_masked_nodata_cells: usize,
    pub stitch_tin_masked_nodata_cell_ids: Vec<usize>,
    pub cache: serde_json::Value,
}

/// Borrowed mesh inputs of one area.
pub struct AreaMesh<'a> {
    pub topology: MeshTopology<'a>,
    pub face_minimum_elevation: &'a [f32],
}

impl<'a> AreaMesh<'a> {
    pub fn from_area(area: &'a Area2D) -> Result<Self, Stage4Error> {
        let face_cells = area
            .faces_cell_indexes
            .as_deref()
            .ok_or_else(|| Stage4Error::Input(format!("{}: no Faces Cell Indexes", area.name)))?;
        let face_min = area.faces_minimum_elevation.as_deref().ok_or_else(|| {
            Stage4Error::Input(format!(
                "{}: no Faces Minimum Elevation (Stage 3 output) to clamp cell minima",
                area.name
            ))
        })?;
        let (pi, pv) = match &area.faces_perimeter {
            Some(t) => (Some(t.info.as_slice()), Some(t.values.as_slice())),
            None => (None, None),
        };
        Ok(Self {
            topology: MeshTopology {
                cell_face_info: &area.cells_face_and_orientation.info,
                cell_face_values: &area.cells_face_and_orientation.values,
                face_facepoints: &area.faces_facepoint_indexes,
                face_cells,
                facepoint_xy: &area.facepoints_coordinate,
                face_perimeter_info: pi,
                face_perimeter_values: pv,
            },
            face_minimum_elevation: face_min,
        })
    }

    /// The mesh without face minima, for a cell loop whose base clamp is applied later
    /// ([`compute_cell_unclamped`], [`AreaStage4::apply_face_clamp`]).
    pub fn topology_only(area: &'a Area2D) -> Result<Self, Stage4Error> {
        let face_cells = area
            .faces_cell_indexes
            .as_deref()
            .ok_or_else(|| Stage4Error::Input(format!("{}: no Faces Cell Indexes", area.name)))?;
        let (pi, pv) = match &area.faces_perimeter {
            Some(t) => (Some(t.info.as_slice()), Some(t.values.as_slice())),
            None => (None, None),
        };
        Ok(Self {
            topology: MeshTopology {
                cell_face_info: &area.cells_face_and_orientation.info,
                cell_face_values: &area.cells_face_and_orientation.values,
                face_facepoints: &area.faces_facepoint_indexes,
                face_cells,
                facepoint_xy: &area.facepoints_coordinate,
                face_perimeter_info: pi,
                face_perimeter_values: pv,
            },
            face_minimum_elevation: &[],
        })
    }
}

/// Per-thread working storage.
pub struct Worker {
    ring: Vec<[f64; 2]>,
    polygon: Polygon,
    values: Vec<f32>,
    mask: Vec<bool>,
    raster: RasterizeScratch,
    resample: ResampleScratch,
    cell: CellScratch,
}

impl Default for Worker {
    fn default() -> Self {
        Self {
            ring: Vec::new(),
            polygon: Polygon::default(),
            values: vec![0.0; MAX_SUBGRID_PIXELS as usize],
            mask: vec![false; MAX_SUBGRID_PIXELS as usize],
            raster: RasterizeScratch::default(),
            resample: ResampleScratch::default(),
            cell: CellScratch::default(),
        }
    }
}

impl Worker {
    /// The last cell's resampled sub-grid values (`-9999` = no data).
    pub fn values(&self) -> &[f32] {
        &self.values
    }

    /// The last cell's polygon mask.
    pub fn mask(&self) -> &[bool] {
        &self.mask
    }

    /// The stitch edges the last cell's resample gathered, in the order its TIN consumed them.
    pub fn stitches(&self) -> &[ras_commander_fast_preprocess_core::stitch_tin::StitchSegment] {
        self.resample.stitches()
    }
}

/// The native per-cell step. `values`/`mask` are left holding the cell's sub-grid samples,
/// which the Composite LC pass and diagnostics reuse.
pub fn compute_cell(
    mesh: &AreaMesh<'_>,
    terrain: &Terrain,
    params: Stage4Params,
    cell: usize,
    w: &mut Worker,
) -> Result<(CellResult, Option<RasterGrid>), Stage4Error> {
    let (mut out, grid) = compute_cell_unclamped(mesh, terrain, params, cell, w)?;
    if grid.is_some() {
        let faces = mesh
            .topology
            .cell_faces(cell)
            .map_err(|e| Stage4Error::Input(format!("cell {cell}: {e}")))?;
        let fmin = mesh.face_minimum_elevation;
        clamp_to_face_minimum(
            &mut out.curve.points,
            faces
                .iter()
                .map(|f| fmin.get(f[0] as usize).copied().unwrap_or(f32::NAN)),
        );
        set_minimum(&mut out);
    }
    Ok((out, grid))
}

/// `Cells Minimum Elevation` and the no-data flag from the curve (after any clamp).
fn set_minimum(out: &mut CellResult) {
    out.minimum_elevation = out.curve.points.first().map_or(DOTNET_NAN, |p| p.y);
    out.flags &= !flags::NO_DATA;
    if out.minimum_elevation == f32::MAX {
        out.flags |= flags::NO_DATA;
    }
}

/// [`compute_cell`] without the base clamp (native step 8), the only step that needs Stage 3's
/// face minima; apply it later with [`AreaStage4::apply_face_clamp`]. The grid is `None` for a
/// ghost cell, which has no curve and is never clamped.
pub fn compute_cell_unclamped(
    mesh: &AreaMesh<'_>,
    terrain: &Terrain,
    params: Stage4Params,
    cell: usize,
    w: &mut Worker,
) -> Result<(CellResult, Option<RasterGrid>), Stage4Error> {
    let topo = &mesh.topology;
    let options = params.resample;
    topo.cell_ring(cell, &mut w.ring)
        .map_err(|e| Stage4Error::Input(format!("cell {cell}: {e}")))?;
    w.polygon.assign(w.ring.iter().copied());
    let area = w.polygon.area();
    let mut out = CellResult {
        surface_area: area as f32,
        minimum_elevation: DOTNET_NAN,
        ..Default::default()
    };
    if topo.is_ghost(cell) || w.ring.is_empty() {
        return Ok((out, None));
    }
    let p = &w.polygon;
    let grid = RasterGrid::fit(MAX_SUBGRID_PIXELS, p.max_x, p.min_x, p.max_y, p.min_y);
    let n = grid.cell_count();
    if n > w.values.len() {
        w.values.resize(n, 0.0);
        w.mask.resize(n, false);
    }
    // Masked no-data is judged on the source resample (before the TIN), as before the port.
    let pre = resample_with(
        terrain,
        &grid,
        &mut w.values,
        &mut w.resample,
        ResampleOptions {
            stitch_tin: false,
            ..ResampleOptions::default()
        },
    )?;
    w.mask[..n].fill(false);
    p.rasterize(&grid, &mut w.mask[..n], &mut w.raster);
    let masked_nodata = w.values[..n]
        .iter()
        .zip(&w.mask[..n])
        .any(|(v, m)| *m && *v == -9999.0);
    let outcome: ResampleOutcome = if pre.needs_stitch_tin() {
        resample_with(terrain, &grid, &mut w.values, &mut w.resample, options)?
    } else {
        pre
    };
    if masked_nodata {
        out.flags |= flags::MASKED_NODATA;
    }
    if outcome.needs_stitch_tin() && options.stitch_tin {
        out.flags |= flags::STITCH_TIN;
        if outcome.tin_error.is_some() {
            out.flags |= flags::TIN_ERROR;
        }
    }
    if outcome.max_level > 0 {
        out.flags |= flags::PYRAMID_LEVEL;
    }
    out.stitch_segments = outcome.stitch_segments;
    out.level = outcome.max_level;
    // Terrain modifications, evaluated at the sub-grid pixel centres after the resample and the
    // stitch TIN (workstream K).
    if let Some(m) = terrain.modifications.as_deref() {
        m.apply_grid(&grid, &mut w.values[..n]);
    }

    compute_cell_curve(
        &grid,
        &w.values[..n],
        &w.mask[..n],
        area,
        params.table,
        &mut w.cell,
        &mut out.curve,
    );
    set_minimum(&mut out);
    Ok((out, Some(grid)))
}

/// `FacePoints Elevation` as Stage 1 sets it: `-9999` everywhere, then each face with a profile
/// (in face order) writes its first elevation at face point A and its last at face point B.
pub fn facepoints_elevation(area: &Area2D) -> Option<Vec<f32>> {
    let prof = area.faces_profile.as_ref()?;
    let mut out = vec![-9999.0f32; area.facepoints_coordinate.len()];
    for (f, [a, b]) in area.faces_facepoint_indexes.iter().enumerate() {
        let Some(row) = prof.row(f) else { continue };
        if row.is_empty() {
            continue;
        }
        out[*a as usize] = row[0][1];
        out[*b as usize] = row[row.len() - 1][1];
    }
    Some(out)
}

/// The tolerances native reads from the flow-area record (falling back to the area group).
pub fn params_of(area: &Area2D) -> Result<Stage4Params, Stage4Error> {
    let r = area.record.as_ref();
    let a = &area.attributes;
    let vol = r
        .and_then(|r| r.cell_vol_tol)
        .or(a.cell_volume_tolerance)
        .ok_or_else(|| Stage4Error::Input(format!("{}: no Cell Volume Tolerance", area.name)))?;
    let frac = r
        .and_then(|r| r.cell_min_area_fraction)
        .or(a.cell_minimum_area_fraction)
        .ok_or_else(|| {
            Stage4Error::Input(format!("{}: no Cell Minimum Area Fraction", area.name))
        })?;
    if vol < 0.0 || vol.is_nan() || !(0.0..=1.0).contains(&frac) {
        return Err(Stage4Error::Input(format!(
            "{}: invalid tolerances (Cell Volume Tolerance {vol}, Cell Minimum Area Fraction {frac})",
            area.name
        )));
    }
    Ok(Stage4Params {
        table: CellTableParams {
            volume_tolerance: vol,
            min_area_fraction: frac,
        },
        resample: ResampleOptions::default(),
    })
}

/// Run Stage 4 over every cell of `area` (or the first `limit` cells) on the current Rayon pool.
pub fn run_area(
    area: &Area2D,
    terrain: &Terrain,
    limit: Option<usize>,
) -> Result<AreaStage4, Stage4Error> {
    run_area_with(area, terrain, ResampleOptions::default(), limit)
}

/// [`run_area`] with explicit terrain-resampling options (e.g. a non-default Stage 4 stitch-TIN
/// CLR type id via [`ResampleOptions::with_stitch_type_id`]).
pub fn run_area_with(
    area: &Area2D,
    terrain: &Terrain,
    resample: ResampleOptions,
    limit: Option<usize>,
) -> Result<AreaStage4, Stage4Error> {
    let start = Instant::now();
    let mesh = AreaMesh::from_area(area)?;
    let mut params = params_of(area)?;
    params.resample = resample;
    let total = mesh.topology.cell_count();
    let n = limit.map_or(total, |l| l.min(total));
    // Cells are scheduled in chunks of 64 along a Hilbert curve over their centres, so the
    // tiles each worker touches stay close together and the shared tile cache stays small
    // (`RAS_PREPROCESS_CELL_ORDER=id` restores cell-id order). Every cell is computed
    // independently and the results are stored by cell id, so the order changes only how often
    // a tile is decoded, never a value.
    const CHUNK: usize = 64;
    let order = cell_schedule(area, n);
    let computed: Vec<(usize, Result<CellResult, Stage4Error>)> = order
        .into_par_iter()
        .with_min_len(CHUNK)
        .map_init(Worker::default, |w, c| {
            (
                c,
                compute_cell(&mesh, terrain, params, c, w).map(|(r, _)| r),
            )
        })
        .collect();
    let mut results: Vec<Result<CellResult, Stage4Error>> =
        (0..n).map(|_| Ok(CellResult::default())).collect();
    for (c, r) in computed {
        results[c] = r;
    }
    let mut out = pack_results(area, &mesh.topology, results)?;
    out.report.seconds = start.elapsed().as_secs_f64();
    out.report.cache = serde_json::from_str(&terrain.cache_stats().to_json()).unwrap_or_default();
    Ok(out)
}

/// Pack per-cell results (indexed by cell id) into the HDF layout, with the report counts.
pub fn pack_results(
    area: &Area2D,
    topology: &MeshTopology<'_>,
    results: Vec<Result<CellResult, Stage4Error>>,
) -> Result<AreaStage4, Stage4Error> {
    let n = results.len();
    let mut out = AreaStage4 {
        area: area.name.clone(),
        ..Default::default()
    };
    out.volume_info.reserve(n);
    out.surface_area.reserve(n);
    out.minimum_elevation.reserve(n);
    out.cell_flags.reserve(n);
    let mut report = RunReport {
        cells: n,
        threads: rayon::current_num_threads(),
        ..Default::default()
    };
    for (c, r) in results.into_iter().enumerate() {
        let r = r?;
        let start_row = i32::try_from(out.volume_values.len())
            .map_err(|_| Stage4Error::Input("more than i32::MAX volume rows".into()))?;
        out.volume_info
            .push([start_row, r.curve.points.len() as i32]);
        out.volume_values
            .extend(r.curve.points.iter().map(|p| [p.y, p.x]));
        out.surface_area.push(r.surface_area);
        out.minimum_elevation.push(r.minimum_elevation);
        if !topology.is_ghost(c) {
            report.real_cells += 1;
        }
        if r.flags & flags::STITCH_TIN != 0 {
            report.stitch_tin_cells += 1;
            report.stitch_tin_cell_ids.push(c);
        }
        if r.flags & flags::STITCH_TIN != 0 && r.flags & flags::MASKED_NODATA != 0 {
            report.stitch_tin_masked_nodata_cells += 1;
            report.stitch_tin_masked_nodata_cell_ids.push(c);
        }
        if r.flags & flags::PYRAMID_LEVEL != 0 {
            report.pyramid_level_cells += 1;
        }
        if r.flags & flags::NO_DATA != 0 {
            report.no_data_cells += 1;
        }
        out.cell_flags.push(r.flags);
    }
    out.facepoints_elevation = facepoints_elevation(area);
    out.report = report;
    Ok(out)
}

impl AreaStage4 {
    /// Apply the native base clamp (step 8) to packed results computed without it
    /// ([`compute_cell_unclamped`]). Each real cell's first curve elevation is lowered to the
    /// lowest of its faces' `face_minimum_elevation`, with the same operations as
    /// [`compute_cell`], and `Cells Minimum Elevation` and the no-data flags follow. Returns the
    /// number of cells whose first elevation changed.
    pub fn apply_face_clamp(
        &mut self,
        topology: &MeshTopology<'_>,
        face_minimum_elevation: &[f32],
    ) -> Result<usize, Stage4Error> {
        let mut changed = 0usize;
        let mut first = [Point::new(0.0, 0.0)];
        for c in 0..self.volume_info.len() {
            let [start, count] = self.volume_info[c];
            // Ghost cells (and real cells without a ring) have no curve and are never clamped.
            if count <= 0 {
                continue;
            }
            let row = &mut self.volume_values[start as usize];
            first[0] = Point::new(row[1], row[0]);
            let faces = topology
                .cell_faces(c)
                .map_err(|e| Stage4Error::Input(format!("cell {c}: {e}")))?;
            if clamp_to_face_minimum(
                &mut first,
                faces.iter().map(|f| {
                    face_minimum_elevation
                        .get(f[0] as usize)
                        .copied()
                        .unwrap_or(f32::NAN)
                }),
            ) {
                row[0] = first[0].y;
                changed += 1;
            }
            self.minimum_elevation[c] = row[0];
            let fl = &mut self.cell_flags[c];
            *fl &= !flags::NO_DATA;
            if row[0] == f32::MAX {
                *fl |= flags::NO_DATA;
            }
        }
        self.report.no_data_cells = self
            .cell_flags
            .iter()
            .filter(|&&f| f & flags::NO_DATA != 0)
            .count();
        Ok(changed)
    }
}

/// The order in which Stage 4 schedules cells `0..n` (see [`run_area`]).
pub fn cell_schedule(area: &Area2D, n: usize) -> Vec<usize> {
    let id_order = std::env::var("RAS_PREPROCESS_CELL_ORDER")
        .is_ok_and(|v| v.trim().eq_ignore_ascii_case("id"));
    let centers = &area.cells_center_coordinate;
    if id_order || centers.len() < n || n < 2 {
        return (0..n).collect();
    }
    let (mut x0, mut y0, mut x1, mut y1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
    for c in &centers[..n] {
        if c[0].is_finite() && c[1].is_finite() {
            x0 = x0.min(c[0]);
            y0 = y0.min(c[1]);
            x1 = x1.max(c[0]);
            y1 = y1.max(c[1]);
        }
    }
    let span = (x1 - x0).max(y1 - y0);
    if !(span > 0.0) {
        return (0..n).collect();
    }
    const SIDE: u32 = 1 << 16;
    let scale = (SIDE - 1) as f64 / span;
    let mut keyed: Vec<(u64, usize)> = (0..n)
        .map(|i| {
            let c = centers[i];
            let q = |v: f64, o: f64| {
                if v.is_finite() {
                    ((v - o) * scale).clamp(0.0, (SIDE - 1) as f64) as u32
                } else {
                    0
                }
            };
            (hilbert_index(SIDE, q(c[0], x0), q(c[1], y0)), i)
        })
        .collect();
    keyed.sort_unstable();
    keyed.into_iter().map(|(_, i)| i).collect()
}

/// Position of `(x, y)` on the Hilbert curve filling a `side`×`side` grid (`side` a power of 2).
pub fn hilbert_index(side: u32, mut x: u32, mut y: u32) -> u64 {
    let mut d = 0u64;
    let mut s = side / 2;
    while s > 0 {
        let rx = u32::from(x & s > 0);
        let ry = u32::from(y & s > 0);
        d += u64::from(s) * u64::from(s) * u64::from((3 * rx) ^ ry);
        if ry == 0 {
            if rx == 1 {
                x = side - 1 - x;
                y = side - 1 - y;
            }
            std::mem::swap(&mut x, &mut y);
        }
        s /= 2;
    }
    d
}
