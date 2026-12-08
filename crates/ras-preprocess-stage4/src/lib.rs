//! Native HEC-RAS 7.0.1 Stage 4 ("Processing 2D Cells (4/4)"): per-cell elevationâ€“volume
//! tables, surface areas and minimum elevations, from the mesh, the stored Stage 3 face minima
//! and the registered terrain.
//!
//! - [`terrain`]: the RAS Mapper terrain model (sources, pyramid levels, tile/perimeter/mask
//!   rows) over a shared byte-bounded tile cache.
//! - [`resample`]: native the native routine onto a cell sub-grid.
//! - [`pipeline`]: the Rayon-parallel, deterministic cell loop.
//! - [`output`]: the separate HDF5 result file (never the input geometry).

mod boundary;
/// Direct single-row reads of row-chunked `Terrain.hdf` datasets (workstream H).
pub mod chunk_rows;
pub mod connection_hdf;
pub mod geometry_hdf;
pub mod h5write;
/// Per-phase wall time and process read counters (workstream H).
pub mod ioprof;
/// Terrain modifications across faces: Stage 1 obstruction and the native TIN rules (workstream L).
pub mod mods;
pub mod output;
pub mod parity;
pub mod pipeline;
pub mod resample;
pub mod scaffold;
/// Native Stage 1 face profiles (workstream D).
pub mod stage1;
pub mod stage1_eval;
/// Stage 1 sampling and the Stage 4 cell loop in one terrain sweep (workstream I).
pub mod sweep;
pub mod terrain;

pub use pipeline::{
    AreaStage4, CellResult, RunReport, Stage4Error, Stage4Params, run_area, run_area_with,
};
pub use sweep::{run_area_stages_1_and_4, run_area_stages_1_and_4_with};
pub use terrain::{Terrain, TerrainError};

/// Default tile-cache budget: 1 GiB of decoded tiles (about 3,200 256Â² tiles).
pub const DEFAULT_CACHE_BYTES: u64 = 1 << 30;

pub mod river_hdf;

pub mod inline_hdf;
pub mod lateral_hdf;
