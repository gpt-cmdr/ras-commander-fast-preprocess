//! ras-commander-fast-preprocess: an **experimental** HEC-RAS geometry preprocessor in Rust.
//! Not for regulatory use.
//!
//! This umbrella crate re-exports the engine's library crates. Most users want the
//! `ras-preprocess` command-line tool from `ras-commander-fast-preprocess-cli`, which applies
//! the qualified scope: it refuses, before writing anything, every geometry component whose
//! output has not been shown equal to native HEC-RAS (see the repository's
//! `docs/known-gaps.md`). The library crates below do not apply that scope on their own.
//!
//! - [`core`]: I/O-free 2D hydraulic math (Stage 3 face property tables and kernels).
//! - [`hdf`]: geometry HDF reading and component detection.
//! - [`terrain`]: terrain and classification raster access.
//! - [`stage4`]: Stage 1, 2 and 4 pipelines (face profiles, classification layers, cell
//!   elevation-volume tables) and terrain modifications.
//! - [`xs`]: 1D cross-section tables and solver connectivity (HEC-RAS 7.0.2).
//! - [`pipes`]: HEC-RAS 7.0.2 pipe-network tables.
//! - [`structures`]: 2D-structure connectivity tables.

pub use ras_commander_fast_preprocess_core as core;
pub use ras_commander_fast_preprocess_hdf as hdf;
pub use ras_commander_fast_preprocess_pipes as pipes;
pub use ras_commander_fast_preprocess_stage4 as stage4;
pub use ras_commander_fast_preprocess_structures as structures;
pub use ras_commander_fast_preprocess_terrain as terrain;
pub use ras_commander_fast_preprocess_xs as xs;
