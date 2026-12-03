//! Clipper 6 integer polygon clipping, ported unchanged from `ras-commander-fast-map`
//! (`src/boundary_clip_legacy`, gpt-cmdr; base: solidmesh-clipper 0.2.0, Lars Brubaker,
//! BSD-2-Clause, from Angus Johnson's Clipper 6.4.2, Boost Software License 1.0).
//! The only change is a local `IntPoint` in place of `clipper2_rust::Point64`.
//! Terrain modifications use it for the union step of the polygon footprint buffer
//! ([`super::buffer`]).
#![allow(dead_code, clippy::all)]
mod clipper_base;
mod engine;
mod horizontals;
mod intersections;
mod joins;
mod out_polys;
mod poly_tree;
mod statics;
mod types;
pub(crate) use engine::Clipper;
pub(crate) use statics::area;
pub(crate) use types::{ClipType, IntPoint, Path, Paths, PolyFillType, PolyType};
