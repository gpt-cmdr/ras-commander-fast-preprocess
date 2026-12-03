//! Workstream Q: the stitch-TIN cells whose Stage 4 curve depends on the stitch-edge order,
//! against their native HEC-RAS 7.0.1 oracles. Each must be bitwise with the default
//! `NATIVE_SEGMENT_HASH_MIX` (K(9)); K(7) breaks the four Vermilion cells listed.
//!
//! Oracles (the tests skip when absent):
//! - `RAS_PREPROCESS_ENDMC_VE` (default a local work folder),
//!   the EnDMC LWI Vermilion g09 Mapper recompute;
//! - `RAS_PREPROCESS_Q_SAFB`, default `usgs-safb/src/SAFB_RAS2D.g01.L.oracle.hdf` under
//!   `FAST_PREPROCESS_ORACLE_ROOT` (default a local work folder).

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

#[path = "../../../test-support/oracle_root.rs"]
mod oracle_root;

use ras_commander_fast_preprocess_hdf::{AreaParts, GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::pipeline::{AreaMesh, Worker, compute_cell, params_of};
use ras_commander_fast_preprocess_stage4::resample::{
    NATIVE_SEGMENT_HASH_MIX, ResampleOptions, segment_hash_type_constant,
};
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain};

fn path(var: &str, default: &str) -> Option<PathBuf> {
    let p = PathBuf::from(std::env::var(var).unwrap_or_else(|_| default.into()));
    if !p.exists() {
        fixture_policy::missing(format_args!("{} not found", p.display()));
        return None;
    }
    Some(p)
}

/// The cells of `cells` whose curve under `mix` is bitwise with the oracle.
fn bitwise_cells(oracle: &PathBuf, cells: &[usize], mix: i32) -> Vec<usize> {
    let g = GeometryHdf::open(oracle).unwrap();
    let area = g
        .read_area_parts(
            None,
            AreaParts {
                face_profiles: false,
                face_tables: false,
                cell_tables: true,
            },
        )
        .unwrap();
    let tf = area.attributes.terrain_filename.clone().unwrap();
    let terrain = Terrain::open(
        &resolve_terrain_hdf(oracle, &tf).unwrap(),
        DEFAULT_CACHE_BYTES,
    )
    .unwrap();
    let mesh = AreaMesh::from_area(&area).unwrap();
    let mut p = params_of(&area).unwrap();
    p.resample = ResampleOptions {
        segment_hash_mix: mix,
        ..ResampleOptions::default()
    };
    let native = area.cells_volume_elevation.as_ref().unwrap();
    let mut w = Worker::default();
    cells
        .iter()
        .copied()
        .filter(|&c| {
            let r = compute_cell(&mesh, &terrain, p, c, &mut w).unwrap().0;
            let n = native.row(c).unwrap();
            r.curve.points.len() == n.len()
                && r.curve.points.iter().zip(n).all(|(q, v)| {
                    q.y.to_bits() == v[0].to_bits() && q.x.to_bits() == v[1].to_bits()
                })
        })
        .collect()
}

#[test]
fn vermilion_order_sensitive_stitch_cells_are_bitwise() {
    let Some(o) = path(
        "RAS_PREPROCESS_ENDMC_VE",
        r"<fixture root: set the environment variable>",
    ) else {
        return;
    };
    let cells = [106323, 142576, 149088, 269708, 272827, 272989];
    assert_eq!(bitwise_cells(&o, &cells, NATIVE_SEGMENT_HASH_MIX), cells);
    // With fast-map's export value K(7) only 142576 and 272989 are bitwise.
    assert_eq!(
        bitwise_cells(&o, &cells, segment_hash_type_constant(7)),
        [142576, 272989]
    );
}

#[test]
fn scott_afb_cell_7808_is_bitwise() {
    let safb = oracle_root::oracle_path(r"usgs-safb\src\SAFB_RAS2D.g01.L.oracle.hdf");
    let Some(o) = path("RAS_PREPROCESS_Q_SAFB", &safb.to_string_lossy()) else {
        return;
    };
    assert_eq!(bitwise_cells(&o, &[7808], NATIVE_SEGMENT_HASH_MIX), [7808]);
}
