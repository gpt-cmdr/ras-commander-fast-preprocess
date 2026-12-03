//! Stitch TIN diagnostics for one geometry: which cells native resamples through a stitch TIN,
//! how many pixels the TIN writes, whether the cell's Stage 4 curve changes because of it, and
//! whether the curve depends on the stitch-edge order (the.NET type id mixed into the edge
//! hash is not observable, so several values are tried).
//!
//! ```text
//! cargo run --release -p ras-preprocess-stage4 --example stitch_tin_report -- <g.hdf> [out.json]
//! ```

use std::path::PathBuf;

use ras_commander_fast_preprocess_hdf::{GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::pipeline::{
    AreaMesh, Worker, compute_cell, flags, params_of,
};
use ras_commander_fast_preprocess_stage4::resample::ResampleOptions;
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain};
use rayon::prelude::*;
use serde_json::json;

fn curve_bits(r: &ras_commander_fast_preprocess_stage4::CellResult) -> Vec<(u32, u32)> {
    r.curve
        .points
        .iter()
        .map(|p| (p.x.to_bits(), p.y.to_bits()))
        .collect()
}

fn main() {
    let args: Vec<PathBuf> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    let Some(g_path) = args.first() else {
        eprintln!("usage: stitch_tin_report <g.hdf> [out.json]");
        std::process::exit(2);
    };
    let g = GeometryHdf::open(g_path).unwrap();
    let mut areas = Vec::new();
    for name in g.area_names().unwrap() {
        let area = g.read_area(Some(&name)).unwrap();
        let tf = area
            .attributes
            .terrain_filename
            .clone()
            .expect("Terrain Filename");
        let terrain = Terrain::open(
            &resolve_terrain_hdf(g_path, &tf).unwrap(),
            DEFAULT_CACHE_BYTES,
        )
        .unwrap();
        let mesh = AreaMesh::from_area(&area).unwrap();
        let base = params_of(&area).unwrap();
        let n = mesh.topology.cell_count();
        let run = |opts: ResampleOptions| -> Vec<ras_commander_fast_preprocess_stage4::CellResult> {
            let mut p = base;
            p.resample = opts;
            (0..n)
                .into_par_iter()
                .map_init(Worker::default, |w, c| {
                    compute_cell(&mesh, &terrain, p, c, w).unwrap().0
                })
                .collect()
        };
        let native = run(ResampleOptions::default());
        let off = run(ResampleOptions {
            stitch_tin: false,
            ..ResampleOptions::default()
        });
        let tin_cells: Vec<usize> = (0..n)
            .filter(|&c| native[c].flags & flags::STITCH_TIN != 0)
            .collect();
        let errors: Vec<usize> = (0..n)
            .filter(|&c| native[c].flags & flags::TIN_ERROR != 0)
            .collect();
        let changed_by_tin: Vec<usize> = tin_cells
            .iter()
            .copied()
            .filter(|&c| curve_bits(&native[c]) != curve_bits(&off[c]))
            .collect();
        let mut order = Vec::new();
        for mix in [0x0000_1234i32, 0x5a5a_5a5a, -1, i32::MIN] {
            let v = run(ResampleOptions {
                segment_hash_mix: mix,
                ..ResampleOptions::default()
            });
            let differ: Vec<usize> = tin_cells
                .iter()
                .copied()
                .filter(|&c| curve_bits(&native[c]) != curve_bits(&v[c]))
                .collect();
            order.push(json!({"segment_hash_mix": mix, "cells_differing_from_mix_0": differ}));
        }
        let masked: Vec<usize> = tin_cells
            .iter()
            .copied()
            .filter(|&c| native[c].flags & flags::MASKED_NODATA != 0)
            .collect();
        areas.push(json!({
            "area": name,
            "cells": n,
            "stitch_tin_cells": tin_cells.len(),
            "stitch_tin_cells_with_masked_nodata": masked,
            "tin_build_errors": errors,
            "cells_whose_curve_the_tin_changes": changed_by_tin,
            "max_stitch_segments": tin_cells.iter().map(|&c| native[c].stitch_segments).max(),
            "edge_order_sensitivity": order,
        }));
    }
    let out = json!({"geometry": g_path.display().to_string(), "areas": areas});
    let text = serde_json::to_string_pretty(&out).unwrap();
    if let Some(p) = args.get(1) {
        std::fs::write(p, &text).unwrap();
    }
    println!("{text}");
}
