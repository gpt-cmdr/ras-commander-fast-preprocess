//! Diagnostic (workstream Q): fit the CLR runtime type id t of the native segment type to
//! a native oracle. Every stitch-TIN cell whose Stage 4 curve depends on the stitch-edge order is
//! found (several hash mixes are tried), and for each t in `[t_from, t_to)` the tool counts how
//! many of those cells are bitwise with the oracle's `Cells Volume Elevation` rows.
//!
//! ```text
//! typeid_fit <g.oracle.hdf> <t_from> <t_to> [out.json]
//! ```
use std::path::PathBuf;

use ras_commander_fast_preprocess_hdf::{AreaParts, GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::pipeline::{
    AreaMesh, Worker, compute_cell, flags, params_of,
};
use ras_commander_fast_preprocess_stage4::resample::{ResampleOptions, segment_hash_type_constant};
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain};
use rayon::prelude::*;
use serde_json::json;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let g_path = PathBuf::from(&args[1]);
    let from: u32 = args[2].parse().unwrap();
    let to: u32 = args[3].parse().unwrap();
    let g = GeometryHdf::open(&g_path).unwrap();
    let mut areas = Vec::new();
    for name in g.area_names().unwrap() {
        let area = g
            .read_area_parts(
                Some(&name),
                AreaParts {
                    face_profiles: false,
                    face_tables: false,
                    cell_tables: true,
                },
            )
            .unwrap();
        let Some(cve) = area.cells_volume_elevation.as_ref() else {
            continue;
        };
        let tf = area.attributes.terrain_filename.clone().unwrap();
        let terrain = Terrain::open(
            &resolve_terrain_hdf(&g_path, &tf).unwrap(),
            DEFAULT_CACHE_BYTES,
        )
        .unwrap();
        let mesh = AreaMesh::from_area(&area).unwrap();
        let base = params_of(&area).unwrap();
        let n = mesh.topology.cell_count();
        let native = |c: usize| -> Vec<(u32, u32)> {
            cve.row(c)
                .map(|r| r.iter().map(|q| (q[0].to_bits(), q[1].to_bits())).collect())
                .unwrap_or_default()
        };
        let run = |cells: &[usize], mix: i32| -> Vec<(Vec<(u32, u32)>, u8)> {
            let mut p = base;
            p.resample = ResampleOptions {
                segment_hash_mix: mix,
                ..ResampleOptions::default()
            };
            cells
                .par_iter()
                .map_init(Worker::default, |w, &c| {
                    let r = compute_cell(&mesh, &terrain, p, c, w).unwrap().0;
                    (
                        r.curve
                            .points
                            .iter()
                            .map(|q| (q.y.to_bits(), q.x.to_bits()))
                            .collect(),
                        r.flags,
                    )
                })
                .collect()
        };
        let all: Vec<usize> = (0..n).collect();
        let k7 = run(&all, segment_hash_type_constant(7));
        let tin: Vec<usize> = all
            .iter()
            .copied()
            .filter(|&c| k7[c].1 & flags::STITCH_TIN != 0)
            .collect();
        let k7_differ: Vec<usize> = tin
            .iter()
            .copied()
            .filter(|&c| k7[c].0 != native(c))
            .collect();
        // Order-sensitive: some mix gives another curve.
        let mut sensitive = std::collections::BTreeSet::new();
        for mix in [
            0i32,
            16,
            -1,
            i32::MIN,
            0x5a5a_5a5a,
            0x1234_5678,
            segment_hash_type_constant(9),
            segment_hash_type_constant(0),
        ] {
            let v = run(&tin, mix);
            for (i, &c) in tin.iter().enumerate() {
                if v[i].0 != k7[c].0 {
                    sensitive.insert(c);
                }
            }
        }
        let sensitive: Vec<usize> = sensitive.into_iter().collect();
        let mut per_t = Vec::new();
        let mut best = Vec::new();
        for t in from..to {
            let v = run(&sensitive, segment_hash_type_constant(t));
            let bad: Vec<usize> = sensitive
                .iter()
                .enumerate()
                .filter(|(i, c)| v[*i].0 != native(**c))
                .map(|(_, c)| *c)
                .collect();
            if bad.is_empty() {
                best.push(t);
            }
            per_t.push(json!({"t": t, "bitwise": sensitive.len() - bad.len(), "differ": bad}));
        }
        println!(
            "{name}: {} cells, {} stitch-TIN, {} order-sensitive {:?}; K(7) differs on {:?}; t all bitwise: {:?}",
            n,
            tin.len(),
            sensitive.len(),
            &sensitive[..sensitive.len().min(20)],
            k7_differ,
            best
        );
        areas.push(json!({"area": name, "cells": n, "stitch_tin_cells": tin.len(), "order_sensitive": sensitive,
                          "k7_differ": k7_differ, "t_all_bitwise": best, "per_t": per_t}));
    }
    let out = json!({"geometry": g_path.display().to_string(), "areas": areas});
    if let Some(p) = args.get(4) {
        std::fs::write(p, serde_json::to_string_pretty(&out).unwrap()).unwrap();
    }
}
