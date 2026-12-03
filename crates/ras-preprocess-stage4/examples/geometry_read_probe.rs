//! Diagnostic (workstream H): time `GeometryHdf::read_area_parts` with process read counters.
//! `cargo run --release -p ras-preprocess-stage4 --example geometry_read_probe -- <g.hdf> <all|topology> [threads]`
//! `RAS_PREPROCESS_HDF_PARALLEL=0` disables chunk-parallel decompression of large datasets.
use ras_commander_fast_preprocess_hdf::{AreaParts, GeometryHdf};
use ras_commander_fast_preprocess_stage4::ioprof::PhaseTimer;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let parts = if a.get(2).map(String::as_str) == Some("topology") {
        AreaParts::TOPOLOGY
    } else {
        AreaParts::ALL
    };
    let threads: usize = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(0);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    let ph = PhaseTimer::start("geometry_read");
    let g = GeometryHdf::open(&a[1]).unwrap();
    let area = pool.install(|| g.read_area_parts(None, parts)).unwrap();
    let p = ph.finish(None);
    println!(
        "{}",
        serde_json::json!({
            "geometry": a[1], "parts": a.get(2), "threads": pool.current_num_threads(),
            "parallel_env": std::env::var("RAS_PREPROCESS_HDF_PARALLEL").ok(),
            "cells": area.cells_center_coordinate.len(), "faces": area.faces_facepoint_indexes.len(),
            "phase": p,
        })
    );
}
