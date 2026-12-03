//! Time the whole-geometry 1D tables: `time_tables HDF [TEXT_GEOMETRY] [REPEATS]`.
//!
//! Prints one JSON line: geometry read time, the best and median `tables` time over the
//! repeats on the current rayon pool (`RAYON_NUM_THREADS` sets its size), the per-component
//! single-thread times, the section count and whether the geometry was refused. A refused
//! geometry still evaluates every section, cell and junction before it is refused, except that
//! sections refused for an authored input stop at that check.

use std::time::Instant;

use ras_commander_fast_preprocess_xs::{
    PowerBody, SliceEvaluator, cross_section_rows, junction_cell_rows, junction_layouts,
    reach_cell_rows, read_geometry, set_power_body, storage_properties, tables,
};

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    set_power_body(PowerBody::L9);
    let started = Instant::now();
    let hdf = ras_commander_fast_preprocess_hdf::GeometryHdf::open(&args[1])?;
    let geometry = read_geometry(&hdf)?;
    let read = started.elapsed().as_secs_f64();
    let layouts = match args.get(2).filter(|a| !a.is_empty() && *a != "-") {
        Some(path) => Some(junction_layouts(&std::fs::read_to_string(path)?)?),
        None => None,
    };
    let repeats: usize = args.get(3).map_or(Ok(5), |r| r.parse())?;
    let mut times = Vec::new();
    let mut refused = None;
    for _ in 0..repeats {
        let t = Instant::now();
        let result = tables(&geometry, layouts.as_deref());
        times.push(t.elapsed().as_secs_f64());
        refused = Some(
            result
                .err()
                .map(|e| e.to_string().chars().take(80).collect::<String>()),
        );
    }
    times.sort_by(f64::total_cmp);

    // Serial per-component times.
    let sections = &geometry.sections;
    let t = Instant::now();
    let mut ok = 0usize;
    for s in sections {
        ok += usize::from(cross_section_rows(s).is_ok());
    }
    let htab = t.elapsed().as_secs_f64();
    let t = Instant::now();
    for s in sections {
        if let (Ok(grid), Ok(e)) = (
            ras_commander_fast_preprocess_xs::flow_grid(s),
            SliceEvaluator::new(s),
        ) {
            let _ = e.rows(&grid[1..]);
        }
    }
    let slices = t.elapsed().as_secs_f64();
    let t = Instant::now();
    for s in sections {
        let _ = storage_properties(s);
    }
    let properties = t.elapsed().as_secs_f64();
    let t = Instant::now();
    for pair in sections.windows(2).filter(|p| p[0].reach == p[1].reach) {
        let _ = reach_cell_rows(&pair[0], &pair[1]);
    }
    let cells = t.elapsed().as_secs_f64();
    let t = Instant::now();
    for layout in layouts.iter().flatten() {
        let _ = junction_cell_rows(&geometry, layout);
    }
    let junctions = t.elapsed().as_secs_f64();
    println!(
        "{}",
        serde_json::json!({
            "input": args[1], "sections": sections.len(), "htab_sections_computed": ok,
            "threads": rayon::current_num_threads(), "read_geometry_s": read,
            "tables_best_s": times[0], "tables_median_s": times[times.len() / 2], "repeats": repeats,
            "refused": refused.flatten(),
            "serial_s": {"htab": htab, "slices": slices, "elv": properties, "reach_cells": cells,
                         "junction_cells": junctions,
                         "total": htab + slices + properties + cells + junctions},
        })
    );
    Ok(())
}
