//! Diagnostic (workstream M): which stitch-segment hash mixes (the CLR type id XORed into
//! `ValueType.GetHashCode`) reproduce one cell's native `Cells Volume Elevation` row.
//! `cell_mix_search <g.hdf> <cell> <from> <to>`: prints each mix in `[from, to)` that is bitwise,
//! and a summary of the distinct curves seen.
use ras_commander_fast_preprocess_hdf::{AreaParts, GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::pipeline::{AreaMesh, Worker, compute_cell, params_of};
use ras_commander_fast_preprocess_stage4::resample::ResampleOptions;
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = GeometryHdf::open(&a[1]).unwrap();
    let cell: usize = a[2].parse().unwrap();
    let from: i64 = a[3].parse().unwrap();
    let to: i64 = a[4].parse().unwrap();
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
    let native = area
        .cells_volume_elevation
        .as_ref()
        .unwrap()
        .row(cell)
        .unwrap()
        .to_vec();
    let tf = area.attributes.terrain_filename.clone().unwrap();
    let terrain = Terrain::open(
        &resolve_terrain_hdf(std::path::Path::new(&a[1]), &tf).unwrap(),
        DEFAULT_CACHE_BYTES,
    )
    .unwrap();
    let mesh = AreaMesh::from_area(&area).unwrap();
    let base = params_of(&area).unwrap();
    let mut w = Worker::default();
    let mut distinct: Vec<(Vec<(u32, u32)>, i64, usize)> = Vec::new();
    let mut hits = 0;
    for mix in from..to {
        let mut p = base;
        p.resample = ResampleOptions {
            segment_hash_mix: mix as i32,
            ..ResampleOptions::default()
        };
        let r = compute_cell(&mesh, &terrain, p, cell, &mut w).unwrap().0;
        let bits: Vec<(u32, u32)> = r
            .curve
            .points
            .iter()
            .map(|q| (q.y.to_bits(), q.x.to_bits()))
            .collect();
        let nb: Vec<(u32, u32)> = native
            .iter()
            .map(|q| (q[0].to_bits(), q[1].to_bits()))
            .collect();
        if bits == nb {
            hits += 1;
            if hits <= 20 {
                println!("mix {mix} reproduces native cell {cell}");
            }
        }
        match distinct.iter_mut().find(|d| d.0 == bits) {
            Some(d) => d.2 += 1,
            None => distinct.push((bits, mix, 1)),
        }
    }
    println!(
        "{hits} of {} mixes bitwise; {} distinct curves:",
        to - from,
        distinct.len()
    );
    let nb: Vec<(u32, u32)> = native
        .iter()
        .map(|q| (q[0].to_bits(), q[1].to_bits()))
        .collect();
    for (b, first, n) in &distinct {
        let maxd = b
            .iter()
            .zip(&nb)
            .map(|(x, y)| {
                (f32::from_bits(x.0) - f32::from_bits(y.0))
                    .abs()
                    .max((f32::from_bits(x.1) - f32::from_bits(y.1)).abs() / 1000.0)
            })
            .fold(0.0f32, f32::max);
        println!(
            "  first mix {first}: {n} mixes, {} rows (native {}), max |dz| or |dV|/1000 {maxd}",
            b.len(),
            nb.len()
        );
    }
}
