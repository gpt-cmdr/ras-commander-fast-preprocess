//! Diagnostic (workstream Q): which CLR runtime type ids t, through K(t), make
//! one or more cells' Stage 4 curves bitwise with the native `Cells Volume Elevation` rows.
//! `cell_typeid_search <g.hdf> <t_from> <t_to> <cell> [cell...]`: prints, per t in
//! `[t_from, t_to)`, which of the listed cells are bitwise.
use ras_commander_fast_preprocess_hdf::{AreaParts, GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::pipeline::{AreaMesh, Worker, compute_cell, params_of};
use ras_commander_fast_preprocess_stage4::resample::{ResampleOptions, segment_hash_type_constant};
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = GeometryHdf::open(&a[1]).unwrap();
    let from: u32 = a[2].parse().unwrap();
    let to: u32 = a[3].parse().unwrap();
    let cells: Vec<usize> = a[4..].iter().map(|s| s.parse().unwrap()).collect();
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
    let native: Vec<Vec<(u32, u32)>> = cells
        .iter()
        .map(|&c| {
            area.cells_volume_elevation
                .as_ref()
                .unwrap()
                .row(c)
                .unwrap()
                .iter()
                .map(|q| (q[0].to_bits(), q[1].to_bits()))
                .collect()
        })
        .collect();
    let tf = area.attributes.terrain_filename.clone().unwrap();
    let terrain = Terrain::open(
        &resolve_terrain_hdf(std::path::Path::new(&a[1]), &tf).unwrap(),
        DEFAULT_CACHE_BYTES,
    )
    .unwrap();
    let mesh = AreaMesh::from_area(&area).unwrap();
    let base = params_of(&area).unwrap();
    let mut w = Worker::default();
    let mut all = Vec::new();
    for t in from..to {
        let mut p = base;
        p.resample = ResampleOptions {
            segment_hash_mix: segment_hash_type_constant(t),
            ..ResampleOptions::default()
        };
        let hits: Vec<bool> = cells
            .iter()
            .zip(&native)
            .map(|(&c, nb)| {
                let r = compute_cell(&mesh, &terrain, p, c, &mut w).unwrap().0;
                let bits: Vec<(u32, u32)> = r
                    .curve
                    .points
                    .iter()
                    .map(|q| (q.y.to_bits(), q.x.to_bits()))
                    .collect();
                &bits == nb
            })
            .collect();
        let s: String = hits.iter().map(|h| if *h { '=' } else { '.' }).collect();
        println!(
            "t {t:4} K {:#010x} {s}",
            segment_hash_type_constant(t) as u32
        );
        if hits.iter().all(|h| *h) {
            all.push(t);
        }
    }
    println!("t with every listed cell bitwise: {all:?}");
}
