//! Diagnostic (workstream Q): for each listed cell, the sub-grid pixels whose value changes
//! between two stitch-edge hash type ids, and whether each curve is bitwise with the oracle.
//! `stitch_cell_pixels <g.oracle.hdf> <t_a> <t_b> <cell> [cell...]`
use ras_commander_fast_preprocess_core::stitch_tin::native_segment_hash;
use ras_commander_fast_preprocess_hdf::{AreaParts, GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::pipeline::{AreaMesh, Worker, compute_cell, params_of};
use ras_commander_fast_preprocess_stage4::resample::{ResampleOptions, segment_hash_type_constant};
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = GeometryHdf::open(&a[1]).unwrap();
    let ta: u32 = a[2].parse().unwrap();
    let tb: u32 = a[3].parse().unwrap();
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
    let tf = area.attributes.terrain_filename.clone().unwrap();
    let terrain = Terrain::open(
        &resolve_terrain_hdf(std::path::Path::new(&a[1]), &tf).unwrap(),
        DEFAULT_CACHE_BYTES,
    )
    .unwrap();
    let mesh = AreaMesh::from_area(&area).unwrap();
    let base = params_of(&area).unwrap();
    let cve = area.cells_volume_elevation.as_ref().unwrap();
    for &c in &cells {
        let native: Vec<[f32; 2]> = cve.row(c).unwrap().to_vec();
        let mut out = Vec::new();
        for t in [ta, tb] {
            let mut p = base;
            p.resample = ResampleOptions {
                segment_hash_mix: segment_hash_type_constant(t),
                ..ResampleOptions::default()
            };
            let mut w = Worker::default();
            let (r, grid) = compute_cell(&mesh, &terrain, p, c, &mut w).unwrap();
            let grid = grid.unwrap();
            let n = grid.cell_count();
            let segs = w_stitches(&w);
            let mut hashes: Vec<i32> = segs.iter().map(|s| native_segment_hash(s, 0)).collect();
            hashes.sort();
            hashes.dedup();
            let bitwise = r.curve.points.len() == native.len()
                && r.curve.points.iter().zip(&native).all(|(q, nv)| {
                    q.y.to_bits() == nv[0].to_bits() && q.x.to_bits() == nv[1].to_bits()
                });
            out.push((
                t,
                w.values()[..n].to_vec(),
                w.mask()[..n].to_vec(),
                grid,
                r,
                bitwise,
                segs.len(),
                hashes.len(),
            ));
        }
        let (ref va, ref ma, ref grid, ref ra) = (&out[0].1, &out[0].2, &out[0].3, &out[0].4);
        let vb = &out[1].1;
        let mut diff_in = 0;
        let mut diff_out = 0;
        let mut maxd = 0f32;
        let mut first = Vec::new();
        for i in 0..va.len() {
            if va[i].to_bits() != vb[i].to_bits() {
                if ma[i] {
                    diff_in += 1;
                    maxd = maxd.max((va[i] - vb[i]).abs());
                    if first.len() < 6 {
                        let (r, cc) = (i / grid.cols as usize, i % grid.cols as usize);
                        first.push(format!("({r},{cc}) {} vs {}", va[i], vb[i]));
                    }
                } else {
                    diff_out += 1;
                }
            }
        }
        println!(
            "cell {c}: grid {}x{} pixel {:.3}; {} stitch edges, {} distinct x-hashes; flags {}; \
             t={} bitwise {}, t={} bitwise {}; masked pixels differing {diff_in} (outside mask {diff_out}), max |dz| {maxd}; {:?}",
            grid.rows,
            grid.cols,
            grid.cell_size,
            out[0].6,
            out[0].7,
            ra.flags,
            out[0].0,
            out[0].5,
            out[1].0,
            out[1].5,
            first
        );
        let nb = &out[1].4;
        for (i, (p, q)) in ra.curve.points.iter().zip(&nb.curve.points).enumerate() {
            if p.x != q.x || p.y != q.y {
                println!(
                    "   row {i}: z {} V t{}={} t{}={} native V {}",
                    p.y,
                    out[0].0,
                    p.x,
                    out[1].0,
                    q.x,
                    native.get(i).map_or(f32::NAN, |v| v[1])
                );
            }
        }
    }
}

fn w_stitches(w: &Worker) -> Vec<ras_commander_fast_preprocess_core::stitch_tin::StitchSegment> {
    w.stitches().to_vec()
}
