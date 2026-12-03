//! Profiling probe for Stage 2 point sampling: splits the cost into HDF open/read, layer open,
//! cold raster reads (tile decode), warm raster lookups, classification polygons and regions.
//!
//! ```text
//! cargo run --release -p ras-preprocess-terrain --example stage2_probe -- <geometry.hdf>
//! ```

use std::path::{Path, PathBuf};
use std::time::Instant;

use ras_commander_fast_preprocess_core::landcover::{RegionPolygon, face_chord_midpoint};
use ras_commander_fast_preprocess_hdf::landcover::resolve_relative;
use ras_commander_fast_preprocess_hdf::{AttrValue, GeometryHdf};
use ras_commander_fast_preprocess_terrain::classification_raster::ClassRaster;
use ras_commander_fast_preprocess_terrain::stage2::AssociationLayer;

fn main() {
    let hdf = PathBuf::from(
        std::env::args()
            .nth(1)
            .expect("usage: stage2_probe <geometry.hdf>"),
    );
    let t = Instant::now();
    let g = GeometryHdf::open(&hdf).unwrap();
    let t_open = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let a = g.read_area(None).unwrap();
    let t_area = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let cal = g.land_cover_calibration().unwrap();
    let t_cal = t.elapsed().as_secs_f64();
    println!("geometry open {t_open:.4}s, read_area {t_area:.4}s, calibration {t_cal:.4}s");
    let fp = &a.facepoints_coordinate;
    let mut pts: Vec<[f64; 2]> = a
        .faces_facepoint_indexes
        .iter()
        .map(|f| face_chord_midpoint(fp[f[0] as usize], fp[f[1] as usize]))
        .collect();
    pts.extend_from_slice(&a.cells_center_coordinate);
    println!("points {}", pts.len());

    let dir = hdf.parent().unwrap().to_path_buf();
    let attrs = g
        .file()
        .group("Geometry")
        .ok()
        .and_then(|gr| gr.attributes().ok())
        .map(|at| ras_commander_fast_preprocess_hdf::attrs::decode_attributes(&at))
        .unwrap_or_default();
    for (k, v) in &attrs {
        if !k.ends_with(" Filename") {
            continue;
        }
        let Some(rel) = v.as_str().filter(|s| !s.trim().is_empty()) else {
            continue;
        };
        let p = resolve_relative(&dir, rel);
        if !p.is_file() || !p.extension().is_some_and(|e| e.eq_ignore_ascii_case("hdf")) {
            continue;
        }
        let t = Instant::now();
        let Ok(layer) = AssociationLayer::open(&p) else {
            continue;
        };
        let t_open = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let mut s = 0i64;
        for q in &pts {
            s += layer.classify(q[0], q[1]).unwrap() as i64;
        }
        let cold = t.elapsed().as_secs_f64();
        let t = Instant::now();
        for q in &pts {
            s += layer.classify(q[0], q[1]).unwrap() as i64;
        }
        let warm = t.elapsed().as_secs_f64();
        println!(
            "{k}: {} open {t_open:.4}s classify cold {cold:.4}s warm {warm:.4}s ({s})",
            p.display()
        );
        let plain: Vec<&ras_commander_fast_preprocess_terrain::stage2::PlainLayer> = match &layer {
            AssociationLayer::Plain(p) => vec![p],
            AssociationLayer::Merged { a, b, .. } => {
                std::iter::once(a.as_ref()).chain(b.as_deref()).collect()
            }
        };
        for pl in plain {
            let verts: usize = pl
                .layer
                .polygons
                .iter()
                .map(|(p, _)| p.rings.iter().map(Vec::len).sum::<usize>())
                .sum();
            let t = Instant::now();
            let mut hits = 0;
            for q in &pts {
                for (poly, _) in &pl.layer.polygons {
                    hits += poly.contains(q[0], q[1]) as usize;
                }
            }
            let t_poly = t.elapsed().as_secs_f64();
            if let Some(r) = &pl.raster {
                probe_raster(r.path(), &pts);
            }
            println!(
                "   {}: {} classification polygons, {verts} vertices, contains {t_poly:.4}s ({hits} hits)",
                pl.file.path.display(),
                pl.layer.polygons.len()
            );
        }
    }
    if let Some(cal) = cal {
        let polys: Vec<RegionPolygon> = cal
            .region_polygons
            .iter()
            .map(|r| RegionPolygon::new(r.clone()))
            .collect();
        let verts: usize = polys
            .iter()
            .map(|p| p.rings.iter().map(Vec::len).sum::<usize>())
            .sum();
        let t = Instant::now();
        let mut hits = 0;
        for q in &pts {
            for p in &polys {
                hits += p.contains(q[0], q[1]) as usize;
            }
        }
        println!(
            "regions: {} polygons, {verts} vertices, contains {:.4}s ({hits} hits)",
            polys.len(),
            t.elapsed().as_secs_f64()
        );
    }
    let _ = AttrValue::as_str;
}

fn probe_raster(path: &Path, pts: &[[f64; 2]]) {
    let r = ClassRaster::open(path, 0).unwrap();
    let grid = r.grid();
    let mut blocks = std::collections::BTreeSet::new();
    let b = 256;
    for q in pts {
        if let Some((row, col)) = grid.point_pixel(q[0], q[1]) {
            blocks.insert((row as usize / b, col as usize / b));
        }
    }
    let t = Instant::now();
    for &(by, bx) in &blocks {
        r.id((by * b) as i64, (bx * b) as i64).unwrap();
    }
    let decode = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let mut s = 0i64;
    for q in pts {
        s += r.id_at(q[0], q[1]).unwrap() as i64;
    }
    let warm = t.elapsed().as_secs_f64();
    println!(
        "   raster {}x{}: {} of {} blocks touched, decode {decode:.4}s ({:.2} ms/block), warm id_at {warm:.4}s ({s})",
        r.width(),
        r.height(),
        blocks.len(),
        r.width().div_ceil(b) * r.height().div_ceil(b),
        1e3 * decode / blocks.len().max(1) as f64
    );
}
