//! Compute Rust Stage 2, 3 and 4 products for every 2D area of a geometry HDF and write them as
//! a write-back bundle for `scripts/hdf_writeback.py`.
//!
//! ```text
//! cargo run --release -p ras-preprocess-stage4 --example emit_products -- <g.hdf> <out_dir> [native|corrected]
//! ```
//!
//! Inputs taken from the geometry HDF: the mesh, the stored Stage 1 `Faces Profile Info/Values`
//! (Rust Stage 1 is workstream D's), the area tolerances and the layer associations. Stage 2
//! feeds Stage 3 (face n or MFN profiles); Stage 3's face minima feed Stage 4, so no native
//! Stage 2-4 product is used. `native` (the default) is `Stage2Options::default()` (D-4, D-5
//! reproduced); `corrected` is `Stage2Options::corrected()`.
//!
//! The bundle is `<out_dir>/manifest.json` plus one raw little-endian file per dataset. Each
//! manifest entry names the HDF path relative to the area group, the numpy dtype, the shape,
//! the stage that produced it and the file. Area attributes the engine sets are listed for the
//! writer to verify (it never changes them).

use std::path::{Path, PathBuf};

use ras_commander_fast_preprocess_core::roughness::pack_profiles;
use ras_commander_fast_preprocess_core::{
    FaceRoughness, FaceTableParams, Units, compute_face_tables,
};
use ras_commander_fast_preprocess_hdf::{GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain, run_area};
use ras_commander_fast_preprocess_terrain::stage2::{Stage2Options, compute_stage2};
use serde_json::{Value, json};

struct Bundle {
    dir: PathBuf,
    entries: Vec<Value>,
}

impl Bundle {
    fn put(
        &mut self,
        area: &str,
        path: &str,
        stage: u8,
        dtype: &str,
        shape: Vec<usize>,
        bytes: Vec<u8>,
    ) {
        let file = format!(
            "{}.{}.bin",
            area.replace(' ', "_"),
            path.replace(['/', ' ', '\''], "_")
        );
        std::fs::write(self.dir.join(&file), &bytes).unwrap();
        self.entries.push(json!({
            "area": area, "dataset": path, "stage": stage, "dtype": dtype, "shape": shape, "file": file,
        }));
    }
    fn f32s(&mut self, area: &str, path: &str, stage: u8, v: &[f32], cols: usize) {
        let shape = if cols == 1 {
            vec![v.len()]
        } else {
            vec![v.len() / cols, cols]
        };
        self.put(
            area,
            path,
            stage,
            "<f4",
            shape,
            v.iter().flat_map(|x| x.to_le_bytes()).collect(),
        );
    }
    fn i32s(&mut self, area: &str, path: &str, stage: u8, v: &[i32], cols: usize) {
        let shape = if cols == 1 {
            vec![v.len()]
        } else {
            vec![v.len() / cols, cols]
        };
        self.put(
            area,
            path,
            stage,
            "<i4",
            shape,
            v.iter().flat_map(|x| x.to_le_bytes()).collect(),
        );
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        eprintln!("usage: emit_products <g.hdf> <out_dir> [native|corrected]");
        std::process::exit(2);
    }
    let g_path = Path::new(&args[0]);
    let out = PathBuf::from(&args[1]);
    let mode = args.get(2).map(String::as_str).unwrap_or("native");
    let options = match mode {
        "native" => Stage2Options::native_compatible(),
        "corrected" => Stage2Options::corrected(),
        m => panic!("unknown mode {m}"),
    };
    std::fs::create_dir_all(&out).unwrap();
    let mut b = Bundle {
        dir: out.clone(),
        entries: Vec::new(),
    };
    let g = GeometryHdf::open(g_path).unwrap();
    let mut areas = Vec::new();
    for name in g.area_names().unwrap() {
        let t0 = std::time::Instant::now();
        let mut area = g.read_area(Some(&name)).unwrap();
        // Stage 2.
        let s2 = compute_stage2(g_path, Some(&name), &options)
            .unwrap_or_else(|e| panic!("{name}: stage 2: {e}"));
        let t2 = t0.elapsed().as_secs_f64();
        b.f32s(&name, "Cells Center Manning's n", 2, &s2.cell_n, 1);
        let mut families = Vec::new();
        for fam in &s2.families {
            let assoc = fam.family.association_name();
            for (p, v) in &fam.output.parameters {
                b.f32s(&name, &format!("{assoc}/{p}"), 2, v, 1);
            }
            b.i32s(
                &name,
                &format!("{assoc}/Cell Center Classifications"),
                2,
                &fam.output.cell_classifications,
                1,
            );
            b.i32s(
                &name,
                &format!("{assoc}/Face Center Classifications"),
                2,
                &fam.output.face_classifications,
                1,
            );
            families.push(assoc);
        }
        // Stage 3 from the stored profiles and the Rust Stage 2 roughness.
        let tol = area.tolerances();
        let params = FaceTableParams {
            elev_tol: tol
                .face_area_elevation
                .expect("Face Area Elevation Tolerance"),
            conveyance_ratio_tol: tol
                .face_conveyance_ratio
                .expect("Face Area Conveyance Ratio"),
            laminar_depth: tol.laminar_depth.expect("Laminar Depth"),
            units: if area.root.is_us_customary().unwrap_or(true) {
                Units::UsCustomary
            } else {
                Units::Si
            },
        };
        let prof = area
            .faces_profile
            .as_ref()
            .expect("Faces Profile Info/Values (Stage 1)");
        let packed;
        let roughness = match &s2.mfn_profiles {
            Some(p) => {
                packed = pack_profiles(p);
                FaceRoughness::Multi {
                    face_n: &s2.face_n,
                    mesh_n: s2.n0,
                    mann_info: &packed.0,
                    mann_values: &packed.1,
                }
            }
            None => FaceRoughness::Single { face_n: &s2.face_n },
        };
        let s3 = compute_face_tables(&prof.info, &prof.values, roughness, &params).unwrap();
        let t3 = t0.elapsed().as_secs_f64();
        let info: Vec<i32> = s3.info.iter().flatten().copied().collect();
        let vals: Vec<f32> = s3.values.iter().flatten().copied().collect();
        b.i32s(&name, "Faces Area Elevation Info", 3, &info, 2);
        b.f32s(&name, "Faces Area Elevation Values", 3, &vals, 4);
        b.f32s(
            &name,
            "Faces Minimum Elevation",
            3,
            &s3.minimum_elevation,
            1,
        );
        b.f32s(
            &name,
            "Faces Low Elevation Centroid",
            3,
            &s3.low_elevation_centroid,
            1,
        );
        // Stage 4 clamps to the Rust Stage 3 face minima.
        area.faces_minimum_elevation = Some(s3.minimum_elevation.clone());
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
        let s4 = run_area(&area, &terrain, None).unwrap();
        let info: Vec<i32> = s4.volume_info.iter().flatten().copied().collect();
        let vals: Vec<f32> = s4.volume_values.iter().flatten().copied().collect();
        b.i32s(&name, "Cells Volume Elevation Info", 4, &info, 2);
        b.f32s(&name, "Cells Volume Elevation Values", 4, &vals, 2);
        b.f32s(&name, "Cells Surface Area", 4, &s4.surface_area, 1);
        b.f32s(
            &name,
            "Cells Minimum Elevation",
            4,
            &s4.minimum_elevation,
            1,
        );
        if let Some(fp) = &s4.facepoints_elevation {
            b.f32s(&name, "FacePoints Elevation", 4, fp, 1);
        }
        let tin_errors = s4
            .cell_flags
            .iter()
            .filter(|f| *f & ras_commander_fast_preprocess_stage4::pipeline::flags::TIN_ERROR != 0)
            .count();
        areas.push(json!({
            "area": name,
            "families": families,
            "multiple_face_mann_n": s2.multiple_face_mann_n,
            "composite_lc": s2.composite_lc,
            // Area attributes the engine sets; the writer checks the file already holds them.
            "attributes": {
                "Manning's n": s2.n0,
                "Multiple Face Mann n": s2.multiple_face_mann_n as u8,
                "Composite LC": s2.composite_lc as u8,
                "Cell Volume Tolerance": tol.cell_volume,
                "Cell Minimum Area Fraction": tol.cell_min_area_fraction,
                "Face Profile Tolerance": tol.face_profile,
                "Face Area Elevation Tolerance": tol.face_area_elevation,
                "Face Area Conveyance Ratio": tol.face_conveyance_ratio,
                "Laminar Depth": tol.laminar_depth,
            },
            "stage4_stitch_tin_cells": s4.report.stitch_tin_cells,
            "stage4_tin_errors": tin_errors,
            "seconds": {"stage2": t2, "stage3": t3 - t2, "total": t0.elapsed().as_secs_f64()},
        }));
    }
    let manifest = json!({
        "geometry_hdf": g_path.display().to_string(),
        "mode": mode,
        "stage1_source": "stored Faces Profile Info/Values (native)",
        "areas": areas,
        "datasets": b.entries,
    });
    std::fs::write(
        out.join("manifest.json"),
        serde_json::to_string_pretty(&manifest).unwrap(),
    )
    .unwrap();
    println!(
        "{}",
        serde_json::to_string_pretty(&manifest["areas"]).unwrap()
    );
}
