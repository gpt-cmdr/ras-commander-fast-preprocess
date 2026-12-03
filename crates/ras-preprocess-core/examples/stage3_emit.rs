//! Compute Rust Stage 3 face tables from a native fixture dump and write them out.
//!
//! ```text
//! cargo run --release -p ras-preprocess-core --features rayon --example stage3_emit -- <fixture_dir> <out_dir>
//! ```
//!
//! `<fixture_dir>` is a `scripts/dump_stage3_fixture.py` dump (`manifest.json` plus raw
//! little-endian `<area>.<dataset>.bin`). For every area the example writes the four
//! Rust outputs as `<area>.<dataset>.bin` (same layout as the native dumps) into
//! `<out_dir>` and prints a JSON report: bitwise faces and max ulp against native, long
//! faces, and (with `--features rayon`) equality across 1, 2, 4 and 8 threads.
//!
//! Face Manning's n comes from column 4 of the native `Faces Area Elevation Values`
//! (single-n areas only); native Stage 2 does not store per-face n separately.

use std::path::{Path, PathBuf};

use ras_commander_fast_preprocess_core::{
    FaceRoughness, FaceTableParams, PackedFaceTables, Units, compute_face_tables, is_long_face,
};

fn read_bin<T: Copy, const N: usize>(path: &Path, elem: fn([u8; 4]) -> T) -> Vec<[T; N]> {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    bytes
        .chunks_exact(4 * N)
        .map(|c| std::array::from_fn(|i| elem(c[4 * i..4 * i + 4].try_into().unwrap())))
        .collect()
}

fn write_bin<const N: usize>(path: &Path, rows: impl Iterator<Item = [[u8; 4]; N]>) {
    let mut out = Vec::new();
    for r in rows {
        for b in r {
            out.extend_from_slice(&b);
        }
    }
    std::fs::write(path, out).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
}

fn json_field<'a>(obj: &'a str, key: &str) -> Option<&'a str> {
    let k = format!("\"{key}\":");
    let start = obj.find(&k)? + k.len();
    let rest = obj[start..].trim_start();
    let end = rest.find([',', '\n', '}']).unwrap();
    Some(rest[..end].trim().trim_matches('"'))
}

fn ulp(a: f32, b: f32) -> u64 {
    if a.to_bits() == b.to_bits() {
        return 0;
    }
    if a.is_nan() || b.is_nan() {
        return u64::MAX;
    }
    let ord = |x: f32| {
        let bits = x.to_bits();
        if bits & 0x8000_0000 != 0 {
            -((bits & 0x7fff_ffff) as i64)
        } else {
            bits as i64
        }
    };
    ord(a).abs_diff(ord(b))
}

#[cfg(feature = "rayon")]
fn thread_sweep(
    pinfo: &[[i32; 2]],
    pvals: &[[f32; 2]],
    face_n: &[f32],
    params: &FaceTableParams,
    serial: &PackedFaceTables,
) -> String {
    let mut parts = Vec::new();
    for threads in [1usize, 2, 4, 8] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let got = pool.install(|| {
            ras_commander_fast_preprocess_core::compute_face_tables_par(
                pinfo,
                pvals,
                FaceRoughness::Single { face_n },
                params,
            )
            .unwrap()
        });
        parts.push(format!("\"{threads}\": {}", got == *serial));
    }
    format!("{{{}}}", parts.join(", "))
}

#[cfg(not(feature = "rayon"))]
fn thread_sweep(
    _: &[[i32; 2]],
    _: &[[f32; 2]],
    _: &[f32],
    _: &FaceTableParams,
    _: &PackedFaceTables,
) -> String {
    "null".into()
}

fn main() {
    let args: Vec<PathBuf> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    let [dir, out] = args.as_slice() else {
        eprintln!("usage: stage3_emit <fixture_dir> <out_dir>");
        std::process::exit(2);
    };
    std::fs::create_dir_all(out).unwrap();
    let manifest = std::fs::read_to_string(dir.join("manifest.json")).unwrap();
    let units = match json_field(&manifest, "conveyance_units") {
        Some("Si") => Units::Si,
        _ => Units::UsCustomary,
    };
    let mut reports = Vec::new();
    for area in manifest.split("\"name\":").skip(1) {
        let name = area.trim_start().split('"').nth(1).unwrap();
        let field = |k: &str| json_field(area, k).unwrap_or_else(|| panic!("missing {k}"));
        assert_eq!(
            field("multiple_face_mann_n"),
            "0",
            "{name}: multi-n needs the n profiles"
        );
        let prefix = field("file_prefix");
        let bits = |k: &str| f32::from_bits(field(k).parse().unwrap());
        let params = FaceTableParams {
            elev_tol: bits("elev_tol_bits"),
            conveyance_ratio_tol: bits("conveyance_ratio_tol_bits"),
            laminar_depth: bits("laminar_depth_bits"),
            units,
        };
        let f = |ds: &str| dir.join(format!("{prefix}.{ds}.bin"));
        let pinfo: Vec<[i32; 2]> = read_bin(&f("Faces_Profile_Info"), i32::from_le_bytes);
        let pvals: Vec<[f32; 2]> = read_bin(&f("Faces_Profile_Values"), f32::from_le_bytes);
        let einfo: Vec<[i32; 2]> = read_bin(&f("Faces_Area_Elevation_Info"), i32::from_le_bytes);
        let evals: Vec<[f32; 4]> = read_bin(&f("Faces_Area_Elevation_Values"), f32::from_le_bytes);
        let emin: Vec<[f32; 1]> = read_bin(&f("Faces_Minimum_Elevation"), f32::from_le_bytes);
        let ecen: Vec<[f32; 1]> = read_bin(&f("Faces_Low_Elevation_Centroid"), f32::from_le_bytes);
        let face_n: Vec<f32> = einfo.iter().map(|[s, _]| evals[*s as usize][3]).collect();

        let t0 = std::time::Instant::now();
        let got = compute_face_tables(
            &pinfo,
            &pvals,
            FaceRoughness::Single { face_n: &face_n },
            &params,
        )
        .unwrap();
        let serial_ms = t0.elapsed().as_secs_f64() * 1e3;
        let sweep = thread_sweep(&pinfo, &pvals, &face_n, &params, &got);

        let (mut exact, mut compared, mut max_ulp, mut rows_differ) =
            (0usize, 0usize, 0u64, 0usize);
        let mut long = Vec::new();
        for face in 0..pinfo.len() {
            if is_long_face(pinfo[face][1].max(0) as usize) {
                long.push(face);
                continue;
            }
            compared += 1;
            let [gs, gc] = got.info[face];
            let [es, ec] = einfo[face];
            if gc != ec {
                rows_differ += 1;
                continue;
            }
            let mut face_max = ulp(got.minimum_elevation[face], emin[face][0])
                .max(ulp(got.low_elevation_centroid[face], ecen[face][0]));
            for (g, e) in got.values[gs as usize..(gs + gc) as usize]
                .iter()
                .zip(&evals[es as usize..(es + ec) as usize])
            {
                for c in 0..4 {
                    face_max = face_max.max(ulp(g[c], e[c]));
                }
            }
            exact += (face_max == 0 && gs == es) as usize;
            max_ulp = max_ulp.max(face_max);
        }

        let o = |ds: &str| out.join(format!("{prefix}.{ds}.bin"));
        write_bin(
            &o("Faces_Area_Elevation_Info"),
            got.info.iter().map(|r| r.map(i32::to_le_bytes)),
        );
        write_bin(
            &o("Faces_Area_Elevation_Values"),
            got.values.iter().map(|r| r.map(f32::to_le_bytes)),
        );
        write_bin(
            &o("Faces_Minimum_Elevation"),
            got.minimum_elevation.iter().map(|v| [v.to_le_bytes()]),
        );
        write_bin(
            &o("Faces_Low_Elevation_Centroid"),
            got.low_elevation_centroid.iter().map(|v| [v.to_le_bytes()]),
        );
        reports.push(format!(
            "{{\"area\": \"{name}\", \"faces\": {}, \"compared\": {compared}, \"bitwise_faces\": {exact}, \
             \"bitwise_pct\": {:.6}, \"max_ulp\": {max_ulp}, \"row_count_differences\": {rows_differ}, \
             \"long_faces\": {long:?}, \"units\": \"{units:?}\", \"serial_ms\": {serial_ms:.2}, \
             \"value_rows\": {}, \"thread_invariant\": {sweep}}}",
            pinfo.len(),
            if compared == 0 { 100.0 } else { 100.0 * exact as f64 / compared as f64 },
            got.values.len(),
        ));
    }
    println!(
        "{{\"fixture\": \"{}\", \"pow\": \"{:?}\", \"areas\": [{}]}}",
        dir.display().to_string().replace('\\', "/"),
        ras_commander_fast_preprocess_core::dotnet::pow_backend(),
        reports.join(", ")
    );
}
