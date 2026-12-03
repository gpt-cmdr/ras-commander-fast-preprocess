//! Benchmark Rust Stage 3 face tables alone, compute separated from I/O.
//!
//! ```text
//! cargo run --release -p ras-preprocess-core --features rayon --example stage3_bench -- \
//!     <fixture_dir>... [--threads 1,2,4,8] [--repeats 5]
//! ```
//!
//! Each `<fixture_dir>` is a `scripts/dump_stage3_fixture.py` dump. Per area the example times
//! reading the dumped inputs (`read_s`), the serial kernel and `compute_face_tables_par` on
//! dedicated Rayon pools of each thread count (minimum and median of the repeats), and packing
//! the outputs to little-endian bytes as the HDF writer would (`pack_s`, no file write). Every
//! parallel result is checked equal to the serial one. Prints one JSON object per fixture.

use std::path::{Path, PathBuf};
use std::time::Instant;

use ras_commander_fast_preprocess_core::{
    FaceRoughness, FaceTableParams, Units, compute_face_tables, compute_face_tables_par,
};

fn read_bin<T: Copy, const N: usize>(path: &Path, elem: fn([u8; 4]) -> T) -> Vec<[T; N]> {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    bytes
        .chunks_exact(4 * N)
        .map(|c| std::array::from_fn(|i| elem(c[4 * i..4 * i + 4].try_into().unwrap())))
        .collect()
}

fn json_field<'a>(obj: &'a str, key: &str) -> Option<&'a str> {
    let k = format!("\"{key}\":");
    let start = obj.find(&k)? + k.len();
    let rest = obj[start..].trim_start();
    let end = rest.find([',', '\n', '}']).unwrap();
    Some(rest[..end].trim().trim_matches('"'))
}

fn stats(mut v: Vec<f64>) -> (f64, f64) {
    v.sort_by(|a, b| a.total_cmp(b));
    (v[0], v[v.len() / 2])
}

fn main() {
    let mut dirs = Vec::new();
    let (mut threads, mut repeats) = (vec![1usize, 2, 4, 8], 5usize);
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--threads" => {
                threads = args
                    .next()
                    .unwrap()
                    .split(',')
                    .map(|s| s.parse().unwrap())
                    .collect()
            }
            "--repeats" => repeats = args.next().unwrap().parse().unwrap(),
            _ => dirs.push(PathBuf::from(a)),
        }
    }
    for dir in &dirs {
        let manifest = std::fs::read_to_string(dir.join("manifest.json")).unwrap();
        let units = match json_field(&manifest, "conveyance_units") {
            Some("Si") => Units::Si,
            _ => Units::UsCustomary,
        };
        let mut areas = Vec::new();
        for area in manifest.split("\"name\":").skip(1) {
            let name = area.trim_start().split('"').nth(1).unwrap();
            let field = |k: &str| json_field(area, k).unwrap_or_else(|| panic!("missing {k}"));
            let prefix = field("file_prefix");
            let bits = |k: &str| f32::from_bits(field(k).parse().unwrap());
            let params = FaceTableParams {
                elev_tol: bits("elev_tol_bits"),
                conveyance_ratio_tol: bits("conveyance_ratio_tol_bits"),
                laminar_depth: bits("laminar_depth_bits"),
                units,
            };
            let f = |ds: &str| dir.join(format!("{prefix}.{ds}.bin"));
            let t = Instant::now();
            let pinfo: Vec<[i32; 2]> = read_bin(&f("Faces_Profile_Info"), i32::from_le_bytes);
            let pvals: Vec<[f32; 2]> = read_bin(&f("Faces_Profile_Values"), f32::from_le_bytes);
            let einfo: Vec<[i32; 2]> =
                read_bin(&f("Faces_Area_Elevation_Info"), i32::from_le_bytes);
            let evals: Vec<[f32; 4]> =
                read_bin(&f("Faces_Area_Elevation_Values"), f32::from_le_bytes);
            let face_n: Vec<f32> = einfo.iter().map(|[s, _]| evals[*s as usize][3]).collect();
            let read_s = t.elapsed().as_secs_f64();
            let rough = || FaceRoughness::Single { face_n: &face_n };

            let serial: Vec<f64> = (0..repeats)
                .map(|_| {
                    let t = Instant::now();
                    std::hint::black_box(
                        compute_face_tables(&pinfo, &pvals, rough(), &params).unwrap(),
                    );
                    t.elapsed().as_secs_f64()
                })
                .collect();
            let reference = compute_face_tables(&pinfo, &pvals, rough(), &params).unwrap();
            let t = Instant::now();
            let mut bytes: Vec<u8> =
                Vec::with_capacity(reference.values.len() * 16 + reference.info.len() * 16);
            for r in &reference.info {
                bytes.extend(r.iter().flat_map(|v| v.to_le_bytes()));
            }
            for r in &reference.values {
                bytes.extend(r.iter().flat_map(|v| v.to_le_bytes()));
            }
            for v in reference
                .minimum_elevation
                .iter()
                .chain(&reference.low_elevation_centroid)
            {
                bytes.extend(v.to_le_bytes());
            }
            let pack_s = t.elapsed().as_secs_f64();
            let (smin, smed) = stats(serial);
            let mut par = Vec::new();
            for &n in &threads {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(n)
                    .build()
                    .unwrap();
                let mut times = Vec::new();
                let mut same = true;
                for _ in 0..repeats {
                    let t = Instant::now();
                    let got = pool.install(|| {
                        compute_face_tables_par(&pinfo, &pvals, rough(), &params).unwrap()
                    });
                    times.push(t.elapsed().as_secs_f64());
                    same &= got == reference;
                }
                let (mn, md) = stats(times);
                par.push(format!("{{\"threads\": {n}, \"min_s\": {mn:.5}, \"median_s\": {md:.5}, \"identical_to_serial\": {same}}}"));
            }
            areas.push(format!(
                "{{\"area\": \"{name}\", \"faces\": {}, \"profile_points\": {}, \"table_rows\": {}, \"read_s\": {read_s:.5}, \"pack_s\": {pack_s:.5}, \"packed_bytes\": {}, \"serial_min_s\": {smin:.5}, \"serial_median_s\": {smed:.5}, \"parallel\": [{}]}}",
                pinfo.len(),
                pvals.len(),
                reference.values.len(),
                bytes.len(),
                par.join(", ")
            ));
        }
        println!(
            "{{\"fixture\": \"{}\", \"repeats\": {repeats}, \"areas\": [{}]}}",
            dir.display().to_string().replace('\\', "/"),
            areas.join(", ")
        );
    }
}
