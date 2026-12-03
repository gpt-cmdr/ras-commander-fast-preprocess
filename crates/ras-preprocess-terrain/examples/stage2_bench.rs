//! Time `compute_stage2` per phase and dump its products for before/after bitwise checks.
//!
//! ```text
//! cargo run --release -p ras-preprocess-terrain --example stage2_bench -- \
//!     <geometry.hdf> [--mode corrected|native] [--chunk N | --workers W --processors P] [--threads 1,8] [--repeats 3] [--dump <file>]
//! ```
//!
//! Prints one JSON line per (mode, threads, repeat) with the `Stage2Timings` fields. With
//! `--dump`, the products of the last run are written as raw little-endian bytes (face n,
//! cell n, MFN profiles, then every family's parameters and classifications), so two builds can
//! be compared with a file hash.

use std::io::Write;
use std::path::PathBuf;

use ras_commander_fast_preprocess_terrain::stage2::{
    Stage2Options, Stage2Products, compute_stage2,
};

fn dump(p: &Stage2Products, path: &std::path::Path) {
    let mut out = Vec::new();
    let f32s = |out: &mut Vec<u8>, tag: &str, v: &[f32]| {
        out.extend_from_slice(tag.as_bytes());
        out.extend_from_slice(&(v.len() as u64).to_le_bytes());
        for x in v {
            out.extend_from_slice(&x.to_bits().to_le_bytes());
        }
    };
    f32s(&mut out, "face_n", &p.face_n);
    f32s(&mut out, "cell_n", &p.cell_n);
    if let Some(profiles) = &p.mfn_profiles {
        for (f, prof) in profiles.iter().enumerate() {
            let flat: Vec<f32> = prof.iter().flatten().copied().collect();
            f32s(&mut out, &format!("mfn{f}"), &flat);
        }
    }
    for fam in &p.families {
        for (name, v) in &fam.output.parameters {
            f32s(
                &mut out,
                &format!("{}/{name}", fam.family.association_name()),
                v,
            );
        }
        let ids = |v: &[i32]| {
            v.iter()
                .map(|i| f32::from_bits(*i as u32))
                .collect::<Vec<_>>()
        };
        f32s(&mut out, "cellcls", &ids(&fam.output.cell_classifications));
        f32s(&mut out, "facecls", &ids(&fam.output.face_classifications));
    }
    std::fs::File::create(path)
        .unwrap()
        .write_all(&out)
        .unwrap();
}

fn main() {
    let mut args = std::env::args().skip(1);
    let hdf = PathBuf::from(
        args.next()
            .expect("usage: stage2_bench <geometry.hdf> [options]"),
    );
    let (mut mode, mut threads, mut repeats, mut dump_path) =
        ("native".to_string(), vec![1usize, 8], 3usize, None);
    let mut chunk: Option<usize> = None;
    let (mut workers, mut processors): (Option<usize>, Option<usize>) = (None, None);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--mode" => mode = args.next().unwrap(),
            "--threads" => {
                threads = args
                    .next()
                    .unwrap()
                    .split(',')
                    .map(|s| s.parse().unwrap())
                    .collect()
            }
            "--repeats" => repeats = args.next().unwrap().parse().unwrap(),
            "--dump" => dump_path = Some(PathBuf::from(args.next().unwrap())),
            "--chunk" => chunk = Some(args.next().unwrap().parse().unwrap()),
            "--workers" => workers = Some(args.next().unwrap().parse().unwrap()),
            "--processors" => processors = Some(args.next().unwrap().parse().unwrap()),
            other => panic!("unknown argument {other}"),
        }
    }
    let options = match mode.as_str() {
        "native" => Stage2Options::default(),
        // `default` is the former name of the corrected mode (scripts/ebfe_rust.py history).
        "corrected" | "default" => Stage2Options::corrected(),
        m => panic!("unknown mode {m}"),
    };
    // `--chunk N`: a fresh mask every N cells. `--workers W`,
    // `--processors P`: the native rule for that RAS Mapper worker limit and host.
    let mut options = options;
    if let Some(chunk) = chunk {
        options.composite_mask =
            ras_commander_fast_preprocess_terrain::stage2::CompositeMask::Partitioned { chunk };
    } else if workers.is_some() || processors.is_some() {
        options.composite_mask =
            ras_commander_fast_preprocess_terrain::stage2::CompositeMask::native_on(
                workers.unwrap_or(
                    ras_commander_fast_preprocess_terrain::stage2::DEFAULT_HECRAS_WORKERS,
                ),
                processors.unwrap_or(
                    ras_commander_fast_preprocess_terrain::stage2::DEFAULT_HECRAS_PROCESSORS,
                ),
            );
    }
    for &t in &threads {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(t)
            .build()
            .unwrap();
        let mut last = None;
        for r in 0..repeats {
            let t0 = std::time::Instant::now();
            let p = pool
                .install(|| compute_stage2(&hdf, None, &options))
                .unwrap();
            let total = t0.elapsed().as_secs_f64();
            let tm = &p.timings;
            println!(
                "{{\"hdf\": {:?}, \"mode\": \"{mode}\", \"threads\": {t}, \"repeat\": {r}, \"mfn\": {}, \"clc\": {}, \"load\": {:.4}, \"points\": {:.4}, \"polylines\": {:.4}, \"composite\": {:.4}, \"total\": {:.4}}}",
                hdf.display().to_string(),
                p.multiple_face_mann_n,
                p.composite_lc,
                tm.load_s,
                tm.points_s,
                tm.polylines_s,
                tm.composite_s,
                total
            );
            last = Some(p);
        }
        if let (Some(path), Some(p)) = (&dump_path, &last) {
            let path = PathBuf::from(format!("{}.t{t}.bin", path.display()));
            dump(p, &path);
        }
    }
}
