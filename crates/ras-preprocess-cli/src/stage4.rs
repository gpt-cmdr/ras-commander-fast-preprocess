//! `ras-preprocess stage4`: Stage 4 for every (or one) 2D flow area of a geometry HDF.
//!
//! The geometry HDF is opened read-only. Results go to `--out` (a new HDF5 file that must not be
//! the input). `--compare` reports parity against the native Stage 4 datasets already stored in
//! the input. `--threads` sets the Rayon pool (default: all logical CPUs); `--repeat` reruns the
//! cell loop for timing; `--report` writes the JSON report to a file as well as stdout.

use std::path::PathBuf;
use std::time::Instant;

use anyhow::{Context, bail};
use clap::Args as ClapArgs;
use ras_commander_fast_preprocess_hdf::{AreaParts, GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::output::write_results;
use ras_commander_fast_preprocess_stage4::parity::compare;
use ras_commander_fast_preprocess_stage4::resample::{
    NATIVE_SEGMENT_HASH_TYPE_ID, ResampleOptions,
};
use ras_commander_fast_preprocess_stage4::terrain::TerrainOptions;
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain, run_area_with};

#[derive(ClapArgs, Debug)]
pub struct Args {
    /// Geometry HDF (`.g##.hdf`), opened read-only.
    g_hdf: PathBuf,
    /// Result HDF5 file to create (never the input geometry).
    #[arg(long)]
    out: Option<PathBuf>,
    /// 2D flow area name (default: every area).
    #[arg(long)]
    area: Option<String>,
    /// Rayon worker threads (default: all logical CPUs).
    #[arg(long)]
    threads: Option<usize>,
    /// Decoded-tile cache budget in MiB.
    #[arg(long, default_value_t = DEFAULT_CACHE_BYTES / (1 << 20))]
    cache_mib: u64,
    /// CLR runtime type id `t` mixed into native Stage 4 stitch-TIN edge hashes
    /// (`K(t) = t * 711650207 + 2506965631 mod 2^32`, defect N-3). Default: 9.
    #[arg(long, default_value_t = NATIVE_SEGMENT_HASH_TYPE_ID)]
    stitch_tin_type_id: u32,
    /// Compare with the native Stage 4 datasets stored in the input.
    #[arg(long)]
    compare: bool,
    /// Run the cell loop this many times (timing); results come from the last run.
    #[arg(long, default_value_t = 1)]
    repeat: usize,
    /// Only the first N cells (diagnostics).
    #[arg(long)]
    limit: Option<usize>,
    /// Print a per-cell diagnostic (sub-grid, data coverage, curve vs native) and exit.
    #[arg(long)]
    dump_cell: Option<usize>,
    /// Also write the JSON report here.
    #[arg(long)]
    report: Option<PathBuf>,
}

pub fn run(args: &Args, common: &crate::Common) -> anyhow::Result<()> {
    if args.out.is_none() && !args.compare && args.dump_cell.is_none() {
        bail!("nothing to do: give --out and/or --compare");
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads.unwrap_or(0))
        .build()
        .context("building the thread pool")?;
    let g = GeometryHdf::open(&args.g_hdf)
        .with_context(|| format!("opening {}", args.g_hdf.display()))?;
    // Before anything is written: `--require-supported-version` refuses an unsupported
    // input here.
    let version = crate::version::check(&g, common.require_supported_version)?;
    // Also before anything is written: geometry with 1D, storage-area or pipe-network components
    // is refused (exit code 3, a `refused` record in the report).
    let scope = crate::scope::enforce(
        &g,
        &args.g_hdf,
        "stage4",
        common,
        &version,
        args.report.as_deref(),
        false,
    )?;
    let names = match &args.area {
        Some(a) => vec![a.clone()],
        None => g.area_names()?,
    };
    let total = Instant::now();
    let mut areas = Vec::new();
    let mut results = Vec::new();
    let mut reports = Vec::new();
    for name in &names {
        // Stored profiles give the final `FacePoints Elevation`; native cell tables only when
        // compared.
        let parts = AreaParts {
            face_profiles: true,
            face_tables: false,
            cell_tables: args.compare || args.dump_cell.is_some(),
        };
        let t_read = Instant::now();
        let area = pool.install(|| g.read_area_parts(Some(name), parts))?;
        let read_s = t_read.elapsed().as_secs_f64();
        let tf = area
            .attributes
            .terrain_filename
            .clone()
            .with_context(|| format!("{name}: no Terrain Filename"))?;
        let terrain_hdf = resolve_terrain_hdf(&args.g_hdf, &tf)?;
        let open = Instant::now();
        let terrain = scope.terrain_result(
            Terrain::open_with(
                &terrain_hdf,
                TerrainOptions::from_env(args.cache_mib << 20).with_legacy_66(version.legacy_2d()),
            )
            .with_context(|| format!("opening terrain {}", terrain_hdf.display())),
            &args.g_hdf,
            "stage4",
            &version,
            args.report.as_deref(),
        )?;
        let open_s = open.elapsed().as_secs_f64();
        let resample = ResampleOptions::with_stitch_type_id(args.stitch_tin_type_id);
        if let Some(c) = args.dump_cell {
            println!(
                "{}",
                serde_json::to_string_pretty(&dump_cell(
                    &area,
                    &terrain,
                    c,
                    args.stitch_tin_type_id,
                    resample,
                )?)?
            );
            return Ok(());
        }
        let mut runs = Vec::new();
        let mut last = None;
        for _ in 0..args.repeat.max(1) {
            let r = pool.install(|| run_area_with(&area, &terrain, resample, args.limit))?;
            runs.push(r.report.seconds);
            last = Some(r);
        }
        let r = last.unwrap();
        let parity = args.compare.then(|| compare(&r, &area));
        reports.push(serde_json::json!({
            "area": name,
            "terrain": terrain_hdf.display().to_string(),
            "sources": terrain.sources.iter().map(|s| s.name.clone()).collect::<Vec<_>>(),
            "geometry_read_seconds": read_s,
            "terrain_open_seconds": open_s,
            "terrain_io": terrain.io_report(),
            "cell_loop_seconds": runs,
            "run": r.report,
            "parity": parity,
        }));
        areas.push(area);
        results.push(r);
    }
    let mut report = serde_json::json!({
        "geometry": args.g_hdf.display().to_string(),
        "threads": pool.current_num_threads(),
        "stitch_tin_type_id": args.stitch_tin_type_id,
        "total_seconds": total.elapsed().as_secs_f64(),
        "areas": reports,
    });
    version.record(&mut report);
    scope.record(&args.g_hdf, &mut report);
    // Stage 4 is not affected by the 7.0.2 ground-line system fix, but still surfaces active
    // environment overrides.
    let mut notices = crate::notices::Notices::default();
    if common.allow_unqualified_from_env && !common.allow_unqualified.is_empty() {
        notices.add_env_allow_unqualified(&common.allow_unqualified);
    }
    notices.emit(&mut report);
    let text = serde_json::to_string_pretty(&report)?;
    if let Some(out) = &args.out {
        let pairs: Vec<_> = areas.iter().zip(results.iter()).collect();
        write_results(&args.g_hdf, out, &pairs, &serde_json::to_string(&report)?)?;
        eprintln!("ras-preprocess: wrote {}", out.display());
    }
    if let Some(p) = &args.report {
        std::fs::write(p, &text).with_context(|| format!("writing {}", p.display()))?;
    }
    println!("{text}");
    Ok(())
}

fn dump_cell(
    area: &ras_commander_fast_preprocess_hdf::Area2D,
    terrain: &Terrain,
    cell: usize,
    stitch_tin_type_id: u32,
    resample: ResampleOptions,
) -> anyhow::Result<serde_json::Value> {
    use ras_commander_fast_preprocess_stage4::pipeline::{
        AreaMesh, Worker, compute_cell, params_of,
    };
    let mesh = AreaMesh::from_area(area)?;
    let mut w = Worker::default();
    let mut params = params_of(area)?;
    params.resample = resample;
    let (r, grid) = compute_cell(&mesh, terrain, params, cell, &mut w)?;
    let mut info = serde_json::json!({
        "cell": cell,
        "stitch_tin_type_id": stitch_tin_type_id,
        "flags": r.flags,
        "stitch_segments": r.stitch_segments,
        "level": r.level,
        "surface_area": r.surface_area,
        "rust_rows": r.curve.points.len(),
    });
    if let Some(g) = grid {
        let n = g.cell_count();
        let (v, m) = (&w.values()[..n], &w.mask()[..n]);
        let masked = m.iter().filter(|x| **x).count();
        let masked_nodata = v
            .iter()
            .zip(m)
            .filter(|(v, m)| **m && **v == -9999.0)
            .count();
        let (mut lo, mut hi) = (f32::MAX, f32::MIN);
        for (x, k) in v.iter().zip(m) {
            if *k && *x != -9999.0 {
                lo = lo.min(*x);
                hi = hi.max(*x);
            }
        }
        info["grid"] = serde_json::json!({"rows": g.rows, "cols": g.cols, "cell_size": g.cell_size,
            "min_x": g.min_x, "max_y": g.max_y});
        info["masked_pixels"] = masked.into();
        info["masked_nodata_pixels"] = masked_nodata.into();
        info["rust_zmin_zmax"] = serde_json::json!([lo, hi]);
    }
    let rust: Vec<[f32; 2]> = r.curve.points.iter().map(|p| [p.y, p.x]).collect();
    let native: Vec<[f32; 2]> = area
        .cells_volume_elevation
        .as_ref()
        .and_then(|t| t.row(cell))
        .map(|r| r.to_vec())
        .unwrap_or_default();
    let first_diff = rust
        .iter()
        .zip(&native)
        .position(|(a, b)| a[0].to_bits() != b[0].to_bits() || a[1].to_bits() != b[1].to_bits());
    info["native_rows"] = native.len().into();
    info["first_differing_row"] = serde_json::json!(first_diff);
    info["rust_head"] = serde_json::json!(rust.iter().take(4).collect::<Vec<_>>());
    info["native_head"] = serde_json::json!(native.iter().take(4).collect::<Vec<_>>());
    info["rust_tail"] = serde_json::json!(rust.last());
    info["native_tail"] = serde_json::json!(native.last());
    Ok(info)
}
