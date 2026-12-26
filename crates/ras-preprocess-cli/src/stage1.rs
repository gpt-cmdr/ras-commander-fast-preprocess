//! `ras-preprocess stage1`: native-equivalent Stage 1 face profiles for every (or one) 2D flow
//! area of a geometry HDF.
//!
//! The geometry HDF is opened read-only. Results go to `--out`, a new HDF5 file that must not be
//! the input. `--compare` reports parity against the native `Faces Profile Info/Values` stored
//! in the input; `--chain-stage3` also runs Rust Stage 3 on the Rust profiles and compares the
//! face tables with the stored native ones. `--sort` selects the.NET sort whose tie order the
//! native producer used (`introsort`: HEC-RAS plan compute; `legacy`: RAS Commander's pythonnet
//! RasMapper recompute).

use std::path::PathBuf;
use std::time::Instant;

use anyhow::{Context, bail};
use clap::{Args as ClapArgs, ValueEnum};
use ras_commander_fast_preprocess_core::Units;
use ras_commander_fast_preprocess_core::face_profile::SortAlgorithm;
use ras_commander_fast_preprocess_hdf::{AreaParts, GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::stage1::{
    Stage1Params, StoredStitchTin, flags, run_area_stage1,
};
use ras_commander_fast_preprocess_stage4::stage1_eval::{
    chain_stage3, compare_profiles, profile_equality, write_stage1_results,
};
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain};

/// 6.6 computes profiles internally but does not persist them. Zero percent
/// agreement would imply mismatches even though no native comparison exists.
pub(crate) fn profile_comparison(
    version: &crate::version::VersionCheck,
    result: &ras_commander_fast_preprocess_stage4::stage1::AreaStage1,
    area: &ras_commander_fast_preprocess_hdf::Area2D,
    exclude_tin: bool,
    diffs: usize,
) -> serde_json::Result<serde_json::Value> {
    if version.legacy_2d() && area.faces_profile.is_none() {
        return Ok(serde_json::json!({
            "status": "not-stored",
            "faces": result.profile_info.len(),
            "faces_compared": 0,
            "rust_points": result.profile_values.len(),
        }));
    }
    serde_json::to_value(compare_profiles(result, area, exclude_tin, diffs))
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum Sort {
    Introsort,
    Legacy,
}

/// Stage 3 conveyance unit constant.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum UnitsArg {
    /// 1.0 (the SI Manning constant).
    Si,
    /// 1.486, which native HEC-RAS 7.0.1 applies to every model, SI included (workstream J
    /// section 4: Cummins 10 m is bitwise only with it, against both native producers).
    Us,
    /// From the geometry's root `Units System`: 1.0 for SI, 1.486 for US Customary. The
    /// corrected choice for SI models (candidate native defect D-6).
    Root,
}

/// The constant to use: an explicit `--units`, else `us` in native-compatible mode and `root`
/// in corrected mode.
pub fn resolve_units(
    arg: Option<UnitsArg>,
    native_compatible: bool,
    root_us_customary: Option<bool>,
) -> (Units, UnitsArg) {
    let choice = arg.unwrap_or(if native_compatible {
        UnitsArg::Us
    } else {
        UnitsArg::Root
    });
    let units = match choice {
        UnitsArg::Si => Units::Si,
        UnitsArg::Us => Units::UsCustomary,
        UnitsArg::Root if root_us_customary == Some(false) => Units::Si,
        UnitsArg::Root => Units::UsCustomary,
    };
    (units, choice)
}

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
    /// .NET sort tie order of the native producer.
    #[arg(long, value_enum, default_value = "introsort")]
    sort: Sort,
    /// Ignore the stored stitch TIN.
    #[arg(long)]
    no_stitch_tin: bool,
    /// Decode terrain tiles through terrio and the shared tile cache instead of the direct
    /// TIFF tile decoder (same values, slower).
    #[arg(long)]
    terrio_decode: bool,
    /// Compare with the native Stage 1 datasets stored in the input.
    #[arg(long)]
    compare: bool,
    /// Run Rust Stage 3 on the Rust profiles and compare with the stored native face tables.
    #[arg(long)]
    chain_stage3: bool,
    /// Conveyance unit constant for `--chain-stage3` (default `us`, as native 7.0.1 applies it to
    /// SI models too; `root` takes it from the root units).
    #[arg(long, value_enum)]
    units: Option<UnitsArg>,
    /// Run Stage 1 this many times (timing); results come from the last run.
    #[arg(long, default_value_t = 1)]
    repeat: usize,
    /// Mismatching faces to list in the report.
    #[arg(long, default_value_t = 5)]
    diffs: usize,
    /// Also write the JSON report here.
    #[arg(long)]
    report: Option<PathBuf>,
    /// Correct HEC-RAS defect W-1 (unfixed in 7.0.1 and 7.0.2): Stage 1 crosses faces with the
    /// true outline of rotated non-circular ellipse modifications instead of native's
    /// rotated-frame projection. Off by default (native HEC-RAS behaviour). When it changes a
    /// face, the run lists it in `corrections` and marks written HDF files.
    #[arg(long)]
    correct_rotated_ellipse_crossings: bool,
}

pub fn run(args: &Args, common: &crate::Common) -> anyhow::Result<()> {
    if args.out.is_none() && !args.compare && !args.chain_stage3 {
        bail!("nothing to do: give --out, --compare and/or --chain-stage3");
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
        "stage1",
        common,
        &version,
        args.report.as_deref(),
        false,
    )?;
    let names = match &args.area {
        Some(a) => vec![a.clone()],
        None => g.area_names()?,
    };
    let sort = match args.sort {
        Sort::Introsort => SortAlgorithm::Introsort,
        Sort::Legacy => SortAlgorithm::LegacyQuickSort,
    };
    let total = Instant::now();
    let mut areas = Vec::new();
    let mut results = Vec::new();
    let mut reports = Vec::new();
    let mut notices = crate::notices::Notices::default();
    if common.allow_unqualified_from_env && !common.allow_unqualified.is_empty() {
        notices.add_env_allow_unqualified(&common.allow_unqualified);
    }
    let mut corrections =
        crate::corrections::Corrections::new(args.correct_rotated_ellipse_crossings);
    for name in &names {
        // Native tables only when compared (the profiles are most of a large geometry HDF).
        let parts = AreaParts {
            face_profiles: args.compare || args.chain_stage3,
            face_tables: args.chain_stage3,
            cell_tables: false,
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
                corrections
                    .terrain_options(args.cache_mib << 20)
                    .with_legacy_66(version.legacy_2d()),
            )
            .with_context(|| format!("opening terrain {}", terrain_hdf.display())),
            &args.g_hdf,
            "stage1",
            &version,
            args.report.as_deref(),
        )?;
        notices.add_terrain(&terrain);
        let tin = if args.no_stitch_tin {
            None
        } else {
            StoredStitchTin::read(&terrain_hdf)?
        };
        let open_s = open.elapsed().as_secs_f64();
        let tol = area
            .record
            .as_ref()
            .and_then(|r| r.face_profile_tol)
            .or(area.attributes.face_profile_tolerance)
            .unwrap_or(f32::NAN);
        let params = Stage1Params {
            filter_tol: tol,
            sort,
            stitch_tin: !args.no_stitch_tin,
            fast_decode: !args.terrio_decode,
        };
        let mut runs = Vec::new();
        let mut last = None;
        for _ in 0..args.repeat.max(1) {
            let r = pool.install(|| run_area_stage1(&area, &terrain, tin.as_ref(), params))?;
            runs.push(r.report.seconds);
            last = Some(r);
        }
        let r = last.unwrap();
        corrections.add_layers(&r.report.corrected_layers);
        let mut rep = serde_json::json!({
            "area": name,
            "terrain": terrain_hdf.display().to_string(),
            "geometry_read_seconds": read_s,
            "terrain_open_seconds": open_s,
            "terrain_io": terrain.io_report(),
            "run_seconds": runs,
            "run": r.report,
        });
        if args.compare || args.chain_stage3 {
            rep["parity"] = profile_comparison(&version, &r, &area, true, args.diffs)?;
        }
        if args.chain_stage3 {
            let (units, _) = resolve_units(args.units, true, area.root.is_us_customary());
            let eq = profile_equality(&r, &area);
            let excluded: Vec<bool> = r
                .face_flags
                .iter()
                .map(|f| f & flags::STITCH_TIN != 0)
                .collect();
            let none = vec![false; excluded.len()];
            rep["stage3_chain"] =
                serde_json::to_value(chain_stage3(&r, &area, units, &eq, &excluded))?;
            rep["stage3_chain_all_faces"] =
                serde_json::to_value(chain_stage3(&r, &area, units, &eq, &none))?;
        }
        reports.push(rep);
        areas.push(area);
        results.push(r);
    }
    let mut report = serde_json::json!({
        "geometry": args.g_hdf.display().to_string(),
        "threads": pool.current_num_threads(),
        "sort": sort.name(),
        "areas": reports,
        "total_seconds": total.elapsed().as_secs_f64(),
    });
    version.record(&mut report);
    scope.record(&args.g_hdf, &mut report);
    notices.emit(&mut report);
    corrections.emit(&mut report);
    let text = serde_json::to_string_pretty(&report)?;
    if let Some(out) = &args.out {
        let pairs: Vec<_> = areas.iter().zip(results.iter()).collect();
        write_stage1_results(
            &args.g_hdf,
            out,
            &pairs,
            &serde_json::to_string(&report)?,
            &corrections.applied_ids(),
        )?;
    }
    if let Some(p) = &args.report {
        std::fs::write(p, &text).with_context(|| format!("writing {}", p.display()))?;
    }
    println!("{text}");
    Ok(())
}
