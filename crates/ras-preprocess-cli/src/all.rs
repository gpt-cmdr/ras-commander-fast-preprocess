//! `ras-preprocess all`: Stages 1-4 for every (or one) 2D flow area in one process.
//!
//! The geometry HDF is read once per area and the terrain is opened once, and its decoded-tile
//! cache is shared by Stage 1 and Stage 4. Each stage feeds the next exactly as native does:
//!
//! 1. Stage 1 face profiles and `FacePoints Elevation` from the terrain;
//! 2. Stage 2 roughness and classifications from the layer associations;
//! 3. Stage 3 face tables from the Rust Stage 1 profiles and the Rust Stage 2 face n (or MFN
//!    profiles);
//! 4. Stage 4 cell tables clamped to the Rust Stage 3 face minima; the final
//!    `FacePoints Elevation` is Stage 1's.
//!
//! No stored native Stage 1-4 product is used. `--compare` reads the native tables stored in the
//! input and reports bitwise parity for each stage. `--out DIR` writes a write-back bundle
//! (`manifest.json` plus one raw little-endian file per dataset) in the layout of the
//! `emit_products` example, for `scripts/hdf_writeback.py`. The input geometry is never written.
//!
//! HEC-RAS 7.0.2 river geometries also get their cross-section tables in the qualified scope.
//! The `1d` subdirectory holds those tables. The qualified mixed layout also includes the
//! lateral weir map in `structures`, applied with the mesh and cross sections by
//! `scripts/hdf_writeback.py`. The 1D and structure checks run before the bundle is created.

use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{Context, bail};
use clap::{Args as ClapArgs, ValueEnum};
use ras_commander_fast_preprocess_core::face_profile::SortAlgorithm;
use ras_commander_fast_preprocess_core::roughness::pack_profiles;
use ras_commander_fast_preprocess_core::{FaceRoughness, FaceTableParams, compute_face_tables_par};
use ras_commander_fast_preprocess_hdf::{
    Area2D, AreaParts, Component, GeometryHdf, resolve_terrain_hdf,
};
use ras_commander_fast_preprocess_stage4::parity::compare as compare_stage4;
use ras_commander_fast_preprocess_stage4::pipeline::AreaMesh;
use ras_commander_fast_preprocess_stage4::resample::{
    NATIVE_SEGMENT_HASH_TYPE_ID, ResampleOptions,
};
use ras_commander_fast_preprocess_stage4::stage1::{
    Stage1Params, StoredStitchTin, run_area_stage1,
};
use ras_commander_fast_preprocess_stage4::sweep::run_area_stages_1_and_4_with;
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain, run_area_with};
use ras_commander_fast_preprocess_terrain::stage2::{
    CompositeMask, MfnBaseOverrides, Stage2Options, Stage2Products, TiffTileRule,
    compute_stage2_area,
};
use serde_json::{Value, json};

use crate::qualified_culverts::{self, Qualified};
use crate::stage1::{Sort, UnitsArg};

/// Former `--mode` (hidden alias, kept so existing scripts work): `native` is the default;
/// `corrected` turns on `--correct-composite-mask` and makes
/// `--units` default to `root`, as the former corrected mode did.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum Mode {
    Native,
    Corrected,
}

/// Release that produced the region oracle. Mapper can leave an earlier HDF File Version.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum RegionOracleVersion {
    #[value(name = "7.0.1")]
    V701,
    #[value(name = "7.0.2")]
    V702,
}

#[derive(ClapArgs, Debug)]
pub struct Args {
    #[command(flatten)]
    pub pipe_corrections: crate::pipes::CorrectionArgs,
    /// Include regenerated pipe products in the write-back bundle for unpinned networks.
    #[arg(long, requires = "out")]
    rebuild_pipes: bool,
    /// Geometry HDF (`.g##.hdf`), opened read-only.
    g_hdf: PathBuf,
    /// Write-back bundle directory to create (`manifest.json` + raw datasets).
    #[arg(long)]
    out: Option<PathBuf>,
    /// 2D flow area name (default: every area).
    #[arg(long)]
    area: Option<String>,
    /// Rayon worker threads (default: all logical CPUs).
    #[arg(long)]
    threads: Option<usize>,
    /// Decoded-tile cache budget in MiB (shared by Stage 1 and Stage 4).
    #[arg(long, default_value_t = DEFAULT_CACHE_BYTES / (1 << 20))]
    cache_mib: u64,
    /// .NET sort tie order of the native producer (Stage 1).
    #[arg(long, value_enum, default_value = "introsort")]
    sort: Sort,
    /// CLR runtime type id `t` mixed into native Stage 4 stitch-TIN edge hashes
    /// (`K(t) = t * 711650207 + 2506965631 mod 2^32`, defect N-3). Default: 9.
    #[arg(long, default_value_t = NATIVE_SEGMENT_HASH_TYPE_ID)]
    stitch_tin_type_id: u32,
    /// Stage 3 conveyance unit constant. Default: `us` (1.486), because native HEC-RAS 7.0.1
    /// applies it to SI models too (workstream J section 4); `root` takes it from the root
    /// `Units System`.
    #[arg(long, value_enum)]
    units: Option<UnitsArg>,
    /// Hidden alias of the former Stage 2 mode (see [`Mode`]).
    #[arg(long, value_enum, hide = true)]
    mode: Option<Mode>,
    /// Correct HEC-RAS defect D-4 (unfixed in 7.0.1 and 7.0.2): start every Composite LC cell
    /// from an empty pixel mask, so composite Manning's n and land-cover parameters do not depend
    /// on cell order or worker count. Off by default (native HEC-RAS behaviour).
    #[arg(long)]
    correct_composite_mask: bool,
    /// Approximate network-share RAS Mapper behaviour (D-5): drop MFN polyline base overrides
    /// when the calibration row count differs from the land-cover class count. By default,
    /// keep the overrides, as HEC-RAS does on local disks.
    #[arg(long)]
    hecras_network_share_mfn_drop: bool,
    /// Correct HEC-RAS defect D-2 (unfixed in 7.0.1 and 7.0.2): let a Green-Ampt layer lack
    /// `Residual Soil Water Content` and `Pore Size Distribution Index` (written as -9999), as
    /// an SCS layer may lack `Minimum Infiltration Rate`. Off by default: HEC-RAS then fails and
    /// writes no tables, and so does the engine.
    #[arg(long)]
    correct_green_ampt_optional: bool,
    /// Correct HEC-RAS defect D-7 (unfixed in 7.0.1 and 7.0.2): when a region or classification
    /// containment TIN splits an already-flagged edge, flag only the two halves, not all four
    /// spokes of the new vertex. Off by default (native HEC-RAS behaviour).
    #[arg(long)]
    correct_split_spokes: bool,
    /// Correct HEC-RAS defect D-8 (unfixed in 7.0.1 and 7.0.2): a Composite LC cell query reads
    /// every tile of a tiled land-cover, soils or impervious GeoTIFF it overlaps; native drops
    /// the last tile column or row when the query reaches into it by less than
    /// (tile size x cell size)^2 / 10^7 map units, and averages those pixels as NoData. Off by
    /// default (native HEC-RAS behaviour).
    #[arg(long)]
    correct_tiff_tile_drop: bool,
    #[arg(long, hide = true, conflicts_with = "hecras_network_share_mfn_drop")]
    correct_face_mann_overrides: bool,
    /// The RAS Mapper worker-thread limit whose Composite LC result to reproduce (defect D-4;
    /// RAS Commander's native recompute uses 1). Ignored with `--correct-composite-mask`.
    #[arg(long, default_value_t = ras_commander_fast_preprocess_terrain::stage2::DEFAULT_HECRAS_WORKERS)]
    hecras_workers: usize,
    /// The logical processor count of the host whose HEC-RAS Composite LC result to reproduce
    /// (defect D-4: it sizes HEC-RAS's cell ranges). Ignored with `--correct-composite-mask`.
    #[arg(long, default_value_t = ras_commander_fast_preprocess_terrain::stage2::DEFAULT_HECRAS_PROCESSORS)]
    hecras_processors: usize,
    /// Compare every stage with the native tables stored in the input.
    #[arg(long)]
    compare: bool,
    /// Compare unqualified storage-area association layouts (including 1D layouts). Bundles are comparison-only.
    #[arg(long, requires = "compare")]
    storage_association_replay: bool,
    /// Compare mixed river, mesh and storage products beside retained 1D bridges (7.0.2 only).
    #[arg(long, requires = "compare", conflicts_with_all = ["out", "area", "storage_association_replay"])]
    mixed_river_replay: bool,
    /// Release that produced the stored region tables (defaults to the HDF File Version).
    #[arg(long, requires = "compare", value_enum)]
    region_oracle_version: Option<RegionOracleVersion>,
    /// Also write the JSON report here.
    #[arg(long)]
    report: Option<PathBuf>,
    /// Correct HEC-RAS defect W-1 (unfixed in 7.0.1 and 7.0.2): Stage 1 crosses faces with the
    /// true outline of rotated non-circular ellipse modifications instead of native's
    /// rotated-frame projection. Off by default (native HEC-RAS behaviour). When it changes a
    /// face, the run lists it in `corrections` and marks written HDF files.
    #[arg(long)]
    correct_rotated_ellipse_crossings: bool,
    /// Native power-routine class for the 1D cross-section tables: `host` follows the HEC-RAS
    /// 7.0.2 CPU dispatch on this machine, `l9` is the AVX2/FMA class and `legacy` the class of
    /// hosts without usable AVX2 and FMA.
    #[arg(long, default_value = "host")]
    power_body: ras_commander_fast_preprocess_xs::PowerBody,
    /// Plain-text `.g##` geometry for the 1D junction endpoint order. Defaults to the geometry
    /// HDF's sibling without the `.hdf` extension.
    #[arg(long)]
    text_geometry: Option<PathBuf>,
    /// Authored .p## unsteady plan for 1D plan-dependent geometry, bridge, or culvert preprocessing.
    /// Defaults to sibling plan discovery.
    #[arg(long)]
    plan: Option<PathBuf>,
}

fn compare_internal_cells(
    regions: &ras_commander_fast_preprocess_terrain::regions::LandCoverRegions,
    native_shape: &[usize],
    native_bytes: &[u8],
) -> (bool, bool) {
    let expected = &regions.internal_cells;
    let (records, remainder) = native_bytes.as_chunks::<8>();
    if native_shape != [expected.len()] || records.len() != expected.len() || !remainder.is_empty()
    {
        return (false, false);
    }

    // Compare the exact multiset and the sequence of (region, bin) keys independently.
    // A row assigned by the fallback has no proven bin and cannot qualify for permutation.
    let mut ordered = true;
    let mut remaining: std::collections::HashMap<_, _> = expected
        .iter()
        .zip(&regions.internal_cell_bins)
        .map(|(&row, &bin)| (row, bin))
        .collect();
    for (record, (&[region, _], &bin)) in records
        .iter()
        .zip(expected.iter().zip(&regions.internal_cell_bins))
    {
        let row = [
            i32::from_le_bytes(record[..4].try_into().unwrap()),
            i32::from_le_bytes(record[4..].try_into().unwrap()),
        ];
        let Some(native_bin) = remaining.remove(&row) else {
            return (false, false);
        };
        ordered &= (row[0], native_bin) == (region, bin) && bin != u32::MAX;
    }
    let same_set = remaining.is_empty() && regions.internal_cell_bins.len() == expected.len();
    (same_set, same_set && ordered)
}

#[cfg(test)]
mod region_comparison_tests {
    use super::compare_internal_cells;
    use ras_commander_fast_preprocess_terrain::regions::LandCoverRegions;

    #[test]
    fn standalone_regions_and_scope_ignore_the_output_sibling() -> anyhow::Result<()> {
        use ras_commander_fast_preprocess_hdf::{
            GeometryHdf, features,
            regions::{TextLandCover, TextRegion},
        };
        use ras_commander_fast_preprocess_stage4::h5write::{self, File};

        let directory = tempfile::tempdir()?;
        let hdf_path = directory.path().join("Export.g01.hdf");
        let sibling = hdf_path.with_extension("");
        let coords = format!("{:16}{:16}{:16}{:16}\n{:16}{:16}\n", 2, 2, 3, 2, 2, 3);
        std::fs::write(
            &sibling,
            format!(
                "River Reach=Unrelated, Fake\nLCMann Region Name=Unrelated\nLCMann Region Polygon=3\n{coords}"
            ),
        )?;
        let bytes = h5write::encode(&File {
            group_attrs: vec![("Geometry/2D Flow Areas".to_string(), Vec::new())],
            ..File::default()
        });
        let geometry = GeometryHdf::from_bytes(&hdf_path, &bytes)?;
        let expected = TextLandCover {
            base: Vec::new(),
            regions: vec![TextRegion {
                name: "Authored".into(),
                polygon: vec![[0., 0.], [1., 0.], [0., 1.]],
                ..TextRegion::default()
            }],
        };
        assert!(features::scan(&geometry)?.features.is_empty());
        let explicit = super::compute_regions(&geometry, Some(&expected))?.unwrap();
        assert_eq!(explicit.attributes[0].0, "Authored");
        assert_eq!(explicit.polygons[0][0][0], [0., 0.]);

        std::fs::write(&hdf_path, bytes)?;
        let existing = GeometryHdf::open(hdf_path)?;
        assert!(!features::scan(&existing)?.features.is_empty());
        let discovered = super::compute_regions(&existing, None)?.unwrap();
        assert_eq!(discovered.attributes[0].0, "Unrelated");
        Ok(())
    }

    #[test]
    fn permutations_are_local_to_each_region_and_bin() {
        let regions = LandCoverRegions {
            internal_cells: vec![[0, 2], [0, 7], [0, 8], [1, 2]],
            internal_cell_bins: vec![3, 3, 4, 3],
            ..LandCoverRegions::default()
        };
        let compare = |rows: [[i32; 2]; 4]| {
            let bytes: Vec<_> = rows
                .into_iter()
                .flatten()
                .flat_map(i32::to_le_bytes)
                .collect();
            compare_internal_cells(&regions, &[4], &bytes)
        };
        assert_eq!(compare([[0, 7], [0, 2], [0, 8], [1, 2]]), (true, true));
        assert_eq!(compare([[0, 8], [0, 2], [0, 7], [1, 2]]), (true, false));
        assert_eq!(compare([[1, 2], [0, 2], [0, 7], [0, 8]]), (true, false));
        assert_eq!(compare([[0, 2], [0, 2], [0, 8], [1, 2]]), (false, false));
        assert_eq!(
            compare_internal_cells(&regions, &[4, 1], &[0; 32]),
            (false, false)
        );
    }
}

pub fn run(args: &Args, common: &crate::Common) -> anyhow::Result<()> {
    run_impl(args, common, None)
}

fn compute_regions(
    geometry: &GeometryHdf,
    authored: Option<&ras_commander_fast_preprocess_hdf::regions::TextLandCover>,
) -> ras_commander_fast_preprocess_terrain::stage2::Stage2Result<
    Option<ras_commander_fast_preprocess_terrain::regions::LandCoverRegions>,
> {
    use ras_commander_fast_preprocess_terrain::regions;
    match authored {
        Some(text) => regions::compute_land_cover_regions_from_text(geometry, text),
        None => regions::compute_land_cover_regions(geometry),
    }
}

pub(crate) fn run_with_geometry(
    args: &Args,
    common: &crate::Common,
    geometry: GeometryHdf,
    land_cover: &ras_commander_fast_preprocess_hdf::regions::TextLandCover,
) -> anyhow::Result<()> {
    run_impl(args, common, Some((geometry, land_cover)))
}

fn run_impl(
    args: &Args,
    common: &crate::Common,
    standalone: Option<(
        GeometryHdf,
        &ras_commander_fast_preprocess_hdf::regions::TextLandCover,
    )>,
) -> anyhow::Result<()> {
    let mut effective = crate::Common {
        storage_association_replay: args.storage_association_replay,
        ..common.clone()
    };
    if args.mixed_river_replay {
        anyhow::ensure!(
            args.compare
                && args.out.is_none()
                && args.area.is_none()
                && !args.storage_association_replay
                && !args.rebuild_pipes
                && standalone.is_none()
                && common.allow_unqualified.is_empty(),
            "mixed river replay requires whole-geometry comparison without output or scope overrides"
        );
        effective.allow_unqualified = MIXED_RIVER_REPLAY_COMPONENTS.to_vec();
    }
    let common = &effective;
    if args.out.is_none() && !args.compare {
        bail!("nothing to do: give --out and/or --compare");
    }
    if let Some(out) = &args.out
        && out.exists()
        && out
            .read_dir()
            .map(|mut d| d.next().is_some())
            .unwrap_or(true)
    {
        bail!("{} exists and is not empty", out.display());
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads.unwrap_or(0))
        .build()
        .context("building the thread pool")?;
    let total = Instant::now();
    let (g, authored) = match standalone {
        Some((geometry, land_cover)) => (geometry, Some(land_cover)),
        None => (
            GeometryHdf::open(&args.g_hdf)
                .with_context(|| format!("opening {}", args.g_hdf.display()))?,
            None,
        ),
    };
    let print_report = authored.is_none();
    // Before anything is written: `--require-supported-version` refuses an unsupported
    // input here.
    let version = crate::version::check(&g, common.require_supported_version)?;
    // Check component scope before creating any output.
    let ungaged_gages =
        match crate::scope::enforce_1d_plan_geometry(&g, args.plan.as_deref(), "all") {
            Ok(gages) => gages,
            Err(error) => {
                if let (Some(refusal), Some(path)) =
                    (error.downcast_ref::<crate::scope::Refused>(), &args.report)
                {
                    std::fs::write(path, serde_json::to_string_pretty(&refusal.report)?)?;
                }
                return Err(error);
            }
        };
    let culvert = qualify_culverts(common, || {
        qualified_culverts::qualify(&g, args.plan.as_deref(), "all", args.report.as_deref())
    })?;
    let bridges = if common.allow_unqualified.is_empty() {
        crate::qualified_bridges::qualify_all(
            &g,
            args.plan.as_deref(),
            args.power_body,
            args.report.as_deref(),
        )?
    } else {
        Vec::new()
    };
    let scope = crate::scope::enforce_with_structures(
        &g,
        &args.g_hdf,
        "all",
        common,
        &version,
        args.report.as_deref(),
        crate::scope::QualifiedStructures {
            culverts: culvert.is_some(),
            bridge: !bridges.is_empty(),
        },
    )?;
    if args.mixed_river_replay {
        validate_mixed_river_replay(&g, &scope, args, &version)?;
    }
    let rebuilt_pipes = if args.rebuild_pipes {
        crate::pipes::build_for_all(&g, args.pipe_corrections)?
    } else {
        None
    };
    let (pipe_networks, pipe_corrections) = match &rebuilt_pipes {
        Some(pipes) => (pipes.networks.clone(), pipes.corrections.clone()),
        None => {
            crate::pipes::qualify_all(&g, args.compare, args.out.is_some(), args.pipe_corrections)?
        }
    };
    // Compute the 1D tables before writing a bundle. Refuse a geometry containing
    // an unsupported section, cell, junction, slice, or lateral connectivity layout.
    let has_cross_sections = scope.features.features.iter().any(|f| {
        f.component == ras_commander_fast_preprocess_hdf::Component::CrossSections && f.count > 0
    });
    // Under `--allow-unqualified-component`, unqualified 1D components get no tables.
    let mixed_river = scope.mixed_river || args.mixed_river_replay;
    let mixed_weir = if mixed_river {
        Some(
            verified_mixed_weir(&g)
                .map_err(|error| mixed_refusal(&scope, args, &version, &error))?,
        )
    } else {
        None
    };
    let one_d = if has_cross_sections && (scope.one_d_qualified() || args.mixed_river_replay) {
        let computed = if mixed_river {
            crate::xs_htab::compute_mixed(
                &g,
                &args.g_hdf,
                args.text_geometry.clone(),
                args.power_body,
                if args.mixed_river_replay {
                    crate::xs_htab::MixedMode::Comparison
                } else if let [bridge] = bridges.as_slice() {
                    crate::xs_htab::MixedMode::QualifiedBridge(&bridge.name)
                } else {
                    crate::xs_htab::MixedMode::Qualified
                },
            )
        } else {
            crate::xs_htab::compute(
                &g,
                &args.g_hdf,
                args.text_geometry.clone(),
                args.power_body,
                &ungaged_gages,
                args.storage_association_replay && !scope.storage_associations.datasets.is_empty(),
            )
        };
        match computed {
            Ok(t) => Some(t),
            Err(e) => match e.downcast_ref::<ras_commander_fast_preprocess_xs::Refused>() {
                Some(r) => {
                    let message = format!(
                        "refused: {}: {r} (nothing was written)",
                        args.g_hdf.display()
                    );
                    let mut report = json!({
                        "status": "refused", "command": "all", "geometry": args.g_hdf.display().to_string(),
                        "wrote": false,
                    });
                    version.record(&mut report);
                    scope.record(&args.g_hdf, &mut report);
                    report["refused"] = json!({
                        "reason": "1d-tables-refused", "message": message, "items": r.reasons,
                    });
                    if let Some(p) = &args.report {
                        std::fs::write(p, serde_json::to_string_pretty(&report)?)?;
                    }
                    return Err(crate::scope::Refused { report, message }.into());
                }
                None => return Err(e),
            },
        }
    } else {
        None
    };
    for bridge in &bridges {
        bridge.check_inputs(&g)?;
    }
    // In mixed Storage Area + 2D or mixed 1D/2D + SA geometries, compute
    // `Geometry/Storage Areas/Polygon Area` before writing anything so an absent or unreadable
    // storage-area table fails closed rather than silently omitting Polygon Area.
    let sa_count = scope
        .features
        .count(ras_commander_fast_preprocess_hdf::Component::StorageAreas);
    let one_d_has_polygon_area = one_d
        .as_ref()
        .is_some_and(|computed| computed.polygon_area.is_some());
    let storage_polygon_area = if sa_count > 0
        && ((one_d.is_none() && scope.sa_2d_qualified())
            || !scope.storage_associations.datasets.is_empty()
            || (one_d.is_some() && one_d_has_polygon_area && mixed_river))
    {
        let product = ras_commander_fast_preprocess_xs::polygon_areas(&g)?.ok_or_else(|| {
            anyhow::anyhow!(
                "geometry has {sa_count} storage area(s) but \
                 Geometry/Storage Areas/Attributes is absent or empty in {}",
                args.g_hdf.display()
            )
        })?;
        let inputs_sha256 = ras_commander_fast_preprocess_xs::polygon_inputs_sha256(&g)?
            .ok_or_else(|| {
                anyhow::anyhow!(
                    "Geometry/Storage Areas polygon inputs are missing in {}",
                    args.g_hdf.display()
                )
            })?;
        Some((product, inputs_sha256))
    } else {
        None
    };
    let names = match &args.area {
        Some(a) => vec![a.clone()],
        None if one_d.is_some() || rebuilt_pipes.is_some() => g.area_names().unwrap_or_default(),
        None => g.area_names()?,
    };
    let sort = match args.sort {
        Sort::Introsort => SortAlgorithm::Introsort,
        Sort::Legacy => SortAlgorithm::LegacyQuickSort,
    };
    // One walk memory for the geometry: native's region TINs keep their remembered start from
    // one 2D area to the next (areas are processed in index order).
    let legacy_corrected = args.mode == Some(Mode::Corrected);
    let correct_d4 = args.correct_composite_mask || legacy_corrected;
    if args.correct_face_mann_overrides {
        eprintln!(
            "ras-preprocess: note: --correct-face-mann-overrides is obsolete; applying MFN base overrides is the default."
        );
    }
    let share_mfn_drop = args.hecras_network_share_mfn_drop;
    let mut corrections = crate::corrections::Corrections::with_stage2(
        args.correct_rotated_ellipse_crossings,
        correct_d4,
        share_mfn_drop,
    );
    corrections.request_green_ampt(args.correct_green_ampt_optional);
    corrections.request_split_spokes(args.correct_split_spokes);
    corrections.request_tiff_tiles(args.correct_tiff_tile_drop);
    use ras_commander_fast_preprocess_core::tin_rules::{
        SplitSpokeRule, set_split_spoke_rule, split_spoke_fallbacks,
    };
    set_split_spoke_rule(if args.correct_split_spokes {
        SplitSpokeRule::Corrected
    } else {
        SplitSpokeRule::Native
    });
    for (flag, v) in [
        ("--hecras-workers", args.hecras_workers),
        ("--hecras-processors", args.hecras_processors),
    ] {
        if !(1..=ras_commander_fast_preprocess_terrain::stage2::NATIVE_PARTITION_MAX_WORKERS)
            .contains(&v)
        {
            anyhow::bail!(
                "{flag} {v}: must be 1 to {}",
                ras_commander_fast_preprocess_terrain::stage2::NATIVE_PARTITION_MAX_WORKERS
            );
        }
    }
    let native_mask = CompositeMask::native_on(args.hecras_workers, args.hecras_processors);
    let with = |d4: bool, share_drop: bool| Stage2Options {
        composite_mask: if d4 {
            CompositeMask::Fresh
        } else {
            native_mask
        },
        mfn_base_overrides: if share_drop {
            MfnBaseOverrides::NetworkShareDropWhenMismatched
        } else {
            MfnBaseOverrides::Applied
        },
        correct_green_ampt_optional: args.correct_green_ampt_optional,
        tiff_tile_rule: if args.correct_tiff_tile_drop {
            TiffTileRule::Corrected
        } else {
            TiffTileRule::Native
        },
        ..Stage2Options::default()
    };
    let s2_options = with(correct_d4, share_mfn_drop).for_geometry();
    // Run each requested option against its default rule, using the same area order and a
    // separate walk memory.
    let s2_native_d4 = correct_d4.then(|| with(false, share_mfn_drop).for_geometry());
    let s2_local_d5 = share_mfn_drop.then(|| with(correct_d4, false).for_geometry());
    let mut bundle = args
        .out
        .as_ref()
        .map(|d| Bundle::new(d.clone()))
        .transpose()?;
    let mut reports = Vec::new();
    let mut manifest_areas = Vec::new();
    let mut notices = crate::notices::Notices::default();
    if common.allow_unqualified_from_env && !common.allow_unqualified.is_empty() {
        notices.add_env_allow_unqualified(&common.allow_unqualified);
    }
    for name in &names {
        let mut sec = serde_json::Map::new();
        let mut t = Instant::now();
        let mut lap = |sec: &mut serde_json::Map<String, Value>, k: &str| {
            sec.insert(k.into(), json!(t.elapsed().as_secs_f64()));
            t = Instant::now();
        };
        let parts = if args.compare || (version.legacy_2d() && args.out.is_some()) {
            AreaParts::ALL
        } else {
            AreaParts::TOPOLOGY
        };
        let mut area = pool.install(|| g.read_area_parts(Some(name), parts))?;
        lap(&mut sec, "geometry_read");

        let geom_tf = g
            .file()
            .group("Geometry")
            .ok()
            .and_then(|grp| grp.attributes().ok())
            .and_then(|a| {
                ras_commander_fast_preprocess_hdf::attrs::decode_attributes(&a)
                    .get("Terrain Filename")
                    .and_then(|v| v.as_str().map(str::to_owned))
            })
            .filter(|s| !s.trim().is_empty());
        let area_tf = area
            .attributes
            .terrain_filename
            .as_deref()
            .filter(|s| !s.trim().is_empty());
        let terrain_hdf = match (geom_tf.as_deref(), area_tf) {
            (Some(gtf), Some(atf)) => resolve_terrain_hdf(&args.g_hdf, gtf)
                .or_else(|_| resolve_terrain_hdf(&args.g_hdf, atf))?,
            (Some(tf), None) | (None, Some(tf)) => resolve_terrain_hdf(&args.g_hdf, tf)?,
            (None, None) => anyhow::bail!("{name}: no Terrain Filename"),
        };
        let terrain = scope.terrain_result(
            Terrain::open_with(
                &terrain_hdf,
                corrections
                    .terrain_options(args.cache_mib << 20)
                    .with_legacy_66(version.legacy_2d()),
            )
            .with_context(|| format!("opening terrain {}", terrain_hdf.display())),
            &args.g_hdf,
            "all",
            &version,
            args.report.as_deref(),
        )?;
        notices.add_terrain(&terrain);
        let tin = StoredStitchTin::read(&terrain_hdf)?;
        lap(&mut sec, "terrain_open");

        // Stage 2 runs first: it needs only the mesh and the layers, and running it after
        // Stage 1 (with a full tile cache and heap) made its point sampling several times slower.
        let spokes_before = split_spoke_fallbacks();
        let s2 = pool
            .install(|| compute_stage2_area(&g, &area, &s2_options))
            .map_err(|e| anyhow::anyhow!("{name}: stage 2: {e}"))?;
        let spokes = split_spoke_fallbacks() - spokes_before;
        if args.correct_split_spokes && spokes > 0 {
            corrections.add_split_spokes_area(name);
        }
        if args.correct_tiff_tile_drop && s2.tiff_tile_drop_pixels > 0 {
            corrections.add_tiff_tiles_area(name);
        }
        // Where the native and corrected D-7/D-8 rules part (zero: identical either way).
        let d78 = json!({"split_spoke_lookups": spokes, "tiff_tile_drop_pixels": s2.tiff_tile_drop_pixels});
        if s2.green_ampt_optional_corrected {
            corrections.add_green_ampt_area(name);
        }
        if s2.composite_lc && !correct_d4 {
            notices.add_composite_mask(name, args.hecras_workers, args.hecras_processors);
        }
        if let Some(schedule) = s2.d4_schedule_override.as_deref() {
            notices.add_d4_schedule_override(name, schedule);
        }
        if s2.mfn_calibration_rows_mismatch {
            notices.add_mfn_network_share(name);
        }
        if let Some(o) = &s2_native_d4 {
            let alt = pool
                .install(|| compute_stage2_area(&g, &area, o))
                .map_err(|e| anyhow::anyhow!("{name}: stage 2 (native composite mask): {e}"))?;
            if let Some(schedule) = alt.d4_schedule_override.as_deref() {
                notices.add_d4_schedule_override(name, schedule);
            }
            if s2.composite_lc && !same_stage2(&s2, &alt) {
                corrections.add_composite_mask_area(name);
            }
        }
        if let Some(o) = &s2_local_d5 {
            let alt = pool
                .install(|| compute_stage2_area(&g, &area, o))
                .map_err(|e| {
                    anyhow::anyhow!("{name}: stage 2 (local face Mann n base table): {e}")
                })?;
            if s2.mfn_calibration_rows_mismatch && !same_stage2(&s2, &alt) {
                corrections.add_face_mann_area(name);
            }
        }
        lap(&mut sec, "stage2");

        // Stage 1.
        let tol = area
            .record
            .as_ref()
            .and_then(|r| r.face_profile_tol)
            .or(area.attributes.face_profile_tolerance)
            .unwrap_or(f32::NAN);
        let s1_params = Stage1Params {
            filter_tol: tol,
            sort,
            stitch_tin: true,
            fast_decode: true,
        };
        let resample = ResampleOptions::with_stitch_type_id(args.stitch_tin_type_id);
        // Stage 1 and the terrain half of Stage 4 share one sweep over the terrain tiles; the
        // Stage 4 base clamp waits for Stage 3 (workstream I). `RAS_PREPROCESS_ALL_SWEEP=separate`
        // runs the stages one after the other instead.
        let (s1, s4_unclamped, sweep_report, cache_after_s1) = if separate_stages() {
            let s1 = pool.install(|| run_area_stage1(&area, &terrain, tin.as_ref(), s1_params))?;
            let cache = terrain.cache_stats();
            lap(&mut sec, "stage1");
            (s1, None, None, cache)
        } else {
            let out = pool
                // Nothing reads the terrain after the sweep, so its tiles are released.
                .install(|| {
                    run_area_stages_1_and_4_with(
                        &area,
                        &terrain,
                        tin.as_ref(),
                        s1_params,
                        resample,
                        true,
                    )
                })
                .map_err(|e| anyhow::anyhow!("{name}: stages 1 and 4: {e}"))?;
            let cache = terrain.cache_stats();
            lap(&mut sec, "stage1_stage4_sweep");
            (
                out.stage1,
                Some(out.stage4_unclamped),
                Some(out.report),
                cache,
            )
        };

        corrections.add_layers(&s1.report.corrected_layers);

        // Stage 3 from the Rust profiles and roughness.
        let tolr = area.tolerances();
        let (units, _) = crate::stage1::resolve_units(
            args.units,
            !legacy_corrected,
            area.root.is_us_customary(),
        );
        let default_elev_tol = if area.root.is_us_customary() != Some(false) {
            0.01f32
        } else {
            0.003f32
        };
        let default_laminar = if area.root.is_us_customary() != Some(false) {
            0.2f32
        } else {
            0.06f32
        };
        let s3_params = FaceTableParams {
            elev_tol: tolr.face_area_elevation.unwrap_or(default_elev_tol),
            conveyance_ratio_tol: tolr.face_conveyance_ratio.unwrap_or(0.02f32),
            laminar_depth: tolr.laminar_depth.unwrap_or(default_laminar),
            units,
        };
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
        let s3 = pool
            .install(|| {
                compute_face_tables_par(&s1.profile_info, &s1.profile_values, roughness, &s3_params)
            })
            .map_err(|e| anyhow::anyhow!("{name}: stage 3: {e}"))?;
        notices.add_long_faces(name, &s1.profile_info);
        lap(&mut sec, "stage3");

        // Compare Stages 1-3 before the face minima are replaced.
        let mut parity = serde_json::Map::new();
        if args.compare {
            parity.insert(
                "stage1".into(),
                crate::stage1::profile_comparison(&version, &s1, &area, false, 5)?,
            );
            parity.insert(
                "stage2_cell_n".into(),
                compare_f32(&s2.cell_n, area.cells_center_mannings_n.as_deref()),
            );
            parity.insert(
                "stage2_families".into(),
                compare_stage2_families(&g, name, &s2.families),
            );
            parity.insert("stage3".into(), compare_stage3(&s3, &area));
        }

        // Stage 4 clamps to the Rust Stage 3 face minima.
        let native_face_min = area
            .faces_minimum_elevation
            .replace(s3.minimum_elevation.clone());
        let mut s4 = match s4_unclamped {
            Some(mut s4) => {
                let mesh = AreaMesh::topology_only(&area)?;
                s4.apply_face_clamp(&mesh.topology, &s3.minimum_elevation)?;
                lap(&mut sec, "stage4_clamp");
                s4
            }
            None => {
                let s4 = pool.install(|| run_area_with(&area, &terrain, resample, None))?;
                lap(&mut sec, "stage4");
                s4
            }
        };
        s4.facepoints_elevation = Some(s1.facepoints_elevation.clone());
        if args.compare {
            parity.insert(
                "stage4".into(),
                serde_json::to_value(compare_stage4(&s4, &area))?,
            );
            lap(&mut sec, "compare");
        }
        area.faces_minimum_elevation = native_face_min;

        // 6.6 stores no face profiles. On modified terrain its downstream
        // curves can differ from 7.x even with the same mesh and rasters.
        // Never publish that replay until the native face and cell products
        // agree. A comparison without --out remains available for diagnosis.
        if version.legacy_2d()
            && args.out.is_some()
            && terrain.modifications.is_some()
            && !legacy_terrain_matches(&area, &s3, &s4)
        {
            let error = ras_commander_fast_preprocess_stage4::terrain::TerrainError::UnsupportedModification(
                format!("{name}: modified HEC-RAS 6.6 terrain requires bitwise agreement with stored native face and cell tables. Run all --compare without --out for diagnostics")
            );
            return scope.terrain_result(
                Err(error.into()),
                &args.g_hdf,
                "all",
                &version,
                args.report.as_deref(),
            );
        }

        if let Some(b) = bundle.as_mut() {
            let i = |v: &[[i32; 2]]| v.as_flattened().to_vec();
            // The Stage 1 intermediates feed Stages 3 and 4 in both layouts.
            // Only 7.x has targets for these three datasets in the geometry HDF.
            if !version.legacy_2d() {
                b.i32s(name, "Faces Profile Info", 1, &i(&s1.profile_info), 2)?;
                b.f32s(
                    name,
                    "Faces Profile Values",
                    1,
                    s1.profile_values.as_flattened(),
                    2,
                )?;
            }
            b.f32s(name, "Cells Center Manning's n", 2, &s2.cell_n, 1)?;
            let mut families = Vec::new();
            for fam in &s2.families {
                let assoc = fam.family.association_name();
                for (p, v) in &fam.output.parameters {
                    b.f32s(name, &format!("{assoc}/{p}"), 2, v, 1)?;
                }
                b.i32s(
                    name,
                    &format!("{assoc}/Cell Center Classifications"),
                    2,
                    &fam.output.cell_classifications,
                    1,
                )?;
                b.i32s(
                    name,
                    &format!("{assoc}/Face Center Classifications"),
                    2,
                    &fam.output.face_classifications,
                    1,
                )?;
                families.push(assoc);
            }
            b.i32s(name, "Faces Area Elevation Info", 3, &i(&s3.info), 2)?;
            b.f32s(
                name,
                "Faces Area Elevation Values",
                3,
                s3.values.as_flattened(),
                4,
            )?;
            b.f32s(name, "Faces Minimum Elevation", 3, &s3.minimum_elevation, 1)?;
            b.f32s(
                name,
                "Faces Low Elevation Centroid",
                3,
                &s3.low_elevation_centroid,
                1,
            )?;
            b.i32s(
                name,
                "Cells Volume Elevation Info",
                4,
                &i(&s4.volume_info),
                2,
            )?;
            b.f32s(
                name,
                "Cells Volume Elevation Values",
                4,
                s4.volume_values.as_flattened(),
                2,
            )?;
            b.f32s(name, "Cells Surface Area", 4, &s4.surface_area, 1)?;
            b.f32s(name, "Cells Minimum Elevation", 4, &s4.minimum_elevation, 1)?;
            if !version.legacy_2d() {
                b.f32s(name, "FacePoints Elevation", 4, &s1.facepoints_elevation, 1)?;
            }
            manifest_areas.push(json!({
                "area": name,
                "families": families,
                "multiple_face_mann_n": s2.multiple_face_mann_n,
                "composite_lc": s2.composite_lc,
                "attributes": {
                    "Manning's n": s2.n0,
                    "Multiple Face Mann n": s2.multiple_face_mann_n as u8,
                    "Composite LC": s2.composite_lc as u8,
                    "Cell Volume Tolerance": tolr.cell_volume,
                    "Cell Minimum Area Fraction": tolr.cell_min_area_fraction,
                    "Face Profile Tolerance": tolr.face_profile,
                    "Face Area Elevation Tolerance": tolr.face_area_elevation,
                    "Face Area Conveyance Ratio": tolr.face_conveyance_ratio,
                    "Laminar Depth": tolr.laminar_depth,
                },
            }));
            lap(&mut sec, "write");
        }

        reports.push(json!({
            "area": name,
            "terrain": terrain_hdf.display().to_string(),
            "faces": s1.profile_info.len(),
            "cells": s4.volume_info.len(),
            "seconds": sec,
            "stage1": s1.report,
            "stage1_cache": serde_json::from_str::<Value>(&cache_after_s1.to_json()).unwrap_or_default(),
            "stage2_timings": {
                "load": s2.timings.load_s, "points": s2.timings.points_s,
                "polylines": s2.timings.polylines_s, "composite": s2.timings.composite_s,
            },
            "stage4": s4.report,
            "tin_and_tiff_rules": d78,
            "sweep": sweep_report,
            "terrain_io": terrain.io_report(),
            "parity": parity,
        }));
    }
    // Geometry/Land Cover (Manning's n): calibration regions and their membership (R2).
    // A failure here is reported, not fatal: the 2D tables above do not depend on it.
    let (regions, mut regions_report) = match pool.install(|| compute_regions(&g, authored)) {
        Ok(r) => (r, Value::Null),
        Err(e) => {
            eprintln!("ras-preprocess: warning: land cover regions not computed: {e}");
            (None, json!({"error": e.to_string()}))
        }
    };
    if let Some(r) = &regions {
        use ras_commander_fast_preprocess_terrain::regions::LandCoverRegions;
        let allow_within_bin_order = args.region_oracle_version.map_or(
            version.file_version.as_deref() == Some(crate::version::V701),
            |release| release == RegionOracleVersion::V701,
        );
        let mut parity = serde_json::Map::new();
        for (name, dtype, shape, bytes) in r.datasets() {
            let path = LandCoverRegions::path(&name);
            if let Some(b) = bundle.as_mut() {
                b.put_geometry(&path, &dtype, shape.clone(), &bytes, None)?;
            }
            if args.compare {
                let entry = match g.read_raw(&path)? {
                    None => json!({"native": "absent"}),
                    Some((nshape, nb)) => {
                        let nshape: Vec<usize> = nshape.iter().map(|&x| x as usize).collect();
                        let bitwise = nshape == shape && nb == bytes;
                        let mut e = json!({
                            "bitwise": bitwise,
                            "equivalent": bitwise,
                            "rows": shape[0],
                            "native_rows": nshape.first(),
                        });
                        if name == "Internal Cells" {
                            let (same_set, same_bins_in_order) =
                                compare_internal_cells(r, &nshape, &nb);
                            e["same_set"] = json!(same_set);
                            e["same_bins_in_order"] = json!(same_bins_in_order);
                            e["equivalent"] =
                                json!(bitwise || (allow_within_bin_order && same_bins_in_order));
                            e["comparison"] = json!(if allow_within_bin_order {
                                "within-bin-permutation"
                            } else {
                                "bitwise"
                            });
                        }
                        e
                    }
                };
                parity.insert(name, entry);
            }
        }
        regions_report = json!({
            "source": r.source,
            "regions": r.attributes.iter().map(|a| json!({"name": a.0, "2d_area": a.1})).collect::<Vec<_>>(),
            "internal_cells": r.internal_cells.len(),
            "internal_faces": r.internal_faces.len(),
            "external_faces": r.external_faces.len(),
            "equivalent": args.compare.then(|| parity.values().all(|e| e["equivalent"] == true)),
            "parity": parity,
        });
    }
    let storage_areas_report = if let Some((product, inputs_sha256)) = &storage_polygon_area {
        if let Some(b) = bundle.as_mut() {
            b.put_geometry(
                &product.path,
                &product.element.dtype(),
                product.shape.clone(),
                &product.bytes,
                Some(inputs_sha256.as_str()),
            )?;
        }
        let mut associations = serde_json::Map::new();
        for table in &scope.storage_associations.datasets {
            if let Some(b) = bundle.as_mut() {
                b.put_geometry(
                    &table.path,
                    &table.dtype,
                    table.shape.clone(),
                    &table.bytes,
                    Some(inputs_sha256.as_str()),
                )?;
            }
            if args.compare {
                let bitwise = g.read_raw(&table.path)?.is_some_and(|(shape, bytes)| {
                    shape
                        .iter()
                        .copied()
                        .eq(table.shape.iter().map(|&size| size as u64))
                        && bytes == table.bytes
                });
                associations.insert(table.path.clone(), json!({"bitwise": bitwise}));
            }
        }
        let count = product.shape.first().copied().unwrap_or(0);
        let mut entry = json!({
            "count": count,
            "dataset": product.path,
            "source_inputs_sha256": inputs_sha256,
            "associations": associations,
        });
        if args.compare {
            let rust_vals: Vec<f64> = product
                .bytes
                .as_chunks::<8>()
                .0
                .iter()
                .map(|c| f64::from_le_bytes(*c))
                .collect();
            let sa_group = g
                .file()
                .group(ras_commander_fast_preprocess_xs::STORAGE_AREAS)
                .with_context(|| {
                    format!(
                        "opening {} to compare {}",
                        ras_commander_fast_preprocess_xs::STORAGE_AREAS,
                        product.path
                    )
                })?;
            let (_, sa_datasets) = sa_group.member_names().with_context(|| {
                format!(
                    "listing {} to compare {}",
                    ras_commander_fast_preprocess_xs::STORAGE_AREAS,
                    product.path
                )
            })?;
            let native_vals: Option<Vec<f64>> =
                if sa_datasets.iter().any(|name| name == "Polygon Area") {
                    let ds = sa_group
                        .dataset("Polygon Area")
                        .with_context(|| format!("opening {}", product.path))?;
                    let arr = ds
                        .read_array::<f64>()
                        .with_context(|| format!("reading {}", product.path))?;
                    Some(arr.into_raw_vec_and_offset().0)
                } else {
                    None
                };
            entry["polygon_area"] = compare_f64(&rust_vals, native_vals.as_deref());
        }
        Some(entry)
    } else {
        None
    };
    let mut report = json!({
        "geometry": args.g_hdf.display().to_string(),
        "threads": pool.current_num_threads(),
        "sort": sort.name(),
        "stitch_tin_type_id": args.stitch_tin_type_id,
        // Former field: `native` unless a Stage 2 correction was requested.
        "mode": if correct_d4 { "corrected" } else { "native" },
        "stage2_corrections_requested": {"composite_mask": correct_d4, "network_share_mfn_drop": share_mfn_drop},
        "hecras_workers": args.hecras_workers,
        "hecras_processors": args.hecras_processors,
        "units": format!("{:?}", args.units.unwrap_or(if legacy_corrected { UnitsArg::Root } else { UnitsArg::Us })).to_lowercase(),
        "areas": reports,
        "pipe_networks": pipe_networks,
        "land_cover_regions": regions_report,
        "total_seconds": total.elapsed().as_secs_f64(),
    });
    if let Some(sa) = storage_areas_report {
        report["storage_areas"] = sa;
        if !scope.storage_associations.datasets.is_empty() {
            report["storage_area_association_inputs"] = json!({
                "references": scope.storage_associations.references,
                "sources": scope.storage_associations.sources,
            });
            if args.storage_association_replay {
                report["storage_area_association_inputs"]["qualification_replay"] = json!(true);
            }
        }
    }
    version.record(&mut report);
    scope.record(&args.g_hdf, &mut report);
    if args.mixed_river_replay {
        let one_d = one_d
            .as_ref()
            .context("mixed river replay compiled no 1D tables")?;
        let weir = mixed_weir
            .as_ref()
            .context("mixed river replay compiled no weir map")?;
        report["mixed_river_replay"] = json!({
            "comparison_only": true,
            "bridge_rating_families": "retained; not evaluated",
            "one_d": one_d.compare_mixed_replay(&g)?,
            "default_weir_connectivity": {
                "path": "Geometry/Structures/Default Weir Connectivity",
                "rows": weir.shape[0],
                "status": "bitwise",
            },
        });
    }
    notices.emit(&mut report);
    corrections.emit(&mut report);
    report["corrections"]
        .as_array_mut()
        .unwrap()
        .extend(pipe_corrections);
    if let Some(t) = &one_d {
        report["one_d"] = match &bundle {
            Some(b) => {
                let mut summary = t.write_with_bridges(
                    &b.dir.join(ONE_D_BUNDLE),
                    args.storage_association_replay,
                    &bridges,
                )?;
                summary["bundle"] = json!(ONE_D_BUNDLE);
                summary
            }
            None => t.summary(),
        };
    }
    if let Some(culvert) = &culvert {
        report["culverts"] = match &bundle {
            Some(bundle) => culvert.write_bundle(&bundle.dir.join("culverts"), &args.g_hdf)?,
            None => json!({"structure": culvert.name, "curves": culvert.family.info.len()}),
        };
    }
    if bridges.len() == 1 {
        report["bridge"] = bridges[0].summary();
    } else if !bridges.is_empty() {
        report["bridges"] = json!(bridges.iter().map(|b| b.summary()).collect::<Vec<_>>());
    }
    if let Some(b) = bundle {
        if let Some(pipes) = rebuilt_pipes {
            let subdir = "pipes";
            pipes.write(&b.dir.join(subdir), &args.g_hdf)?;
            report["pipe_bundle"] = json!(subdir);
        }
        if let Some(weir) = &mixed_weir {
            let name = "structures";
            crate::structures::write_bundle(
                &b.dir.join(name),
                &args.g_hdf,
                None,
                Some(weir),
                false,
            )?;
            report["structure_bundle"] = json!(name);
        }
        publish_bundle(
            b,
            &args.g_hdf,
            &report,
            manifest_areas,
            culvert.as_ref(),
            args.report.as_deref(),
        )?;
    }
    let text = serde_json::to_string_pretty(&report)?;
    if let Some(p) = &args.report {
        std::fs::write(p, &text).with_context(|| format!("writing {}", p.display()))?;
    }
    if print_report {
        println!("{text}");
    }
    Ok(())
}

const MIXED_RIVER_REPLAY_COMPONENTS: [Component; 8] = [
    Component::RiverReaches,
    Component::CrossSections,
    Component::InlineStructures,
    Component::LateralStructures,
    Component::StorageAreas,
    Component::StorageAreaConnections,
    Component::TwoDConnections,
    Component::Bridges,
];

fn validate_mixed_river_replay(
    g: &GeometryHdf,
    scope: &crate::scope::Scope,
    args: &Args,
    version: &crate::version::VersionCheck,
) -> anyhow::Result<()> {
    let f = &scope.features;
    if version.file_version.as_deref() != Some(crate::scope::XS_FILE_VERSION)
        || f.count(Component::RiverReaches) != 1
        || f.count(Component::CrossSections) == 0
        || f.count(Component::Bridges) == 0
        || crate::scope::flow_area_count(g)? == 0
        || f.features
            .iter()
            .any(|feature| !MIXED_RIVER_REPLAY_COMPONENTS.contains(&feature.component))
    {
        return Err(mixed_refusal(
            scope,
            args,
            version,
            &anyhow::anyhow!(
                "comparison requires a 7.0.2 single reach with cross sections, 1D bridges and a 2D mesh, with only weir, inline and storage components"
            ),
        ));
    }
    Ok(())
}

fn qualify_culverts(
    common: &crate::Common,
    qualify: impl FnOnce() -> anyhow::Result<Option<Qualified>>,
) -> anyhow::Result<Option<Qualified>> {
    if common.allow_unqualified.contains(&Component::Culverts) {
        Ok(None)
    } else {
        qualify()
    }
}

fn publish_bundle(
    bundle: Bundle,
    geometry: &Path,
    report: &Value,
    areas: Vec<Value>,
    culvert: Option<&Qualified>,
    report_path: Option<&Path>,
) -> anyhow::Result<()> {
    if let Some(culvert) = culvert {
        culvert
            .verify_inputs()
            .map_err(|error| qualified_culverts::refused(geometry, "all", report_path, &error))?;
    }
    bundle.finish(geometry, report, areas)
}

/// `RAS_PREPROCESS_ALL_SWEEP=separate`: run Stage 1 and Stage 4 as separate passes (the
/// workstream H order) instead of one sweep.
fn separate_stages() -> bool {
    std::env::var("RAS_PREPROCESS_ALL_SWEEP")
        .is_ok_and(|v| v.trim().eq_ignore_ascii_case("separate"))
}

/// Stage 2 classification families (infiltration, percent impervious,...) against the native
/// `<area>/<Family>/` group: every parameter array, both classification arrays and the
/// `Properties` table. A native family group that Rust did not produce is reported as well.
fn compare_stage2_families(
    g: &GeometryHdf,
    area: &str,
    families: &[ras_commander_fast_preprocess_terrain::stage2::FamilyProducts],
) -> Value {
    let base = format!("Geometry/2D Flow Areas/{area}");
    let mut out = serde_json::Map::new();
    let mut produced = Vec::new();
    for fam in families {
        let assoc = fam.family.association_name();
        produced.push(assoc);
        let group = format!("{base}/{assoc}");
        let mut f = serde_json::Map::new();
        let native_names = g.dataset_names(&group);
        if native_names.is_empty() {
            out.insert(assoc.into(), json!({"native": "absent"}));
            continue;
        }
        for (p, v) in &fam.output.parameters {
            let native = g.read_f32s(&format!("{group}/{p}")).ok().flatten();
            f.insert(p.clone(), compare_f32(v, native.as_deref()));
        }
        for (k, v) in [
            (
                "Cell Center Classifications",
                &fam.output.cell_classifications,
            ),
            (
                "Face Center Classifications",
                &fam.output.face_classifications,
            ),
        ] {
            let native = g.read_i32s(&format!("{group}/{k}")).ok().flatten();
            f.insert(k.into(), compare_i32(v, native.as_deref()));
        }
        let native_props = ras_commander_fast_preprocess_hdf::landcover::read_compound(
            g.file(),
            &format!("{group}/Properties"),
        )
        .ok()
        .flatten();
        f.insert(
            "Properties".into(),
            match native_props {
                None if fam.properties.is_empty() => json!({"native": "absent", "rust": "absent"}),
                None => json!({"native": "absent", "rust_rows": fam.properties.len()}),
                Some(t) => {
                    let native: Vec<(String, f32)> = (0..t.rows.len())
                        .map(|r| (t.text(r, "Name"), t.f32(r, "Value")))
                        .collect();
                    let same =
                        |a: f32, b: f32| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
                    let equal = native.len() == fam.properties.len()
                        && native
                            .iter()
                            .zip(&fam.properties)
                            .all(|(a, b)| a.0.trim() == b.0.trim() && same(a.1, b.1));
                    json!({"rows": native.len(), "equal": equal})
                }
            },
        );
        let rust_names: Vec<String> = fam
            .output
            .parameters
            .iter()
            .map(|(p, _)| p.clone())
            .chain([
                "Cell Center Classifications".into(),
                "Face Center Classifications".into(),
                "Properties".into(),
            ])
            .collect();
        let not_produced: Vec<&String> = native_names
            .iter()
            .filter(|n| !rust_names.contains(n))
            .collect();
        if !not_produced.is_empty() {
            f.insert("native_not_produced".into(), json!(not_produced));
        }
        out.insert(assoc.into(), Value::Object(f));
    }
    // Native family groups Rust did not produce at all.
    let (groups, _) = g
        .file()
        .group(&base)
        .ok()
        .and_then(|gr| gr.member_names().ok())
        .unwrap_or_default();
    let missing: Vec<&String> = groups
        .iter()
        .filter(|n| !produced.contains(&n.as_str()))
        .collect();
    if !missing.is_empty() {
        out.insert("native_groups_not_produced".into(), json!(missing));
    }
    Value::Object(out)
}

/// Exact comparison of an integer dataset.
fn compare_i32(rust: &[i32], native: Option<&[i32]>) -> Value {
    let Some(native) = native else {
        return json!({"native": "absent"});
    };
    if rust.len() != native.len() {
        return json!({"length_mismatch": [rust.len(), native.len()]});
    }
    let diff: Vec<usize> = (0..rust.len()).filter(|&k| rust[k] != native[k]).collect();
    json!({"compared": rust.len(), "equal": rust.len() - diff.len(), "first_differing": &diff[..diff.len().min(10)]})
}

/// Bitwise comparison of a scalar dataset: matching values, max ulp of the others.
fn compare_f32(rust: &[f32], native: Option<&[f32]>) -> Value {
    let Some(native) = native else {
        return json!({"native": "absent"});
    };
    if rust.len() != native.len() {
        return json!({"length_mismatch": [rust.len(), native.len()]});
    }
    let (mut eq, mut max_ulp, mut max_abs) = (0usize, 0u64, 0f64);
    let mut first = Vec::new();
    for (k, (a, b)) in rust.iter().zip(native).enumerate() {
        if a.to_bits() == b.to_bits() {
            eq += 1;
        } else {
            max_ulp = max_ulp.max(ras_commander_fast_preprocess_stage4::stage1_eval::ulp(
                *a, *b,
            ));
            if a.is_finite() && b.is_finite() {
                max_abs = max_abs.max((*a as f64 - *b as f64).abs());
            }
            if first.len() < 10 {
                first.push(k);
            }
        }
    }
    json!({"values": rust.len(), "bitwise": eq, "max_ulp": max_ulp, "max_abs": max_abs, "first_differing": first})
}

/// Bitwise comparison of a float64 scalar dataset: matching values, max ulp and max abs diff.
fn compare_f64(rust: &[f64], native: Option<&[f64]>) -> Value {
    let Some(native) = native else {
        return json!({"native": "absent"});
    };
    if rust.len() != native.len() {
        return json!({"length_mismatch": [rust.len(), native.len()]});
    }
    let (mut eq, mut max_ulp, mut max_abs) = (0usize, 0u64, 0f64);
    let mut first = Vec::new();
    for (k, (&a, &b)) in rust.iter().zip(native).enumerate() {
        if a.to_bits() == b.to_bits() {
            eq += 1;
        } else {
            if a.is_finite() && b.is_finite() {
                max_abs = max_abs.max((a - b).abs());
                let ord = |x: f64| -> u64 {
                    let bits = x.to_bits();
                    if bits >> 63 != 0 {
                        !bits
                    } else {
                        bits | (1 << 63)
                    }
                };
                max_ulp = max_ulp.max(ord(a).abs_diff(ord(b)));
            }
            if first.len() < 10 {
                first.push(k);
            }
        }
    }
    json!({"values": rust.len(), "bitwise": eq, "max_ulp": max_ulp, "max_abs": max_abs, "first_differing": first})
}

fn same_bits(values: &[f32], stored: Option<&[f32]>) -> bool {
    stored.is_some_and(|other| {
        values
            .iter()
            .map(|v| v.to_bits())
            .eq(other.iter().map(|v| v.to_bits()))
    })
}

fn legacy_terrain_matches(
    area: &Area2D,
    faces: &ras_commander_fast_preprocess_core::PackedFaceTables,
    cells: &ras_commander_fast_preprocess_stage4::pipeline::AreaStage4,
) -> bool {
    area.faces_area_elevation.as_ref().is_some_and(|stored| {
        faces.info == stored.info
            && same_bits(
                faces.values.as_flattened(),
                Some(stored.values.as_flattened()),
            )
    }) && same_bits(
        &faces.minimum_elevation,
        area.faces_minimum_elevation.as_deref(),
    ) && same_bits(
        &faces.low_elevation_centroid,
        area.faces_low_elevation_centroid.as_deref(),
    ) && area.cells_volume_elevation.as_ref().is_some_and(|stored| {
        cells.volume_info == stored.info
            && same_bits(
                cells.volume_values.as_flattened(),
                Some(stored.values.as_flattened()),
            )
    }) && same_bits(
        &cells.minimum_elevation,
        area.cells_minimum_elevation.as_deref(),
    ) && same_bits(&cells.surface_area, area.cells_surface_area.as_deref())
}

#[test]
fn legacy_terrain_requires_matching_bits_and_lengths() {
    assert!(same_bits(&[0.0, 1.0], Some(&[0.0, 1.0])));
    assert!(!same_bits(&[0.0], Some(&[-0.0])));
    assert!(!same_bits(&[0.0], Some(&[0.0, 1.0])));
    assert!(!same_bits(&[], None));
}

/// Stage 3 against the stored native face tables: faces whose row count and every value are
/// bitwise equal, plus the face minima and low-elevation centroids.
fn compare_stage3(
    s3: &ras_commander_fast_preprocess_core::PackedFaceTables,
    area: &Area2D,
) -> Value {
    let Some(native) = &area.faces_area_elevation else {
        return json!({"native": "absent"});
    };
    let nf = s3.info.len();
    let (mut faces_eq, mut max_ulp, mut count_mismatch) = (0usize, 0u64, 0usize);
    for f in 0..nf {
        let [s, n] = s3.info[f];
        let rust = &s3.values[s as usize..(s + n) as usize];
        let Some(nat) = native.row(f) else {
            count_mismatch += 1;
            continue;
        };
        if nat.len() != rust.len() {
            count_mismatch += 1;
            continue;
        }
        let mut same = true;
        for (a, b) in rust.iter().flatten().zip(nat.iter().flatten()) {
            if a.to_bits() != b.to_bits() {
                same = false;
                max_ulp = max_ulp.max(ras_commander_fast_preprocess_stage4::stage1_eval::ulp(
                    *a, *b,
                ));
            }
        }
        faces_eq += same as usize;
    }
    json!({
        "faces": nf,
        "faces_bitwise": faces_eq,
        "row_count_mismatches": count_mismatch,
        "max_ulp": max_ulp,
        "faces_minimum_elevation": compare_f32(&s3.minimum_elevation, area.faces_minimum_elevation.as_deref()),
        "faces_low_elevation_centroid": compare_f32(&s3.low_elevation_centroid, area.faces_low_elevation_centroid.as_deref()),
    })
}

/// Whether two Stage 2 results of one area are bitwise identical in every product.
fn same_stage2(a: &Stage2Products, b: &Stage2Products) -> bool {
    let f = |x: &[f32], y: &[f32]| {
        x.len() == y.len() && x.iter().zip(y).all(|(p, q)| p.to_bits() == q.to_bits())
    };
    let profiles = match (&a.mfn_profiles, &b.mfn_profiles) {
        (None, None) => true,
        (Some(x), Some(y)) => {
            x.len() == y.len()
                && x.iter()
                    .zip(y)
                    .all(|(p, q)| f(p.as_flattened(), q.as_flattened()))
        }
        _ => false,
    };
    profiles
        && f(&a.cell_n, &b.cell_n)
        && f(&a.face_n, &b.face_n)
        && a.families.len() == b.families.len()
        && a.families.iter().zip(&b.families).all(|(x, y)| {
            let (x, y) = (&x.output, &y.output);
            x.cell_classifications == y.cell_classifications
                && x.face_classifications == y.face_classifications
                && x.parameters.len() == y.parameters.len()
                && x.parameters
                    .iter()
                    .zip(&y.parameters)
                    .all(|(p, q)| p.0 == q.0 && f(&p.1, &q.1))
        })
}

/// Subdirectory of an `all --out` bundle holding the 1D cross-section table bundle.
pub const ONE_D_BUNDLE: &str = "1d";

/// Check completion and lateral connectivity before using a mixed geometry.
pub(crate) fn verified_mixed_weir(
    g: &GeometryHdf,
) -> anyhow::Result<ras_commander_fast_preprocess_structures::output::Dataset> {
    let geometry = g.file().group("Geometry")?;
    let attrs =
        ras_commander_fast_preprocess_hdf::attrs::decode_attributes(&geometry.attributes()?);
    anyhow::ensure!(
        attrs
            .get("Complete Geometry")
            .and_then(ras_commander_fast_preprocess_hdf::AttrValue::as_str)
            .is_some_and(|s| s
                .trim_matches(|c: char| c == '\0' || c.is_whitespace())
                .eq_ignore_ascii_case("true")),
        "mixed river write-back requires a completed geometry"
    );
    let outcome = ras_commander_fast_preprocess_structures::run(g.file(), g.file())?
        .context("the geometry has no lateral structures")?;
    outcome
        .weir_product
        .context("the stored lateral connectivity was not reproduced")
}

fn mixed_refusal(
    scope: &crate::scope::Scope,
    args: &Args,
    version: &crate::version::VersionCheck,
    error: &anyhow::Error,
) -> anyhow::Error {
    let message = format!(
        "refused: {}: {error} (nothing was written)",
        args.g_hdf.display()
    );
    let mut report = json!({"status": "refused", "command": "all", "geometry": args.g_hdf});
    version.record(&mut report);
    scope.record(&args.g_hdf, &mut report);
    report["refused"] = json!({"reason": "mixed-river-refused", "message": message});
    if let Some(p) = &args.report
        && let Err(error) = serde_json::to_string_pretty(&report)
            .map_err(anyhow::Error::from)
            .and_then(|text| std::fs::write(p, text).map_err(anyhow::Error::from))
    {
        return error;
    }
    crate::scope::Refused { report, message }.into()
}

/// A write-back bundle: raw little-endian files plus `manifest.json`.
struct Bundle {
    dir: PathBuf,
    destination: PathBuf,
    _staging: tempfile::TempDir,
    entries: Vec<Value>,
    /// Geometry-level datasets (not under a 2D area), listed as `geometry_datasets`.
    geometry_entries: Vec<Value>,
}

impl Bundle {
    fn new(destination: PathBuf) -> anyhow::Result<Self> {
        let parent = destination
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        std::fs::create_dir_all(parent)?;
        // Later areas can refuse terrain modifications. Only publish a complete bundle.
        let staging = tempfile::Builder::new()
            .prefix(".ras-preprocess-")
            .tempdir_in(parent)?;
        let dir = staging.path().join("bundle");
        std::fs::create_dir(&dir)?;
        Ok(Self {
            dir,
            destination,
            _staging: staging,
            entries: Vec::new(),
            geometry_entries: Vec::new(),
        })
    }

    fn put(
        &mut self,
        area: &str,
        path: &str,
        stage: u8,
        dtype: &str,
        shape: Vec<usize>,
        bytes: &[u8],
    ) -> anyhow::Result<()> {
        let file = format!(
            "{}.{}.bin",
            area.replace(' ', "_"),
            path.replace(['/', ' ', '\''], "_")
        );
        std::fs::write(self.dir.join(&file), bytes).with_context(|| format!("writing {file}"))?;
        self.entries.push(json!({
            "area": area, "dataset": path, "stage": stage, "dtype": dtype, "shape": shape, "file": file,
        }));
        Ok(())
    }

    /// A geometry-level dataset at full HDF `path`; `dtype` is NumPy notation (compound records
    /// packed, strings null-padded).
    fn put_geometry(
        &mut self,
        path: &str,
        dtype: &str,
        shape: Vec<usize>,
        bytes: &[u8],
        source_inputs_sha256: Option<&str>,
    ) -> anyhow::Result<()> {
        let file = format!(
            "geometry.{}.bin",
            path.trim_start_matches("Geometry/")
                .replace(['/', ' ', '\'', '(', ')'], "_")
        );
        std::fs::write(self.dir.join(&file), bytes).with_context(|| format!("writing {file}"))?;
        let mut entry = json!({"dataset": path, "dtype": dtype, "shape": shape, "file": file});
        if let Some(sha) = source_inputs_sha256 {
            entry["source_inputs_sha256"] = json!(sha);
        }
        self.geometry_entries.push(entry);
        Ok(())
    }

    fn f32s(
        &mut self,
        area: &str,
        path: &str,
        stage: u8,
        v: &[f32],
        cols: usize,
    ) -> anyhow::Result<()> {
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
            &le_bytes(v, f32::to_le_bytes),
        )
    }

    fn i32s(
        &mut self,
        area: &str,
        path: &str,
        stage: u8,
        v: &[i32],
        cols: usize,
    ) -> anyhow::Result<()> {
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
            &le_bytes(v, i32::to_le_bytes),
        )
    }

    fn finish(self, g_hdf: &Path, report: &Value, areas: Vec<Value>) -> anyhow::Result<()> {
        let manifest = json!({
            "geometry_hdf": g_hdf.display().to_string(),
            "file_version": report["file_version"],
            "version_warning": report["version_warning"],
            "notices": report["notices"],
            "corrections": report["corrections"],
            "pipe_networks": report["pipe_networks"],
            "pipe_bundle": report.get("pipe_bundle").cloned().unwrap_or(Value::Null),
            "structure_bundle": report.get("structure_bundle").cloned().unwrap_or(Value::Null),
            "components": report["components"],
            "qualified_components": report["qualified_components"],
            "unqualified_components_allowed": report["unqualified_components_allowed"],
            "mode": report["mode"],
            "sort": report["sort"],
            "stage1_source": "Rust Stage 1 (ras-preprocess all)",
            "areas": areas,
            "datasets": self.entries,
            // The 1D cross-section tables, a separate bundle for scripts/xs_tables/write_back.py.
            "one_d": report.get("one_d").cloned().unwrap_or(Value::Null),
            "culverts": report.get("culverts").cloned().unwrap_or(Value::Null),
            "geometry_datasets": self.geometry_entries,
            "storage_area_association_inputs": report["storage_area_association_inputs"],
            "report": report,
        });
        std::fs::write(
            self.dir.join("manifest.json"),
            serde_json::to_string_pretty(&manifest)?,
        )?;
        if self.destination.exists() {
            // The caller may supply an empty output directory. Recheck it when publishing.
            std::fs::remove_dir(&self.destination).with_context(|| {
                format!(
                    "replacing empty bundle directory {}",
                    self.destination.display()
                )
            })?;
        }
        std::fs::rename(&self.dir, &self.destination)
            .with_context(|| format!("publishing bundle {}", self.destination.display()))?;
        eprintln!("ras-preprocess: wrote {}", self.destination.display());
        Ok(())
    }
}

/// Little-endian bytes of 4-byte values (a plain copy on little-endian hosts).
fn le_bytes<T: Copy>(v: &[T], to: fn(T) -> [u8; 4]) -> Vec<u8> {
    let mut out = Vec::with_capacity(v.len() * 4);
    for x in v {
        out.extend_from_slice(&to(*x));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixed_river_replay_requires_comparison_and_rejects_writeback() {
        use clap::Parser;
        let args = [
            "ras-preprocess",
            "all",
            "Test.g01.hdf",
            "--mixed-river-replay",
        ];
        assert!(crate::Cli::try_parse_from(args).is_err());
        let compare = [args.as_slice(), &["--compare"]].concat();
        assert!(crate::Cli::try_parse_from(&compare).is_ok());
        let write = [compare.as_slice(), &["--out", "products"]].concat();
        assert!(crate::Cli::try_parse_from(write).is_err());
        let single_area = [compare.as_slice(), &["--area", "Mesh"]].concat();
        assert!(crate::Cli::try_parse_from(single_area).is_err());
    }

    fn culvert_inputs(dir: &Path) -> (PathBuf, PathBuf, Qualified) {
        let geometry = dir.join("Test.g01");
        let plan = dir.join("Test.p01");
        std::fs::write(&geometry, "River Reach=River, Reach\n").unwrap();
        std::fs::write(&plan, "Geom File=g01\nFlow File=u01\n").unwrap();
        let culvert = qualified_culverts::test_qualified(plan.clone(), geometry.clone());
        (geometry, plan, culvert)
    }

    #[test]
    fn unrelated_unqualified_allowance_admits_a_qualified_culvert() {
        let dir = tempfile::tempdir().unwrap();
        let (_, _, qualified) = culvert_inputs(dir.path());
        let mut common = crate::Common {
            storage_association_replay: false,
            require_supported_version: true,
            allow_unqualified: vec![Component::Bridges],
            allow_unqualified_from_env: false,
        };
        let result = qualify_culverts(&common, || Ok(Some(qualified))).unwrap();
        assert_eq!(result.unwrap().name, "River, Reach (20)");
        common.allow_unqualified.push(Component::Culverts);
        assert!(
            qualify_culverts(&common, || panic!(
                "culvert allowance bypasses qualification"
            ))
            .unwrap()
            .is_none()
        );
    }

    #[test]
    fn bundle_publish_rechecks_the_authored_culvert_files() {
        for changed in [None, Some("plan"), Some("text geometry")] {
            let dir = tempfile::tempdir().unwrap();
            let (geometry, plan, culvert) = culvert_inputs(dir.path());
            let destination = dir.path().join("published");
            let hdf = geometry.with_extension("g01.hdf");
            let bundle = Bundle::new(destination.clone()).unwrap();
            std::fs::write(bundle.dir.join("staged-product.bin"), b"staged").unwrap();
            match changed {
                Some("plan") => {
                    std::fs::write(&plan, "Geom File=g01\nFlow File=u02\n").unwrap();
                }
                Some("text geometry") => {
                    std::fs::write(&geometry, "River Reach=River, Changed\n").unwrap();
                }
                None => {}
                Some(name) => panic!("unexpected file {name}"),
            }
            let result = publish_bundle(bundle, &hdf, &json!({}), Vec::new(), Some(&culvert), None);
            if let Some(name) = changed {
                let error = result
                    .unwrap_err()
                    .downcast::<crate::scope::Refused>()
                    .unwrap();
                assert!(
                    error
                        .message
                        .contains(&format!("authored culvert {name} changed"))
                );
                assert_eq!(error.report["wrote"], false);
                assert!(!destination.exists());
            } else {
                result.unwrap();
                assert!(destination.join("staged-product.bin").is_file());
                assert!(destination.join("manifest.json").is_file());
            }
        }
    }
}
