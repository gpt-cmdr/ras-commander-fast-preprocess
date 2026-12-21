//! Stage 4 parity against native HEC-RAS 7.0.1 outputs stored in retained geometry HDFs.
//!
//! Fixtures are external read-only copies laid out as
//! `<root>/<fixture>/<geometry>.hdf` plus the terrain the area references. The root defaults
//! to the NAS copy a local work folder (moved from
//! a local work folder on 2026-11-28) and can be set with
//! `RAS_PREPROCESS_STAGE4_FIXTURES`; a missing fixture is skipped. `RAS_PREPROCESS_STAGE4_ONLY`
//! selects fixtures by name (comma separated). The fixture root is only read: each run writes
//! its report to `<report dir>/<fixture>/stage4-parity-<area>.json`, where the report dir is
//! `RAS_PREPROCESS_STAGE4_REPORT` or, by default, `stage4-parity` under Cargo's
//! `CARGO_TARGET_TMPDIR`.
//!
//! Acceptance (decision 1.3.1): bitwise, except a <= 1 ulp difference that traces to a
//! transcendental function. Stage 4 uses no transcendental functions (only `+ - * /`, `sqrt`,
//! `floor` and round-half-even), so the target is bitwise on every supported cell. Stitch-TIN
//! cells are included since the TIN port; only cells whose TIN build failed are excluded.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::{Path, PathBuf};

use ras_commander_fast_preprocess_hdf::{GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::parity::{AreaParity, compare};
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain, run_area};

const FIXTURES: &[(&str, &str)] = &[
    ("ether_hollow_701", "EtherHollow.g01.hdf"),
    ("cummins_ble_701", "Cummins2D.g01.hdf"),
    ("weise_701", "Weise.g08.hdf"),
    ("bald_eagle_701", "BaldEagleDamBrk.g09.hdf"),
];

fn root() -> PathBuf {
    std::env::var_os("RAS_PREPROCESS_STAGE4_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
}

fn report_dir(fixture: &Path) -> PathBuf {
    let base = std::env::var_os("RAS_PREPROCESS_STAGE4_REPORT")
        .map(PathBuf::from)
        .unwrap_or_else(|| Path::new(env!("CARGO_TARGET_TMPDIR")).join("stage4-parity"));
    base.join(fixture.file_name().unwrap())
}

fn selected(name: &str) -> bool {
    match std::env::var("RAS_PREPROCESS_STAGE4_ONLY") {
        Ok(v) if !v.is_empty() => v.split(',').any(|s| s.trim() == name),
        _ => true,
    }
}

fn run_fixture(dir: &Path, geometry: &str) -> Vec<AreaParity> {
    let g_path = dir.join(geometry);
    let g = GeometryHdf::open(&g_path).unwrap();
    let mut out = Vec::new();
    for name in g.area_names().unwrap() {
        let area = g.read_area(Some(&name)).unwrap();
        let tf = area
            .attributes
            .terrain_filename
            .clone()
            .expect("Terrain Filename");
        let terrain = Terrain::open(
            &resolve_terrain_hdf(&g_path, &tf).unwrap(),
            DEFAULT_CACHE_BYTES,
        )
        .unwrap();
        let r = run_area(&area, &terrain, None).unwrap();
        let p = compare(&r, &area);
        eprintln!(
            "{}/{}: cells {} ({} s), stitch-TIN cells excluded {}, volume bitwise {:.6} (all {:.6}), \
             row-count mismatches {}, max ulp {}; min elev {:.6} max ulp {}; surface area {:.6} max ulp {}; \
             facepoints {:?}",
            dir.file_name().unwrap().to_string_lossy(),
            name,
            p.cells,
            r.report.seconds,
            p.excluded_stitch_tin_cells,
            p.volume.bitwise_rate,
            p.volume_all.bitwise_rate,
            p.volume.row_count_mismatch,
            p.volume.max_ulp,
            p.minimum_elevation.bitwise_rate,
            p.minimum_elevation.max_ulp,
            p.surface_area.bitwise_rate,
            p.surface_area.max_ulp,
            p.facepoints_elevation
                .as_ref()
                .map(|f| (f.bitwise_rate, f.max_ulp)),
        );
        let report = serde_json::json!({ "parity": p, "run": r.report });
        let out_dir = report_dir(dir);
        std::fs::create_dir_all(&out_dir).unwrap();
        std::fs::write(
            out_dir.join(format!("stage4-parity-{name}.json")),
            serde_json::to_string_pretty(&report).unwrap(),
        )
        .unwrap();
        out.push(p);
    }
    out
}

#[test]
fn stage4_native_parity() {
    let root = root();
    let mut ran = 0;
    for (fixture, geometry) in FIXTURES {
        let dir = root.join(fixture_policy::stored_path(fixture));
        if !selected(fixture) {
            continue;
        }
        if !dir.join(geometry).is_file() {
            fixture_policy::missing(format_args!(
                "{fixture}: {} not present",
                dir.join(geometry).display()
            ));
            continue;
        }
        ran += 1;
        for p in run_fixture(&dir, geometry) {
            // Surface areas involve no terrain: they must be bitwise everywhere.
            assert_eq!(
                p.surface_area.bitwise_rate, 1.0,
                "{fixture}/{} surface area",
                p.area
            );
            if std::env::var_os("RAS_PREPROCESS_STAGE4_REPORT_ONLY").is_none() {
                assert_eq!(
                    p.volume.bitwise_rate, 1.0,
                    "{fixture}/{} volume tables",
                    p.area
                );
                assert_eq!(
                    p.minimum_elevation.bitwise_rate, 1.0,
                    "{fixture}/{} minimum elevation",
                    p.area
                );
            }
        }
    }
    if ran == 0 {
        eprintln!("no Stage 4 fixtures under {}", root.display());
    }
}

/// The same products for 1 and 4 Rayon threads (Ether Hollow).
#[test]
fn stage4_thread_count_invariant() {
    let dir = root().join("ether_hollow_701");
    let g_path = dir.join("EtherHollow.g01.hdf");
    if !g_path.is_file() {
        fixture_policy::missing(format_args!("{} not present", g_path.display()));
        return;
    }
    let g = GeometryHdf::open(&g_path).unwrap();
    let area = g.read_area(None).unwrap();
    let tf = area.attributes.terrain_filename.clone().unwrap();
    let run = |threads| {
        let terrain = Terrain::open(
            &resolve_terrain_hdf(&g_path, &tf).unwrap(),
            DEFAULT_CACHE_BYTES,
        )
        .unwrap();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| run_area(&area, &terrain, None)).unwrap()
    };
    let (a, b) = (run(1), run(4));
    let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    assert_eq!(a.volume_info, b.volume_info);
    assert_eq!(
        a.volume_values
            .iter()
            .flatten()
            .map(|x| x.to_bits())
            .collect::<Vec<_>>(),
        b.volume_values
            .iter()
            .flatten()
            .map(|x| x.to_bits())
            .collect::<Vec<_>>()
    );
    assert_eq!(bits(&a.minimum_elevation), bits(&b.minimum_elevation));
    assert_eq!(bits(&a.surface_area), bits(&b.surface_area));
}
