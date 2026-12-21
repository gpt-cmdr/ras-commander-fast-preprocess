//! Stage 1 (face profiles) parity against native HEC-RAS 7.0.1 outputs stored in retained
//! geometry HDFs, the chained Rust Stage 1 → Stage 3 comparison, and thread-count invariance.
//!
//! Fixtures are external read-only copies under the NAS root a local work folder
//! `RAS_PREPROCESS_STAGE1_ROOT`); a missing fixture is skipped. `RAS_PREPROCESS_STAGE1_ONLY`
//! selects fixtures by name (comma separated). Each run writes
//! `evidence/stage1-parity/<fixture>.json` in the repository.
//!
//! Every fixture names the.NET sort of its native producer: plan compute (HEC-RAS hosts
//! targeting.NET Framework 4.5+) uses the introspective sort; RAS Commander's pythonnet
//! RasMapper recompute runs.NET Framework in pre-4.5 compatibility and uses the legacy
//! quicksort.
//!
//! Acceptance: bitwise on every face, including faces that take points from the stored stitch
//! TIN (reported separately).

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::{Path, PathBuf};

use ras_commander_fast_preprocess_core::Units;
use ras_commander_fast_preprocess_core::face_profile::SortAlgorithm;
use ras_commander_fast_preprocess_hdf::{GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::stage1::{
    Stage1Params, StoredStitchTin, flags, run_area_stage1,
};
use ras_commander_fast_preprocess_stage4::stage1_eval::{
    chain_stage3, compare_profiles, profile_equality,
};
use ras_commander_fast_preprocess_stage4::{DEFAULT_CACHE_BYTES, Terrain};

struct Fixture {
    name: &'static str,
    path: &'static str,
    producer: &'static str,
    sort: SortAlgorithm,
    units: Units,
}

const FIXTURES: &[Fixture] = &[
    Fixture {
        name: "ether_hollow_701",
        path: "fixtures-c/ether_hollow_701/EtherHollow.g01.hdf",
        producer: "RasMapper recompute (archive equal)",
        sort: SortAlgorithm::LegacyQuickSort,
        units: Units::UsCustomary,
    },
    Fixture {
        name: "cummins_ble_701",
        path: "fixtures-c/cummins_ble_701/Cummins2D.g01.hdf",
        producer: "RasMapper recompute (pythonnet)",
        sort: SortAlgorithm::LegacyQuickSort,
        units: Units::UsCustomary,
    },
    Fixture {
        name: "weise_701_archive",
        path: "fixtures-c/weise_701/Weise.g08.hdf",
        producer: "plan compute",
        sort: SortAlgorithm::Introsort,
        units: Units::Si,
    },
    Fixture {
        name: "weise_701_mapper",
        path: "evidence/weise-fresh/mapper-1/Weise.g08.hdf",
        producer: "RasMapper recompute (pythonnet)",
        sort: SortAlgorithm::LegacyQuickSort,
        units: Units::UsCustomary,
    },
    Fixture {
        name: "weise_701_plancompute",
        path: "evidence/weise-fresh/plancompute-1/Weise.g08.hdf",
        producer: "plan compute replay",
        sort: SortAlgorithm::Introsort,
        units: Units::Si,
    },
    Fixture {
        name: "bald_eagle_701",
        path: "fixtures-c/bald_eagle_701/BaldEagleDamBrk.g09.hdf",
        producer: "plan compute",
        sort: SortAlgorithm::Introsort,
        units: Units::UsCustomary,
    },
];

fn root() -> PathBuf {
    std::env::var_os("RAS_PREPROCESS_STAGE1_ROOT")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
}

fn selected(name: &str) -> bool {
    match std::env::var("RAS_PREPROCESS_STAGE1_ONLY") {
        Ok(v) if !v.is_empty() => v.split(',').any(|s| s.trim() == name),
        _ => true,
    }
}

fn evidence_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../evidence/stage1-parity")
}

fn run_fixture(fx: &Fixture, g_path: &Path) -> bool {
    let g = GeometryHdf::open(g_path).unwrap();
    let mut ok = true;
    let mut areas = Vec::new();
    for name in g.area_names().unwrap() {
        let area = g.read_area(Some(&name)).unwrap();
        let tf = area
            .attributes
            .terrain_filename
            .clone()
            .expect("Terrain Filename");
        let thdf = resolve_terrain_hdf(g_path, &tf).unwrap();
        let terrain = Terrain::open(&thdf, DEFAULT_CACHE_BYTES).unwrap();
        let tin = StoredStitchTin::read(&thdf).unwrap();
        let tol = area
            .record
            .as_ref()
            .and_then(|r| r.face_profile_tol)
            .or(area.attributes.face_profile_tolerance)
            .unwrap_or(f32::NAN);
        let params = Stage1Params {
            filter_tol: tol,
            sort: fx.sort,
            stitch_tin: true,
            fast_decode: true,
        };
        let r = run_area_stage1(&area, &terrain, tin.as_ref(), params).unwrap();
        let p = compare_profiles(&r, &area, true, 5);
        // The other sort, to show which producer the fixture discriminates.
        let other = match fx.sort {
            SortAlgorithm::Introsort => SortAlgorithm::LegacyQuickSort,
            SortAlgorithm::LegacyQuickSort => SortAlgorithm::Introsort,
        };
        let r_other = run_area_stage1(
            &area,
            &terrain,
            tin.as_ref(),
            Stage1Params {
                sort: other,
                ..params
            },
        )
        .unwrap();
        let p_other = compare_profiles(&r_other, &area, true, 1);
        // Terrio decode path must give the same output.
        let r_terrio = run_area_stage1(
            &area,
            &terrain,
            tin.as_ref(),
            Stage1Params {
                fast_decode: false,
                ..params
            },
        )
        .unwrap();
        let eq = profile_equality(&r, &area);
        let tin_faces: Vec<bool> = r
            .face_flags
            .iter()
            .map(|f| f & flags::STITCH_TIN != 0)
            .collect();
        let none = vec![false; tin_faces.len()];
        let chain = chain_stage3(&r, &area, fx.units, &eq, &tin_faces);
        let chain_all = chain_stage3(&r, &area, fx.units, &eq, &none);
        eprintln!(
            "{}/{}: faces {} bitwise {} ({:.6}), all incl. stitch-TIN {} ({:.6}), TIN faces {}, \
             other sort {:.6}; stage3 chain {:.6} (all {:.6}); {:.3} s",
            fx.name,
            name,
            p.faces,
            p.bitwise_faces,
            p.bitwise_rate,
            p.bitwise_faces_all,
            p.bitwise_rate_all,
            r.report.stitch_tin_faces,
            p_other.bitwise_rate_all,
            chain.bitwise_rate,
            chain_all.bitwise_rate,
            r.report.seconds,
        );
        ok &= p.bitwise_rate_all == 1.0
            && p.facepoints_elevation_bitwise == p.facepoints_elevation_total
            && chain_all.bitwise_rate == 1.0
            && chain_all.error.is_none()
            && r_terrio.report.output_hash == r.report.output_hash;
        areas.push(serde_json::json!({
            "area": name,
            "producer": fx.producer,
            "sort": fx.sort.name(),
            "parity": p,
            "other_sort": { "sort": other.name(), "bitwise_rate_all": p_other.bitwise_rate_all,
                            "value_mismatch_faces": p_other.value_mismatch_faces,
                            "max_elevation_abs_diff": p_other.max_elevation_abs_diff },
            "terrio_decode_output_hash_equal": r_terrio.report.output_hash == r.report.output_hash,
            "stage3_chain": chain,
            "stage3_chain_all_faces": chain_all,
            "run": r.report,
        }));
    }
    let dir = evidence_dir();
    std::fs::create_dir_all(&dir).unwrap();
    let report = serde_json::json!({
        "fixture": fx.name,
        "geometry": g_path.display().to_string(),
        "areas": areas,
    });
    std::fs::write(
        dir.join(format!("{}.json", fx.name)),
        serde_json::to_string_pretty(&report).unwrap(),
    )
    .unwrap();
    ok
}

#[test]
fn stage1_native_parity() {
    let root = root();
    let mut ran = 0;
    let mut failed = Vec::new();
    for fx in FIXTURES {
        let path = root.join(fixture_policy::stored_path(fx.path));
        if !selected(fx.name) {
            continue;
        }
        if !path.is_file() {
            fixture_policy::missing(format_args!("{} ({})", fx.name, path.display()));
            continue;
        }
        ran += 1;
        if !run_fixture(fx, &path) {
            failed.push(fx.name);
        }
    }
    eprintln!("stage1 parity: {ran} fixtures run");
    assert!(failed.is_empty(), "Stage 1 parity failed on {failed:?}");
}

/// Rust Stage 1 output must not depend on the thread count.
#[test]
fn stage1_thread_count_invariance() {
    let root = root();
    for fx in FIXTURES
        .iter()
        .filter(|f| ["ether_hollow_701", "bald_eagle_701", "weise_701_archive"].contains(&f.name))
    {
        let g_path = root.join(fixture_policy::stored_path(fx.path));
        if !selected(fx.name) {
            continue;
        }
        if !g_path.is_file() {
            fixture_policy::missing(format_args!("{} ({})", fx.name, g_path.display()));
            continue;
        }
        let g = GeometryHdf::open(&g_path).unwrap();
        for name in g.area_names().unwrap() {
            let area = g.read_area(Some(&name)).unwrap();
            let tf = area.attributes.terrain_filename.clone().unwrap();
            let thdf = resolve_terrain_hdf(&g_path, &tf).unwrap();
            let terrain = Terrain::open(&thdf, DEFAULT_CACHE_BYTES).unwrap();
            let tin = StoredStitchTin::read(&thdf).unwrap();
            let params = Stage1Params {
                filter_tol: area.attributes.face_profile_tolerance.unwrap_or(f32::NAN),
                sort: fx.sort,
                stitch_tin: true,
                fast_decode: true,
            };
            let mut hashes = Vec::new();
            for threads in [1usize, 2, 4, 8] {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .unwrap();
                let r = pool
                    .install(|| run_area_stage1(&area, &terrain, tin.as_ref(), params))
                    .unwrap();
                hashes.push(r.report.output_hash);
            }
            eprintln!("{}/{name}: hashes at 1/2/4/8 threads {hashes:?}", fx.name);
            assert!(
                hashes.windows(2).all(|w| w[0] == w[1]),
                "{}: thread-count dependent output",
                fx.name
            );
        }
    }
}
