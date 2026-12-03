//! Stage 2 regressions from workstream J on the Chippewa_2D RasExamples model (HEC-RAS 7.0.1
//! Mapper oracle; `Composite LC` and `Multiple Face Mann n` on; polygon-only sediment layer).
//!
//! Fixture: `RAS_PREPROCESS_CHIPPEWA_701` (default a local work folder),
//! staged by workstream J from `m\chippewa-g01`:
//! - `Chippewa_2D.g01.stale-refs.hdf`: the native oracle as written. Its `Land Cover Filename` and
//!   `Sediment Bed Material Filename` name `..\Chippewa\…`, which does not exist; the project's layers
//!   are under `.\External Dependencies\`.
//! - `Chippewa_2D.g01.lcref.hdf`: the same file with only those two attributes (geometry and area)
//!   pointed at `.\External Dependencies\…`; every compared dataset is the untouched native output.
//!
//! The tests skip when the fixture is absent.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_terrain::stage2::{Stage2Options, compute_stage2};

fn fixture() -> Option<PathBuf> {
    let d = PathBuf::from(
        std::env::var("RAS_PREPROCESS_CHIPPEWA_701")
            .unwrap_or_else(|_| r"<fixture root: set the environment variable>".into()),
    );
    if d.join("Chippewa_2D.g01.lcref.hdf").is_file() {
        Some(d)
    } else {
        fixture_policy::missing(format_args!("Chippewa not found at {}", d.display()));
        None
    }
}

fn native_i32(g: &GeometryHdf, path: &str) -> Vec<i32> {
    g.read_i32s(path)
        .unwrap()
        .unwrap_or_else(|| panic!("{path} missing"))
}

fn native_f32(g: &GeometryHdf, path: &str) -> Vec<f32> {
    g.read_f32s(path)
        .unwrap()
        .unwrap_or_else(|| panic!("{path} missing"))
}

/// The last stored classification polygon wins where polygons overlap (`Channel` and `Island`
/// lie inside `Banks`). With first-wins, 263 of 354 cell classes and 572 of 814 face classes differ.
#[test]
fn sediment_polygon_priority_is_last_wins() {
    let Some(d) = fixture() else { return };
    let hdf = d.join("Chippewa_2D.g01.lcref.hdf");
    let p = compute_stage2(&hdf, None, &Stage2Options::native_compatible()).expect("stage 2");
    let g = GeometryHdf::open(&hdf).unwrap();
    let base = "Geometry/2D Flow Areas/Perimeter 1";
    let sed = p
        .families
        .iter()
        .find(|f| f.family.association_name() == "Sediment Bed Material")
        .expect("sediment family");
    assert_eq!(
        sed.output.cell_classifications,
        native_i32(
            &g,
            &format!("{base}/Sediment Bed Material/Cell Center Classifications")
        )
    );
    assert_eq!(
        sed.output.face_classifications,
        native_i32(
            &g,
            &format!("{base}/Sediment Bed Material/Face Center Classifications")
        )
    );
    // Composite LC cell n, native-compatible (D-4), bitwise.
    let native_n = native_f32(&g, &format!("{base}/Cells Center Manning's n"));
    let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&p.cell_n), bits(&native_n));
}

/// Native 7.0.1 resolves a referenced layer that does not exist through the file of the same
/// name in `External Dependencies` beside the geometry HDF (workstream P). The stale-reference
/// oracle as written is then bitwise.
#[test]
fn stale_reference_resolves_through_external_dependencies() {
    let Some(d) = fixture() else { return };
    let hdf = d.join("Chippewa_2D.g01.stale-refs.hdf");
    let p = compute_stage2(&hdf, None, &Stage2Options::native_compatible()).expect("stage 2");
    let g = GeometryHdf::open(&hdf).unwrap();
    let base = "Geometry/2D Flow Areas/Perimeter 1";
    let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    assert_eq!(
        bits(&p.cell_n),
        bits(&native_f32(&g, &format!("{base}/Cells Center Manning's n")))
    );
    let sed = p
        .families
        .iter()
        .find(|f| f.family.association_name() == "Sediment Bed Material")
        .expect("sediment family");
    assert_eq!(
        sed.output.cell_classifications,
        native_i32(
            &g,
            &format!("{base}/Sediment Bed Material/Cell Center Classifications")
        )
    );
}

/// Without that fallback file the missing layer is still an error, as it is for native (which
/// writes no tables). Before workstream J the layer was dropped silently and every cell and face
/// got the area default n (409 of 433 cells wrong).
#[test]
fn missing_land_cover_layer_is_an_error() {
    let Some(d) = fixture() else { return };
    let dir = std::env::temp_dir().join(format!("ras-pp-chippewa-missing-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let hdf = dir.join("Chippewa_2D.g01.stale-refs.hdf");
    std::fs::copy(d.join("Chippewa_2D.g01.stale-refs.hdf"), &hdf).unwrap();
    let result = compute_stage2(&hdf, None, &Stage2Options::native_compatible());
    let _ = std::fs::remove_dir_all(&dir);
    let err = match result {
        Ok(_) => panic!("stage 2 accepted a missing land cover layer"),
        Err(e) => e.to_string(),
    };
    assert!(
        err.contains("Land Cover Filename") && err.contains("does not exist"),
        "{err}"
    );
}
