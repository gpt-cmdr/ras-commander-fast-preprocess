//! Fixture tests against retained native HEC-RAS 7.0.1 geometry HDFs (read-only).
//!
//! Each test is skipped, with a message, when its fixture is not on this host. Override paths
//! with `RAS_PREPROCESS_ETHER_HOLLOW_G01` / `RAS_PREPROCESS_CUMMINS_G01`; the Cummins default is
//! resolved from `RAS_COMMANDER_EBFE_ROOT` (falling back to a local work folder).

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;
use std::time::Instant;

use ras_commander_fast_preprocess_hdf::{GeometryHdf, read_terrain_sources, resolve_terrain_hdf};

const ETHER_HOLLOW_DEFAULT: &str = r"<fixture root: set the environment variable>";

fn ether_hollow() -> Option<PathBuf> {
    fixture(
        "RAS_PREPROCESS_ETHER_HOLLOW_G01",
        PathBuf::from(ETHER_HOLLOW_DEFAULT),
    )
}

fn cummins() -> Option<PathBuf> {
    let root = std::env::var_os("RAS_COMMANDER_EBFE_ROOT")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    fixture(
        "RAS_PREPROCESS_CUMMINS_G01",
        root.join("12090301")
            .join("runs")
            .join("low_detail_20261106")
            .join("Cummins2D.g01.hdf"),
    )
}

fn fixture(var: &str, default: PathBuf) -> Option<PathBuf> {
    let p = std::env::var_os(var).map(PathBuf::from).unwrap_or(default);
    if p.is_file() {
        Some(p)
    } else {
        fixture_policy::missing(format_args!("{} not found (set {var})", p.display()));
        None
    }
}

#[test]
fn ether_hollow_area_tables() {
    let Some(path) = ether_hollow() else { return };
    let t = Instant::now();
    let g = GeometryHdf::open(&path).unwrap();
    let root = g.root_attributes().unwrap();
    assert_eq!(root.is_us_customary(), Some(true));
    assert_eq!(g.area_names().unwrap(), vec!["DebrisFlowArea".to_string()]);
    let area = g.read_area(Some("DebrisFlowArea")).unwrap();
    eprintln!(
        "ether hollow read_area: {:.1} ms",
        t.elapsed().as_secs_f64() * 1e3
    );

    let c = area.counts();
    assert_eq!(c.faces, 20_797);
    // 10,201 = `Cell Count` of the flow-area record = real cells = cells with a non-empty
    // volume-elevation curve. The 446 ghost (perimeter) cells after them have count 0 and
    // NaN minimum elevation.
    assert_eq!(c.cells_with_volume_curves, Some(10_201));
    assert_eq!(c.cells_real, Some(10_201));
    assert_eq!(c.cells_total, 10_647);
    assert_eq!(c.cells_ghost, Some(446));
    assert_eq!(c.facepoints, 10_597);

    let vol = area.cells_volume_elevation.as_ref().unwrap();
    assert!(vol.info[..10_201].iter().all(|r| r[1] > 0));
    assert!(vol.info[10_201..].iter().all(|r| r[1] == 0));
    assert_eq!(vol.values.len(), 1_149_093);
    assert!(vol.stats().dense_in_order);
    let cmin = area.cells_minimum_elevation.as_ref().unwrap();
    assert!(cmin[10_201..].iter().all(|v| v.is_nan()));
    assert_eq!(cmin[0], vol.row(0).unwrap()[0][0]);

    let fae = area.faces_area_elevation.as_ref().unwrap();
    assert_eq!(fae.values.len(), 433_251);
    assert_eq!(
        fae.value_columns,
        ["Z", "Area", "Wetted Perimeter", "Manning's n"]
    );
    assert_eq!(fae.info[0], [0, 16]);
    assert!(fae.stats().dense_in_order);
    // Faces Minimum Elevation = first Z of each face's table.
    let fmin = area.faces_minimum_elevation.as_ref().unwrap();
    for (f, min) in fmin.iter().enumerate() {
        if let Some(first) = fae.row(f).unwrap().first() {
            assert_eq!(first[0].to_bits(), min.to_bits(), "face {f}");
        }
    }
    let prof = area.faces_profile.as_ref().unwrap();
    assert_eq!(prof.values.len(), 383_365);
    assert_eq!(prof.value_columns, ["Station", "Elevation"]);
    assert_eq!(
        area.faces_low_elevation_centroid.as_ref().unwrap().len(),
        20_797
    );
    assert_eq!(area.faces_perimeter.as_ref().unwrap().values.len(), 295);

    let tol = area.tolerances();
    assert_eq!(tol.face_profile, Some(0.01));
    assert_eq!(tol.face_area_elevation, Some(0.01));
    assert_eq!(tol.face_conveyance_ratio, Some(0.02));
    assert_eq!(tol.laminar_depth, Some(0.2));
    assert_eq!(tol.cell_volume, Some(0.01));
    assert_eq!(tol.mannings_n, Some(0.08));
    assert_eq!(tol.multiple_face_mann_n, Some(false));
    assert_eq!(
        area.attributes.terrain_filename.as_deref(),
        Some(r".\Terrain\Terrain.hdf")
    );
    let record = area.record.as_ref().unwrap();
    assert_eq!(record.cell_count, Some(10_201));
    assert_eq!(record.multiple_face_mann_n, Some(false));
}

#[test]
fn ether_hollow_terrain_sources() {
    let Some(path) = ether_hollow() else { return };
    let g = GeometryHdf::open(&path).unwrap();
    let area = g.read_area(None).unwrap();
    let terrain_hdf =
        resolve_terrain_hdf(&path, area.attributes.terrain_filename.as_deref().unwrap()).unwrap();
    let sources = read_terrain_sources(&terrain_hdf).unwrap();
    assert_eq!(sources.len(), 1);
    assert_eq!(sources[0].file_attr, "Terrain.EtherHollow_terrain_ft.tif");
    assert_eq!(sources[0].priority, Some(0));
    assert!(sources[0].path.is_file(), "{}", sources[0].path.display());
}

#[test]
fn cummins_smoke_timed() {
    let Some(path) = cummins() else { return };
    let t = Instant::now();
    let g = GeometryHdf::open(&path).unwrap();
    let area = g.read_area(None).unwrap();
    let ms = t.elapsed().as_secs_f64() * 1e3;
    let c = area.counts();
    eprintln!("cummins read_area: {ms:.1} ms, counts {c:?}");
    assert_eq!(c.faces, 429_628);
    assert_eq!(c.cells_with_volume_curves, Some(191_810));
    assert_eq!(c.cells_real, Some(191_810));
    assert_eq!(area.root.is_us_customary(), Some(false));
}
