//! Open the Ether Hollow terrain GeoTIFF, found through the geometry HDF's `Terrain Filename`
//! and the Terrain HDF, and read one window through terrio (read-only; skipped when absent).

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;
use std::time::Instant;

use ras_commander_fast_preprocess_hdf::{GeometryHdf, read_terrain_sources, resolve_terrain_hdf};
use ras_commander_fast_preprocess_terrain::TerrainRaster;

const ETHER_HOLLOW_DEFAULT: &str = r"<fixture root: set the environment variable>";

#[test]
fn ether_hollow_terrain_window() {
    let path = std::env::var_os("RAS_PREPROCESS_ETHER_HOLLOW_G01")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(ETHER_HOLLOW_DEFAULT));
    if !path.is_file() {
        fixture_policy::missing(format_args!("{} not found", path.display()));
        return;
    }
    let g = GeometryHdf::open(&path).unwrap();
    let area = g.read_area(None).unwrap();
    let terrain_hdf =
        resolve_terrain_hdf(&path, area.attributes.terrain_filename.as_deref().unwrap()).unwrap();
    let source = read_terrain_sources(&terrain_hdf).unwrap().remove(0);

    let t = Instant::now();
    let mut raster = TerrainRaster::open(&source.path).unwrap();
    assert_eq!(raster.band_count(), 1);
    let gt = raster.geo_transform();
    eprintln!(
        "terrain {}x{} gt {gt:?} nodata {:?} block {:?}",
        raster.width(),
        raster.height(),
        raster.nodata(),
        raster.block_size()
    );

    // A window centred on the first cell centre, which lies inside the 2D area.
    let [cx, cy] = area.cells_center_coordinate[0];
    let (col, row) = raster.pixel_of(cx, cy).expect("cell centre inside terrain");
    let (w, h) = (32usize, 32usize);
    let x = col.saturating_sub(w / 2).min(raster.width() - w);
    let y = row.saturating_sub(h / 2).min(raster.height() - h);
    let win = raster.read_window_f32(x, y, w, h).unwrap();
    eprintln!(
        "terrain open+window: {:.1} ms",
        t.elapsed().as_secs_f64() * 1e3
    );
    assert_eq!(win.values.len(), w * h);
    assert!(win.valid_count() > 0);
    // Terrain statistics stored in Terrain.hdf level 0: 4786.53.. 7535.69 ft.
    let centre = win.get(col - x, row - y).unwrap();
    assert!(
        (4786.0..=7536.0).contains(&centre),
        "centre elevation {centre}"
    );
    // The cell's stored minimum elevation is at or below the terrain at its centre.
    let cell_min = area.cells_minimum_elevation.as_ref().unwrap()[0];
    assert!(
        cell_min <= centre + 1.0,
        "cell min {cell_min} vs centre {centre}"
    );

    let outside = raster.read_window_f32(raster.width(), 0, 1, 1);
    assert!(outside.is_err());
}
