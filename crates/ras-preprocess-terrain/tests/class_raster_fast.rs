//! The direct `tiff` decode of classification blocks against terrio, on every block of the
//! Bald Eagle land cover and soil rasters (skipped when no fixture is present).
//!
//! Fixture roots as in `stage2_parity.rs` (`RAS_PREPROCESS_STAGE2_FIXTURES` overrides).

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

use ras_commander_fast_preprocess_terrain::classification_raster::ClassRaster;

fn rasters() -> Vec<PathBuf> {
    let roots: Vec<PathBuf> = match std::env::var("RAS_PREPROCESS_STAGE2_FIXTURES") {
        Ok(v) => v.split(';').map(PathBuf::from).collect(),
        Err(_) => [
            r"<fixture root: set the environment variable>",
            r"<fixture root: set the environment variable>",
            r"<fixture root: set the environment variable>",
        ]
        .iter()
        .map(PathBuf::from)
        .collect(),
    };
    for root in roots {
        let Ok(dirs) = std::fs::read_dir(&root) else {
            continue;
        };
        for d in dirs.flatten() {
            // The `clc` variants may be under native recomputation; any other variant has the
            // same rasters.
            if d.file_name().to_string_lossy().contains("clc") {
                continue;
            }
            let run = d.path().join("run1");
            let lc = run.join("Land Classification").join("LandCover.tif");
            let soils = run.join("Soils Data").join("Hydrologic Soil Groups.tif");
            if lc.is_file() && soils.is_file() {
                return vec![lc, soils];
            }
        }
    }
    Vec::new()
}

#[test]
fn fast_block_decode_matches_terrio() {
    let paths = rasters();
    if paths.is_empty() {
        fixture_policy::missing(format_args!(
            "no Bald Eagle Stage 2 land cover/soil fixture found"
        ));
        return;
    }
    for p in paths {
        for nodata_id in [0, -7] {
            let r = ClassRaster::open(&p, nodata_id).unwrap();
            assert!(
                r.uses_fast_decoder(),
                "{}: fast decoder not applicable",
                p.display()
            );
            let bad = r.cross_check_all_blocks().unwrap();
            assert_eq!(bad, None, "{}: first differing block", p.display());
            eprintln!(
                "{}: every block identical (nodata class {nodata_id})",
                p.display()
            );
        }
    }
}
