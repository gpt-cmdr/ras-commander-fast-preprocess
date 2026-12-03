//! Whole-geometry 1D tables for write-back against native HEC-RAS 7.0.2.
//!
//! [`tables`] must produce every native cross-section dataset of a geometry,
//! with the native shape and every stored element bit for bit, including the
//! flow-distribution padding and trailing row. A geometry with any refused
//! item is refused as a whole. The fixtures come from an AVX2/FMA host, so
//! the tests select the `l9` power body.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, Refused, Values, junction_layouts, read_geometry, set_power_body, tables,
};

fn fixtures() -> PathBuf {
    std::env::var_os("RAS_PREPROCESS_XS_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
}

/// The S2 fixtures (inline structures, lids, pilots, end walls).
fn s2() -> PathBuf {
    std::env::var_os("RAS_PREPROCESS_S2_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
}

/// Native 1D datasets of a fixture: every dataset of the three groups.
fn native_paths(hdf: &GeometryHdf) -> Result<Vec<String>> {
    let mut out = Vec::new();
    for group in [
        "Geometry/Cross Sections/Property Tables",
        "Geometry/Cross Sections/Flow Distribution",
        "Geometry/GeomPreprocess/XSEC Properties",
    ] {
        let (_, datasets) = hdf.file().group(group)?.member_names()?;
        out.extend(datasets.into_iter().map(|d| format!("{group}/{d}")));
    }
    out.sort();
    Ok(out)
}

fn run_in(
    dir: PathBuf,
    geometry: &str,
    text: Option<&str>,
) -> Result<Option<Result<ras_commander_fast_preprocess_xs::Tables>>> {
    set_power_body(PowerBody::L9);
    let path = dir.join(geometry);
    if !path.is_file() {
        fixture_policy::missing(format_args!("1D tables {}", path.display()));
        return Ok(None);
    }
    let hdf = GeometryHdf::open(&path)?;
    let g = read_geometry(&hdf)?;
    let layouts = text
        .filter(|_| !g.junctions.is_empty())
        .map(|t| std::fs::read_to_string(dir.join(t)).map_err(anyhow::Error::from))
        .transpose()?
        .map(|t| junction_layouts(&t))
        .transpose()?;
    Ok(Some(tables(&g, layouts.as_deref())))
}

fn assert_native(case: &str, geometry: &str, text: Option<&str>) -> Result<()> {
    assert_native_in(fixtures().join(case), geometry, text)
}

fn assert_native_in(dir: PathBuf, geometry: &str, text: Option<&str>) -> Result<()> {
    let case = dir.display().to_string();
    let Some(result) = run_in(dir.clone(), geometry, text)? else {
        return Ok(());
    };
    let t = result?;
    let hdf = GeometryHdf::open(&dir.join(geometry))?;
    let mut ours: Vec<String> = t.datasets.iter().map(|d| d.path.clone()).collect();
    ours.sort();
    assert_eq!(ours, native_paths(&hdf)?, "{case}: dataset inventory");
    for table in &t.datasets {
        let ds = hdf.file().dataset(&table.path)?;
        let shape: Vec<usize> = ds.shape().iter().map(|&n| n as usize).collect();
        assert_eq!(table.shape, shape, "{case}: {} shape", table.path);
        match &table.values {
            Values::F32(v) => {
                let native = ds.read_array::<f32>()?.into_raw_vec_and_offset().0;
                let bad = v
                    .iter()
                    .zip(&native)
                    .filter(|(a, b)| a.to_bits() != b.to_bits())
                    .count();
                assert_eq!(bad, 0, "{case}: {} has {bad} unequal elements", table.path);
            }
            Values::I32(v) => {
                let native = ds.read_array::<i32>()?.into_raw_vec_and_offset().0;
                assert_eq!(v, &native, "{case}: {}", table.path);
            }
        }
    }
    Ok(())
}

fn assert_refused(case: &str, geometry: &str, text: Option<&str>, reasons: usize) -> Result<()> {
    assert_refused_in(fixtures().join(case), geometry, text, reasons)
}

fn assert_refused_in(
    dir: PathBuf,
    geometry: &str,
    text: Option<&str>,
    reasons: usize,
) -> Result<()> {
    let case = dir.display().to_string();
    let Some(result) = run_in(dir, geometry, text)? else {
        return Ok(());
    };
    let error = result.expect_err("geometry with refused items must be refused");
    let refused = error.downcast_ref::<Refused>().expect("a Refused error");
    assert_eq!(refused.reasons.len(), reasons, "{case}: {refused}");
    Ok(())
}

#[test]
fn bald_eagle_writes_every_native_table() -> Result<()> {
    assert_native("eagle", "BaldEagle.g01.hdf", None)
}

#[test]
fn junction_writes_every_native_table() -> Result<()> {
    assert_native(
        "junction",
        "JunctionHydraulics.g01.hdf",
        Some("JunctionHydraulics.g01"),
    )
}

#[test]
fn junction_without_text_geometry_is_refused() -> Result<()> {
    assert_refused("junction", "JunctionHydraulics.g01.hdf", None, 1)
}

#[test]
fn beaver_creek_writes_every_native_table() -> Result<()> {
    // River station 5.13 combines a permanent ineffective block with a levee.
    assert_native("bridge", "beaver.g01.hdf", None)
}

#[test]
fn beaver_creek_obstruction_writes_every_native_table() -> Result<()> {
    assert_native("obstruction", "beaver.g01.hdf", None)
}

#[test]
fn west_fork_writes_every_native_table() -> Result<()> {
    // All 1,808 sections, 24 reaches and 10 junctions, including reach cell
    // 172, whose second wet run starts at the walker's retried start.
    assert_native(
        "westfork",
        "WF_WestForkCalcasieu.g01.hdf",
        Some("WF_WestForkCalcasieu.g01"),
    )
}

#[test]
fn round3_constructed_writes_every_native_table() -> Result<()> {
    // Two junctions (`DS Cell` -2) and the slice chunks of 14 sections.
    assert_native(
        "xs-round3-constructed",
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
    )
}

#[test]
fn round4_constructed_writes_every_native_table() -> Result<()> {
    assert_native(
        "xs-round4-constructed",
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
    )
}

#[test]
fn round5_constructed_writes_every_native_table() -> Result<()> {
    for run in ["proj5", "proj5c"] {
        assert_native_in(
            fixtures().join("xs-round5-constructed").join(run),
            "JunctionHydraulics.g03.hdf",
            Some("JunctionHydraulics.g03"),
        )?;
    }
    Ok(())
}

#[test]
fn inline_structures_write_every_native_table() -> Result<()> {
    // One auxiliary `XSEC Info` row per inline structure after the cross
    // sections, and the split reach cells in place.
    for (case, geometry) in [
        ("overflow-g01", "Overflow.g01.hdf"),
        ("overflow-g02", "Overflow.g02.hdf"),
        ("inline", "Inline_3Gates.g01.hdf"),
        ("rulepoolandlat", "RulePoolAndLat.g01.hdf"),
        ("ruletimeofday", "RuleTimeofDay.g01.hdf"),
    ] {
        assert_native_in(s2().join(case), geometry, None)?;
    }
    Ok(())
}

#[test]
fn end_walled_sections_write_every_native_table() -> Result<()> {
    // HagerLatWeir g02: banks on vertical end walls.
    assert_native_in(s2().join("hager-g02"), "HagerLatWeir.g02.hdf", None)
}

#[test]
fn pilot_channels_write_every_native_table() -> Result<()> {
    // Canal g01: 66 pilot sections, two inline weirs
    // and the 23 sections that start left of station 0.
    assert_native_in(s2().join("canal"), "Canal.g01.hdf", Some("Canal.g01"))
}

#[test]
fn round6_zmn_constructed_writes_every_native_table() -> Result<()> {
    assert_native_in(
        fixtures().join("xs-round6-constructed").join("zmn6"),
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
    )
}

#[test]
fn lidded_and_storage_geometries_write_every_native_table() -> Result<()> {
    // Orleans: every lidded section, cell and junction is computed
    // and its storage areas by the connectivity compiler (S2).
    assert_native_in(
        s2().join("orleans"),
        "OrleansEx.g04.hdf",
        Some("OrleansEx.g04"),
    )
}

#[test]
fn partial_lids_and_obstruction_geometries_are_refused() -> Result<()> {
    // Round 6 `lid6`: two partial lids and a soffit touching the ground,
    // with the three reach cells and two junctions that touch them.
    assert_refused_in(
        fixtures().join("xs-round6-constructed").join("lid6"),
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
        8,
    )?;
    // Manning's n Calibration: 14 obstruction layouts and 4 cells (its storage
    // areas are computed since the S2 merge).
    assert_refused_in(
        s2().join("mannings"),
        "Manning'snCalibra.g01.hdf",
        Some("Manning'snCalibra.g01"),
        18,
    )?;
    Ok(())
}

#[test]
fn storage_area_geometries_write_every_native_table() -> Result<()> {
    // Storage areas only, refused before the S2 merge: every 1D table is now
    // computed and equal to native.
    assert_native_in(
        s2().join("ruleandtimeseries"),
        "RuleAndTimeSeries.g01.hdf",
        None,
    )?;
    assert_native_in(s2().join("dam-g03"), "BaldEagleDamBrk.g03.hdf", None)
}
