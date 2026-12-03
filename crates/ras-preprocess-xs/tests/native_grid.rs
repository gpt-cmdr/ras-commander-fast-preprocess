#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PROPERTY_TABLES, VALUE_COLUMNS, XSEC_PROPERTIES, cross_section_grid, cross_section_rows,
    flow_distribution_stations, reach_cell_rows, read_geometry,
};

const FLOW_DISTRIBUTION: &str = "Geometry/Cross Sections/Flow Distribution";

fn check_grid(path: PathBuf) -> Result<()> {
    let hdf = GeometryHdf::open(path)?;
    let geometry = read_geometry(&hdf)?;
    let starts = hdf
        .file()
        .dataset(&format!("{XSEC_PROPERTIES}/ZSTRT"))?
        .read_array::<f32>()?;
    let info = hdf
        .file()
        .dataset(&format!("{PROPERTY_TABLES}/XSEC Info"))?
        .read_array::<i32>()?
        .into_raw_vec_and_offset()
        .0;
    let values = hdf
        .file()
        .dataset(&format!("{PROPERTY_TABLES}/XSEC Value"))?
        .read_array::<f32>()?
        .into_raw_vec_and_offset()
        .0;
    let flow_info = hdf
        .file()
        .dataset(&format!("{FLOW_DISTRIBUTION}/Info"))?
        .read_array::<i32>()?;
    let flow_stations = hdf
        .file()
        .dataset(&format!("{FLOW_DISTRIBUTION}/Stations"))?
        .read_array::<f32>()?;
    let flow_water = hdf
        .file()
        .dataset(&format!("{FLOW_DISTRIBUTION}/Water Surface"))?
        .read_array::<f32>()?;
    assert_eq!(info.len(), geometry.sections.len() * 3);
    assert_eq!(starts.len(), geometry.sections.len());
    let mut start = 0;
    let mut flow_start = 0;
    for (i, ((section, record), &expected_start)) in geometry
        .sections
        .iter()
        .zip(info.chunks_exact(3))
        .zip(&starts)
        .enumerate()
    {
        let grid = cross_section_grid(section)?;
        assert_eq!(
            grid[1].to_bits(),
            expected_start.to_bits(),
            "{}",
            section.id
        );
        assert_eq!(
            record[..2],
            [i32::try_from(start)?, i32::try_from(grid.len())?],
            "{}",
            section.id
        );
        let boundaries = flow_distribution_stations(section)?;
        let row_count = grid.len() - 1;
        assert_eq!(
            [flow_info[[i, 0]], flow_info[[i, 1]], flow_info[[i, 2]]],
            [
                i32::try_from(flow_start)?,
                i32::try_from(row_count)?,
                i32::try_from(boundaries.len() - 1)?
            ],
            "{}",
            section.id
        );
        assert!(
            boundaries.len() <= flow_stations.shape()[1],
            "{}",
            section.id
        );
        for (j, station) in boundaries
            .into_iter()
            .chain(std::iter::repeat(0.0))
            .take(flow_stations.shape()[1])
            .enumerate()
        {
            assert_eq!(
                station.to_bits(),
                flow_stations[[i, j]].to_bits(),
                "{} slice {j}",
                section.id
            );
        }
        for (row, elevation) in grid.into_iter().enumerate() {
            assert_eq!(
                values[(start + row) * VALUE_COLUMNS].to_bits(),
                elevation.to_bits(),
                "{} row {row}",
                section.id
            );
            if row > 0 {
                assert_eq!(
                    elevation.to_bits(),
                    flow_water[[flow_start + row - 1, 0]].to_bits(),
                    "{} flow row {row}",
                    section.id
                );
            }
        }
        start += usize::try_from(record[1])?;
        flow_start += row_count;
    }
    assert_eq!(start * VALUE_COLUMNS, values.len());
    assert_eq!(flow_water.shape(), [flow_start + 1, 3]);
    assert_eq!(flow_water[[flow_start, 0]].to_bits(), 0);
    Ok(())
}

fn fixtures() -> PathBuf {
    std::env::var_os("RAS_PREPROCESS_XS_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
}

fn check_pair(case: &str, names: [&str; 2]) -> Result<()> {
    let root = fixtures();
    for name in names {
        let path = root.join(case).join(name);
        if !path.is_file() {
            fixture_policy::missing(format_args!("cross-section HTAB {}", path.display()));
            continue;
        }
        check_grid(path)?;
    }
    Ok(())
}

#[test]
fn beaver_creek_native_grid() -> Result<()> {
    check_pair("bridge", ["beaver.g01.hdf", "beaver.p03.hdf"])
}

#[test]
fn bald_eagle_native_grid() -> Result<()> {
    check_pair("eagle", ["BaldEagle.g01.hdf", "BaldEagle.p01.hdf"])
}

#[test]
fn junction_native_grid() -> Result<()> {
    check_pair(
        "junction",
        ["JunctionHydraulics.g01.hdf", "JunctionHydraulics.p01.hdf"],
    )
}

#[test]
fn obstruction_native_grid() -> Result<()> {
    check_pair("obstruction", ["beaver.g01.hdf", "beaver.p03.hdf"])
}

#[test]
fn west_fork_native_grid() -> Result<()> {
    check_pair(
        "westfork",
        [
            "WF_WestForkCalcasieu.g01.hdf",
            "WF_WestForkCalcasieu.p01.hdf",
        ],
    )
}

#[test]
fn blocked_obstruction_profile_and_terminal_cell_match_native() -> Result<()> {
    for name in ["beaver.g01.hdf", "beaver.p03.hdf"] {
        let path = fixtures().join("obstruction").join(name);
        if !path.is_file() {
            fixture_policy::missing(format_args!("blocked obstruction HTAB {}", path.display()));
            continue;
        }
        let hdf = GeometryHdf::open(path)?;
        let geometry = read_geometry(&hdf)?;
        let index = geometry
            .sections
            .iter()
            .position(|s| !s.obstructions.is_empty())
            .expect("obstruction fixture must contain an obstruction");
        let section = &geometry.sections[index];
        let rows = cross_section_rows(section)?;
        let file = hdf.file();
        let info = file
            .dataset(&format!("{PROPERTY_TABLES}/XSEC Info"))?
            .read_array::<i32>()?;
        let values = file
            .dataset(&format!("{PROPERTY_TABLES}/XSEC Value"))?
            .read_array::<f32>()?;
        let start = usize::try_from(info[[index, 0]])?;
        assert_eq!(rows.len(), usize::try_from(info[[index, 1]])?);
        // Numerical parity on the geometry columns through an overtopped obstruction.
        for (j, row) in rows.iter().enumerate() {
            for column in [2, 5, 11, 16, 18, 21] {
                assert_eq!(
                    row[column].to_bits(),
                    values[[start + j, column]].to_bits(),
                    "row {j}, column {column}"
                );
            }
        }
        let cells = reach_cell_rows(section, &geometry.sections[index + 1])?;
        let cell_info = file
            .dataset(&format!("{PROPERTY_TABLES}/Cell Info"))?
            .read_array::<i32>()?;
        let cell_values = file
            .dataset(&format!("{PROPERTY_TABLES}/Cell Value"))?
            .read_array::<f32>()?;
        let row_count = usize::try_from(cell_info[[index, 1]])?;
        assert_eq!(cells.len(), row_count);
        let terminal = usize::try_from(cell_info[[index, 0]])? + row_count - 1;
        for (column, computed) in cells.last().unwrap().iter().enumerate() {
            assert_eq!(
                computed.to_bits(),
                cell_values[[terminal, column]].to_bits(),
                "terminal column {column}"
            );
        }
    }
    Ok(())
}
