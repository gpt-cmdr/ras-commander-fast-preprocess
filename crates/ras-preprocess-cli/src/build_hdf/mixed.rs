//! Standalone geometry assembly for a single reach joined to a 2D area by lateral weirs.

use std::path::Path;

use anyhow::{Result, ensure};
use jiff::{Timestamp, tz::TimeZone};
use ras_commander_fast_preprocess_hdf::{
    GeometryHdf,
    authored_geometry::{Project, Units, river::River},
};
use ras_commander_fast_preprocess_stage4::{
    h5write::{self, File},
    lateral_hdf, river_hdf,
};
use ras_commander_fast_preprocess_xs as xs;

use super::{
    Args, append_weir_product,
    dates::{clamp_structure_edit, file_mtime},
    one_d, placeholder, river_mapper,
};

pub(super) fn read_river(
    args: &Args,
    authored: &str,
    zone: &TimeZone,
    now: Timestamp,
) -> Result<River> {
    let project = Project::read(&args.prj)?;
    ensure!(
        project.units == Units::UsCustomary,
        "mixed 1D river and 2D geometry requires English units"
    );
    let mut river = River::parse(authored)?;
    let modified = file_mtime(&args.geom)?;
    for lateral in &mut river.laterals {
        clamp_structure_edit(&mut lateral.edited, modified, zone, now)?;
    }
    Ok(river)
}

pub(super) fn append(
    file: &mut File,
    path: &Path,
    area_names: &[String],
    river: &River,
    authored: &str,
) -> Result<()> {
    ensure!(
        !area_names.is_empty(),
        "mixed geometry requires at least one 2D flow area"
    );
    // Staged carrier-free build-hdf gate: keep single-area lateral-only fail-closed
    // until multi-area/multi-structure carrier-free serializers are verified.
    ensure!(
        area_names.len() == 1,
        "carrier-free build-hdf mixed geometry currently admits one 2D flow area (found {}); \
         use native carrier + `all --out` write-back for multi-area mixed geometries",
        area_names.len()
    );
    ensure!(
        !river.laterals.is_empty() && river.laterals.iter().all(|l| area_names.contains(&l.area)),
        "every lateral tailwater must reference an authored 2D flow area"
    );
    river_hdf::append(file, river)?;
    lateral_hdf::append(file, river)?;
    river_hdf::append_interpolation_index(file, river, [0, 1], [0, 1])?;
    let geometry = GeometryHdf::from_bytes(path, &h5write::encode(file))?;
    river_mapper::append(file, river)?;

    let sections = xs::read_geometry(&geometry)?;
    one_d::check_table_budget(river, &sections)?;
    let lateral =
        ras_commander_fast_preprocess_structures::compile_lateral_weir_map(geometry.file())?;
    append_weir_product(file, lateral);
    let topology_input = xs::read_topology_input(&geometry, Some(authored))?;
    let topology = xs::compile_with_mesh_laterals(&topology_input, &[])?;
    let tables = xs::tables_with_mesh(&sections, None)?;
    file.group_attrs.push((
        xs::XSEC_PROPERTIES.to_owned(),
        vec![placeholder::i32_attr(
            "ICS",
            i32::try_from(tables.sections)?,
        )],
    ));
    placeholder::append_xs_tables(file, tables, false);
    placeholder::append_topology(file, topology)?;
    Ok(())
}
