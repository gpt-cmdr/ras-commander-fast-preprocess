//! A mesh-free witness for a structure-free, single-reach geometry.

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::{
    Component, GeometryHdf,
    authored_geometry::{Geometry, Project, Units, authored_text, river::River},
    mapper::MapperProject,
    one_d_writeback::FILE_VERSION,
};
use ras_commander_fast_preprocess_stage4::{
    h5write::{self, Attr, File, H5Type},
    river_hdf,
};
use ras_commander_fast_preprocess_xs as xs;
use std::{env, path::PathBuf};

use super::{complete, placeholder, products, storage};

#[test]
fn build_authored_one_d_witness() -> Result<()> {
    let Some(geom) = env::var_os("RAS_PREPROCESS_C3_GEOMETRY").map(PathBuf::from) else {
        return Ok(());
    };
    let prj = env::var_os("RAS_PREPROCESS_C3_PROJECT")
        .map(PathBuf::from)
        .unwrap_or_else(|| geom.with_extension("prj"));
    let out =
        PathBuf::from(env::var_os("RAS_PREPROCESS_C3_OUTPUT").context("missing scratch output")?);
    let project = Project::read(&prj)?;
    let extension = geom
        .extension()
        .and_then(|suffix| suffix.to_str())
        .context("missing geometry number")?;
    ensure!(
        project
            .geometry_files
            .contains(&extension.to_ascii_lowercase()),
        "the geometry must be listed in the authored project"
    );
    let authored = authored_text(&geom)?;
    let header = Geometry::parse(&authored, project.units)?;
    ensure!(
        header.areas.is_empty()
            && header.breaklines.is_empty()
            && header.boundary_lines.is_empty()
            && header.components.iter().all(|component| matches!(
                component,
                Component::RiverReaches | Component::CrossSections
            )),
        "only structure-free 1D geometry qualifies for this witness"
    );
    ensure!(
        header.land_cover.base.is_empty() && header.land_cover.regions.is_empty(),
        "land-cover overrides require a separate qualification"
    );
    let river = River::parse_legacy_1d(&authored)?;
    let mut file = File {
        attrs: vec![
            Attr::text("File Type", "HEC-RAS Results"),
            Attr::text("File Version", FILE_VERSION),
            Attr::text("Units System", project.units.hdf_name()),
        ],
        group_attrs: vec![(
            "Geometry".into(),
            vec![
                Attr::text("Title", &header.title),
                Attr::text("Version", "1.0.22 (07Apr2026)"),
                Attr::numbers(
                    "Extents",
                    H5Type::Float { size: 8 },
                    4,
                    header
                        .viewing_extents
                        .iter()
                        .flat_map(|v| v.to_le_bytes())
                        .collect(),
                ),
            ],
        )],
        ..File::default()
    };
    let rasmap = env::var_os("RAS_PREPROCESS_C3_RASMAP")
        .map(PathBuf::from)
        .or_else(|| {
            let path = geom.with_extension("rasmap");
            path.is_file().then_some(path)
        });
    if let Some(path) = rasmap
        && let Some(wkt) = MapperProject::read(&path)?.projection
    {
        file.attrs.push(Attr::text("Projection", &wkt));
    }
    river_hdf::append(&mut file, &river)?;
    river_hdf::append_interpolation_index(&mut file, &river, [0, 1], [0, 1])?;
    let scaffold = GeometryHdf::from_bytes(&out, &h5write::encode(&file))?;
    let input = xs::read_topology_input(&scaffold, Some(&authored))?;
    let topology = xs::compile_topology(&input, &[])?;
    let tables = xs::tables(&xs::read_geometry(&scaffold)?, None)?;
    file.group_attrs.push((
        xs::XSEC_PROPERTIES.to_owned(),
        vec![placeholder::i32_attr(
            "ICS",
            i32::try_from(tables.sections)?,
        )],
    ));
    placeholder::append_xs_tables(&mut file, tables, project.units == Units::Si);
    placeholder::append_topology(&mut file, topology)?;
    products::add_base_calibration(&mut file, &[], &[String::new()])?;
    complete::append_metadata(&mut file, &[], 0, &[], "07Dec2026 18:00:00")?;
    let with_tin = env::var_os("RAS_PREPROCESS_C3_WITH_TIN").is_some();
    if !with_tin {
        file.group_attrs
            .iter_mut()
            .filter(|(path, _)| path == "Geometry")
            .for_each(|(_, attrs)| attrs.retain(|attr| attr.name != "Complete Geometry"));
    }
    if with_tin || env::var_os("RAS_PREPROCESS_C3_WITH_BANKS").is_some() {
        super::ribbon_witness::append_authored_mapper(
            &mut file,
            &authored,
            env::var_os("RAS_PREPROCESS_C3_WITH_EDGES").is_some(),
            with_tin,
        )?;
    }
    storage::apply(&mut file)?;
    complete::write_new(&out, &file)
}
