//! Standalone geometry assembly for a single-reach 1D river.

use super::{
    Args, complete, dates::RasterDates, mapper_geometry, placeholder, products, project_geometry,
    river_mapper, storage,
};
use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::{
    Component, GeometryHdf,
    authored_geometry::{Geometry, Project, Units, river::River},
    mapper::MapperProject,
    one_d_writeback::FILE_VERSION,
};
use ras_commander_fast_preprocess_stage4::{
    h5write::{self, Attr, File, H5Type},
    river_hdf,
};
use ras_commander_fast_preprocess_xs as xs;

pub(super) fn compile(args: &Args, authored: &str, timestamp: &str) -> Result<File> {
    compile_reach(args, authored, timestamp, Layout::Plain)
}

pub(super) fn compile_free_lateral(args: &Args, authored: &str, timestamp: &str) -> Result<File> {
    compile_reach(args, authored, timestamp, Layout::FreeLateral)
}

pub(super) fn compile_inline(args: &Args, authored: &str, timestamp: &str) -> Result<File> {
    compile_reach(args, authored, timestamp, Layout::Inline)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Layout {
    Plain,
    FreeLateral,
    Inline,
}

fn compile_reach(args: &Args, authored: &str, timestamp: &str, layout: Layout) -> Result<File> {
    let free_lateral = layout == Layout::FreeLateral;
    let inline = layout == Layout::Inline;
    ensure!(
        args.mesh_hdf.is_none(),
        "a pure 1D geometry does not accept a 2D mesh handoff"
    );
    ensure!(
        [
            &args.terrain,
            &args.land_cover,
            &args.infiltration,
            &args.percent_impervious,
            &args.sediment_bed,
            &args.soil,
        ]
        .into_iter()
        .all(Option::is_none),
        "raster bindings are unqualified for a standalone 1D geometry"
    );
    let project = Project::read(&args.prj)?;
    ensure!(
        project.units == Units::UsCustomary,
        "standalone 1D geometry requires English units"
    );
    project_geometry(&project, &args.geom)?;
    let header = Geometry::parse(authored, project.units)?;
    ensure!(
        header.areas.is_empty()
            && header.breaklines.is_empty()
            && header.boundary_lines.is_empty()
            && header.connections.is_empty()
            && header.components.iter().all(|component| matches!(
                component,
                Component::RiverReaches | Component::CrossSections
            ) || free_lateral
                && *component == Component::LateralStructures
                || inline && *component == Component::InlineStructures),
        "standalone 1D geometry has unqualified reach components"
    );
    ensure!(
        header.land_cover.base.is_empty() && header.land_cover.regions.is_empty(),
        "land-cover overrides are unqualified for standalone 1D geometry"
    );
    let (river, weir) = match layout {
        Layout::Plain => (River::parse_legacy_1d(authored)?, None),
        Layout::FreeLateral => (River::parse_free_lateral_1d(authored)?, None),
        Layout::Inline => {
            let (river, weir) = River::parse_inline_1d(authored)?;
            (river, Some(weir))
        }
    };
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
    let sibling = args.prj.with_extension("rasmap");
    if let Some(path) = args
        .rasmap
        .as_deref()
        .or_else(|| sibling.is_file().then_some(sibling.as_path()))
    {
        let mapper = MapperProject::read_raster_free_river(path)?;
        mapper_geometry(&mapper, &args.geom)?;
        if let Some(wkt) = mapper.projection {
            ensure!(
                crate::storage_associations::projected_sampling_units(
                    Some(project.units.hdf_name()),
                    Some(&wkt),
                    false,
                ),
                "standalone 1D Mapper projection must use US survey feet"
            );
            file.attrs.push(Attr::text("Projection", &wkt));
        }
    }
    river_hdf::append(&mut file, &river)?;
    if free_lateral {
        ras_commander_fast_preprocess_stage4::lateral_hdf::append(&mut file, &river)?;
    }
    if let Some(weir) = &weir {
        ras_commander_fast_preprocess_stage4::inline_hdf::append(&mut file, &river, weir)?;
    }
    river_hdf::append_interpolation_index(&mut file, &river, [0, 1], [0, 1])?;
    let scaffold = GeometryHdf::from_bytes(&args.out_hdf, &h5write::encode(&file))?;
    let hydraulic_geometry = xs::read_geometry(&scaffold)?;
    check_table_budget(&river, &hydraulic_geometry)?;
    let input = xs::read_topology_input(&scaffold, Some(authored))?;
    let topology = xs::compile_topology(&input, &[])?;
    let tables = xs::tables(&hydraulic_geometry, None)?;
    if free_lateral {
        let weir = ras_commander_fast_preprocess_structures::compile_free_lateral_weir_map(
            scaffold.file(),
        )?;
        let integer = H5Type::Int {
            size: 4,
            signed: true,
        };
        let dtype = H5Type::Compound {
            size: 20,
            fields: [
                ("SID", 0, integer),
                ("HW/TW", 4, H5Type::Str { len: 2 }),
                ("RS/FP", 6, H5Type::Str { len: 10 }),
                ("Station", 16, H5Type::Float { size: 4 }),
            ]
            .into_iter()
            .map(|(name, offset, dtype)| h5write::Field {
                name: name.to_owned(),
                offset,
                dtype,
            })
            .collect(),
        };
        file.datasets.push(placeholder::raw(
            "Geometry/Structures/Default Weir Connectivity".to_owned(),
            dtype,
            weir.shape.into_iter().map(|dim| dim as u64).collect(),
            weir.bytes,
        ));
    }
    file.group_attrs.push((
        xs::XSEC_PROPERTIES.to_owned(),
        vec![placeholder::i32_attr(
            "ICS",
            i32::try_from(hydraulic_geometry.sections.len())?,
        )],
    ));
    placeholder::append_xs_tables(&mut file, tables, project.units == Units::Si);
    placeholder::append_topology(&mut file, topology)?;
    products::add_base_calibration(&mut file, &[], &[String::new()])?;
    if free_lateral {
        river_mapper::append_schematic(&mut file, &river)?;
    } else {
        river_mapper::append(&mut file, &river)?;
    }
    complete::append_metadata(
        &mut file,
        &[],
        0,
        0,
        &[],
        timestamp,
        &RasterDates::default(),
    )?;
    if inline || free_lateral {
        let attribute = if inline {
            "Inline Structure Count"
        } else {
            "Lateral Structure Count"
        };
        let count = file
            .group_attrs
            .iter_mut()
            .find(|(name, _)| name == "Geometry/Structures")
            .and_then(|(_, attrs)| attrs.iter_mut().find(|attr| attr.name == attribute))
            .context("missing geometry structure count")?;
        *count = placeholder::i32_attr(attribute, 1);
    }
    storage::apply(&mut file)?;
    Ok(file)
}

// Bound the elevations evaluated in parallel and the packed slice tables.
pub(super) fn check_table_budget(river: &River, geometry: &xs::Geometry) -> Result<()> {
    const MAX_ROWS: u64 = 250_000;
    const MAX_SLICE_VALUES: u64 = 16 * 1024 * 1024;
    ensure!(
        river.sections.len() == geometry.sections.len(),
        "standalone 1D hydraulic-table section inventory changed"
    );
    let rows = river
        .sections
        .iter()
        .zip(&geometry.sections)
        .try_fold(0_u64, |rows, (authored, effective)| {
            // The effective grid may replace a below-bed request with 20 steps.
            let count = u64::try_from(authored.elevation_count.max(effective.grid.count)).ok()?;
            rows.checked_add(count + 1)
        })
        .and_then(|rows| {
            geometry.inline.iter().try_fold(rows, |total, inline| {
                let count = u64::try_from(inline.section.grid.count).ok()?;
                total.checked_add(count + 1)
            })
        })
        .filter(|&rows| rows <= MAX_ROWS)
        .with_context(|| {
            format!("standalone 1D hydraulic-table row budget exceeds {MAX_ROWS} elevations")
        })?;

    let packed_rows = rows + 1;
    let slice_width = xs::slice_width(&geometry.sections) as u64;
    ensure!(
        slice_width <= MAX_SLICE_VALUES / xs::SLICE_DATASETS.len() as u64 / packed_rows,
        "standalone 1D hydraulic-table row budget exceeds {MAX_SLICE_VALUES} slice values"
    );
    Ok(())
}
