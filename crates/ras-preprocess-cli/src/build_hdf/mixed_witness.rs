//! Opt-in scratch witness for the mixed geometry under qualification.

use super::*;
use clap::Parser;
use ras_commander_fast_preprocess_hdf::{GeometryHdf, authored_geometry::river::River};
use ras_commander_fast_preprocess_stage4::{h5write::Field, lateral_hdf, river_hdf};
use ras_commander_fast_preprocess_xs as xs;

#[path = "break_precision.rs"]
mod break_precision;

#[derive(Parser)]
struct Witness {
    #[command(flatten)]
    args: Args,
}

#[test]
fn compile_mixed_geometry_scaffold_and_solver() -> Result<()> {
    let Some(params) = std::env::var_os("RAS_PREPROCESS_C2_FIXTURE_ARGS") else {
        return Ok(());
    };
    let args: Vec<String> = serde_json::from_str(&std::fs::read_to_string(params)?)?;
    let cfg = Witness::try_parse_from(std::iter::once("build-hdf".into()).chain(args))?;
    let args = &cfg.args;
    let authored = authored_text(&args.geom)?;
    let include_mapper = std::env::var_os("RAS_PREPROCESS_C3_MIXED_MAPPER_WITNESS").is_some();
    let (mut input, timestamp, rasters) = if include_mapper {
        let zone = local_zone(args.local_tz.as_deref())?;
        let now = Timestamp::now();
        let timestamp = completion_time(args.timestamp.as_deref(), now)?;
        let input = prepare_geometry(args, &authored, None, &zone, now)?;
        let rasters =
            RasterDates::read(&input.hdf, &args.out_hdf, &zone, args.timestamp.is_some())?;
        (input, timestamp, rasters)
    } else {
        // Preserve the fixed clock of the earlier scaffold-only witness.
        (
            prepare_geometry(args, &authored, None, &TimeZone::UTC, Timestamp::UNIX_EPOCH)?,
            "07Dec2026 18:00:00".to_owned(),
            RasterDates::default(),
        )
    };
    let scratch = tempfile::tempdir()?;
    let bundle = scratch.path().join("products");
    let strict = Common {
        storage_association_replay: false,
        require_supported_version: true,
        allow_unqualified: vec![],
    };
    stages(&input, args, &strict, &bundle)?;
    let metric = matches!(input.units, Units::Si);
    let area_names: Vec<_> = input
        .geometry
        .areas
        .iter()
        .map(|a| a.name.clone())
        .collect();
    let regions: Vec<_> = input
        .geometry
        .land_cover
        .regions
        .iter()
        .map(|r| r.name.clone())
        .collect();
    products::append(&mut input.hdf, &bundle, metric, &regions)?;

    let river = River::parse(&authored)?;
    ensure!(
        river.laterals.iter().all(|l| area_names.contains(&l.area)),
        "lateral refers to an absent 2D area"
    );
    river_hdf::append(&mut input.hdf, &river)?;
    lateral_hdf::append(&mut input.hdf, &river)?;
    river_hdf::append_interpolation_index(&mut input.hdf, &river, [0, 1], [0, 1])?;
    let geometry = GeometryHdf::from_bytes(&args.out_hdf, &h5write::encode(&input.hdf))?;
    break_precision::preserve(&mut input.hdf, &geometry, &area_names)?;
    if include_mapper {
        super::super::river_mapper::append(&mut input.hdf, &river)?;
    }
    let lateral =
        ras_commander_fast_preprocess_structures::compile_lateral_weir_map(geometry.file())?;
    input.hdf.datasets.push(placeholder::raw(
        "Geometry/Structures/Default Weir Connectivity".into(),
        H5Type::Compound {
            size: 20,
            fields: [
                (
                    "SID",
                    0,
                    H5Type::Int {
                        size: 4,
                        signed: true,
                    },
                ),
                ("HW/TW", 4, H5Type::Str { len: 2 }),
                ("RS/FP", 6, H5Type::Str { len: 10 }),
                ("Station", 16, H5Type::Float { size: 4 }),
            ]
            .into_iter()
            .map(|(name, offset, dtype)| Field {
                name: name.into(),
                offset,
                dtype,
            })
            .collect(),
        },
        lateral.shape.into_iter().map(|n| n as u64).collect(),
        lateral.bytes,
    ));

    let topology_input = xs::read_topology_input(&geometry, Some(&authored))?;
    let topology = xs::compile_with_mesh_laterals(&topology_input, &[])?;
    let sections = xs::read_geometry(&geometry)?;
    let tables = xs::tables_with_mesh(&sections, None)?;
    input.hdf.group_attrs.push((
        xs::XSEC_PROPERTIES.to_owned(),
        vec![placeholder::i32_attr(
            "ICS",
            i32::try_from(tables.sections)?,
        )],
    ));
    placeholder::append_xs_tables(&mut input.hdf, tables, metric);
    placeholder::append_topology(&mut input.hdf, topology)?;
    append_metadata(
        &mut input.hdf,
        &area_names,
        0,
        &input.calibration_hashes,
        &timestamp,
        &rasters,
    )?;
    for (path, attrs) in &mut input.hdf.group_attrs {
        if path == "Geometry" && !include_mapper {
            attrs.retain(|attr| attr.name != "Complete Geometry");
        }
        if path == "Geometry/Structures" {
            *attrs
                .iter_mut()
                .find(|attr| attr.name == "Lateral Structure Count")
                .context("missing lateral count")? = placeholder::i32_attr(
                "Lateral Structure Count",
                i32::try_from(river.laterals.len())?,
            );
        }
    }
    storage::apply(&mut input.hdf)?;
    write_new(&args.out_hdf, &input.hdf)
}
