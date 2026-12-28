//! Pipe-network qualification against stored or independently generated native results.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use clap::Parser;
use ras_commander_fast_preprocess_hdf::{
    GeometryHdf,
    attrs::{AttrValue, decode_attributes},
    resolve_terrain_hdf,
};
use ras_commander_fast_preprocess_pipes::{
    input::{CONDUITS, Input, NETWORKS},
    mesh::{Hydraulics, Mesh},
    output, pumps, surface, tables,
};
use ras_commander_fast_preprocess_stage4::terrain::Terrain;
use serde_json::{Value, json};

#[derive(Clone, Copy, Debug, Default, Parser)]
pub struct CorrectionArgs {
    /// Use the authored total rise for Conspan arches with valid native shape coordinates.
    #[arg(long)]
    correct_conspan_height: bool,
    /// Shift a junction box's upstream volume curve from its actual minimum invert.
    #[arg(long)]
    correct_junction_invert: bool,
    /// Include the actual cell drop when reusing a conduit volume curve.
    #[arg(long)]
    correct_link_drop: bool,
    /// Exclude the duplicated full conduit length at a culvert opening.
    #[arg(long)]
    correct_culvert_volume: bool,
    /// Build the mesh from the node types refreshed from the modified terrain, as the node volume
    /// tables do (native builds the mesh from the stored `Node Type`).
    #[arg(long)]
    correct_node_terrain_mods: bool,
}

impl From<CorrectionArgs> for tables::Corrections {
    fn from(args: CorrectionArgs) -> Self {
        Self {
            conspan_height: args.correct_conspan_height,
            junction_invert: args.correct_junction_invert,
            link_drop: args.correct_link_drop,
            culvert_volume: args.correct_culvert_volume,
        }
    }
}

#[derive(Debug, Parser)]
pub struct Args {
    /// Authored geometry HDF.
    geometry: PathBuf,
    /// Independently completed geometry to compare. Defaults to the input file.
    #[arg(long, value_name = "G.HDF")]
    compare_to: Option<PathBuf>,
    /// Regenerate pump inlet and outlet cell tables without requiring a pipe network.
    #[arg(
        long,
        conflicts_with_all = [
            "terrain", "correct_conspan_height", "correct_junction_invert",
            "correct_link_drop", "correct_culvert_volume", "correct_node_terrain_mods",
        ]
    )]
    pump_cells_only: bool,
    /// Write regenerated products to a new bundle directory.
    #[arg(long, value_name = "DIR")]
    out: Option<PathBuf>,
    /// Terrain HDF to sample when the geometry's terrain is stored elsewhere.
    #[arg(long, value_name = "TERRAIN.HDF")]
    terrain: Option<PathBuf>,
    #[command(flatten)]
    corrections: CorrectionArgs,
}

pub fn run(args: &Args, common: &crate::Common) -> Result<()> {
    let geom = GeometryHdf::open(&args.geometry)?;
    let version = crate::version::check(&geom, common.require_supported_version)?;
    if args.pump_cells_only {
        return run_pump_cells(args, &geom, &version);
    }
    let scope = crate::scope::enforce(
        &geom,
        &args.geometry,
        "pipes",
        common,
        &version,
        None,
        false,
    )?;
    let oracle = args
        .compare_to
        .as_ref()
        .map(GeometryHdf::open)
        .transpose()?;
    let mut notices = crate::notices::Notices::default();
    if common.allow_unqualified_from_env && !common.allow_unqualified.is_empty() {
        notices.add_env_allow_unqualified(&common.allow_unqualified);
    }
    let mut report = json!({
        "geometry": args.geometry,
        "corrections": [],
    });
    version.record(&mut report);
    scope.record(&args.geometry, &mut report);
    notices.emit(&mut report);
    if let Some(mut input) = Input::read(geom.file())? {
        let native = oracle.as_ref().unwrap_or(&geom);
        let (sample, terrain) = sample_terrain(&geom, &mut input, args.terrain.as_deref())?;
        report["node_terrain"] = sample;
        let (networks, corrections, products) = compute(&geom, native, &input, args.corrections)?;
        let pump_cells = pumps::build(&geom)?;
        if let Some(products) = &pump_cells {
            report["pump_cells"] = compare_pump_cells(native, products)?;
            // Stage-C records: compared with the stored tables, never written.
            report["pump_connection_tables"] = match pumps::connection_tables(&geom) {
                Ok(Some(tables)) => pumps::compare_connection_tables(native.file(), &tables)?,
                Ok(None) => json!(null),
                Err(error) => json!({"status": "not_generated", "reason": format!("{error:#}")}),
            };
        }
        let profiles = terrain
            .as_ref()
            .map(|terrain| output::terrain_profiles(&input, terrain))
            .transpose()?;
        if let Some(profiles) = &profiles {
            report["conduit_terrain_profiles"] =
                output::compare_group(native.file(), CONDUITS, profiles)?;
        }
        report["pipe_networks"] = networks;
        report["corrections"] = json!(corrections);
        if let Some(path) = &args.out {
            let profiles = profiles
                .context("pipe write-back needs the terrain HDF (use --terrain if detached)")?;
            write_bundle(
                path,
                &args.geometry,
                &report["corrections"],
                &products,
                &profiles,
                pump_cells.as_ref(),
            )?;
        }
    } else {
        ensure!(args.out.is_none(), "no authored pipe conduits to write");
        report["pipe_networks"] = json!([]);
    }
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn run_pump_cells(
    args: &Args,
    geom: &GeometryHdf,
    version: &crate::version::VersionCheck,
) -> Result<()> {
    let expected = crate::version::SUPPORTED_FILE_VERSIONS[1];
    ensure!(
        version.file_version.as_deref() == Some(expected),
        "pump cell regeneration requires a HEC-RAS 7.0.2 geometry"
    );
    let oracle = args
        .compare_to
        .as_ref()
        .map(GeometryHdf::open)
        .transpose()?;
    let native = oracle.as_ref().unwrap_or(geom);
    ensure!(
        native.root_attributes()?.file_version.as_deref() == Some(expected),
        "pump cell comparison requires a HEC-RAS 7.0.2 reference"
    );
    let cells = pumps::build(geom)?
        .filter(|cells| !cells.is_empty())
        .context("the geometry has no pump cell tables to generate")?;
    let mut report = json!({
        "geometry": args.geometry,
        "compare_to": args.compare_to,
        "pump_cells": compare_pump_cells(native, &cells)?,
    });
    version.record(&mut report);
    if let Some(path) = &args.out {
        let source = std::path::absolute(&args.geometry)?;
        std::fs::create_dir(path)?;
        let manifest = json!({
            "geometry": source,
            "pump_cells_only": true,
            "pump_cells": write_products(path, "pump-cells", &cells)?,
        });
        std::fs::write(
            path.join("manifest.json"),
            serde_json::to_vec_pretty(&manifest)?,
        )?;
    }
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn compare_pump_cells(geom: &GeometryHdf, products: &output::Products) -> Result<Value> {
    let mut parity = output::compare_group(geom.file(), pumps::PUMPS, products)?;
    for name in pumps::CELL_DATASETS {
        if !products.contains_key(name) {
            let path = format!("{}/{name}", pumps::PUMPS);
            parity[name] = json!({
                "bitwise": geom.file().dataset(&path).is_err(),
                "generated": false,
            });
        }
    }
    Ok(parity)
}

fn sample_terrain(
    geom: &GeometryHdf,
    input: &mut Input,
    override_path: Option<&Path>,
) -> Result<(Value, Option<Terrain>)> {
    if input.pinned {
        return Ok((json!({"source": "pinned"}), None));
    }
    let path = if let Some(path) = override_path {
        Some(path.to_path_buf())
    } else {
        let attrs = decode_attributes(&geom.file().group("Geometry")?.attributes()?);
        attrs
            .get("Terrain Filename")
            .and_then(AttrValue::as_str)
            .map(|reference| resolve_terrain_hdf(geom.path(), reference))
            .transpose()?
            .filter(|path| path.is_file())
    };
    if let Some(path) = path {
        let terrain = Terrain::open(&path, 64 << 20)?;
        let [changed, modified] = input.resample_terrain(&terrain)?;
        Ok((
            json!({
                "source": path,
                "stored_elevation_differences": changed,
                "modified_terrain_nodes": modified,
            }),
            Some(terrain),
        ))
    } else {
        Ok((json!({"source": "stored_node_elevations"}), None))
    }
}

fn compare(
    geom: &GeometryHdf,
    oracle: &GeometryHdf,
    input: &Input,
    args: CorrectionArgs,
) -> Result<(Value, Vec<Value>)> {
    let (report, corrections, _) = compute(geom, oracle, input, args)?;
    Ok((report, corrections))
}

struct NetworkProduct {
    name: String,
    extents: [f64; 4],
    datasets: output::Products,
}

fn compute(
    geom: &GeometryHdf,
    oracle: &GeometryHdf,
    input: &Input,
    args: CorrectionArgs,
) -> Result<(Value, Vec<Value>, Vec<NetworkProduct>)> {
    if input.pinned {
        return Ok((json!({"status": "pinned"}), Vec::new(), Vec::new()));
    }
    let mapping = surface::locate(geom, input)?;
    let on_surface = mapping.iter().map(Option::is_some).collect::<Vec<_>>();
    let hydraulic =
        Hydraulics::with_terrain_mods(input, &on_surface, args.correct_node_terrain_mods);
    let native_hydraulic = Hydraulics::new(input, &on_surface);
    let gravity = match geom.root_attributes()?.is_us_customary() {
        Some(false) => 9.80665,
        _ => 32.174,
    };
    let plans = [
        (
            args.correct_conspan_height,
            "hecras-conspan-height",
            "Conspan Arch height",
            tables::Corrections {
                conspan_height: true,
                ..Default::default()
            },
        ),
        (
            args.correct_junction_invert,
            "hecras-pipe-junction-invert",
            "pipe junction invert",
            tables::Corrections {
                junction_invert: true,
                ..Default::default()
            },
        ),
        (
            args.correct_link_drop,
            "hecras-pipe-link-drop",
            "pipe link-cell table reuse",
            tables::Corrections {
                link_drop: true,
                ..Default::default()
            },
        ),
        (
            args.correct_culvert_volume,
            "hecras-pipe-culvert-volume",
            "culvert-opening cell volume",
            tables::Corrections {
                culvert_volume: true,
                ..Default::default()
            },
        ),
    ];
    let mut affected = [const { Vec::new() }; 4];
    let mut terrain_mods_affected = Vec::new();
    let mut networks = Vec::new();
    let mut generated = Vec::new();
    for name in &input.networks {
        let mesh = Mesh::build(input, name, &hydraulic)?;
        if mesh.links.is_empty() {
            networks.push(json!({"network": name, "status": "empty"}));
            continue;
        }
        let native = tables::build(
            input,
            &mesh,
            &hydraulic,
            gravity,
            tables::Corrections::default(),
        )?;
        let baseline = output::pack(&mesh, &native, &mapping)?;
        for (i, (enabled, _, _, single)) in plans.iter().enumerate() {
            if *enabled {
                let modified = tables::build(input, &mesh, &hydraulic, gravity, *single)?;
                let products = output::pack(&mesh, &modified, &mapping)?;
                if products
                    .iter()
                    .any(|(key, data)| data.bytes != baseline[key].bytes)
                {
                    affected[i].push(name.clone());
                }
            }
        }
        if args.correct_node_terrain_mods {
            let mesh = Mesh::build(input, name, &native_hydraulic)?;
            let tables = tables::build(
                input,
                &mesh,
                &native_hydraulic,
                gravity,
                tables::Corrections::default(),
            )?;
            let native = output::pack(&mesh, &tables, &mapping)?;
            if native
                .iter()
                .any(|(key, data)| data.bytes != baseline[key].bytes)
            {
                terrain_mods_affected.push(name.clone());
            }
        }
        let products = if plans.iter().any(|(enabled, ..)| *enabled) {
            let modified = tables::build(input, &mesh, &hydraulic, gravity, args.into())?;
            output::pack(&mesh, &modified, &mapping)?
        } else {
            baseline
        };
        let parity = output::compare(oracle.file(), name, &products)?;
        let bitwise = parity
            .as_object()
            .unwrap()
            .values()
            .all(|dataset| dataset["bitwise"] == true);
        networks.push(json!({"network": name, "bitwise": bitwise, "datasets": parity}));
        let extents = mesh
            .cells
            .iter()
            .flat_map(|cell| cell.rings.iter().flatten())
            .fold(
                [
                    f64::INFINITY,
                    f64::NEG_INFINITY,
                    f64::INFINITY,
                    f64::NEG_INFINITY,
                ],
                |[xmin, xmax, ymin, ymax], [x, y, _]| {
                    [xmin.min(*x), xmax.max(*x), ymin.min(*y), ymax.max(*y)]
                },
            );
        generated.push(NetworkProduct {
            name: name.clone(),
            extents,
            datasets: products,
        });
    }
    let mut corrections = Vec::new();
    for ((enabled, id, name, _), networks) in plans.into_iter().zip(affected) {
        if enabled {
            if networks.is_empty() {
                eprintln!("ras-preprocess: correction {name} changed no pipe networks");
            } else {
                eprintln!(
                    "ras-preprocess: correction {name} changed {}",
                    networks.join(", ")
                );
                corrections.push(json!({"id": id, "name": name, "networks": networks}));
            }
        }
    }
    if args.correct_node_terrain_mods {
        let name = "pipe-node surface connections from the refreshed node type";
        if terrain_mods_affected.is_empty() {
            eprintln!("ras-preprocess: correction {name} changed no pipe networks");
        } else {
            eprintln!(
                "ras-preprocess: correction {name} changed {}",
                terrain_mods_affected.join(", ")
            );
            corrections.push(json!({
                "id": "hecras-pipe-node-terrain-mods",
                "name": name,
                "networks": terrain_mods_affected,
            }));
        }
    }
    Ok((json!(networks), corrections, generated))
}

fn write_bundle(
    path: &Path,
    geometry: &Path,
    corrections: &Value,
    products: &[NetworkProduct],
    profiles: &output::Products,
    pump_cells: Option<&output::Products>,
) -> Result<()> {
    ensure!(
        !products.is_empty(),
        "no regenerated pipe networks to write"
    );
    let source = std::path::absolute(geometry)?;
    std::fs::create_dir(path)?;
    let mut networks = Vec::new();
    for (index, product) in products.iter().enumerate() {
        let datasets = write_products(path, &format!("pipe-{index}"), &product.datasets)?;
        networks
            .push(json!({"name": product.name, "extents": product.extents, "datasets": datasets}));
    }
    let mut manifest = json!({
        "geometry": source,
        "corrections": corrections,
        "networks": networks,
        "conduit_terrain_profiles": write_products(path, "profiles", profiles)?,
    });
    if let Some(pump_cells) = pump_cells {
        manifest["pump_cells"] = json!(write_products(path, "pump-cells", pump_cells)?);
    }
    std::fs::write(
        path.join("manifest.json"),
        serde_json::to_vec_pretty(&manifest)?,
    )?;
    Ok(())
}

fn write_products(path: &Path, prefix: &str, products: &output::Products) -> Result<Vec<Value>> {
    products
        .iter()
        .enumerate()
        .map(|(number, (name, dataset))| {
            let file = format!("{prefix}-{number}.bin");
            std::fs::write(path.join(&file), &dataset.bytes)?;
            Ok(json!({"name": name, "file": file, "dtype": dataset.dtype, "shape": dataset.shape}))
        })
        .collect()
}

pub struct PipeBundle {
    pub networks: Value,
    pub corrections: Vec<Value>,
    products: Vec<NetworkProduct>,
    profiles: output::Products,
    /// Rebuilt pump `Inlet Cells` and `Outlet Cells` (P1), carried as `pipes --out` does.
    pump_cells: Option<output::Products>,
}

impl PipeBundle {
    pub fn write(self, path: &Path, geometry: &Path) -> Result<()> {
        write_bundle(
            path,
            geometry,
            &json!(self.corrections),
            &self.products,
            &self.profiles,
            self.pump_cells.as_ref(),
        )
    }
}

/// Regenerate products from authored inputs. Empty and pinned networks keep their stored tables.
pub fn build_for_all(geom: &GeometryHdf, args: CorrectionArgs) -> Result<Option<PipeBundle>> {
    let Some(mut input) = Input::read(geom.file())? else {
        return Ok(None);
    };
    if input.pinned || input.links.is_empty() {
        return Ok(None);
    }
    let (_, terrain) = sample_terrain(geom, &mut input, None)?;
    let terrain = terrain.context("pipe write-back needs the geometry's registered terrain HDF")?;
    let (networks, corrections, products) = compute(geom, geom, &input, args)?;
    let profiles = output::terrain_profiles(&input, &terrain)?;
    let pump_cells = pumps::build(geom)?;
    Ok(Some(PipeBundle {
        networks,
        corrections,
        products,
        profiles,
        pump_cells,
    }))
}

/// Retain current or pinned products during a 2D write-back.
pub fn qualify_all(
    geom: &GeometryHdf,
    compare_requested: bool,
    writing: bool,
    args: CorrectionArgs,
) -> Result<(Value, Vec<Value>)> {
    let Some(mut input) = Input::read(geom.file())? else {
        return Ok((json!([]), Vec::new()));
    };
    if !writing {
        sample_terrain(geom, &mut input, None)?;
        return compare(geom, geom, &input, args);
    }
    ensure!(
        !(args.correct_conspan_height
            || args.correct_junction_invert
            || args.correct_link_drop
            || args.correct_culvert_volume
            || args.correct_node_terrain_mods),
        "use pipes --out to write corrected pipe products before creating the 2D bundle"
    );
    let mut networks = Vec::new();
    for name in &input.networks {
        if !input
            .links
            .iter()
            .any(|link| link.network.eq_ignore_ascii_case(name))
        {
            networks.push(json!({"network": name, "status": "empty"}));
            continue;
        }
        let path = format!("{NETWORKS}/{name}");
        let group = geom.file().group(&path).ok();
        let attrs = group
            .as_ref()
            .map(|group| group.attributes())
            .transpose()?
            .map(|attrs| decode_attributes(&attrs));
        let version = attrs
            .as_ref()
            .and_then(|attrs| attrs.get("Version"))
            .and_then(AttrValue::as_str);
        let exists = geom
            .file()
            .dataset(&format!("{path}/Face Property Table Info"))
            .is_ok();
        ensure!(
            exists && (input.pinned || version == Some("1.0.19")),
            "pipe network {name:?} needs preprocessing, use pipes --out and write_back.py to rebuild it"
        );
        networks.push(json!({"network": name, "status": if input.pinned { "retained_pinned" } else { "retained_current" }}));
    }
    if let Some(products) = pumps::build(geom)? {
        let parity = compare_pump_cells(geom, &products)?;
        ensure!(
            pumps::CELL_DATASETS
                .iter()
                .all(|&name| parity[name]["bitwise"] == true),
            "pump station cells need preprocessing, use pipes --out and write_back.py to rebuild them"
        );
    }
    if compare_requested && !input.pinned {
        sample_terrain(geom, &mut input, None)?;
        let (candidate, _) = compare(geom, geom, &input, args)?;
        if let Some(rows) = candidate.as_array() {
            for (row, comparison) in networks.iter_mut().zip(rows) {
                row["candidate_comparison"] = comparison.clone();
            }
        }
    }
    Ok((json!(networks), Vec::new()))
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use anyhow::Result;
    use ras_commander_fast_preprocess_hdf::GeometryHdf;

    use super::{CorrectionArgs, qualify_all};

    #[test]
    fn only_current_native_pipe_products_can_be_retained_for_writeback() -> Result<()> {
        let Some(root) = std::env::var_os("RAS_PREPROCESS_PIPE_FIXTURES") else {
            return Ok(());
        };
        let paths = PathBuf::from(root).join("davis");
        let native = GeometryHdf::open(paths.join("native.hdf"))?;
        let stale = GeometryHdf::open(paths.join("input.hdf"))?;
        let (report, corrections) = qualify_all(&native, false, true, CorrectionArgs::default())?;
        assert_eq!(report[0]["status"], "retained_current");
        assert!(corrections.is_empty());
        let error = qualify_all(&stale, false, true, CorrectionArgs::default()).unwrap_err();
        assert!(error.to_string().contains("needs preprocessing"));
        Ok(())
    }
}
