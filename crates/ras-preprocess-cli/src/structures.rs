//! `structures`: regenerate HEC-RAS 7.0.2 2D-structure connectivity tables and compare them.
//!
//! Regenerates the six `2DBR *` tables of 2D bridges and `Default Weir Connectivity` (face
//! points and stations), compares each with a completed native geometry, and checks the
//! RasGeomPreprocess inventory rules (IBC nodes, node rows, structure `Property Tables`, the
//! placeholder 1D network). `--out` writes a bundle for `scripts/structures_2d/write_back.py`.
//!
//! River-side lateral stationing is included when the generated connectivity matches the
//! native table. The 2D-bridge family of curves needs native preprocessing.

use std::path::{Path, PathBuf};

use anyhow::{Result, ensure};
use clap::Parser;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_structures::{QUALIFIED_BRIDGE_TABLES, culvert, output};
use serde_json::{Value, json};

#[derive(Debug, Parser)]
pub struct Args {
    /// Geometry HDF with structure attributes and a 2D mesh (opened read-only).
    geometry: PathBuf,
    /// Completed native geometry to compare. Defaults to the input file.
    #[arg(long, value_name = "G.HDF")]
    compare_to: Option<PathBuf>,
    /// Write the regenerated tables to a new bundle directory.
    #[arg(long, value_name = "DIR")]
    out: Option<PathBuf>,
    /// Report the clipped bridge-face profiles used as rating-curve inputs.
    #[arg(long)]
    bridge_profiles: bool,
    /// Also write the 2DBR tables that are not bitwise on every native fixture (validation only).
    #[arg(long)]
    include_unqualified: bool,
    /// Regenerate only the barrel-cell tables for qualified 7.0.2 2D-to-2D culverts.
    #[arg(long, conflicts_with = "include_unqualified")]
    culvert_cells: bool,
}

pub fn run(args: &Args, common: &crate::Common) -> Result<()> {
    let geom = GeometryHdf::open(&args.geometry)?;
    let version = crate::version::check(
        &geom,
        common.require_supported_version && !args.culvert_cells,
    )?;
    let oracle = args
        .compare_to
        .as_ref()
        .map(GeometryHdf::open)
        .transpose()?;
    let native = oracle.as_ref().unwrap_or(&geom);
    let mut report = json!({
        "command": "structures",
        "geometry": args.geometry,
        "compare_to": args.compare_to,
    });
    version.record(&mut report);
    if args.culvert_cells {
        return run_culvert_cells(args, &geom, native, version.file_version.as_deref(), report);
    }
    if version.legacy_2d() {
        let message = "HEC-RAS 6.6 retains connection products. Structure regeneration requires native preprocessing.";
        report["status"] = json!("refused");
        report["wrote"] = json!(false);
        report["refused"] = json!({"reason": "structure-file-version", "message": message});
        return Err(crate::scope::Refused {
            report,
            message: message.into(),
        }
        .into());
    }
    let scope = crate::scope::Scope::of(&geom, &common.allow_unqualified)?;
    scope.record(&args.geometry, &mut report);
    let Some(outcome) = ras_commander_fast_preprocess_structures::run(geom.file(), native.file())?
    else {
        ensure!(
            args.out.is_none(),
            "the geometry has no structures to write"
        );
        report["structures"] = Value::Null;
        println!("{}", serde_json::to_string_pretty(&report)?);
        return Ok(());
    };
    report["structures"] = outcome.report;
    if args.bridge_profiles {
        report["structures"]["bridge_rating_profiles"] =
            ras_commander_fast_preprocess_structures::rating_geometry::report(geom.file())?;
    }
    if let Some(dir) = &args.out {
        let written = write_bundle(
            dir,
            &args.geometry,
            outcome.bridge_products.as_ref(),
            outcome.weir_product.as_ref(),
            args.include_unqualified,
        )?;
        report["bundle"] = written;
    }
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn run_culvert_cells(
    args: &Args,
    geom: &GeometryHdf,
    native: &GeometryHdf,
    version: Option<&str>,
    mut report: Value,
) -> Result<()> {
    let products = (|| {
        ensure!(
            version == Some(crate::version::V702),
            "culvert cells require HEC-RAS 7.0.2"
        );
        culvert::explicit_barrel_cells(geom.file())
    })()
    .map_err(|error| culvert_refusal(report.clone(), format!("{error:#}")))?;
    let comparison = culvert::compare_explicit_barrel_cells(native.file(), &products)?;
    let bitwise = ["upstream", "downstream"]
        .iter()
        .all(|side| comparison[side]["bitwise"] == true);
    report["structures"]["culvert_barrel_cells"] = comparison;
    if args.out.is_some() && args.compare_to.is_some() && !bitwise {
        return Err(culvert_refusal(
            report,
            "barrel-cell tables differ from the comparison geometry".into(),
        )
        .into());
    }
    report["wrote"] = json!(false);
    if let Some(dir) = &args.out {
        let entries = products
            .iter()
            .map(|(&name, product)| (name, product, true));
        report["bundle"] = emit_bundle(dir, &args.geometry, culvert::BARREL_GROUP, entries, &[])?;
        report["wrote"] = json!(true);
    }
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn culvert_refusal(mut report: Value, reason: String) -> crate::scope::Refused {
    report["status"] = json!("refused");
    report["wrote"] = json!(false);
    report["structures"]["culvert_barrel_cells"]["status"] = json!("refused");
    report["structures"]["culvert_barrel_cells"]["reason"] = json!(reason);
    crate::scope::Refused {
        report,
        message: format!("refused: {reason}"),
    }
}

pub(crate) fn write_bundle(
    dir: &Path,
    geometry: &Path,
    bridges: Option<&output::Products>,
    weir: Option<&output::Dataset>,
    include_unqualified: bool,
) -> Result<Value> {
    ensure!(
        bridges.is_some() || weir.is_some(),
        "nothing to write: no unrefused 2D bridge and no complete weir map (see the report)"
    );
    let mut entries = Vec::new();
    let mut skipped = Vec::new();
    if let Some(products) = bridges {
        for (&name, product) in products {
            let qualified = QUALIFIED_BRIDGE_TABLES.contains(&name);
            if qualified || include_unqualified {
                entries.push((name, product, qualified));
            } else {
                skipped
                    .push(json!({"name": name, "reason": "not bitwise on every native fixture"}));
            }
        }
    }
    if let Some(product) = weir {
        entries.push((output::WEIR_CONNECTIVITY, product, true));
    }
    emit_bundle(
        dir,
        geometry,
        ras_commander_fast_preprocess_structures::input::STRUCTURES,
        entries,
        &skipped,
    )
}

fn emit_bundle<'a>(
    dir: &Path,
    geometry: &Path,
    group: &str,
    entries: impl IntoIterator<Item = (&'a str, &'a output::Dataset, bool)>,
    skipped: &[Value],
) -> Result<Value> {
    let geometry = std::path::absolute(geometry)?;
    std::fs::create_dir(dir)?;
    let mut datasets = Vec::new();
    for (name, product, qualified) in entries {
        let file = format!("dataset-{}.bin", datasets.len());
        std::fs::write(dir.join(&file), &product.bytes)?;
        datasets.push(json!({
            "name": name,
            "file": file,
            "dtype": product.dtype,
            "shape": product.shape,
            "qualified": qualified,
        }));
    }
    let manifest = json!({
        "geometry": geometry,
        "group": group,
        "file_version": crate::version::V702,
        "datasets": datasets,
        "skipped": skipped,
        "family_of_curves": {"status": "refused", "reason": ras_commander_fast_preprocess_structures::HTAB_REFUSAL},
    });
    std::fs::write(
        dir.join("manifest.json"),
        serde_json::to_vec_pretty(&manifest)?,
    )?;
    Ok(json!({"path": dir, "datasets": manifest["datasets"], "skipped": skipped}))
}
