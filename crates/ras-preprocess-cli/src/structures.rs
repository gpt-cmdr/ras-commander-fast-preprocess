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
use ras_commander_fast_preprocess_structures::{QUALIFIED_BRIDGE_TABLES, output};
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
}

pub fn run(args: &Args, common: &crate::Common) -> Result<()> {
    let geom = GeometryHdf::open(&args.geometry)?;
    let version = crate::version::check(&geom, common.require_supported_version)?;
    let scope = crate::scope::Scope::of(&geom, &common.allow_unqualified)?;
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
    std::fs::create_dir(dir)?;
    let mut datasets = Vec::new();
    let mut skipped = Vec::new();
    let mut emit = |name: &str, product: &output::Dataset, qualified: bool| -> Result<()> {
        let file = format!("dataset-{}.bin", datasets.len());
        std::fs::write(dir.join(&file), &product.bytes)?;
        datasets.push(json!({
            "name": name,
            "file": file,
            "dtype": product.dtype,
            "shape": product.shape,
            "qualified": qualified,
        }));
        Ok(())
    };
    if let Some(products) = bridges {
        for (&name, product) in products {
            let qualified = QUALIFIED_BRIDGE_TABLES.contains(&name);
            if qualified || include_unqualified {
                emit(name, product, qualified)?;
            } else {
                skipped
                    .push(json!({"name": name, "reason": "not bitwise on every native fixture"}));
            }
        }
    }
    if let Some(product) = weir {
        emit(output::WEIR_CONNECTIVITY, product, true)?;
    }
    let manifest = json!({
        "geometry": std::path::absolute(geometry)?,
        "group": ras_commander_fast_preprocess_structures::input::STRUCTURES,
        "file_version": "HEC-RAS 7.0.2 October 2026",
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
