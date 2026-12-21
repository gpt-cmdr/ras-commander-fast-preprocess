use std::path::PathBuf;

use anyhow::{Result, ensure};
use clap::Parser;
use ras_commander_fast_preprocess_hdf::{Component, GeometryHdf, one_d_writeback as writer};
use ras_commander_fast_preprocess_xs as xs;

#[derive(Parser)]
pub struct Args {
    /// Completed 7.0.2 geometry HDF in a disposable project copy.
    pub geometry: PathBuf,
    /// Absolute path to a trusted HDF5 shared library for this platform.
    #[arg(long)]
    pub hdf5_library: PathBuf,
    /// Leave the new HDF modification time. By default restore the previous time.
    #[arg(long)]
    pub new_mtime: bool,
    /// Authored .p## unsteady plan for 1D plan-dependent geometry and culvert preprocessing.
    /// Defaults to sibling plan discovery.
    #[arg(long)]
    pub plan: Option<PathBuf>,
}

pub fn run(args: &Args) -> Result<()> {
    let target = &args.geometry;
    let name = target
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or_default();
    ensure!(
        name.strip_suffix(".hdf")
            .and_then(|s| s.rsplit_once('.'))
            .is_some_and(|(_, ext)| ext.len() == 3
                && ext.starts_with('g')
                && ext[1..].bytes().all(|b| b.is_ascii_digit())),
        "1D write-back requires a staged .g##.hdf geometry"
    );
    let source_sha256 = writer::file_sha256(target)?;
    let hdf = GeometryHdf::open(target)?;
    let ungaged_gages =
        crate::scope::enforce_1d_plan_geometry(&hdf, args.plan.as_deref(), "write-back-1d")?;
    let culvert =
        crate::qualified_culverts::qualify(&hdf, args.plan.as_deref(), "write-back-1d", None)?;
    let bridges = crate::qualified_bridges::qualify_all(
        &hdf,
        args.plan.as_deref(),
        xs::PowerBody::host(),
        None,
    )?;
    let scope = crate::scope::enforce_with_structures(
        &hdf,
        target,
        "write-back-1d",
        &crate::Common {
            storage_association_replay: false,
            require_supported_version: true,
            allow_unqualified: Vec::new(),
            allow_unqualified_from_env: false,
        },
        &crate::version::check(&hdf, true)?,
        None,
        crate::scope::QualifiedStructures {
            culverts: culvert.is_some(),
            bridge: !bridges.is_empty(),
        },
    )?;
    writer::check_geometry(&hdf)?;
    let active = || scope.features.features.iter().filter(|f| f.count > 0);
    ensure!(
        scope.one_d_qualified()
            && active().any(|f| f.component == Component::CrossSections)
            && active().all(|f| {
                crate::scope::XS_COMPONENTS.contains(&f.component)
                    || f.component == Component::PumpStations
                    || (f.component == Component::Culverts && culvert.is_some())
                    || (f.component == Component::Bridges && !bridges.is_empty())
            }),
        "write-back requires qualified 1D-only geometry"
    );
    let text = crate::xs_htab::sibling_text_geometry(target).expect("validated geometry extension");
    let text_sha256 = writer::file_sha256(&text)?;
    let one_d = crate::xs_htab::compute(
        &hdf,
        target,
        Some(text.clone()),
        xs::PowerBody::host(),
        &ungaged_gages,
        false,
    )?;
    ensure!(
        writer::file_sha256(&text)? == text_sha256,
        "authored text geometry changed during computation"
    );

    // These objects include attributes and non-numeric datasets. The guarded
    // writer keeps the native topology only when it matches the compiled one.
    let topology = xs::compare_topology(&hdf, &one_d.topology)?;
    if let Some((path, status)) = topology.iter().find(|(_, status)| status != "bitwise") {
        anyhow::bail!("native 1D connectivity must match generated topology: {path}: {status}");
    }

    let mut tables: Vec<_> = one_d
        .tables
        .datasets
        .into_iter()
        .map(|table| writer::Table {
            path: table.path,
            dtype: table.values.dtype(),
            shape: table.shape.into_iter().map(|n| n as u64).collect(),
            bytes: table.values.le_bytes(),
        })
        .collect();
    if let Some(polygon) = one_d.polygon_area {
        tables.push(writer::Table {
            path: polygon.path,
            dtype: "<f8",
            shape: polygon.shape.into_iter().map(|n| n as u64).collect(),
            bytes: polygon.bytes,
        });
    }
    if let Some(culvert) = &culvert {
        tables.extend(culvert.tables());
    }
    for bridge in &bridges {
        tables.extend(bridge.tables());
    }
    for bridge in &bridges {
        bridge.check_inputs(&hdf)?;
    }
    drop(hdf);
    if let Some(culvert) = &culvert {
        culvert.verify_inputs().map_err(|error| {
            crate::qualified_culverts::refused(target, "write-back-1d", None, &error)
        })?;
    }
    // SAFETY: --hdf5-library is explicitly a caller-trusted native HDF5 runtime.
    let receipt = unsafe {
        writer::write_back(
            target,
            &source_sha256,
            &tables,
            &args.hdf5_library,
            !args.new_mtime,
        )?
    };
    println!(
        "{}",
        serde_json::to_string_pretty(&serde_json::json!({
            "writeback": receipt, "text_geometry_sha256": text_sha256,
            "native_connectivity_verified": topology.len(),
        }))?
    );
    Ok(())
}
