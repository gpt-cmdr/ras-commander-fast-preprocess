//! Compare regenerated pipe mesh products with an independent native HDF.
use std::path::PathBuf;

use anyhow::{Context, Result};
use ras_commander_fast_preprocess_hdf::reader::GeometryHdf;
use ras_commander_fast_preprocess_pipes::{
    input::Input,
    mesh::{Hydraulics, Mesh},
    output, surface, tables,
};

fn main() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let input = PathBuf::from(args.next().context("give an input geometry HDF")?);
    let oracle = PathBuf::from(args.next().context("give a native geometry HDF")?);
    let directory = args.next().map(PathBuf::from);
    let native = GeometryHdf::open(oracle)?;
    let geometry = GeometryHdf::open(input)?;
    let pipe = Input::read(geometry.file())?.context("no authored pipes")?;
    let mapping = surface::locate(&geometry, &pipe)?;
    let on_surface = mapping.iter().map(Option::is_some).collect::<Vec<_>>();
    let hydraulic = Hydraulics::new(&pipe, &on_surface);
    let gravity = if geometry.root_attributes()?.is_us_customary() == Some(false) {
        9.80665
    } else {
        32.174
    };
    let mut report = serde_json::Map::new();
    for network in &pipe.networks {
        let mesh = Mesh::build(&pipe, network, &hydraulic)?;
        let tables = tables::build(
            &pipe,
            &mesh,
            &hydraulic,
            gravity,
            tables::Corrections::default(),
        )?;
        let products = output::pack(&mesh, &tables, &mapping)?;
        report.insert(
            network.clone(),
            output::compare(native.file(), network, &products)?,
        );
        if let Some(path) = &directory {
            let dir = path.join(network);
            std::fs::create_dir_all(&dir)?;
            let mut manifest = serde_json::Map::new();
            for (name, product) in products {
                std::fs::write(dir.join(format!("{name}.bin")), &product.bytes)?;
                manifest.insert(
                    name.to_owned(),
                    serde_json::json!({"shape": product.shape, "dtype": product.dtype}),
                );
            }
            std::fs::write(
                dir.join("manifest.json"),
                serde_json::to_vec_pretty(&manifest)?,
            )?;
        }
    }
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}
