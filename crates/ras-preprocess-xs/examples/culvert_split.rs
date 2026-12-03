//! Probe: the initial group split at trial elevations.
//! Args: geometry HDF, run file, culvert index, total Q, elevations...
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{PowerBody, culvert::*, read_geometry, set_power_body};

fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let run = runfile::RunFile::read(std::path::Path::new(&a[2]))?;
    let index: usize = a[3].parse()?;
    let total: f32 = a[4].parse()?;
    let geometry = read_geometry(&hdf)?;
    let culverts = read_culverts_run(&hdf, &[], Some(&geometry), Ok(Some(&run)))?;
    let c = culverts[index]
        .1
        .as_ref()
        .map_err(|e| anyhow::anyhow!("{e:#}"))?;
    for z in &a[5..] {
        let z: f32 = z.parse()?;
        let s = initial_split(&c.groups, total, z, false);
        println!("z {z}: {s:?}");
    }
    Ok(())
}
