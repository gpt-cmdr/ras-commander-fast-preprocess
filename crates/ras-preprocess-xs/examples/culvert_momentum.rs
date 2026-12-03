//! Probe: barrel momentum M = q^2/(gA) + moment for one culvert group.
//! Args: geometry HDF, run file, culvert index, group, per-barrel q, depths...
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{PowerBody, culvert::*, read_geometry, set_power_body};

fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let run = runfile::RunFile::read(std::path::Path::new(&a[2]))?;
    let index: usize = a[3].parse()?;
    let geometry = read_geometry(&hdf)?;
    let culverts = read_culverts_run(&hdf, &[], Some(&geometry), Ok(Some(&run)))?;
    let (name, c) = &culverts[index];
    let c = c.as_ref().map_err(|e| anyhow::anyhow!("{e:#}"))?;
    for (k, g) in c.groups.iter().enumerate() {
        println!(
            "{name} group {k}: barrels {} {:?} rise {} span {} z_in {} z_out {} L {}",
            g.barrels,
            g.run.barrel.shape(),
            g.run.barrel.rise(),
            g.run.barrel.span(),
            g.run.inlet_invert,
            g.run.outlet_invert,
            g.run.length
        );
    }
    if a.len() > 6 {
        let gi: usize = a[4].parse()?;
        let q: f32 = a[5].parse()?;
        let b = &c.groups[gi].run.barrel;
        for d in &a[6..] {
            let d: f32 = d.parse()?;
            let m = b.momentum(d, q);
            println!(
                "M({d} [{:08x}]) = {m} ({:08x}) area {}",
                d.to_bits(),
                m.to_bits(),
                b.at(d).area
            );
        }
    }
    Ok(())
}
