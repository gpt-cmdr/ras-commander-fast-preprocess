//! Probe: culvert group inverts, approach inverts and the native grid branch.
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{culvert::*, read_geometry};

fn main() -> anyhow::Result<()> {
    let path = std::env::args().nth(1).unwrap();
    let hdf = GeometryHdf::open(&path)?;
    let geometry = read_geometry(&hdf)?;
    for (name, culvert) in read_culverts_with(&hdf, &[], Some(&geometry))? {
        let Ok(c) = culvert else { continue };
        let inv = |id: &str| {
            geometry
                .sections
                .iter()
                .find(|s| s.id == id)
                .map(|s| s.invert())
        };
        let native = NativeFamily::read(&hdf, &name)?;
        let branch = replay_grid(&c.request, native.free_flow())
            .map(|g| g.branch)
            .unwrap_or("?");
        let groups: Vec<_> = c
            .groups
            .iter()
            .map(|g| (g.run.inlet_invert, g.run.outlet_invert))
            .collect();
        println!(
            "{name}: branch {branch} ff1 {:?} us {:?} ds {:?} groups {:?} road {:?}",
            native.free_flow()[0],
            inv(&c.upstream_section),
            inv(&c.downstream_section),
            groups,
            c.roadway_minimum
        );
    }
    Ok(())
}
