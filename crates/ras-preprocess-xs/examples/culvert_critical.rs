//! Probe: the native routine at a culvert's downstream (or upstream) section for one
//! discharge. Set C1_DEBUG_SECTION to list every evaluation.
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
};

fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let run = runfile::RunFile::read(std::path::Path::new(&args[2]))?;
    let index: usize = args[3].parse()?;
    let flow: f32 = args[4].parse()?;
    let upstream = args.get(5).is_some_and(|s| s == "us");
    let geometry = read_geometry(&hdf)?;
    let culverts = read_culverts_run(&hdf, &[], Some(&geometry), Ok(Some(&run)))?;
    let (name, c) = &culverts[index];
    let c = c.as_ref().map_err(|e| anyhow::anyhow!("{e:#}"))?;
    let id = if upstream {
        &c.upstream_section
    } else {
        &c.downstream_section
    };
    let s = geometry.sections.iter().find(|s| &s.id == id).unwrap();
    let h = SectionHydraulics::new(s)?;
    let (z, e) = approach::critical_stage_energy(&h, flow, 0.01);
    println!(
        "{name} {id} q {flow}: stage {z} ({:08x}) energy {e} ({:08x})",
        z.to_bits(),
        e.to_bits()
    );
    Ok(())
}
