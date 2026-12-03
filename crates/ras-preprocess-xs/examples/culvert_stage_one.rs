//! Probe: one energy -> stage step with a given last critical depth, printing
//! the parabolic evaluations and band trials.
//! Usage: culvert_stage_one <geometry.hdf> <name-substring> <E> <Q> [last_depth]
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
};

fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let geometry = read_geometry(&hdf)?;
    let (_, c) = read_culverts_with(&hdf, &[], Some(&geometry))?
        .into_iter()
        .find(|(n, _)| n.contains(&a[2]))
        .expect("culvert");
    let c = c?;
    let find = |id: &str| geometry.sections.iter().find(|s| s.id == id).unwrap();
    let us = SectionHydraulics::new(find(&c.upstream_section))?;
    let (e, q): (f32, f32) = (a[3].parse()?, a[4].parse()?);
    if let Some(d) = a.get(5) {
        approach::set_last_depth(d.parse()?);
    }
    let ds = SectionHydraulics::new(find(&c.downstream_section))?;
    let dap = approach::Approach::new(&ds);
    println!(
        "ds parabolic critical {:?} section critical {:?}",
        dap.critical(q, false),
        ds.critical(q, 0.01)
    );
    println!(
        "us parabolic critical {:?} section critical {:?}",
        approach::Approach::new(&us).critical(q, false),
        us.critical(q, 0.01)
    );
    if let Some(d) = a.get(5) {
        approach::set_last_depth(d.parse()?);
    }
    println!("boundary {:?}", downstream_boundary(&ds, q, None)?);
    let ap = approach::Approach::new(&us);
    println!("crests {:?}", ap.crests());
    let mut trace = approach::Trace::default();
    let s = ap.stage(e, q, Some(&mut trace))?;
    for (k, p) in trace.parabolic.iter().enumerate() {
        println!("parabolic {k}:");
        for z in p {
            println!(
                "  {z} ({:08x}) E {}",
                z.to_bits(),
                ap.energy(*z, approach::Mode::Natural, q)
            );
        }
    }
    for b in &trace.bands {
        println!("band {:?}", b);
    }
    println!(
        "stage {s} ({:08x}) last depth {}",
        s.to_bits(),
        approach::last_depth()
    );
    Ok(())
}
