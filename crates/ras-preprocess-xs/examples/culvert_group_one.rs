//! Probe: one group's barrel solve at a group discharge against the
//! free-flow downstream boundary of a total discharge.
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
};

fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let gi: usize = a[2].parse()?;
    let total: f32 = a[3].parse()?;
    let geometry = read_geometry(&hdf)?;
    // C1_NAME selects a structure by name substring (default: the last).
    let name = std::env::var("C1_NAME").unwrap_or_default();
    let (_, c) = read_culverts_with(&hdf, &[], Some(&geometry))?
        .into_iter()
        .rev()
        .find(|(n, _)| n.contains(&name))
        .unwrap();
    let c = c?;
    let find = |id: &str| geometry.sections.iter().find(|s| s.id == id).unwrap();
    let ds = SectionHydraulics::new(find(&c.downstream_section))?;
    // C1_DS="stage,energy" sets the downstream state (default: free flow).
    let b = match std::env::var("C1_DS").ok() {
        Some(v) => {
            let f: Vec<f32> = v.split(',').map(|x| x.parse().unwrap()).collect();
            Boundary::from_section(&ds, f[0], f[1], total)?
        }
        None => downstream_boundary(&ds, total, None)?,
    };
    let g = &c.groups[gi];
    println!("boundary {b:?}");
    for t in &a[4..] {
        let q: f32 = t.parse()?;
        let qb = q / g.barrels as f32;
        let r = g.run.evaluate(qb, b, g.coefficients, None)?;
        let o = g.run.outlet_head(qb, b)?;
        println!(
            "q {q} per barrel {qb}: energy {} ({:#x}) {:?} inlet {} ({:#x}) outlet {} ({:#x}) state {:?} depths {} .. {} ({:#x} .. {:#x}) exit {} friction {} entrance {}",
            r.energy,
            r.energy.to_bits(),
            r.control,
            r.inlet,
            r.inlet.to_bits(),
            r.outlet,
            r.outlet.to_bits(),
            o.state,
            o.depths[0],
            o.depths[15],
            o.depths[0].to_bits(),
            o.depths[15].to_bits(),
            o.exit_loss,
            o.friction_loss,
            o.entrance_loss
        );
    }
    Ok(())
}
