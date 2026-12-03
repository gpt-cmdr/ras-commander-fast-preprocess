//! Probe: one barrel solve at a discharge and tailwater stage (single group).
//! Usage: culvert_tw_one <geometry.hdf> <Q> <tailwater>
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
        .pop()
        .unwrap();
    let c = c?;
    let find = |id: &str| geometry.sections.iter().find(|s| s.id == id).unwrap();
    let ds = SectionHydraulics::new(find(&c.downstream_section))?;
    let (q, tw): (f32, f32) = (a[2].parse()?, a[3].parse()?);
    let boundary = downstream_boundary(&ds, q, Some(tw))?;
    let g = &c.groups[0];
    let qb = q / g.barrels as f32;
    let (head, steps) = trace_march(|| g.run.outlet_head(qb, boundary));
    let head = head?;
    println!("boundary {boundary:?}");
    println!(
        "outlet {} ({:08x}) inlet depth {} ({:08x}) state {:?} steps {}",
        head.energy,
        head.energy.to_bits(),
        head.depths[15],
        head.depths[15].to_bits(),
        head.state,
        steps.len()
    );
    let r = g.run.evaluate(qb, boundary, g.coefficients, None)?;
    println!("result {r:?}");
    Ok(())
}
