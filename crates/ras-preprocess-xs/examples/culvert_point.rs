//! Probe: one culvert point solve with its inlet and outlet details.
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
};

fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let q: f32 = args[2].parse()?;
    let tw: Option<f32> = args
        .get(3)
        .filter(|s| *s != "-")
        .map(|s| s.parse())
        .transpose()?;
    let geometry = read_geometry(&hdf)?;
    let (_, c) = read_culverts_with(&hdf, &[], Some(&geometry))?
        .pop()
        .unwrap();
    let c = c?;
    let find = |id: &str| geometry.sections.iter().find(|s| s.id == id).unwrap();
    let ds = SectionHydraulics::new(find(&c.downstream_section))?;
    let us = SectionHydraulics::new(find(&c.upstream_section))?;
    let p = solve_point(&c.groups, &ds, &us, q, tw)?;
    let g = &c.groups[0];
    let qb = q / g.barrels as f32;
    let o = g.run.outlet_head(qb, p.boundary)?;
    let i = inlet_head(
        &g.run.barrel,
        qb,
        g.run.inlet_slope(),
        g.run.entrance_loss,
        g.coefficients,
    )?;
    println!("point {p:?}");
    println!("inlet {i:?} energy {}", i.head + g.run.inlet_invert);
    println!(
        "critical {:?} normal {}",
        g.run.barrel.critical_depth(qb),
        g.run.normal_depth(qb)
    );
    println!("outlet {o:?}");
    if let Ok(z) = std::env::var("C1_STAGES") {
        for z in z.split(',') {
            let z: f32 = z.parse()?;
            println!("us stage {z} energy {:?}", us.energy(z, q));
        }
        let (stage, trials) = upstream_stage(&us, p.energy, q)?;
        println!("stage {stage} trials {trials:?}");
    }
    Ok(())
}
