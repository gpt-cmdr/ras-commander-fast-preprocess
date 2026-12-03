use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
};
fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let idx: usize = a[2].parse()?;
    let geometry = read_geometry(&hdf)?;
    let (name, c) = read_culverts_with(&hdf, &[], Some(&geometry))?
        .into_iter()
        .nth(idx)
        .unwrap();
    let c = c?;
    println!(
        "{name}: road min {:?} corrections {:?}",
        c.roadway_minimum, c.corrections
    );
    for g in &c.groups {
        println!(
            "  {:?} rise {} barrels {} inverts {} {} L {} n {} ke {} slope {} coeff {:?} forced {:?} bottom {:?}",
            g.run.barrel,
            g.run.barrel.rise(),
            g.barrels,
            g.run.inlet_invert,
            g.run.outlet_invert,
            g.run.length,
            g.run.roughness,
            g.run.entrance_loss,
            g.run.slope(),
            g.coefficients,
            g.forced_control,
            g.run.bottom_roughness
        );
    }
    let find = |id: &str| geometry.sections.iter().find(|s| s.id == id).unwrap();
    let ds = SectionHydraulics::new(find(&c.downstream_section))?;
    for t in &a[3..] {
        let q: f32 = t.parse()?;
        let b = downstream_boundary(&ds, q, None)?;
        reset_group_state();
        let problem = GroupProblem {
            groups: &c.groups,
            flow: q,
            downstream_energy: b.energy,
            count_barrels: false,
        };
        let sol = solve_groups(&problem, |qs| {
            c.groups
                .iter()
                .zip(qs)
                .map(|(g, &q)| {
                    if q > 0.0 && q < 3e38 {
                        g.energy(q, b)
                    } else {
                        Ok(3.4e38)
                    }
                })
                .collect()
        })?;
        println!(
            "Q {q} Ed {} -> E {} alloc {:?} energies {:?}",
            b.energy, sol.energy, sol.discharge, sol.energies
        );
        for ev in &sol.evaluated {
            println!("    {:?}", ev);
        }
    }
    Ok(())
}
