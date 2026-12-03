//! Probe: find, in a whole family, the outlet marches that start at a given
//! depth (bits) and print their steps.
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
};

fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let start = u32::from_str_radix(args[2].trim_start_matches("0x"), 16)?;
    let geometry = read_geometry(&hdf)?;
    let (_, c) = read_culverts_with(&hdf, &[], Some(&geometry))?
        .pop()
        .unwrap();
    let c = c?;
    let find = |id: &str| geometry.sections.iter().find(|s| s.id == id).unwrap();
    let ds = SectionHydraulics::new(find(&c.downstream_section))?;
    let us = SectionHydraulics::new(find(&c.upstream_section))?;
    let steps = if let Some(q) = args.get(3).map(|q| q.parse::<f32>().unwrap()) {
        // Drive one outlet march at q from the outlet depth with these bits.
        let g = &c.groups[0];
        let y = f32::from_bits(start);
        let stage = g.run.outlet_invert + y;
        let b = Boundary {
            stage,
            energy: stage + 1.0e-3,
            velocity_head: 0.0,
            force: DownstreamForce::UNKNOWN,
        };
        let (r, steps) = trace_march(|| g.run.outlet_head(q / g.barrels as f32, b));
        let r = r?;
        println!(
            "outlet depth {} ({:#x}) energy {}",
            r.depths[0],
            r.depths[0].to_bits(),
            r.energy
        );
        steps
    } else {
        let _ = &us;
        trace_march(|| generate_family(&c, &ds, &us)).1
    };
    let mut k = 0;
    while k < steps.len() {
        let s = steps[k];
        if s[3].is_nan() && s[0].to_bits() == start && !s[0].is_nan() {
            println!("march at record {k}:");
            let mut j = k;
            while j < steps.len() {
                let t = steps[j];
                println!(
                    "  {:4} depth {} ({:#x}) E {} Sf {:e} step {} acc {} ({:#x}) inlet {}",
                    j - k,
                    t[0],
                    t[0].to_bits(),
                    t[1],
                    t[2],
                    t[3],
                    t[4],
                    t[4].to_bits(),
                    t[5]
                );
                if t[0].is_nan() {
                    break;
                }
                j += 1;
            }
            k = j;
        }
        k += 1;
    }
    Ok(())
}
