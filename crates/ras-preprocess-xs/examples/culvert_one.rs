//! Probe one point solve: fixture, Q, TW (or "free").
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
};
fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let idx: usize = a[2].parse()?;
    let q: f32 = a[3].parse()?;
    let tw: Option<f32> = a[4].parse().ok();
    let geometry = read_geometry(&hdf)?;
    let (_, c) = read_culverts_with(&hdf, &[], Some(&geometry))?
        .into_iter()
        .nth(idx)
        .unwrap();
    let c = c?;
    let find = |id: &str| geometry.sections.iter().find(|s| s.id == id).unwrap();
    let ds = SectionHydraulics::new(find(&c.downstream_section))?;
    let us = SectionHydraulics::new(find(&c.upstream_section))?;
    // SAFETY: single-threaded diagnostic example; no concurrent environment readers.
    unsafe { std::env::set_var("C1_DEBUG_LF", "1") };
    let p = solve_crossing(&c, &ds, &us, q, tw)?;
    println!("{:?}", p);
    for g in &c.groups {
        let qb = q / g.barrels as f32;
        let r = g.run.evaluate(qb, p.boundary, g.coefficients, None)?;
        let (o, steps) = trace_march(|| g.run.outlet_head(qb, p.boundary));
        let o = o?;
        println!(
            "  result {:?}\n  outlet {:?}\n  yc {} yn {} slope {} rise {}",
            r,
            o,
            g.run.barrel.critical_depth(qb)?,
            g.run.normal_depth(qb),
            g.run.slope(),
            g.run.barrel.rise()
        );
        for s in steps.iter().take(4).chain(steps.iter().rev().take(4)) {
            println!("    {:?}", s);
        }
    }
    Ok(())
}
