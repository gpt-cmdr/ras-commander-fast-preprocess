//! Probe: one single-group barrel solve with the post-choice check traced.
//! Usage: culvert_check_one <geometry.hdf> <Qc total> <ds energy> <ds stage> [forced: inlet|outlet]
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
};

fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let geometry = read_geometry(&hdf)?;
    let name = std::env::var("C1_NAME").unwrap_or_default();
    let (_, c) = read_culverts_with(&hdf, &[], Some(&geometry))?
        .into_iter()
        .rev()
        .find(|(n, _)| n.contains(&name))
        .unwrap();
    let c = c?;
    let find = |id: &str| geometry.sections.iter().find(|s| s.id == id).unwrap();
    let ds = SectionHydraulics::new(find(&c.downstream_section))?;
    let q: f32 = a[2].parse()?;
    let (de, dw): (f32, f32) = (a[3].parse()?, a[4].parse()?);
    let boundary = Boundary::from_section(&ds, dw, de, q)?;
    let forced = match a.get(5).map(String::as_str) {
        Some("inlet") => Some(Control::Inlet),
        Some("outlet") => Some(Control::Outlet),
        _ => None,
    };
    let g = &c.groups[0];
    let qb = q / g.barrels as f32;
    let head = g.run.outlet_head(qb, boundary)?;
    println!("outlet head {head:?}");
    let r = g.run.evaluate(qb, boundary, g.coefficients, forced)?;
    println!(
        "result {r:?} yc {} yn {}",
        g.run.barrel.critical_depth(qb)?,
        g.run.normal_depth(qb)
    );
    Ok(())
}
