//! Probe: the downstream specific force M_d
//! at the free-flow downstream boundary of a point.
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
};

fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let geometry = read_geometry(&hdf)?;
    let name = std::env::var("C1_NAME").unwrap_or_default();
    let run = std::env::var("C1_RUN")
        .ok()
        .map(|p| runfile::RunFile::read(std::path::Path::new(&p)))
        .transpose()?;
    let all = match &run {
        Some(run) => read_culverts_run(&hdf, &[], Some(&geometry), Ok(Some(run)))?,
        None => read_culverts_with(&hdf, &[], Some(&geometry))?,
    };
    let (_, c) = all
        .into_iter()
        .rev()
        .find(|(n, _)| n.contains(&name))
        .unwrap();
    let c = c?;
    let ds = geometry
        .sections
        .iter()
        .find(|s| s.id == c.downstream_section)
        .unwrap();
    let ds = SectionHydraulics::new(ds)?;
    for q in args[2..].iter().map(|q| q.parse::<f32>().unwrap()) {
        let b = downstream_boundary(&ds, q, None)?;
        let stage = std::env::var("C1_STAGE")
            .ok()
            .map(|s| s.parse::<f32>().unwrap())
            .unwrap_or(b.stage);
        let (m, exact) = ds.specific_force(stage, q);
        println!(
            "Q {q} stage {} energy {} hv {} M_d {m} ({:#x}) exact {exact}",
            b.stage,
            b.energy,
            b.velocity_head,
            m.to_bits()
        );
    }
    Ok(())
}
