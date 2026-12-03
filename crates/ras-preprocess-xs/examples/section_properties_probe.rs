//! B1 probe: table-path energy and velocity head of one bridge section at a
//! stage, for several discharges. Args: g.hdf, friction (1 to 4), section,
//! stage, flows...
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{Friction, read_bridges};

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let friction = match a[2].as_str() {
        "2" => Friction::AverageSlope,
        "3" => Friction::GeometricMean,
        "4" => Friction::HarmonicMean,
        _ => Friction::AverageConveyance,
    };
    let (_, bridge) = read_bridges(&hdf, friction)?
        .into_iter()
        .find(|(id, _)| id.contains("Kentwood"))
        .unwrap();
    let mut bridge = bridge?;
    bridge.set_friction(friction);
    let section: usize = a[3].parse()?;
    let z: f32 = a[4].parse()?;
    let mut e = bridge.energy_solver(false)?;
    for q in a[5..].iter().map(|v| v.parse::<f32>().unwrap()) {
        let eg = e.path_energy(section, z, q)?;
        let hv = e.path_velocity_head(section, z, q)?;
        let parts = e.path_parts(section, z, q)?;
        println!(
            "Q {q} ({:#x}): EG {eg} ({:#x}) hv {hv} ({:#x}) parts {parts:?}",
            q.to_bits(),
            eg.to_bits(),
            hv.to_bits()
        );
    }
    Ok(())
}
