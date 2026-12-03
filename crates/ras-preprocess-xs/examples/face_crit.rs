//! B1 probe: the native routine of one bridge section at given flows.
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{Friction, read_bridges};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let (_, bridge) = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id.contains(&args[2]))
        .unwrap();
    let bridge = bridge?;
    let section: usize = args[3].parse()?;
    let mut e = bridge.energy_solver(false)?;
    for q in args[4].split(',') {
        let q: f32 = q.parse()?;
        let c = e.critical(section, q);
        println!(
            "Q {q}: z_c {} E {} converged {}",
            c.stage, c.energy, c.converged
        );
    }
    Ok(())
}
