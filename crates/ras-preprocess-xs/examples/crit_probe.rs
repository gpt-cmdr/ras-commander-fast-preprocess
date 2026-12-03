//! B1 round 5: start-of-call the native routine on the four real records of a bridge.
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{Friction, read_bridges};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let q: f32 = args[3].parse()?;
    for (id, bridge) in read_bridges(&hdf, Friction::AverageConveyance)? {
        let Ok(bridge) = bridge else { continue };
        if !id.contains(&args[2]) {
            continue;
        }
        let mut e = bridge.energy_solver(false)?;
        for s in [0usize, 3, 2, 1] {
            eprintln!("section {s}: inputs {:?}", e.critical_real[s]);
            println!(
                "section {s}: real {:?} copy {:?}",
                e.real_critical(s, q),
                e.critical(s, q)
            );
        }
    }
    Ok(())
}
