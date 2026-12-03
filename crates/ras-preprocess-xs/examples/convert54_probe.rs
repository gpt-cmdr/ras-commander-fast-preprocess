//! B1 round 6, Q3: the failed interval-1 the native routine of the call-54 conversion.
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{Friction, read_bridges};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let q: f32 = args[3].parse()?;
    let b: f32 = args[4].parse()?;
    for (id, bridge) in read_bridges(&hdf, Friction::AverageConveyance)? {
        let Ok(bridge) = bridge else { continue };
        if !id.contains(&args[2]) {
            continue;
        }
        let mut e = bridge.energy_solver(false)?;
        println!("copy {:?}", e.critical(3, q));
        for state in [b, b.next_down(), b.next_up(), b + 0.01] {
            for br in [true, false] {
                println!(
                    "state {state} breaks {br}: {:?}",
                    e.critical_in_state(3, q, state, br)
                );
            }
        }
        for state in [b, b.next_up()] {
            println!(
                "E({b}) state {state}: {}",
                e.exact_energy_in_state(3, b, state, q)?
            );
        }
    }
    Ok(())
}
