//! B1 round 5: which elevation gives the lid reference field A (207.08432 on
//! the Beaver downstream face) as z - A / T.
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{Friction, read_bridges};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    for (id, bridge) in read_bridges(&hdf, Friction::AverageConveyance)? {
        let Ok(bridge) = bridge else { continue };
        if !id.contains(&args[2]) {
            continue;
        }
        let mut e = bridge.energy_solver(false)?;
        println!(
            "{id}: lid_min {:?} chords {:?}",
            bridge.lid_min, bridge.chords
        );
        for face in [1usize, 2] {
            let bed = bridge.sections()[face].invert() + 0.01;
            for z in [
                bridge.lid_min[face - 1],
                bridge.chords[face - 1].0,
                bed + 0.01,
                bridge.chords[face - 1].0.next_down(),
            ] {
                let p = e.path_parts(face, z, 1.0)?;
                let (a, t) = e.exact_area_width(face, z);
                println!(
                    "  face {face} z {z}: table {} exact {}",
                    z - p[0] / p[1],
                    z - a / t
                );
            }
        }
    }
    Ok(())
}
