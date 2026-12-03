//! B1 probe: exact and table energies of one bridge section on a stage grid.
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
    let q: f32 = args[4].parse()?;
    let (lo, hi, n): (f32, f32, usize) = (args[5].parse()?, args[6].parse()?, args[7].parse()?);
    let mut e = bridge.energy_solver(false)?;
    for i in 0..=n {
        let z = lo + (hi - lo) * i as f32 / n as f32;
        use ras_commander_fast_preprocess_xs::bridge::{FORCED_ACTIVE, FORCED_RELEASED};
        println!(
            "{z} exact {} table {} active {} released {} face {:?}",
            e.exact_energy(section, z, q)?,
            e.path_energy(section, z, q)?,
            e.exact_energy_in_state(section, z, FORCED_ACTIVE, q)?,
            e.exact_energy_in_state(section, z, FORCED_RELEASED, q)?,
            e.face_energy(section, z, q)
        );
    }
    Ok(())
}
