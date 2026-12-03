//! B1 round 5: the energy-to-stage conversion on the upstream
//! section, exact versus table-path energies.
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{
    Friction, pressure::stage_from_energy, read_bridges,
};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let q: f32 = args[3].parse()?;
    let target: f32 = args[4].parse()?;
    for (id, bridge) in read_bridges(&hdf, Friction::AverageConveyance)? {
        let Ok(bridge) = bridge else { continue };
        if !id.contains(&args[2]) {
            continue;
        }
        let mut e = bridge.energy_solver(false)?;
        let c = e.critical(3, q);
        let real = e.real_critical(3, q);
        println!("critical copy {c:?} real {real:?}");
        let hv_t = e.path_velocity_head(3, target, q)?;
        let hv_x = e.exact_energy(3, target, q)? - target;
        for (hl, hv) in [("hvT", hv_t), ("hvX", hv_x)] {
            for (label, table) in [("exact", false), ("table", true)] {
                let r = stage_from_energy(target, hv, (c.stage, c.energy), |z| {
                    if table {
                        e.path_energy(3, z, q).unwrap()
                    } else {
                        e.exact_energy(3, z, q).unwrap()
                    }
                });
                println!("{hl} {label}: {:?}", r.map(|r| (r.0, r.1, r.2)));
            }
        }
    }
    Ok(())
}
