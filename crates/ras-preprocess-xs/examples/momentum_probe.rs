//! B1 probe: the momentum stages of one `beaver-momentum` submerged call
//! (curve, Q near a value), with the energy method's stages beside them.
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{Friction, momentum_profile, read_bridges};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let q_near: f32 = args[2].parse()?;
    let tw: f32 = args[3].parse()?;
    let (_, bridge) = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id.contains("Kentwood") || id.contains("5.4"))
        .unwrap();
    let bridge = bridge?;
    let mut solver = ras_commander_fast_preprocess_xs::bridge::BridgeSolver::new(&bridge, false)?;
    let free = solver.free_flow(50)?;
    let curves = solver.submerged(&free, 50, 20, 220.0)?;
    let mut n = free.range.calls.len() + free.calls.len();
    for c in &curves {
        for call in &c.calls {
            n += 1;
            if call.low.tailwater.to_bits() == tw.to_bits() && (call.flow - q_near).abs() < 0.01 {
                println!(
                    "call {n} Q {} tw {} hw {} m {:?} energy stages {:?} momentum {:?} valid {} err {:?}",
                    call.flow,
                    call.low.tailwater,
                    call.headwater,
                    call.method,
                    call.energy_stages,
                    call.low.momentum_stage,
                    call.low.momentum_valid,
                    call.low.momentum_error
                );
                let cd = bridge.methods.momentum_cd.unwrap();
                let e = solver.energy_mut();
                let crit = e.critical_stages(call.flow)?;
                let lengths = e.reach_lengths();
                println!(
                    "  crit {crit:?} lengths {lengths:?} ceilings {:?}",
                    bridge.ceilings()
                );
                println!(
                    "  profile {:?}",
                    momentum_profile(
                        &bridge,
                        call.flow,
                        call.low.tailwater,
                        cd,
                        crit,
                        bridge.methods.momentum_friction,
                        lengths,
                        call.energy_stages
                    )
                );
            }
        }
    }
    Ok(())
}
