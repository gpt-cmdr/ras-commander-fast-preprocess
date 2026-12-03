//! B1 probe: one the native routine call seeded with the previous call's energy
//! stages, printing every standard-step trial (step, assumed, computed,
//! third word). Args: g.hdf, friction (1 to 4), Q, tailwater, then the
//! previous call's four stages (downstream first).
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{BridgeSolver, Friction, read_bridges};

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
    let f = |i: usize| a[i].parse::<f32>().unwrap();
    let mut solver = BridgeSolver::new(&bridge, false)?;
    solver.seed_previous(Some([f(5), f(6), f(7), f(8)]));
    solver.energy_mut().trace = Some(Vec::new());
    let call = solver.call(f(3), Some(f(4)))?;
    for (step, t) in solver.energy_mut().trace.take().unwrap_or_default() {
        println!("step {step}: {} {} {}", t[0], t[1], t[2]);
    }
    println!(
        "result {:?} {} stages {:?}",
        call.method, call.headwater, call.energy_stages
    );
    Ok(())
}
