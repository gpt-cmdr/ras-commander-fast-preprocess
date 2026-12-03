//! B1 probe: every the native routine call of a generated Kentwood table (range,
//! free flow, submerged curves, the native routine) as CSV: call, q, tailwater,
//! headwater, energy, method, and the energy method stages 2 to 4. Args: g.hdf, friction mode (1 to 4).
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{BridgeSolver, Friction, read_bridges};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let friction = match args.get(2).map(String::as_str) {
        Some("2") => Friction::AverageSlope,
        Some("3") => Friction::GeometricMean,
        Some("4") => Friction::HarmonicMean,
        _ => Friction::AverageConveyance,
    };
    let (_, bridge) = read_bridges(&hdf, friction)?
        .into_iter()
        .find(|(id, _)| id.contains(args.get(3).map_or("Kentwood", String::as_str)))
        .unwrap();
    let mut bridge = bridge?;
    bridge.set_friction(friction);
    for (k, s) in bridge.sections().iter().enumerate() {
        eprintln!("section {k} {}: ineffective {:?}", s.id, s.ineffective);
    }
    let mut solver = BridgeSolver::new(&bridge, false)?;
    let free = solver.free_flow(50)?;
    let curves = solver.submerged(&free, 50, 20, 220.0)?;
    println!("call,q,tailwater,headwater,energy,method,e2,e3,e4");
    let mut n = 0;
    for c in free
        .range
        .calls
        .iter()
        .chain(&free.calls)
        .chain(curves.iter().flat_map(|c| &c.calls))
    {
        n += 1;
        let s = c.energy_stages.unwrap_or([f32::NAN; 4]);
        println!(
            "{n},{},{},{},{},{},{},{},{}",
            c.flow, c.low.tailwater, c.headwater, c.energy, c.method as i32, s[1], s[2], s[3]
        );
    }
    Ok(())
}
