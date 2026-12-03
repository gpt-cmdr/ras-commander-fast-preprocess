//! B1 probe: the standard-step trials of Junction 9.55's range calls
//! (face, assumed, computed, loss), with each call's result.
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{BridgeSolver, Friction, read_bridges};

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let bridge = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id == "Fall River, Lower Reach (9.55)")
        .expect("bridge present")
        .1?;
    let mut solver = BridgeSolver::new(&bridge, false)?;
    solver.energy_mut().trace = Some(Vec::new());
    let range = solver.range()?;
    for (face, t) in solver.energy_mut().trace.take().unwrap_or_default() {
        println!("face {face}: {} {} {}", t[0], t[1], t[2]);
    }
    for c in &range.calls {
        println!(
            "call Q {} tw {} hw {} m {:?} stages {:?}",
            c.flow, c.low.tailwater, c.headwater, c.method, c.energy_stages
        );
    }
    Ok(())
}
