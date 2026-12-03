//! B1 probe: free roadway weir flow of both faces at given energies.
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
    for e in args[3].split(',') {
        let e: f32 = e.parse()?;
        let us = bridge.high_flow.roadways[0]
            .flow(e, f32::MIN, f32::MIN)
            .total;
        let ds = bridge.high_flow.roadways[1]
            .flow(e, f32::MIN, f32::MIN)
            .total;
        println!("E {e}: US {us} DS {ds}");
    }
    Ok(())
}
