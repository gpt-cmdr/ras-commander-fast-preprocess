//! B1 probe: exact face rows (area, perimeter, conveyance, width by zone).
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{Friction, read_bridges, section_row};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let (_, bridge) = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id.contains(&args[2]))
        .unwrap();
    let bridge = bridge?;
    let slot: usize = args[3].parse()?;
    let section = &bridge.sections()[slot];
    if std::env::var_os("POINTS").is_some() {
        println!(
            "points {:?}\nmanning {:?}\nbanks {:?}",
            section.points, section.manning, section.banks
        );
    }
    for z in args[4].split(',') {
        let z: f32 = z.parse()?;
        let r = section_row(section, z)?;
        println!(
            "{z} A {:?} P {:?} K {:?} n {:?} T {} Tz {:?}",
            &r[1..4],
            &r[10..13],
            &r[7..10],
            &r[13..16],
            r[16],
            &r[17..20]
        );
    }
    Ok(())
}
