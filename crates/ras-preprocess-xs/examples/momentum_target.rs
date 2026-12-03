//! B1 probe: the table-mode momentum base term of one bridge
//! section, with the bracketing table rows. Args: g.hdf, section (0 to 3),
//! flow, stages (comma list).
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{Friction, MomentumTable, read_bridges};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let (_, bridge) = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id.contains("Kentwood"))
        .unwrap();
    let bridge = bridge?;
    let k: usize = args[2].parse()?;
    let q: f32 = args[3].parse()?;
    let specs = bridge.table_specs();
    let t = MomentumTable::build(&bridge.sections()[k], &specs[k])?;
    for z in args[4].split(',') {
        let z: f32 = z.parse()?;
        let i = t.table.z.partition_point(|&r| r < z);
        eprintln!(
            "rows {:?} {:?} moments {:?} {:?}",
            t.table.z.get(i.wrapping_sub(1)),
            t.table.z.get(i),
            t.moment.get(i.wrapping_sub(1)),
            t.moment.get(i)
        );
        println!("{z}: {:?}", t.base(z, q));
        let sec = &bridge.sections()[k];
        println!(
            "  exact moment all {} effective {}",
            ras_commander_fast_preprocess_xs::bridge::hydrostatic_moment(sec, z),
            ras_commander_fast_preprocess_xs::bridge::effective_hydrostatic_moment(sec, z)
        );
        if k == 1 || k == 2 {
            let open = &bridge.open_faces()[k - 1];
            println!(
                "  open face moment all {} effective {}; pier term all {} effective {}",
                ras_commander_fast_preprocess_xs::bridge::hydrostatic_moment(open, z),
                ras_commander_fast_preprocess_xs::bridge::effective_hydrostatic_moment(open, z),
                ras_commander_fast_preprocess_xs::bridge::hydrostatic_moment(open, z)
                    - ras_commander_fast_preprocess_xs::bridge::hydrostatic_moment(sec, z),
                ras_commander_fast_preprocess_xs::bridge::effective_hydrostatic_moment(open, z)
                    - ras_commander_fast_preprocess_xs::bridge::effective_hydrostatic_moment(
                        sec, z
                    )
            );
        }
    }
    Ok(())
}
