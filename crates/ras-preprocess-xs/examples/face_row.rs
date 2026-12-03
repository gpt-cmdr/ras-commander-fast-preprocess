//! B1 probe: the exact face record's subsection areas, conveyances and top
//! width at given stages (ground, lid and crest profiles). Args: g.hdf,
//! bridge, face (0 downstream, 1 upstream), flow, stages (comma list).
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{Friction, read_bridges, table::FaceExact};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let (_, bridge) = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id.contains(&args[2]))
        .unwrap();
    let bridge = bridge?;
    let face: usize = args[3].parse()?;
    let q: f32 = args[4].parse()?;
    let above = &bridge.faces_above[face];
    eprintln!(
        "low {} high {} crest {:?}",
        above.low, above.high, above.crest
    );
    let exact = FaceExact::build(&bridge.sections()[1 + face], above)?;
    for z in args[5].split(',') {
        let z: f32 = z.parse()?;
        let (a, k, t) = exact.row(z);
        let at: f32 = (a[1] + a[0]) + a[2];
        let kt: f32 = (k[1] + k[0]) + k[2];
        let mut s = 0.0f32;
        for i in 0..3 {
            if a[i] > 0.0 {
                s += (k[i] * k[i] * k[i]) / (a[i] * a[i]);
            }
        }
        let alpha = (at * at) * s / (kt * kt * kt);
        let v = q / at;
        println!(
            "{z}: A {a:?} = {at} K {k:?} = {kt} T {t} alpha {alpha} E {}",
            z + (v * v * alpha) / 64.348
        );
    }
    Ok(())
}
