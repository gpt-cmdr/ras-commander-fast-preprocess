//! Probe: roadway weir flow of each culvert at given energies (free weir).
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::culvert::read_culverts;

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    for (name, culvert) in read_culverts(&hdf, &[])? {
        let Ok(culvert) = culvert else { continue };
        let Some(road) = &culvert.roadway else {
            continue;
        };
        if std::env::var_os("C1_SPANS").is_some() {
            for s in &road.spans {
                println!("span {s:?}");
            }
            println!("banks {:?} cd {}", road.banks, road.coefficient);
        }
        for e in &args[2..] {
            let e: f32 = e.parse()?;
            let w = road.flow(e, f32::MIN, f32::MIN);
            println!(
                "{name} E {e} W {:?} bits {:08x}",
                w.total,
                w.total.to_bits()
            );
        }
    }
    Ok(())
}
