//! Evaluate one HTAB row: `eval_at HDF INDEX W`.
fn main() -> anyhow::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ras_commander_fast_preprocess_xs::set_power_body(
        ras_commander_fast_preprocess_xs::PowerBody::L9,
    );
    let hdf = ras_commander_fast_preprocess_hdf::GeometryHdf::open(&args[1])?;
    let geometry = ras_commander_fast_preprocess_xs::read_geometry(&hdf)?;
    let section = &geometry.sections[args[2].parse::<usize>()?];
    let w: f32 = args[3].parse()?;
    let row = ras_commander_fast_preprocess_xs::evaluate_section(section, w)?;
    for (i, v) in row.iter().enumerate() {
        println!("{i:2} {v:?} {:#010x}", v.to_bits());
    }
    Ok(())
}
