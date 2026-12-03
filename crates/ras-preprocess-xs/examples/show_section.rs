//! Print one parsed section: `show_section HDF INDEX`.
fn main() -> anyhow::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    let hdf = ras_commander_fast_preprocess_hdf::GeometryHdf::open(&args[1])?;
    let geometry = ras_commander_fast_preprocess_xs::read_geometry(&hdf)?;
    let section = &geometry.sections[args[2].parse::<usize>()?];
    println!("{section:#?}");
    Ok(())
}
