//! Evaluate one flow-distribution row: `slice_row HDF SECTION ROW`.
fn main() -> anyhow::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ras_commander_fast_preprocess_xs::set_power_body(
        ras_commander_fast_preprocess_xs::PowerBody::L9,
    );
    let hdf = ras_commander_fast_preprocess_hdf::GeometryHdf::open(&args[1])?;
    let geometry = ras_commander_fast_preprocess_xs::read_geometry(&hdf)?;
    let section = &geometry.sections[args[2].parse::<usize>()?];
    let grid = ras_commander_fast_preprocess_xs::flow_grid(section)?;
    let water = grid[args[3].parse::<usize>()? + 1];
    let row = ras_commander_fast_preprocess_xs::SliceEvaluator::new(section)?.row(water);
    println!("{row:?}");
    let htab = ras_commander_fast_preprocess_xs::evaluate_section(section, water)?;
    println!("htab K {:?}", &htab[7..10]);
    Ok(())
}
