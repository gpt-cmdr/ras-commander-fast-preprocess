//! Print reach-cell endpoint inputs: `cell_probe HDF CELL_INDEX`.

fn main() -> anyhow::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ras_commander_fast_preprocess_xs::set_power_body(
        ras_commander_fast_preprocess_xs::PowerBody::L9,
    );
    let hdf = ras_commander_fast_preprocess_hdf::GeometryHdf::open(&args[1])?;
    let geometry = ras_commander_fast_preprocess_xs::read_geometry(&hdf)?;
    let index: usize = args[2].parse()?;
    let pair = geometry
        .sections
        .windows(2)
        .filter(|p| p[0].reach == p[1].reach)
        .nth(index)
        .unwrap();
    println!(
        "{} -> {} lengths {:?}",
        pair[0].id, pair[1].id, pair[0].lengths
    );
    let rows = ras_commander_fast_preprocess_xs::reach_cell_rows(&pair[0], &pair[1])?;
    for row in rows {
        let a = ras_commander_fast_preprocess_xs::evaluate_section(&pair[0], row[0])?;
        let b = ras_commander_fast_preprocess_xs::evaluate_section(&pair[1], row[0])?;
        println!(
            "{:?} up {:?} down {:?} upW {:?} downW {:?}",
            row,
            &a[4..7],
            &b[4..7],
            &a[17..20],
            &b[17..20]
        );
    }
    Ok(())
}
