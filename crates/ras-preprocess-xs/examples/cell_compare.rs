//! Compare one reach cell with native, row by row: `cell_compare HDF CELL_INDEX`.
fn main() -> anyhow::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ras_commander_fast_preprocess_xs::set_power_body(
        ras_commander_fast_preprocess_xs::PowerBody::L9,
    );
    let hdf = ras_commander_fast_preprocess_hdf::GeometryHdf::open(&args[1])?;
    let geometry = ras_commander_fast_preprocess_xs::read_geometry(&hdf)?;
    let index: usize = args[2].parse()?;
    let pairs = ras_commander_fast_preprocess_xs::reach_cell_pairs(&geometry);
    let rows = ras_commander_fast_preprocess_xs::cell_pair_rows(&pairs[index])?;
    let info = hdf
        .file()
        .dataset(&format!(
            "{}/Cell Info",
            ras_commander_fast_preprocess_xs::PROPERTY_TABLES
        ))?
        .read_array::<i32>()?
        .into_raw_vec_and_offset()
        .0;
    let values = hdf
        .file()
        .dataset(&format!(
            "{}/Cell Value",
            ras_commander_fast_preprocess_xs::PROPERTY_TABLES
        ))?
        .read_array::<f32>()?
        .into_raw_vec_and_offset()
        .0;
    let (start, count) = (info[index * 2] as usize, info[index * 2 + 1] as usize);
    for k in 0..rows.len().max(count) {
        let ours = rows.get(k);
        let native = (k < count).then(|| &values[(start + k) * 3..(start + k + 1) * 3]);
        let same = matches!((ours, native), (Some(a), Some(b)) if a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()));
        if !same {
            println!("row {k}: ours {ours:?} native {native:?}");
        }
    }
    Ok(())
}
