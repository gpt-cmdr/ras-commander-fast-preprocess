//! Write computed HTAB rows for offline comparison.
//!
//! Usage: `dump_rows HDF OUT.bin`. For each section the file holds an `i32`
//! row count (`-1` when refused) followed by that many 23-column binary32
//! rows. A second block holds, for each same-reach section pair, an `i32` row
//! count followed by 3-column cell rows.

use std::io::Write;

fn main() -> anyhow::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ras_commander_fast_preprocess_xs::set_power_body(
        ras_commander_fast_preprocess_xs::PowerBody::L9,
    );
    let hdf = ras_commander_fast_preprocess_hdf::GeometryHdf::open(&args[1])?;
    let geometry = ras_commander_fast_preprocess_xs::read_geometry(&hdf)?;
    let mut out = std::io::BufWriter::new(std::fs::File::create(&args[2])?);
    for section in &geometry.sections {
        match ras_commander_fast_preprocess_xs::cross_section_rows(section) {
            Ok(rows) => {
                out.write_all(&(rows.len() as i32).to_le_bytes())?;
                for v in rows.iter().flatten() {
                    out.write_all(&v.to_le_bytes())?;
                }
            }
            Err(_) => out.write_all(&(-1i32).to_le_bytes())?,
        }
    }
    for pair in geometry.sections.windows(2) {
        if pair[0].reach != pair[1].reach {
            continue;
        }
        match ras_commander_fast_preprocess_xs::reach_cell_rows(&pair[0], &pair[1]) {
            Ok(rows) => {
                out.write_all(&(rows.len() as i32).to_le_bytes())?;
                for v in rows.iter().flatten() {
                    out.write_all(&v.to_le_bytes())?;
                }
            }
            Err(_) => out.write_all(&(-1i32).to_le_bytes())?,
        }
    }
    Ok(())
}
