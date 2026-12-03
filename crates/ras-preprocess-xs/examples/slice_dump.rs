//! Write flow-distribution rows: `slice_dump HDF OUT.bin`. Per section an
//! `i32` row count (`-1` when refused) and `i32` slice count, then per row
//! the three water-surface values and six slice datasets.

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
        let (Ok(evaluator), Ok(grid)) = (
            ras_commander_fast_preprocess_xs::SliceEvaluator::new(section),
            ras_commander_fast_preprocess_xs::flow_grid(section),
        ) else {
            out.write_all(&(-1i32).to_le_bytes())?;
            out.write_all(&0i32.to_le_bytes())?;
            continue;
        };
        let Ok(rows) = evaluator.rows(&grid[1..]) else {
            out.write_all(&(-1i32).to_le_bytes())?;
            out.write_all(&0i32.to_le_bytes())?;
            continue;
        };
        let slices = evaluator.boundaries().len() - 1;
        out.write_all(&(grid.len() as i32 - 1).to_le_bytes())?;
        out.write_all(&(slices as i32).to_le_bytes())?;
        for row in rows {
            let values = row.water_surface.iter().chain(
                [
                    &row.area,
                    &row.conveyance,
                    &row.velocity_factor,
                    &row.shear_factor,
                    &row.top_width,
                    &row.wetted_perimeter,
                ]
                .into_iter()
                .flatten(),
            );
            for v in values {
                out.write_all(&v.to_le_bytes())?;
            }
        }
    }
    Ok(())
}
