//! Report every section, cell and slice row that differs from a native
//! fixture, without stopping at the first difference.
//!
//! Usage: `fixture_diff GEOMETRY.g##.hdf [TEXT.g##]`. Prints one line per
//! differing (or refused) item with its first differing row and column and
//! the number of differing rows, then a summary.

use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PROPERTY_TABLES, PowerBody, SliceEvaluator, VALUE_COLUMNS, XSEC_PROPERTIES, cell_pair_rows,
    cross_section_rows, downstream_cell_values, float_properties, htab_sections,
    junction_cell_rows, junction_layouts, reach_cell_pairs, read_geometry, set_power_body,
    storage_properties,
};

const FLOW: &str = "Geometry/Cross Sections/Flow Distribution";
const SLICES: [&str; 6] = [
    "Area",
    "Conveyance",
    "Flow Normalized Velocity Factor",
    "Flow Normalized Shear Factor",
    "Top Width",
    "Wetted Perimeter",
];

fn f32s(hdf: &GeometryHdf, path: &str) -> Result<(Vec<f32>, usize)> {
    let ds = hdf.file().dataset(path)?;
    let width = ds.shape().get(1).copied().unwrap_or(1) as usize;
    Ok((ds.read_array::<f32>()?.into_raw_vec_and_offset().0, width))
}

fn i32s(hdf: &GeometryHdf, path: &str) -> Result<Vec<i32>> {
    Ok(hdf
        .file()
        .dataset(path)?
        .read_array::<i32>()?
        .into_raw_vec_and_offset()
        .0)
}

/// First differing column, if any.
fn first_diff(a: &[f32], b: &[f32]) -> Option<(usize, f32, f32)> {
    a.iter()
        .zip(b)
        .enumerate()
        .find(|(_, (x, y))| x.to_bits() != y.to_bits())
        .map(|(c, (x, y))| (c, *x, *y))
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    set_power_body(PowerBody::L9);
    let hdf = GeometryHdf::open(&args[1])?;
    let geometry = read_geometry(&hdf)?;
    let mut problems = 0usize;

    let info = i32s(&hdf, &format!("{PROPERTY_TABLES}/XSEC Info"))?;
    let (values, _) = f32s(&hdf, &format!("{PROPERTY_TABLES}/XSEC Value"))?;
    let htab = htab_sections(&geometry);
    if htab.len() != info.len() / 3 {
        problems += 1;
        println!(
            "XSEC Info: {} rows vs {} native",
            htab.len(),
            info.len() / 3
        );
    }
    for (section, record) in htab.into_iter().zip(info.chunks_exact(3)) {
        match cross_section_rows(section) {
            Err(e) => {
                problems += 1;
                println!("HTAB {}: refused: {e:#}", section.id);
            }
            Ok(rows) => {
                let start = record[0] as usize;
                if rows.len() != record[1] as usize {
                    problems += 1;
                    println!("HTAB {}: {} rows vs {}", section.id, rows.len(), record[1]);
                    continue;
                }
                let mut bad = Vec::new();
                for (r, row) in rows.iter().enumerate() {
                    let at = (start + r) * VALUE_COLUMNS;
                    if let Some(d) = first_diff(row, &values[at..at + VALUE_COLUMNS]) {
                        bad.push((r, row[0], d));
                    }
                }
                if !bad.is_empty() {
                    problems += 1;
                    println!("HTAB {}: {} rows differ", section.id, bad.len());
                    for (r, w, (c, a, b)) in bad.iter().take(6) {
                        println!("    row {r} (W {w}) col {c}: {a} vs {b}");
                    }
                }
            }
        }
    }
    let downstream: Vec<_> = info.chunks_exact(3).map(|r| r[2]).collect();
    if downstream_cell_values(&geometry) != downstream {
        problems += 1;
        println!("DS Cell differs");
    }

    let cell_info = i32s(&hdf, &format!("{PROPERTY_TABLES}/Cell Info"))?;
    let (cell_values, _) = f32s(&hdf, &format!("{PROPERTY_TABLES}/Cell Value"))?;
    let pairs = reach_cell_pairs(&geometry);
    if pairs.len() != cell_info.len() / 2 {
        problems += 1;
        println!(
            "Cell Info: {} cells vs {} native",
            pairs.len(),
            cell_info.len() / 2
        );
    }
    for (index, (pair, record)) in pairs.iter().zip(cell_info.chunks_exact(2)).enumerate() {
        match cell_pair_rows(pair) {
            Err(e) => {
                problems += 1;
                println!("cell {index}: refused: {e:#}");
            }
            Ok(rows) => {
                let start = record[0] as usize;
                let bad = rows
                    .iter()
                    .enumerate()
                    .filter(|(r, row)| {
                        let at = (start + r) * 3;
                        at + 3 > cell_values.len()
                            || first_diff(&row[..], &cell_values[at..at + 3]).is_some()
                    })
                    .count();
                if bad > 0 || rows.len() != record[1] as usize {
                    problems += 1;
                    println!(
                        "cell {index} ({} / {}): {bad} rows differ, {} vs {} rows",
                        pair.upstream.id,
                        pair.downstream.id,
                        rows.len(),
                        record[1]
                    );
                }
            }
        }
    }

    if let Some(text) = args.get(2).filter(|_| !geometry.junctions.is_empty()) {
        let layouts = junction_layouts(&std::fs::read_to_string(text)?)?;
        let info = i32s(&hdf, &format!("{PROPERTY_TABLES}/Junction Cell Info"))?;
        let (jv, _) = f32s(&hdf, &format!("{PROPERTY_TABLES}/Junction Cell Value"))?;
        for (name, record) in geometry.junctions.iter().zip(info.chunks_exact(2)) {
            let Some(layout) = layouts.iter().find(|l| &l.name == name) else {
                println!("junction {name}: not in text");
                continue;
            };
            match junction_cell_rows(&geometry, layout) {
                Err(e) => {
                    problems += 1;
                    println!("junction {name}: refused: {e:#}");
                }
                Ok(rows) => {
                    let start = record[0] as usize;
                    let bad = rows
                        .iter()
                        .enumerate()
                        .filter(|(r, row)| {
                            let at = (start + r) * 3;
                            first_diff(&row[..], &jv[at..at + 3]).is_some()
                        })
                        .count();
                    if bad > 0 || rows.len() != record[1] as usize {
                        problems += 1;
                        println!("junction {name}: {bad} rows differ");
                    }
                }
            }
        }
    }

    let flow_info = i32s(&hdf, &format!("{FLOW}/Info"))?;
    let (water, _) = f32s(&hdf, &format!("{FLOW}/Water Surface"))?;
    let slices = SLICES
        .iter()
        .map(|n| f32s(&hdf, &format!("{FLOW}/{n}")))
        .collect::<Result<Vec<_>>>()?;
    for (section, record) in geometry.sections.iter().zip(flow_info.chunks_exact(3)) {
        let rows = ras_commander_fast_preprocess_xs::flow_grid(section).and_then(|grid| {
            SliceEvaluator::new(section).and_then(|e| e.rows(&grid[1..]).map(|r| (grid, r)))
        });
        let (grid, rows) = match rows {
            Err(e) => {
                problems += 1;
                println!("slices {}: refused: {e:#}", section.id);
                continue;
            }
            Ok(x) => x,
        };
        let start = record[0] as usize;
        let mut lines = Vec::new();
        for (ri, row) in rows.iter().enumerate() {
            let k = start + ri;
            if let Some((c, a, b)) = first_diff(&row.water_surface, &water[k * 3..k * 3 + 3]) {
                lines.push(format!(
                    "    row {ri} (W {}) Water Surface col {c}: {a} vs {b}",
                    grid[ri + 1]
                ));
            }
            let outputs = [
                &row.area,
                &row.conveyance,
                &row.velocity_factor,
                &row.shear_factor,
                &row.top_width,
                &row.wetted_perimeter,
            ];
            for ((name, (vals, width)), out) in SLICES.iter().zip(&slices).zip(outputs) {
                let padded: Vec<f32> = out
                    .iter()
                    .copied()
                    .chain(std::iter::repeat(0.0))
                    .take(*width)
                    .collect();
                if let Some((c, a, b)) = first_diff(&padded, &vals[k * width..(k + 1) * width]) {
                    lines.push(format!(
                        "    row {ri} (W {}) {name} col {c}: {a} vs {b}",
                        grid[ri + 1]
                    ));
                }
            }
        }
        if !lines.is_empty() || rows.len() != record[1] as usize {
            problems += 1;
            println!(
                "slices {}: {} differences, {} vs {} rows",
                section.id,
                lines.len(),
                rows.len(),
                record[1]
            );
            for line in lines.iter().take(8) {
                println!("{line}");
            }
        }
    }
    // Section properties.
    let mut computed: Vec<(&str, Vec<f32>)> = float_properties(&geometry.sections).into();
    let storage: Vec<Option<[f32; 2]>> = geometry.sections.iter().map(storage_properties).collect();
    computed.push((
        "ELV",
        storage
            .iter()
            .map(|s| s.map_or(f32::NAN, |v| v[0]))
            .collect(),
    ));
    computed.push((
        "Z_OB_Store",
        storage
            .iter()
            .map(|s| s.map_or(f32::NAN, |v| v[1]))
            .collect(),
    ));
    for (name, values) in computed {
        let (native, _) = f32s(&hdf, &format!("{XSEC_PROPERTIES}/{name}"))?;
        let mut bad = 0;
        for ((section, a), b) in geometry.sections.iter().zip(&values).zip(&native) {
            if section.unsupported.is_empty() && a.to_bits() != b.to_bits() {
                if bad < 4 {
                    println!("    {name} {}: {a} vs {b}", section.id);
                }
                bad += 1;
            }
        }
        if bad > 0 {
            problems += 1;
            println!("property {name}: {bad} supported sections differ");
        }
    }

    println!("{problems} differing items");
    Ok(())
}
