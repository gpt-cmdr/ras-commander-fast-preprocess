//! Compile the authored reach and cross-section scaffold used by the 1D kernels.

use std::io;

use ras_commander_fast_preprocess_hdf::authored_geometry::river::River;

use crate::h5write::{Attr, File, H5Type};
use crate::scaffold::{column, compound, dataset, invalid, lines, text_field};

const REACH: &str = "Geometry/River Centerlines";
const XS: &str = "Geometry/Cross Sections";
const F32: H5Type = H5Type::Float { size: 4 };
const I32: H5Type = H5Type::Int {
    size: 4,
    signed: true,
};
const U8: H5Type = H5Type::Int {
    size: 1,
    signed: false,
};
const MISSING: f32 = f32::from_bits(0xffc0_0000);

/// Emit only the authored scaffold. The solver tables are generated separately.
pub fn append(file: &mut File, river: &River) -> io::Result<()> {
    let mut reach = Vec::new();
    for (value, width) in [
        (&river.names[0][..], 16),
        (&river.names[1][..], 16),
        ("External", 12),
        ("", 16),
        ("External", 12),
        ("", 16),
    ] {
        text_field(&mut reach, value, width)?;
    }
    reach.extend([MISSING; 2].into_iter().flat_map(f32::to_le_bytes));
    file.datasets.push(compound(
        &format!("{REACH}/Attributes"),
        &[
            text("River Name", 16),
            text("Reach Name", 16),
            text("US Type", 12),
            text("US Name", 16),
            text("DS Type", 12),
            text("DS Name", 16),
            ("Junction to US XS", 4, F32),
            ("DS XS to Junction", 4, F32),
        ],
        1,
        reach,
    ));
    lines(
        file,
        REACH,
        "Polyline",
        std::iter::once(river.centerline.as_slice()),
    )?;
    let sections = &river.sections;
    lines(
        file,
        XS,
        "Polyline",
        sections.iter().map(|xs| xs.cut_line.as_slice()),
    )?;
    let mut rows = Vec::new();
    for xs in sections {
        for (value, width) in [
            (&river.names[0][..], 16),
            (&river.names[1][..], 16),
            (&xs.station[..], 8),
            ("", 16),
            ("", 512),
        ] {
            text_field(&mut rows, value, width)?;
        }
        rows.extend(
            xs.lengths
                .into_iter()
                .chain(xs.banks)
                .flat_map(f32::to_le_bytes),
        );
        text_field(&mut rows, "Basic Mann n", 32)?;
        rows.extend(
            xs.expansion_contraction
                .into_iter()
                .rev()
                .flat_map(f32::to_le_bytes),
        );
        rows.extend(xs.elevation_count.to_le_bytes());
        rows.extend(xs.elevation_start.to_le_bytes());
        rows.extend(xs.elevation_step.to_le_bytes());
        rows.extend(xs.slices.into_iter().flat_map(i32::to_le_bytes));
        rows.extend([u8::from(!xs.ineffective.is_empty()), 0, 0]);
        text_field(&mut rows, &xs.edited, 18)?;
    }
    file.datasets.push(compound(
        &format!("{XS}/Attributes"),
        &[
            text("River", 16),
            text("Reach", 16),
            text("RS", 8),
            text("Name", 16),
            text("Description", 512),
            ("Len Left", 4, F32),
            ("Len Channel", 4, F32),
            ("Len Right", 4, F32),
            ("Left Bank", 4, F32),
            ("Right Bank", 4, F32),
            text("Friction Mode", 32),
            ("Contr", 4, F32),
            ("Expan", 4, F32),
            ("HP Count", 4, I32),
            ("HP Start Elev", 4, F32),
            ("HP Vert Incr", 4, F32),
            ("HP LOB Slices", 4, I32),
            ("HP Chan Slices", 4, I32),
            ("HP ROB Slices", 4, I32),
            ("Ineff Block Mode", 1, U8),
            ("Obstr Block Mode", 1, U8),
            ("Default Centerline", 1, U8),
            text("Last Edited", 18),
        ],
        sections.len(),
        rows,
    ));
    profile(
        file,
        "Station Elevation",
        sections.iter().map(|xs| xs.profile.as_slice()),
        "Elevation",
        "Points",
    )?;
    profile(
        file,
        "Manning's n",
        sections.iter().map(|xs| xs.roughness.as_slice()),
        "Mann n",
        "Values",
    )?;

    let normals = bank_normals(river)?;
    file.datasets.push(dataset(
        &format!("{XS}/Orthogonal Vectors"),
        F32,
        vec![sections.len() as u64, 2],
        normals
            .into_iter()
            .flatten()
            .flat_map(|v| (v as f32).to_le_bytes())
            .collect(),
        Vec::new(),
    ));

    let mut index = Vec::new();
    let mut values = Vec::new();
    let mut start = 0i32;
    for xs in sections {
        let count = i32::try_from(xs.ineffective.len()).map_err(invalid)?;
        index.extend([start, count].into_iter().flat_map(i32::to_le_bytes));
        for block in &xs.ineffective {
            values.extend(
                [block.left, block.right, block.elevation]
                    .into_iter()
                    .flat_map(f32::to_le_bytes),
            );
            values.push(u8::from(block.permanent));
        }
        start = start
            .checked_add(count)
            .ok_or_else(|| invalid("too many ineffective blocks"))?;
    }
    if start != 0 {
        file.datasets
            .push(info("Ineffective", sections.len(), index));
        file.datasets.push(compound(
            &format!("{XS}/Ineffective Blocks"),
            &[
                ("Left Sta", 4, F32),
                ("Right Sta", 4, F32),
                ("Elevation", 4, F32),
                ("Permanent", 1, U8),
            ],
            start as usize,
            values,
        ));
    }
    Ok(())
}

fn bank_normals(river: &River) -> io::Result<Vec<[f64; 2]>> {
    river
        .sections
        .iter()
        .map(|xs| {
            let left = at_distance(&xs.cut_line, f64::from(xs.banks[0]));
            let right = at_distance(&xs.cut_line, f64::from(xs.banks[1]));
            let [dx, dy] = [right[0] - left[0], right[1] - left[1]];
            let length = (dx * dx + dy * dy).sqrt();
            if !length.is_finite() || length <= 0.0 {
                return Err(invalid(format!("{}: degenerate bank normal", xs.station)));
            }
            Ok([(0.0 - dy) / length, dx / length])
        })
        .collect()
}

/// The reach-ordered index and normal tables for the interpolation strips.
/// The caller owns generation and indexing of the corresponding bank and
/// edge line features and each strip's TIN.
pub fn append_interpolation_index(
    file: &mut File,
    river: &River,
    banks: [i32; 2],
    edges: [i32; 2],
) -> io::Result<()> {
    let path = "Geometry/Cross Section Interpolation Surfaces";
    let normals = bank_normals(river)?;
    let rows = normals
        .len()
        .checked_sub(1)
        .ok_or_else(|| invalid("empty cross-section inventory"))?;
    let last = i32::try_from(rows).map_err(invalid)?;
    let ids = (0..last)
        .flat_map(|i| [i, i + 1])
        .flat_map(i32::to_le_bytes)
        .collect();
    let bounds = (0..rows)
        .flat_map(|_| banks.into_iter().chain(edges))
        .flat_map(i32::to_le_bytes)
        .collect();
    let vectors = normals
        .windows(2)
        .flat_map(|pair| {
            std::array::from_fn::<_, 2, _>(|axis| ((pair[0][axis] + pair[1][axis]) * 0.5) as f32)
        })
        .flat_map(f32::to_le_bytes)
        .collect();
    let mut tables = [
        dataset(
            &format!("{path}/XSIDs"),
            I32,
            vec![rows as u64, 2],
            ids,
            vec![column(&["USXSID", "DSXSID"]), Attr::text("Row", "Feature")],
        ),
        dataset(
            &format!("{path}/Bounding Lines"),
            I32,
            vec![rows as u64, 4],
            bounds,
            vec![
                column(&[
                    "Left Bankline FID",
                    "Right Bankline FID",
                    "Left Edgeline FID",
                    "Right Edgeline FID",
                ]),
                Attr::text("Row", "Feature"),
            ],
        ),
        dataset(
            &format!("{path}/Orthogonal Vectors"),
            F32,
            vec![rows as u64, 2],
            vectors,
            Vec::new(),
        ),
    ];
    for table in &mut tables[..2] {
        table.fill = i32::MIN.to_le_bytes().to_vec();
    }
    file.datasets.extend(tables);
    Ok(())
}

fn at_distance(line: &[[f64; 2]], mut station: f64) -> [f64; 2] {
    if station <= 0.0 {
        return line[0];
    }
    for segment in line.windows(2) {
        let [a, b] = [segment[0], segment[1]];
        let [dx, dy] = [b[0] - a[0], b[1] - a[1]];
        let length = (dx * dx + dy * dy).sqrt();
        if station <= length && length > 0.0 {
            let fraction = station / length;
            return [a[0] + dx * fraction, a[1] + dy * fraction];
        }
        station -= length;
    }
    line[line.len() - 1]
}

const fn text(key: &'static str, len: u32) -> (&'static str, u32, H5Type) {
    (key, len, H5Type::Str { len })
}

fn info(name: &str, rows: usize, bytes: Vec<u8>) -> crate::h5write::Dataset {
    dataset(
        &format!("{XS}/{name} Info"),
        I32,
        vec![rows as u64, 2],
        bytes,
        vec![
            column(&["Starting Index", "Count"]),
            Attr::text("Row", "Feature"),
        ],
    )
}

fn profile<'a>(
    file: &mut File,
    name: &str,
    profiles: impl ExactSizeIterator<Item = &'a [[f32; 2]]>,
    column_name: &str,
    row_name: &str,
) -> io::Result<()> {
    let rows = profiles.len();
    let mut index = Vec::with_capacity(8 * rows);
    let mut values = Vec::new();
    let mut start = 0i32;
    for profile in profiles {
        let count = i32::try_from(profile.len()).map_err(invalid)?;
        index.extend([start, count].into_iter().flat_map(i32::to_le_bytes));
        values.extend(profile.iter().flatten().flat_map(|v| v.to_le_bytes()));
        start = start
            .checked_add(count)
            .ok_or_else(|| invalid("too many profile points"))?;
    }
    file.datasets.push(info(name, rows, index));
    file.datasets.push(dataset(
        &format!("{XS}/{name} Values"),
        F32,
        vec![start as u64, 2],
        values,
        vec![
            column(&["Station", column_name]),
            Attr::text("Row", row_name),
        ],
    ));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cross_section_scaffold_can_be_qualified_from_authored_text()
    -> Result<(), Box<dyn std::error::Error>> {
        let Some(source) = std::env::var_os("RAS_PREPROCESS_C2_AUTHORED_GEOMETRY") else {
            return Ok(());
        };
        let output = std::env::var_os("RAS_PREPROCESS_C2_SCAFFOLD_OUTPUT")
            .ok_or("missing scratch output")?;
        let river = River::parse(&std::fs::read_to_string(source)?)?;
        let mut file = File::default();
        append(&mut file, &river)?;
        crate::lateral_hdf::append(&mut file, &river)?;
        let bytes = crate::h5write::encode(&file);
        use std::io::Write;
        std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(output)?
            .write_all(&bytes)?;
        Ok(())
    }
}
