//! Compile the authored reach and cross-section scaffold used by the 1D kernels.

#[cfg(test)]
#[path = "river_tin_qualification.rs"]
mod tin_qualification;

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
    let normals = bank_normals(river)?;
    let mut scaffold = File::default();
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
    scaffold.datasets.push(compound(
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
        &mut scaffold,
        REACH,
        "Polyline",
        std::iter::once(river.centerline.as_slice()),
    )?;
    let sections = &river.sections;
    lines(
        &mut scaffold,
        XS,
        "Polyline",
        sections.iter().map(|xs| xs.cut_line.as_slice()),
    )?;
    let mut rows = Vec::new();
    let has_levees = sections.iter().any(|xs| xs.levees.is_some());
    let has_unsteady = sections
        .iter()
        .any(|xs| xs.unsteady_expansion_contraction.is_some());
    let has_minor_loss = sections.iter().any(|xs| xs.minor_loss.is_some());
    for xs in sections {
        for (value, width) in [
            (&river.names[0][..], 16),
            (&river.names[1][..], 16),
            (&xs.station[..], 8),
            ("", 16),
            (&xs.description, 512),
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
        if has_unsteady {
            rows.extend(
                xs.unsteady_expansion_contraction
                    .unwrap_or(xs.expansion_contraction)
                    .into_iter()
                    .rev()
                    .flat_map(f32::to_le_bytes),
            );
        }
        if has_levees {
            rows.extend(
                xs.levees
                    .unwrap_or([MISSING; 4])
                    .into_iter()
                    .flat_map(f32::to_le_bytes),
            );
        }
        rows.extend(xs.elevation_count.to_le_bytes());
        rows.extend(xs.elevation_start.to_le_bytes());
        rows.extend(xs.elevation_step.to_le_bytes());
        rows.extend(xs.slices.into_iter().flat_map(i32::to_le_bytes));
        if has_minor_loss {
            rows.extend(xs.minor_loss.unwrap_or(MISSING).to_le_bytes());
        }
        rows.extend([u8::from(xs.ineffective_block_mode), 0, 0]);
        text_field(&mut rows, &xs.edited, 18)?;
    }
    let mut fields = vec![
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
    ];
    if has_unsteady {
        fields.extend([("Contr (USF)", 4, F32), ("Expan (USF)", 4, F32)]);
    }
    if has_levees {
        fields.extend([
            ("Left Levee Sta", 4, F32),
            ("Left Levee Elev", 4, F32),
            ("Right Levee Sta", 4, F32),
            ("Right Levee Elev", 4, F32),
        ]);
    }
    fields.extend([
        ("HP Count", 4, I32),
        ("HP Start Elev", 4, F32),
        ("HP Vert Incr", 4, F32),
        ("HP LOB Slices", 4, I32),
        ("HP Chan Slices", 4, I32),
        ("HP ROB Slices", 4, I32),
    ]);
    if has_minor_loss {
        fields.push(("Minor Loss", 4, F32));
    }
    fields.extend([
        ("Ineff Block Mode", 1, U8),
        ("Obstr Block Mode", 1, U8),
        ("Default Centerline", 1, U8),
        text("Last Edited", 18),
    ]);
    scaffold.datasets.push(compound(
        &format!("{XS}/Attributes"),
        &fields,
        sections.len(),
        rows,
    ));
    profile(
        &mut scaffold,
        "Station Elevation",
        sections.iter().map(|xs| xs.profile.as_slice()),
        "Elevation",
        "Points",
    )?;
    profile(
        &mut scaffold,
        "Manning's n",
        sections.iter().map(|xs| xs.roughness.as_slice()),
        "Mann n",
        "Values",
    )?;

    scaffold.datasets.push(dataset(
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
        scaffold
            .datasets
            .push(info("Ineffective", sections.len(), index));
        scaffold.datasets.push(compound(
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
    file.datasets.extend(scaffold.datasets);
    Ok(())
}

fn bank_normals(river: &River) -> io::Result<Vec<[f64; 2]>> {
    river
        .sections
        .iter()
        .map(|xs| {
            if xs.cut_line.len() < 2 {
                return Err(invalid(format!(
                    "{}: cut line requires at least two points",
                    xs.station
                )));
            }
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

    use ras_commander_fast_preprocess_hdf::authored_geometry::river::CrossSection;

    fn with_sections() -> River {
        let section = |station: &str, y: f64| CrossSection {
            description: String::new(),
            station: station.into(),
            edited: "01Dec2026 12:00:00".into(),
            lengths: [10.0; 3],
            banks: [2.0, 8.0],
            cut_line: vec![[0.0, y], [10.0, y]],
            profile: vec![[0.0, 0.0], [10.0, 0.0]],
            roughness: vec![[0.0, 0.03]],
            ineffective: vec![],
            ineffective_block_mode: false,
            levees: None,
            expansion_contraction: [0.3, 0.1],
            unsteady_expansion_contraction: None,
            minor_loss: None,
            elevation_start: 0.0,
            elevation_step: 1.0,
            elevation_count: 10,
            slices: [1; 3],
        };
        River {
            names: ["River".into(), "Reach".into()],
            centerline: vec![[5.0, 10.0], [5.0, 0.0]],
            sections: vec![section("120*", 10.0), section("90", 0.0)],
            laterals: vec![],
        }
    }

    #[test]
    fn overlong_cross_section_station_rolls_back_and_retry_preserves_star_in_rs() {
        let mut file = File {
            group_attrs: vec![("Geometry".into(), vec![Attr::text("Title", "Keep")])],
            datasets: vec![dataset("Geometry/Other", I32, vec![1], vec![0; 4], vec![])],
            ..File::default()
        };
        let before = crate::h5write::encode(&file);
        let mut river = with_sections();
        river.sections[0].station = "123456789".into();
        let error = append(&mut file, &river).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(error.to_string().contains("field width 8"));
        assert_eq!(file.datasets.len(), 1);
        assert_eq!(crate::h5write::encode(&file), before);

        river.sections[0].station = "120*".into();
        append(&mut file, &river).unwrap();
        assert_eq!(
            file.datasets
                .iter()
                .filter(|d| d.name == "Geometry/River Centerlines/Attributes")
                .count(),
            1
        );
        let table = file
            .datasets
            .iter()
            .find(|d| d.name == "Geometry/Cross Sections/Attributes")
            .unwrap();
        let H5Type::Compound { size, fields } = &table.dtype else {
            panic!("expected the cross-section compound table");
        };
        let offset = fields
            .iter()
            .find(|field| field.name == "RS")
            .unwrap()
            .offset as usize;
        assert_eq!(&table.data[offset..offset + 8], b"120*\0\0\0\0");
        let offset = offset + *size as usize;
        assert_eq!(&table.data[offset..offset + 8], b"90\0\0\0\0\0\0");
    }

    #[test]
    fn both_river_writers_refuse_empty_or_single_point_cut_lines() {
        for points in [0, 1] {
            let mut river = with_sections();
            river.sections[1].cut_line.truncate(points);
            let mut file = File {
                attrs: vec![Attr::text("Title", "Keep")],
                ..File::default()
            };
            let before = crate::h5write::encode(&file);
            for result in [
                append(&mut file, &river),
                append_interpolation_index(&mut file, &river, [0, 1], [0, 1]),
            ] {
                let error = result.unwrap_err();
                assert_eq!(error.kind(), io::ErrorKind::InvalidData);
                assert!(
                    error
                        .to_string()
                        .contains("cut line requires at least two points")
                );
            }
            assert!(file.datasets.is_empty());
            assert_eq!(crate::h5write::encode(&file), before);
        }
    }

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
