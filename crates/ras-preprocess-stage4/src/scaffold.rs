//! Authored two-dimensional tables of a fresh geometry HDF.

use std::io::{self, ErrorKind};

use ras_commander_fast_preprocess_hdf::{
    FLOW_AREAS_GROUP, FLOW_AREAS_TABLE,
    attrs::decode_attributes,
    authored_geometry::{Geometry, Project},
    mesh_handoff::MeshHdf,
    one_d_writeback::FILE_VERSION,
};

use crate::geometry_hdf::mesh_file;
use crate::h5write::{Attr, Dataset, Field, File, H5Type, Storage, Values};

const GEOMETRY: &str = "Geometry";
const F32: H5Type = H5Type::Float { size: 4 };
const F64: H5Type = H5Type::Float { size: 8 };
const I32: H5Type = H5Type::Int {
    size: 4,
    signed: true,
};
const U8: H5Type = H5Type::Int {
    size: 1,
    signed: false,
};

const TOLERANCES: [(&str, &str); 6] = [
    ("Cell Volume Tolerance", "Cell Vol Tol"),
    ("Cell Minimum Area Fraction", "Cell Min Area Fraction"),
    ("Face Profile Tolerance", "Face Profile Tol"),
    ("Face Area Elevation Tolerance", "Face Area Tol"),
    ("Face Area Conveyance Ratio", "Face Conv Ratio"),
    ("Laminar Depth", "Laminar Depth"),
];

fn validate_area_order(authored: &[String], mesh: &[String]) -> io::Result<()> {
    if authored != mesh {
        return Err(invalid("mesh and authored flow area order differs"));
    }
    Ok(())
}

fn perimeters_match(authored: &[[f64; 2]], mesh: &[[f64; 2]]) -> bool {
    // The authored fixed-width decimal coordinates can differ from the
    // binary mesh by a few floating-point roundoff bits.
    let same = |a: [f64; 2], b: [f64; 2]| {
        a.into_iter()
            .zip(b)
            .all(|(x, y)| (x - y).abs() <= 4.0 * f64::EPSILON * x.abs().max(y.abs()).max(1.0))
    };
    let mut rings = [authored, mesh];
    for ring in &mut rings {
        if let [first, .., last] = *ring
            && same(*first, *last)
        {
            *ring = &ring[..ring.len() - 1];
        }
    }
    let [authored, mesh] = rings;
    let n = mesh.len();
    n >= 3
        && authored.len() == n
        && mesh.iter().enumerate().any(|(start, &point)| {
            same(authored[0], point)
                && (authored
                    .iter()
                    .enumerate()
                    .all(|(i, &p)| same(p, mesh[(start + i) % n]))
                    || authored
                        .iter()
                        .enumerate()
                        .all(|(i, &p)| same(p, mesh[(start + n - i) % n])))
        })
}

/// Compile core authored data over validated mesh arrays. Layer and hydraulic
/// products are supplied by the caller before publishing a completed geometry.
pub fn compile(
    project: &Project,
    geometry: &Geometry,
    mesh: &MeshHdf,
    projection: Option<&str>,
) -> io::Result<File> {
    let names: Vec<_> = geometry
        .areas
        .iter()
        .map(|area| area.name.clone())
        .collect();
    validate_area_order(&names, mesh.area_names())?;
    for area in &geometry.areas {
        let perimeter = mesh.perimeter(&area.name).map_err(invalid)?;
        if !perimeters_match(&area.perimeter, &perimeter) {
            return Err(invalid(format!(
                "{:?}: authored perimeter differs from the mesh",
                area.name
            )));
        }
    }
    let mut file = mesh_file(mesh, &names)?;
    file.attrs = vec![
        Attr::text("File Type", "HEC-RAS Results"),
        Attr::text("File Version", FILE_VERSION),
        Attr::text("Units System", project.units.hdf_name()),
    ];
    if let Some(wkt) = projection {
        file.attrs.push(Attr::text("Projection", wkt));
    }
    // The geometry header flag is independently serialized in the 7.0.2 schema.
    file.group_attrs.push((
        GEOMETRY.to_string(),
        vec![
            Attr::text("Title", &geometry.title),
            Attr::text("Version", "1.0.22 (07Apr2026)"),
            Attr::text("SI Units", "False"),
            Attr::numbers(
                "Extents",
                F64,
                4,
                geometry
                    .viewing_extents
                    .iter()
                    .flat_map(|v| v.to_le_bytes())
                    .collect(),
            ),
        ],
    ));
    let mut fields = vec![
        ("Name", 16, H5Type::Str { len: 16 }),
        ("Locked", 1, U8),
        ("Mann", 4, F32),
        ("Multiple Face Mann n", 1, U8),
        ("Composite LC", 1, U8),
    ];
    fields.extend(TOLERANCES.iter().map(|&(_, name)| (name, 4, F32)));
    fields.extend([
        ("Min Face Length Ratio", 4, F32),
        ("Spacing dx", 4, F32),
        ("Spacing dy", 4, F32),
        ("Shift dx", 4, F32),
        ("Shift dy", 4, F32),
        ("Cell Count", 4, I32),
    ]);
    let mut rows = Vec::with_capacity(71 * geometry.areas.len());
    for (area, &count) in geometry.areas.iter().zip(mesh.physical_cells()) {
        let path = format!("{FLOW_AREAS_GROUP}/{}", area.name);
        let group = mesh.geometry().file().group(&path).map_err(invalid)?;
        let attrs = decode_attributes(&group.attributes().map_err(invalid)?);
        let ratio = attrs
            .get("Min Face Length Ratio")
            .and_then(|v| v.as_f64())
            .ok_or_else(|| invalid(format!("{path}: missing Min Face Length Ratio")))?;
        let ratio_f32 = ratio_for_attributes(ratio).ok_or_else(|| {
            invalid(format!(
                "{path}: Min Face Length Ratio is neither a widened f32 nor the native lower bound"
            ))
        })?;
        let (_, attrs) = file
            .group_attrs
            .iter_mut()
            .find(|(name, _)| name == &path)
            .ok_or_else(|| invalid(format!("{path}: missing mesh group")))?;
        attrs.extend([
            scalar("Manning's n", F32, &area.manning.to_le_bytes()),
            scalar(
                "Multiple Face Mann n",
                U8,
                &[u8::from(area.multiple_face_manning)],
            ),
            scalar("Composite LC", U8, &[u8::from(area.composite_land_cover)]),
        ]);
        attrs.extend(
            TOLERANCES
                .iter()
                .zip(area.tolerances)
                .map(|(&(name, _), value)| scalar(name, F32, &value.to_le_bytes())),
        );
        text_field(&mut rows, &area.name, 16)?;
        rows.push(u8::from(area.locked));
        rows.extend(area.manning.to_le_bytes());
        rows.extend([
            u8::from(area.multiple_face_manning),
            u8::from(area.composite_land_cover),
        ]);
        for v in area
            .tolerances
            .into_iter()
            .chain([ratio_f32])
            .chain(area.spacing)
            .chain(area.shift)
        {
            rows.extend(v.to_le_bytes());
        }
        rows.extend(i32::try_from(count).map_err(invalid)?.to_le_bytes());
    }
    file.datasets.push(compound(
        FLOW_AREAS_TABLE,
        &fields,
        geometry.areas.len(),
        rows,
    ));
    if !geometry.breaklines.is_empty() {
        let path = "Geometry/2D Flow Area Break Lines";
        let mut rows = Vec::new();
        for line in &geometry.breaklines {
            text_field(&mut rows, &line.name, 32)?;
            rows.extend(line.near_spacing.to_le_bytes());
            rows.extend(line.far_spacing.to_le_bytes());
            rows.extend(line.near_repeats.to_le_bytes());
            rows.push(u8::from(line.protection_radius));
        }
        file.datasets.push(compound(
            &format!("{path}/Attributes"),
            &[
                ("Name", 32, H5Type::Str { len: 32 }),
                ("Cell Spacing Near", 4, F32),
                ("Cell Spacing Far", 4, F32),
                ("Near Repeats", 4, I32),
                ("Protection Radius", 1, U8),
            ],
            geometry.breaklines.len(),
            rows,
        ));
        lines(
            &mut file,
            path,
            "Polyline",
            geometry
                .breaklines
                .iter()
                .map(|line| line.points.as_slice()),
        )?;
    }
    let imported: Vec<_>;
    let boundary_lines = if geometry.program_version == "5.03" {
        imported = geometry
            .boundary_lines
            .iter()
            .map(|line| {
                let area = geometry
                    .areas
                    .iter()
                    .find(|area| area.name == line.area)
                    .ok_or_else(|| invalid(format!("unknown boundary area {:?}", line.area)))?;
                let mut perimeter = area.perimeter.clone();
                let [x, y] = perimeter[0];
                let winding = perimeter
                    .windows(2)
                    .map(|p| (p[0][0] - x) * (p[1][1] - y) - (p[1][0] - x) * (p[0][1] - y))
                    .sum::<f64>();
                if winding < 0.0 {
                    perimeter.reverse();
                }
                crate::boundary::import_legacy_line(line, &perimeter)
            })
            .collect::<io::Result<_>>()?;
        imported.as_slice()
    } else {
        geometry.boundary_lines.as_slice()
    };
    if !boundary_lines.is_empty() {
        let path = "Geometry/Boundary Condition Lines";
        let mut rows = Vec::new();
        let mut faces = Vec::new();
        for (id, line) in geometry.boundary_lines.iter().enumerate() {
            let index = names
                .iter()
                .position(|name| name == &line.area)
                .ok_or_else(|| invalid(format!("unknown boundary area {:?}", line.area)))?;
            let area = mesh
                .geometry()
                .read_area_parts(
                    Some(&line.area),
                    ras_commander_fast_preprocess_hdf::AreaParts::TOPOLOGY,
                )
                .map_err(invalid)?;
            let (length, boundary) =
                crate::boundary::external_faces(line, &area, mesh.physical_cells()[index])?;
            text_field(&mut rows, &line.name, 32)?;
            text_field(&mut rows, &line.area, 16)?;
            text_field(&mut rows, "External", 8)?;
            rows.extend((length as f32).to_le_bytes());
            for row in boundary {
                faces.extend(
                    [
                        i32::try_from(id).map_err(invalid)?,
                        row.face,
                        row.first,
                        row.last,
                    ]
                    .into_iter()
                    .flat_map(i32::to_le_bytes),
                );
                faces.extend([row.start, row.end].into_iter().flat_map(f32::to_le_bytes));
            }
        }
        file.datasets.push(compound(
            &format!("{path}/Attributes"),
            &[
                ("Name", 32, H5Type::Str { len: 32 }),
                ("SA-2D", 16, H5Type::Str { len: 16 }),
                ("Type", 8, H5Type::Str { len: 8 }),
                ("Length", 4, F32),
            ],
            boundary_lines.len(),
            rows,
        ));
        let count = faces.len() / 24;
        file.datasets.push(compound(
            &format!("{path}/External Faces"),
            &[
                ("BC Line ID", 4, I32),
                ("Face Index", 4, I32),
                ("FP Start Index", 4, I32),
                ("FP End Index", 4, I32),
                ("Station Start", 4, F32),
                ("Station End", 4, F32),
            ],
            count,
            faces,
        ));
        lines(
            &mut file,
            path,
            "Polyline",
            boundary_lines.iter().map(|line| line.points.as_slice()),
        )?;
    }
    Ok(file)
}

pub(crate) fn invalid(message: impl std::fmt::Display) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message.to_string())
}

fn scalar(name: &str, dtype: H5Type, data: &[u8]) -> Attr {
    Attr {
        name: name.to_string(),
        dtype,
        shape: None,
        values: Values::Bytes(data.to_vec()),
    }
}

pub(crate) fn text_field(rows: &mut Vec<u8>, text: &str, width: usize) -> io::Result<()> {
    if !text.is_ascii() || text.len() > width || text.as_bytes().contains(&0) {
        return Err(invalid(format!(
            "text {text:?} exceeds native ASCII field width {width}"
        )));
    }
    rows.extend_from_slice(text.as_bytes());
    rows.resize(rows.len() + width - text.len(), 0);
    Ok(())
}

pub(crate) fn compound(
    path: &str,
    fields: &[(&str, u32, H5Type)],
    count: usize,
    bytes: Vec<u8>,
) -> Dataset {
    let mut size = 0;
    let fields = fields
        .iter()
        .map(|(name, width, dtype)| {
            let offset = size;
            size += width;
            Field {
                name: (*name).to_string(),
                offset,
                dtype: dtype.clone(),
            }
        })
        .collect();
    dataset(
        path,
        H5Type::Compound { size, fields },
        vec![count as u64],
        bytes,
        vec![],
    )
}

pub(crate) fn dataset(
    path: &str,
    dtype: H5Type,
    shape: Vec<u64>,
    data: Vec<u8>,
    attrs: Vec<Attr>,
) -> Dataset {
    Dataset {
        name: path.to_string(),
        dtype,
        shape: Some(shape),
        max_shape: None,
        data,
        fill: vec![],
        storage: Storage::default(),
        attrs,
    }
}

pub(crate) fn column(names: &[&str]) -> Attr {
    let width = names.iter().map(|n| n.len()).max().unwrap_or(1);
    let mut bytes = Vec::with_capacity(width * names.len());
    for &name in names {
        bytes.extend_from_slice(name.as_bytes());
        bytes.resize(bytes.len() + width - name.len(), 0);
    }
    Attr::numbers(
        "Column",
        H5Type::Str { len: width as u32 },
        names.len(),
        bytes,
    )
}

pub(crate) fn lines<'a>(
    file: &mut File,
    path: &str,
    prefix: &str,
    lines: impl Iterator<Item = &'a [[f64; 2]]>,
) -> io::Result<()> {
    let mut info = Vec::new();
    let mut parts = Vec::new();
    let mut points = Vec::new();
    let mut point_start = 0i32;
    let mut part_start = 0i32;
    for line in lines {
        let count = i32::try_from(line.len()).map_err(invalid)?;
        info.extend(
            [point_start, count, part_start, 1]
                .into_iter()
                .flat_map(i32::to_le_bytes),
        );
        parts.extend([0, count].into_iter().flat_map(i32::to_le_bytes));
        points.extend(line.iter().flatten().flat_map(|v| v.to_le_bytes()));
        point_start = point_start
            .checked_add(count)
            .ok_or_else(|| invalid("too many polyline points"))?;
        part_start = part_start
            .checked_add(1)
            .ok_or_else(|| invalid("too many polyline parts"))?;
    }
    file.datasets.extend([
        dataset(
            &format!("{path}/{prefix} Info"),
            I32,
            vec![part_start as u64, 4],
            info,
            vec![
                column(&[
                    "Point Starting Index",
                    "Point Count",
                    "Part Starting Index",
                    "Part Count",
                ]),
                Attr::text("Feature Type", "Polyline"),
                Attr::text("Row", "Feature"),
            ],
        ),
        dataset(
            &format!("{path}/{prefix} Parts"),
            I32,
            vec![part_start as u64, 2],
            parts,
            vec![
                column(&["Point Starting Index", "Point Count"]),
                Attr::text("Row", "Part"),
            ],
        ),
        dataset(
            &format!("{path}/{prefix} Points"),
            F64,
            vec![point_start as u64, 2],
            points,
            vec![column(&["X", "Y"]), Attr::text("Row", "Points")],
        ),
    ]);
    Ok(())
}

fn ratio_for_attributes(ratio: f64) -> Option<f32> {
    let packed = ratio as f32;
    // HEC-RAS stores the lower clamp as a double literal.
    (ratio == 0.05_f64 || f64::from(packed) == ratio).then_some(packed)
}

#[cfg(test)]
mod review_tests {
    use super::*;

    #[test]
    fn accepts_native_face_length_ratio_clamps_and_widened_default() {
        let lower_clamp = f64::from_bits(0x3fa9_9999_9999_999a);
        assert_eq!(ratio_for_attributes(lower_clamp), Some(0.05_f32));
        assert_eq!(ratio_for_attributes(f64::from(0.05_f32)), Some(0.05_f32));
        assert_eq!(ratio_for_attributes(0.25_f64), Some(0.25_f32));
        assert_eq!(ratio_for_attributes(0.07_f64), None);
    }

    #[test]
    fn authored_areas_must_stay_in_mesh_order() {
        let names = ["A".to_string(), "B".to_string()];
        let reversed = ["B".to_string(), "A".to_string()];
        assert!(validate_area_order(&names, &names).is_ok());
        assert!(validate_area_order(&reversed, &names).is_err());
    }

    #[test]
    fn authored_perimeter_matches_only_the_same_ring() {
        let mesh = [[100., 0.], [103., 0.], [102., 2.], [100., 0.]];
        let rotated_reversed = [[103., 0.], [100_f64.next_up(), 0.], [102., 2.]];
        assert!(perimeters_match(&rotated_reversed, &mesh));
        let moved = [[103., 0.], [100.01, 0.], [102., 2.]];
        assert!(!perimeters_match(&moved, &mesh));
    }
}
