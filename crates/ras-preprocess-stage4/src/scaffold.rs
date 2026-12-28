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
    compile_for_release(project, geometry, mesh, projection, false)
}

const LEGACY_66: &str = "HEC-RAS 6.6 September 2024";

/// Compile a 6.6 scaffold over the same validated bare topology. Mesh metadata
/// describes the producer of the topology, never the target geometry format.
pub fn compile_legacy_66(
    project: &Project,
    geometry: &Geometry,
    mesh: &MeshHdf,
    projection: Option<&str>,
) -> io::Result<File> {
    compile_for_release(project, geometry, mesh, projection, true)
}

/// Connection records and solver placeholders must use the scaffold's release.
pub fn is_legacy_66(file: &File) -> bool {
    file.attrs.iter().any(|attr| {
        attr.name == "File Version" &&
            matches!(&attr.values, crate::h5write::Values::Bytes(value) if value == LEGACY_66.as_bytes())
    })
}

fn compile_for_release(
    project: &Project,
    geometry: &Geometry,
    mesh: &MeshHdf,
    projection: Option<&str>,
    legacy: bool,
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
        Attr::text(
            "File Version",
            if legacy { LEGACY_66 } else { FILE_VERSION },
        ),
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
            Attr::text(
                "Version",
                if legacy {
                    "1.0.20 (20Sep2024)"
                } else {
                    "1.0.22 (07Apr2026)"
                },
            ),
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
        let ratio = attrs.get("Min Face Length Ratio").and_then(|v| v.as_f64());
        let ratio_f32 = match ratio {
            Some(r) => ratio_for_attributes(r).ok_or_else(|| {
                invalid(format!(
                    "{path}: Min Face Length Ratio is neither a widened f32 nor the native lower bound"
                ))
            })?,
            None => 0.05f32,
        };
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
    if let Some(envelope) = mesh.standalone_envelope() {
        let expected_units = project.units.hdf_name();
        if envelope.units_system != expected_units {
            return Err(invalid(format!(
                "mesh envelope Units System {:?} differs from authored {:?}",
                envelope.units_system, expected_units
            )));
        }
        let expected_si = expected_units == "SI Units";
        if envelope.si_units != expected_si {
            return Err(invalid(format!(
                "mesh envelope SI Units {} differs from authored {}",
                envelope.si_units, expected_si
            )));
        }
        if envelope.projection.as_deref() != projection {
            return Err(invalid(
                "mesh envelope Projection differs from authored Mapper projection",
            ));
        }
        if envelope.attributes_raw != rows {
            return Err(invalid(
                "mesh envelope 2D Flow Areas/Attributes differs from authored geometry attributes",
            ));
        }
    }
    file.datasets.push(compound(
        FLOW_AREAS_TABLE,
        &fields,
        geometry.areas.len(),
        rows,
    ));
    if !geometry.breaklines.is_empty() {
        let path = "Geometry/2D Flow Area Break Lines";
        let name_width = breakline_name_width(
            legacy,
            geometry.breaklines.iter().map(|line| line.name.len()),
        );
        let width = u32::try_from(name_width).map_err(invalid)?;
        let mut rows = Vec::new();
        for line in &geometry.breaklines {
            text_field(&mut rows, &line.name, name_width)?;
            rows.extend(line.near_spacing.to_le_bytes());
            rows.extend(line.far_spacing.to_le_bytes());
            rows.extend(line.near_repeats.to_le_bytes());
            rows.push(u8::from(line.protection_radius));
        }
        file.datasets.push(compound(
            &format!("{path}/Attributes"),
            &[
                ("Name", width, H5Type::Str { len: width }),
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
    let boundary_lines = if geometry.program_version.starts_with("5.0") {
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
        for (id, line) in boundary_lines.iter().enumerate() {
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
        // The 6.6 importer computes stations on the snapped perimeter. For
        // the qualified 5.06/5.07 text layouts it still writes the original
        // display polyline. The 5.03 import also writes the inserted nodes.
        let polylines = if legacy && matches!(geometry.program_version.as_str(), "5.06" | "5.07") {
            geometry.boundary_lines.as_slice()
        } else {
            boundary_lines
        };
        lines(
            &mut file,
            path,
            "Polyline",
            polylines.iter().map(|line| line.points.as_slice()),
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

// In 6.6 the compound reserves at least 32 bytes and widens to the
// longest authored breakline name. Each record shares the same stride.
fn breakline_name_width(legacy: bool, lengths: impl Iterator<Item = usize>) -> usize {
    if legacy {
        lengths.fold(32, usize::max)
    } else {
        32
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
    fn legacy_breakline_names_expand_without_truncation_or_changing_702() {
        assert_eq!(breakline_name_width(true, [1, 31].into_iter()), 32);
        assert_eq!(breakline_name_width(true, [42, 18, 39].into_iter()), 42);
        assert_eq!(breakline_name_width(false, [42, 18, 39].into_iter()), 32);
    }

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

    fn i32_bytes(values: &[i32]) -> Vec<u8> {
        values.iter().flat_map(|v| v.to_le_bytes()).collect()
    }

    fn f32_bytes(values: &[f32]) -> Vec<u8> {
        values.iter().flat_map(|v| v.to_le_bytes()).collect()
    }

    fn f64_bytes(values: &[f64]) -> Vec<u8> {
        values.iter().flat_map(|v| v.to_le_bytes()).collect()
    }

    fn sample_authored() -> (Project, Geometry) {
        use ras_commander_fast_preprocess_hdf::{
            authored_geometry::{FlowArea, Units},
            regions::TextLandCover,
        };
        use std::collections::BTreeSet;

        let mut geometry_files = BTreeSet::new();
        geometry_files.insert("g01".to_string());
        let project = Project {
            title: "Sample".to_string(),
            units: Units::UsCustomary,
            geometry_files,
        };
        let net_nan = f32::from_bits(0xffc0_0000);
        let geometry = Geometry {
            title: "SampleGeom".to_string(),
            viewing_extents: [0.0, 10.0, 0.0, 10.0],
            program_version: "7.0.2".to_string(),
            areas: vec![FlowArea {
                name: "AreaA".to_string(),
                perimeter_time: "01Jan2026 00:00:00".to_string(),
                perimeter: vec![
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 10.0],
                    [0.0, 10.0],
                    [0.0, 0.0],
                ],
                spacing: [10.0, 10.0],
                shift: [net_nan, net_nan],
                tolerances: [0.01, 0.01, 0.01, 0.01, 0.02, 0.2],
                manning: 0.04,
                multiple_face_manning: false,
                composite_land_cover: false,
                locked: false,
            }],
            breaklines: vec![],
            boundary_lines: vec![],
            connections: vec![],
            land_cover: TextLandCover::default(),
            components: vec![],
        };
        (project, geometry)
    }

    fn sample_attributes_dataset_with_locked(
        name: &str,
        mann: f32,
        cell_count: i32,
        locked: u8,
    ) -> Dataset {
        let mut fields = vec![
            ("Name", 16, H5Type::Str { len: 16 }),
            ("Locked", 1, U8),
            ("Mann", 4, F32),
            ("Multiple Face Mann n", 1, U8),
            ("Composite LC", 1, U8),
        ];
        fields.extend(TOLERANCES.iter().map(|&(_, label)| (label, 4, F32)));
        fields.extend([
            ("Min Face Length Ratio", 4, F32),
            ("Spacing dx", 4, F32),
            ("Spacing dy", 4, F32),
            ("Shift dx", 4, F32),
            ("Shift dy", 4, F32),
            ("Cell Count", 4, I32),
        ]);
        let net_nan = f32::from_bits(0xffc0_0000);
        let mut row = Vec::with_capacity(71);
        text_field(&mut row, name, 16).unwrap();
        row.push(locked);
        row.extend(mann.to_le_bytes());
        row.extend([0, 0]);
        for v in [
            0.01_f32, 0.01, 0.01, 0.01, 0.02, 0.2, 0.05, 10.0, 10.0, net_nan, net_nan,
        ] {
            row.extend(v.to_le_bytes());
        }
        row.extend(cell_count.to_le_bytes());
        compound(FLOW_AREAS_TABLE, &fields, 1, row)
    }

    fn sample_attributes_dataset(name: &str, mann: f32, cell_count: i32) -> Dataset {
        sample_attributes_dataset_with_locked(name, mann, cell_count, 0)
    }

    fn sample_bare_mesh_file() -> File {
        let mut file = File::default();
        let area = format!("{FLOW_AREAS_GROUP}/AreaA");
        file.group_attrs.push((
            area.clone(),
            vec![
                scalar("Cell Average Size", F32, &100.0_f32.to_le_bytes()),
                scalar("Cell Maximum Index", I32, &0_i32.to_le_bytes()),
                scalar("Cell Maximum Size", F32, &100.0_f32.to_le_bytes()),
                scalar("Cell Minimum Size", F32, &100.0_f32.to_le_bytes()),
                Attr::text("Data Date", "01Jan2026 00:00:00"),
                Attr::numbers("Extents", F64, 4, f64_bytes(&[0.0, 10.0, 0.0, 10.0])),
                scalar(
                    "Min Face Length Ratio",
                    F64,
                    &f64::from(0.05_f32).to_le_bytes(),
                ),
                Attr::text("Version", "1.0"),
            ],
        ));
        file.datasets.extend([
            dataset(
                &format!("{FLOW_AREAS_GROUP}/Cell Info"),
                I32,
                vec![1, 2],
                i32_bytes(&[0, 1]),
                vec![],
            ),
            dataset(
                &format!("{FLOW_AREAS_GROUP}/Cell Points"),
                F64,
                vec![1, 2],
                f64_bytes(&[5.0, 5.0]),
                vec![],
            ),
            dataset(
                &format!("{FLOW_AREAS_GROUP}/Polygon Info"),
                I32,
                vec![1, 4],
                i32_bytes(&[0, 5, 0, 1]),
                vec![],
            ),
            dataset(
                &format!("{FLOW_AREAS_GROUP}/Polygon Parts"),
                I32,
                vec![1, 2],
                i32_bytes(&[0, 5]),
                vec![],
            ),
            // Clockwise reverse of CCW Perimeter.
            dataset(
                &format!("{FLOW_AREAS_GROUP}/Polygon Points"),
                F64,
                vec![5, 2],
                f64_bytes(&[0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 10.0, 0.0, 0.0, 0.0]),
                vec![],
            ),
            dataset(
                &format!("{area}/Perimeter"),
                F64,
                vec![5, 2],
                f64_bytes(&[0.0, 0.0, 10.0, 0.0, 10.0, 10.0, 0.0, 10.0, 0.0, 0.0]),
                vec![],
            ),
            dataset(
                &format!("{area}/Cells Center Coordinate"),
                F64,
                vec![5, 2],
                f64_bytes(&[5.0, 5.0, 5.0, 0.0, 10.0, 5.0, 5.0, 10.0, 0.0, 5.0]),
                vec![],
            ),
            dataset(
                &format!("{area}/Cells Face and Orientation Info"),
                I32,
                vec![5, 2],
                i32_bytes(&[0, 4, 4, 1, 5, 1, 6, 1, 7, 1]),
                vec![],
            ),
            dataset(
                &format!("{area}/Cells Face and Orientation Values"),
                I32,
                vec![8, 2],
                i32_bytes(&[0, 1, 1, 1, 2, 1, 3, 1, 0, -1, 1, -1, 2, -1, 3, -1]),
                vec![],
            ),
            dataset(
                &format!("{area}/Cells FacePoint Indexes"),
                I32,
                vec![5, 4],
                i32_bytes(&[
                    0, 1, 2, 3, 1, 0, -1, -1, 2, 1, -1, -1, 3, 2, -1, -1, 0, 3, -1, -1,
                ]),
                vec![],
            ),
            dataset(
                &format!("{area}/FacePoints Coordinate"),
                F64,
                vec![4, 2],
                f64_bytes(&[0.0, 0.0, 10.0, 0.0, 10.0, 10.0, 0.0, 10.0]),
                vec![],
            ),
            dataset(
                &format!("{area}/Faces Cell Indexes"),
                I32,
                vec![4, 2],
                i32_bytes(&[0, 1, 0, 2, 0, 3, 0, 4]),
                vec![],
            ),
            dataset(
                &format!("{area}/Faces FacePoint Indexes"),
                I32,
                vec![4, 2],
                i32_bytes(&[0, 1, 1, 2, 2, 3, 3, 0]),
                vec![],
            ),
            dataset(
                &format!("{area}/Faces NormalUnitVector and Length"),
                F32,
                vec![4, 3],
                f32_bytes(&[
                    0.0, -1.0, 10.0, 1.0, 0.0, 10.0, 0.0, 1.0, 10.0, -1.0, 0.0, 10.0,
                ]),
                vec![],
            ),
            dataset(
                &format!("{area}/Faces Perimeter Info"),
                I32,
                vec![4, 2],
                i32_bytes(&[0, 0, 0, 0, 0, 0, 0, 0]),
                vec![],
            ),
            dataset(
                &format!("{area}/Faces Perimeter Values"),
                F64,
                vec![0, 0],
                vec![],
                vec![],
            ),
            dataset(
                &format!("{area}/FacePoints Cell Info"),
                I32,
                vec![4, 2],
                i32_bytes(&[0, 3, 3, 3, 6, 3, 9, 3]),
                vec![],
            ),
            dataset(
                &format!("{area}/FacePoints Cell Index Values"),
                I32,
                vec![12],
                i32_bytes(&[0, 1, 4, 0, 1, 2, 0, 2, 3, 0, 3, 4]),
                vec![],
            ),
            dataset(
                &format!("{area}/FacePoints Face and Orientation Info"),
                I32,
                vec![4, 2],
                i32_bytes(&[0, 2, 2, 2, 4, 2, 6, 2]),
                vec![],
            ),
            dataset(
                &format!("{area}/FacePoints Face and Orientation Values"),
                I32,
                vec![8, 2],
                i32_bytes(&[0, 1, 3, -1, 1, 1, 0, -1, 2, 1, 1, -1, 3, 1, 2, -1]),
                vec![],
            ),
            dataset(
                &format!("{area}/FacePoints Is Perimeter"),
                I32,
                vec![4],
                i32_bytes(&[-1, -1, -1, -1]),
                vec![],
            ),
        ]);
        file
    }

    fn sample_standalone_mesh_file(projection: Option<&str>) -> File {
        let mut file = sample_bare_mesh_file();
        file.attrs = vec![
            Attr::text("File Type", "HEC-RAS Results"),
            Attr::text("File Version", FILE_VERSION),
            Attr::text("Units System", "US Customary"),
            Attr::text(
                "ras-commander-fast-mesh Writer",
                "ras-commander-fast-mesh 0.1.1",
            ),
        ];
        if let Some(wkt) = projection {
            file.attrs.push(Attr::text("Projection", wkt));
        }
        file.group_attrs.push((
            GEOMETRY.to_string(),
            vec![
                Attr::text("SI Units", "False"),
                Attr::numbers("Extents", F64, 4, f64_bytes(&[0.0, 10.0, 0.0, 10.0])),
            ],
        ));
        file.datasets
            .push(sample_attributes_dataset("AreaA", 0.04, 1));
        file
    }

    fn run_compile(
        mesh_file: &File,
        project: &Project,
        geometry: &Geometry,
        projection: Option<&str>,
    ) -> Result<File, String> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let id = COUNTER.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "fp-step4-envelope-{}-{id}.mesh.hdf",
            std::process::id()
        ));
        std::fs::write(&path, crate::h5write::encode(mesh_file)).map_err(|e| e.to_string())?;
        let names = vec!["AreaA".to_string()];
        let result = MeshHdf::open_native_702(&path, &names)
            .map_err(|e| format!("{e:#}"))
            .and_then(|mesh| {
                compile(project, geometry, &mesh, projection).map_err(|e| e.to_string())
            });
        let _ = std::fs::remove_file(&path);
        result
    }

    #[test]
    fn bare_c1_and_standalone_fast_mesh_envelopes_compile_cleanly() {
        let (project, geometry) = sample_authored();
        let wkt = r#"PROJCS["Sample",UNIT["Foot_US",0.3048006096012192]]"#;

        let bare = sample_bare_mesh_file();
        let out_bare = run_compile(&bare, &project, &geometry, Some(wkt)).unwrap();
        assert_eq!(
            out_bare
                .datasets
                .iter()
                .filter(|d| d.name == FLOW_AREAS_TABLE)
                .count(),
            1
        );

        let standalone = sample_standalone_mesh_file(Some(wkt));
        let out_standalone = run_compile(&standalone, &project, &geometry, Some(wkt)).unwrap();
        assert_eq!(
            out_standalone
                .datasets
                .iter()
                .filter(|d| d.name == FLOW_AREAS_TABLE)
                .count(),
            1
        );

        let standalone_no_proj = sample_standalone_mesh_file(None);
        run_compile(&standalone_no_proj, &project, &geometry, None).unwrap();
    }

    #[test]
    fn standalone_mesh_envelope_refuses_every_mutated_missing_or_extra_item() {
        let (project, geometry) = sample_authored();
        let wkt = r#"PROJCS["Sample",UNIT["Foot_US",0.3048006096012192]]"#;

        type MutationCase = (&'static str, &'static str, Box<dyn FnOnce(&mut File)>);
        let cases: Vec<MutationCase> = vec![
            // Item 1: File Type
            (
                "mutated File Type",
                "File Type",
                Box::new(|f| {
                    f.attrs.retain(|a| a.name != "File Type");
                    f.attrs.push(Attr::text("File Type", "Other"));
                }),
            ),
            (
                "missing File Type",
                "File Type",
                Box::new(|f| f.attrs.retain(|a| a.name != "File Type")),
            ),
            // Item 2: File Version
            (
                "mutated File Version",
                "--profile hec702-exact",
                Box::new(|f| {
                    f.attrs.retain(|a| a.name != "File Version");
                    f.attrs
                        .push(Attr::text("File Version", "HEC-RAS 7.0.1 June 2026"));
                }),
            ),
            (
                "missing File Version",
                "File Version",
                Box::new(|f| f.attrs.retain(|a| a.name != "File Version")),
            ),
            // Item 3: Units System
            (
                "invalid Units System",
                "Units System",
                Box::new(|f| {
                    f.attrs.retain(|a| a.name != "Units System");
                    f.attrs.push(Attr::text("Units System", "Metric"));
                }),
            ),
            (
                "mismatched Units System vs authored project",
                "Units System",
                Box::new(|f| {
                    f.attrs.retain(|a| a.name != "Units System");
                    f.attrs.push(Attr::text("Units System", "SI Units"));
                    let (_, ga) = f
                        .group_attrs
                        .iter_mut()
                        .find(|(p, _)| p == GEOMETRY)
                        .unwrap();
                    ga.retain(|a| a.name != "SI Units");
                    ga.push(Attr::text("SI Units", "True"));
                }),
            ),
            // Item 4: Projection
            (
                "mutated Projection",
                "Projection",
                Box::new(|f| {
                    f.attrs.retain(|a| a.name != "Projection");
                    f.attrs.push(Attr::text("Projection", "PROJCS[\"Other\"]"));
                }),
            ),
            (
                "missing Projection when authored has one",
                "Projection",
                Box::new(|f| f.attrs.retain(|a| a.name != "Projection")),
            ),
            // Item 5: Writer
            (
                "mutated Writer",
                "ras-commander-fast-mesh Writer",
                Box::new(|f| {
                    f.attrs
                        .retain(|a| a.name != "ras-commander-fast-mesh Writer");
                    f.attrs
                        .push(Attr::text("ras-commander-fast-mesh Writer", "unknown 1.0"));
                }),
            ),
            (
                "missing Writer",
                "ras-commander-fast-mesh Writer",
                Box::new(|f| {
                    f.attrs
                        .retain(|a| a.name != "ras-commander-fast-mesh Writer")
                }),
            ),
            // Item 6: /Geometry@SI Units
            (
                "inconsistent SI Units",
                "SI Units",
                Box::new(|f| {
                    let (_, ga) = f
                        .group_attrs
                        .iter_mut()
                        .find(|(p, _)| p == GEOMETRY)
                        .unwrap();
                    ga.retain(|a| a.name != "SI Units");
                    ga.push(Attr::text("SI Units", "True"));
                }),
            ),
            (
                "missing SI Units",
                "SI Units",
                Box::new(|f| {
                    let (_, ga) = f
                        .group_attrs
                        .iter_mut()
                        .find(|(p, _)| p == GEOMETRY)
                        .unwrap();
                    ga.retain(|a| a.name != "SI Units");
                }),
            ),
            // Item 7: /Geometry@Extents
            (
                "mutated Extents by 1 ULP",
                "Extents",
                Box::new(|f| {
                    let (_, ga) = f
                        .group_attrs
                        .iter_mut()
                        .find(|(p, _)| p == GEOMETRY)
                        .unwrap();
                    ga.retain(|a| a.name != "Extents");
                    ga.push(Attr::numbers(
                        "Extents",
                        F64,
                        4,
                        f64_bytes(&[0.0, 10.0_f64.next_up(), 0.0, 10.0]),
                    ));
                }),
            ),
            (
                "missing Extents",
                "Extents",
                Box::new(|f| {
                    let (_, ga) = f
                        .group_attrs
                        .iter_mut()
                        .find(|(p, _)| p == GEOMETRY)
                        .unwrap();
                    ga.retain(|a| a.name != "Extents");
                }),
            ),
            // Item 8: /Geometry/2D Flow Areas/Attributes
            (
                "mutated Attributes Mann value",
                "Attributes",
                Box::new(|f| {
                    f.datasets.retain(|d| d.name != FLOW_AREAS_TABLE);
                    f.datasets.push(sample_attributes_dataset("AreaA", 0.05, 1));
                }),
            ),
            (
                "mutated Attributes Cell Count",
                "Attributes",
                Box::new(|f| {
                    f.datasets.retain(|d| d.name != FLOW_AREAS_TABLE);
                    f.datasets.push(sample_attributes_dataset("AreaA", 0.04, 2));
                }),
            ),
            (
                "Attributes with unexpected dataset attribute",
                "Attributes",
                Box::new(|f| {
                    let ds = f
                        .datasets
                        .iter_mut()
                        .find(|d| d.name == FLOW_AREAS_TABLE)
                        .unwrap();
                    ds.attrs.push(Attr::text("Row", "Area"));
                }),
            ),
            (
                "missing Attributes dataset in standalone envelope",
                "missing or unexpected mesh groups/datasets",
                Box::new(|f| f.datasets.retain(|d| d.name != FLOW_AREAS_TABLE)),
            ),
            // Extra attributes on root or /Geometry
            (
                "unexpected root attribute",
                "unexpected attribute",
                Box::new(|f| f.attrs.push(Attr::text("Extra", "1"))),
            ),
            (
                "unexpected /Geometry attribute",
                "unexpected attribute",
                Box::new(|f| {
                    let (_, ga) = f
                        .group_attrs
                        .iter_mut()
                        .find(|(p, _)| p == GEOMETRY)
                        .unwrap();
                    ga.push(Attr::text("Title", "Forbidden"));
                }),
            ),
        ];

        for (label, expected_err, mutate) in cases {
            let mut mesh_file = sample_standalone_mesh_file(Some(wkt));
            mutate(&mut mesh_file);
            let err = run_compile(&mesh_file, &project, &geometry, Some(wkt))
                .expect_err(&format!("expected refusal for {label}"));
            assert!(
                err.contains(expected_err),
                "{label}: expected error containing {expected_err:?}, got {err:?}"
            );
        }

        // Unexpected Projection when authored has None.
        let with_proj = sample_standalone_mesh_file(Some(wkt));
        let err = run_compile(&with_proj, &project, &geometry, None).unwrap_err();
        assert!(err.contains("Projection"), "unexpected err: {err}");

        // Partial bare C1 handoff carrying only Attributes must refuse.
        let mut bare_with_attrs = sample_bare_mesh_file();
        bare_with_attrs
            .datasets
            .push(sample_attributes_dataset("AreaA", 0.04, 1));
        let err = run_compile(&bare_with_attrs, &project, &geometry, Some(wkt)).unwrap_err();
        assert!(err.contains("File Type"), "unexpected err: {err}");
    }

    #[test]
    fn locked_2d_area_matches_locked_standalone_fast_mesh_envelope() {
        let (project, mut geometry) = sample_authored();
        let wkt = r#"PROJCS["Sample",UNIT["Foot_US",0.3048006096012192]]"#;

        let mut locked_mesh = sample_standalone_mesh_file(Some(wkt));
        locked_mesh.datasets.retain(|d| d.name != FLOW_AREAS_TABLE);
        locked_mesh
            .datasets
            .push(sample_attributes_dataset_with_locked("AreaA", 0.04, 1, 1));

        // Unlocked authored text against a locked mesh envelope must still refuse.
        let err = run_compile(&locked_mesh, &project, &geometry, Some(wkt)).unwrap_err();
        assert!(
            err.contains("2D Flow Areas/Attributes differs from authored geometry attributes"),
            "unexpected err: {err}"
        );

        // Authored text carrying `2D Locked=-1` matches the locked mesh envelope.
        let parsed = ras_commander_fast_preprocess_hdf::authored_geometry::Geometry::parse(
            "\
Geom Title=SampleGeom
Program Version=7.0.2
Viewing Rectangle= 0 , 10 , 10 , 0
Storage Area=AreaA          ,5,5
Storage Area Is2D=-1
Storage Area 2D PointsPerimeterTime=01Jan2026 00:00:00
Storage Area Point Generation Data= , , 10, 10
Storage Area Mannings=0.04
2D Locked=-1
Storage Area Surface Line= 5
               0               0              10               0
              10              10               0              10
               0               0
",
            ras_commander_fast_preprocess_hdf::authored_geometry::Units::UsCustomary,
        )
        .unwrap();
        assert!(parsed.areas[0].locked);
        geometry.areas[0].locked = parsed.areas[0].locked;
        run_compile(&locked_mesh, &project, &geometry, Some(wkt)).unwrap();
    }
}
