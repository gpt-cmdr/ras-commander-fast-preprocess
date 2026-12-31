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

fn cell_points_match(authored: &[[f64; 2]], mesh: &[[f64; 2]]) -> bool {
    // Fixed-width 16-character coordinates in `.g##` text round cell seed points
    // to ~14-15 significant digits (~1e-6 ft on 1e7 state-plane coordinates).
    let same = |a: [f64; 2], b: [f64; 2]| {
        a.into_iter()
            .zip(b)
            .all(|(x, y)| (x - y).abs() <= (1e-12 * x.abs().max(y.abs())).max(1e-6))
    };
    authored.len() == mesh.len() && authored.iter().zip(mesh).all(|(&a, &b)| same(a, b))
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
    for (index, area) in geometry.areas.iter().enumerate() {
        let perimeter = mesh.perimeter(&area.name).map_err(invalid)?;
        if !perimeters_match(&area.perimeter, &perimeter) {
            return Err(invalid(format!(
                "{:?}: authored perimeter differs from the mesh",
                area.name
            )));
        }
        if let Some(authored_points) = area.cell_points.as_deref() {
            let mesh_points = mesh.cell_points(index).map_err(invalid)?;
            if !cell_points_match(authored_points, &mesh_points) {
                return Err(invalid(format!(
                    "{:?}: authored Storage Area 2D Points ({} points) differ from mesh Cell Points ({} points)",
                    area.name,
                    authored_points.len(),
                    mesh_points.len(),
                )));
            }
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
        validate_standalone_attributes(&envelope.attributes_raw, &rows, &geometry.areas)?;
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
                match crate::boundary::classify_boundary_line(line, &perimeter)? {
                    crate::boundary::BoundaryKind::Internal => Ok(
                        ras_commander_fast_preprocess_hdf::authored_geometry::BoundaryLine {
                            name: line.name.clone(),
                            area: line.area.clone(),
                            points: line.points.clone(),
                        },
                    ),
                    crate::boundary::BoundaryKind::External => {
                        crate::boundary::import_legacy_line(line, &perimeter)
                    }
                }
            })
            .collect::<io::Result<_>>()?;
        imported.as_slice()
    } else {
        geometry.boundary_lines.as_slice()
    };
    if !boundary_lines.is_empty() {
        let path = "Geometry/Boundary Condition Lines";
        let mut rows = Vec::new();
        let mut external_faces = Vec::new();
        let mut internal_cells = Vec::new();
        let mut internal_faces = Vec::new();
        type AreaBoundaryCacheEntry = (
            ras_commander_fast_preprocess_hdf::Area2D,
            Vec<[f64; 2]>,
            ras_commander_fast_preprocess_hdf::PackedTable<i32, 2>,
        );
        let mut area_cache: std::collections::HashMap<usize, AreaBoundaryCacheEntry> =
            std::collections::HashMap::new();
        type FaceCoverageMap = std::collections::HashMap<(usize, i32), Vec<(i32, f64, f64)>>;
        let mut used_external_faces: FaceCoverageMap = std::collections::HashMap::new();
        let mut used_internal_faces: std::collections::HashMap<(usize, i32), String> =
            std::collections::HashMap::new();

        for (id, line) in boundary_lines.iter().enumerate() {
            let index = names
                .iter()
                .position(|name| name == &line.area)
                .ok_or_else(|| invalid(format!("unknown boundary area {:?}", line.area)))?;
            let (area, perimeter, fp_faces) = match area_cache.entry(index) {
                std::collections::hash_map::Entry::Occupied(entry) => entry.into_mut(),
                std::collections::hash_map::Entry::Vacant(entry) => {
                    let area = mesh
                        .geometry()
                        .read_area_parts(
                            Some(&line.area),
                            ras_commander_fast_preprocess_hdf::AreaParts::TOPOLOGY,
                        )
                        .map_err(invalid)?;
                    let perimeter = mesh.perimeter(&line.area).map_err(invalid)?;
                    let fp_faces = mesh
                        .facepoints_face_and_orientation(&line.area)
                        .map_err(invalid)?;
                    entry.insert((area, perimeter, fp_faces))
                }
            };
            let compiled = crate::boundary::compile_boundary_line(
                line,
                perimeter,
                area,
                mesh.physical_cells()[index],
                fp_faces,
            )?;
            let line_id = i32::try_from(id).map_err(invalid)?;
            text_field(&mut rows, &line.name, 32)?;
            text_field(&mut rows, &line.area, 16)?;
            text_field(&mut rows, compiled.kind.as_hdf_type(), 8)?;
            rows.extend((compiled.length as f32).to_le_bytes());

            for row in compiled.external_faces {
                let face_fps = usize::try_from(row.face)
                    .ok()
                    .and_then(|fi| area.faces_facepoint_indexes.get(fi))
                    .copied()
                    .ok_or_else(|| {
                        invalid(format!(
                            "external boundary face {} out of range for area {:?}",
                            row.face, line.area
                        ))
                    })?;
                if let Some((u0, u1)) = covered_face_interval(&row, compiled.length, face_fps) {
                    let face_len = row.station_end - row.station_start;
                    let tol = 1e-9 * face_len.max(compiled.length).max(1.0);
                    let seen_face = used_external_faces.entry((index, row.face)).or_default();
                    if seen_face.iter().any(|&(other_id, o0, o1)| {
                        other_id != line_id && u0.max(o0) + tol < u1.min(o1)
                    }) {
                        return Err(invalid(format!(
                            "external boundary condition line {:?} overlaps face {} already bound to another external boundary condition line in area {:?}",
                            line.name, row.face, line.area
                        )));
                    }
                    if let Some(internal_name) = used_internal_faces.get(&(index, row.face)) {
                        return Err(invalid(format!(
                            "external boundary condition line {:?} shares face {} with internal boundary condition line {:?} in area {:?}",
                            line.name, row.face, internal_name, line.area
                        )));
                    }
                    seen_face.push((line_id, u0, u1));
                }
                external_faces.extend(
                    [line_id, row.face, row.first, row.last]
                        .into_iter()
                        .flat_map(i32::to_le_bytes),
                );
                external_faces.extend([row.start, row.end].into_iter().flat_map(f32::to_le_bytes));
            }
            for row in compiled.internal_cells {
                internal_cells.extend([line_id, row.cell].into_iter().flat_map(i32::to_le_bytes));
                internal_cells.extend([row.start, row.end].into_iter().flat_map(f32::to_le_bytes));
            }
            let physical = mesh.physical_cells()[index];
            let face_cells = area.faces_cell_indexes.as_deref().ok_or_else(|| {
                invalid(format!(
                    "missing Faces Cell Indexes for area {:?}",
                    line.area
                ))
            })?;
            for row in compiled.internal_faces {
                let Some(&[c0, c1]) = usize::try_from(row.face)
                    .ok()
                    .and_then(|fi| face_cells.get(fi))
                else {
                    return Err(invalid(format!(
                        "internal boundary face {} out of range for area {:?}",
                        row.face, line.area
                    )));
                };
                if c0 < 0
                    || (c0 as usize) >= physical
                    || c1 < 0
                    || (c1 as usize) >= physical
                    || c0 == c1
                {
                    return Err(invalid(format!(
                        "internal boundary condition line {:?} uses perimeter face {} in area {:?}",
                        line.name, row.face, line.area
                    )));
                }
                if used_external_faces.contains_key(&(index, row.face)) {
                    return Err(invalid(format!(
                        "internal boundary condition line {:?} shares face {} already bound to an external boundary condition line in area {:?}",
                        line.name, row.face, line.area
                    )));
                }
                used_internal_faces
                    .entry((index, row.face))
                    .or_insert_with(|| line.name.clone());
                internal_faces.extend(
                    [line_id, row.face, row.first, row.last]
                        .into_iter()
                        .flat_map(i32::to_le_bytes),
                );
                internal_faces.extend([row.start, row.end].into_iter().flat_map(f32::to_le_bytes));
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
        let face_fields = [
            ("BC Line ID", 4, I32),
            ("Face Index", 4, I32),
            ("FP Start Index", 4, I32),
            ("FP End Index", 4, I32),
            ("Station Start", 4, F32),
            ("Station End", 4, F32),
        ];
        if !external_faces.is_empty() {
            let count = external_faces.len() / 24;
            file.datasets.push(compound(
                &format!("{path}/External Faces"),
                &face_fields,
                count,
                external_faces,
            ));
        }
        if !internal_cells.is_empty() {
            let count = internal_cells.len() / 16;
            file.datasets.push(compound(
                &format!("{path}/Internal Cells"),
                &[
                    ("BC Line ID", 4, I32),
                    ("Cell Index", 4, I32),
                    ("Station Start", 4, F32),
                    ("Station End", 4, F32),
                ],
                count,
                internal_cells,
            ));
        }
        if !internal_faces.is_empty() {
            let count = internal_faces.len() / 24;
            file.datasets.push(compound(
                &format!("{path}/Internal Faces"),
                &face_fields,
                count,
                internal_faces,
            ));
        }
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

/// Convert an external boundary row's covered station span within `[0, line_len]`
/// into the face's canonical `[0, face_len]` coordinate (`fp_a -> fp_b`). Returns
/// `None` when the row covers zero positive length on the boundary line.
fn covered_face_interval(
    row: &crate::boundary::FaceRow,
    line_len: f64,
    face_fps: [i32; 2],
) -> Option<(f64, f64)> {
    let s0 = row.station_start;
    let s1 = row.station_end;
    let face_len = s1 - s0;
    if !face_len.is_finite() || face_len <= 0.0 || !line_len.is_finite() || line_len <= 0.0 {
        return None;
    }
    let tol = 1e-9 * face_len.max(line_len).max(1.0);
    let c0 = s0.max(0.0);
    let c1 = s1.min(line_len);
    if c1 - c0 <= tol {
        return None;
    }
    let (u0, u1) = if row.first == face_fps[0] && row.last == face_fps[1] {
        (
            (c0 - s0).clamp(0.0, face_len),
            (c1 - s0).clamp(0.0, face_len),
        )
    } else {
        (
            (s1 - c1).clamp(0.0, face_len),
            (s1 - c0).clamp(0.0, face_len),
        )
    };
    (u1 - u0 > tol).then_some((u0, u1))
}

fn validate_standalone_attributes(
    envelope_raw: &[u8],
    authored_raw: &[u8],
    areas: &[ras_commander_fast_preprocess_hdf::authored_geometry::FlowArea],
) -> io::Result<()> {
    const ROW_BYTES: usize = 71;
    const LOCKED_OFFSET: usize = 16;
    if envelope_raw.len() != authored_raw.len() || envelope_raw.len() != areas.len() * ROW_BYTES {
        return Err(invalid(
            "mesh envelope 2D Flow Areas/Attributes differs from authored geometry attributes",
        ));
    }
    for (area, (env_row, auth_row)) in areas.iter().zip(
        envelope_raw
            .as_chunks::<ROW_BYTES>()
            .0
            .iter()
            .zip(authored_raw.as_chunks::<ROW_BYTES>().0.iter()),
    ) {
        let non_locked_matches = env_row[..LOCKED_OFFSET] == auth_row[..LOCKED_OFFSET]
            && env_row[LOCKED_OFFSET + 1..] == auth_row[LOCKED_OFFSET + 1..];
        if !non_locked_matches {
            return Err(invalid(
                "mesh envelope 2D Flow Areas/Attributes differs from authored geometry attributes",
            ));
        }
        let env_locked = env_row[LOCKED_OFFSET];
        let auth_locked = auth_row[LOCKED_OFFSET];
        match (env_locked, auth_locked) {
            (0, 0) | (1, 1) => {}
            // Older `fast-mesh 0.2.0` standalone envelopes may carry Locked=1 to
            // protect the generated mesh from regeneration. When every other attribute
            // matches identically, accept that harmless lock flag and honor authored Locked=0.
            (1, 0) => {}
            (0, 1) => {
                return Err(invalid(format!(
                    "mesh envelope 2D Flow Areas/Attributes differs from authored geometry attributes: area {:?} is locked in authored geometry (2D Locked=-1) but unlocked in mesh envelope",
                    area.name
                )));
            }
            _ => {
                return Err(invalid(format!(
                    "mesh envelope 2D Flow Areas/Attributes has invalid Locked value {env_locked} for area {:?}",
                    area.name
                )));
            }
        }
    }
    Ok(())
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
                cell_points: None,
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

        // Unlocked authored text against a default-locked standalone fast-mesh envelope
        // succeeds when all other attributes match, honoring authored Locked=0 in output.
        let compiled_unlocked = run_compile(&locked_mesh, &project, &geometry, Some(wkt)).unwrap();
        let attrs_ds = compiled_unlocked
            .datasets
            .iter()
            .find(|d| d.name == FLOW_AREAS_TABLE)
            .unwrap();
        assert_eq!(attrs_ds.data[16], 0, "must honor authored Locked=0");

        // Real attribute mismatch (Mann differs) on a locked mesh envelope must still refuse.
        let mut bad_mann_mesh = sample_standalone_mesh_file(Some(wkt));
        bad_mann_mesh
            .datasets
            .retain(|d| d.name != FLOW_AREAS_TABLE);
        bad_mann_mesh
            .datasets
            .push(sample_attributes_dataset_with_locked("AreaA", 0.05, 1, 1));
        let err = run_compile(&bad_mann_mesh, &project, &geometry, Some(wkt)).unwrap_err();
        assert!(
            err.contains("2D Flow Areas/Attributes differs from authored geometry attributes"),
            "unexpected err: {err}"
        );

        // Invalid Locked byte (>1) must refuse.
        let mut bad_lock_mesh = sample_standalone_mesh_file(Some(wkt));
        bad_lock_mesh
            .datasets
            .retain(|d| d.name != FLOW_AREAS_TABLE);
        bad_lock_mesh
            .datasets
            .push(sample_attributes_dataset_with_locked("AreaA", 0.04, 1, 2));
        let err = run_compile(&bad_lock_mesh, &project, &geometry, Some(wkt)).unwrap_err();
        assert!(
            err.contains("invalid Locked value"),
            "unexpected err: {err}"
        );

        // Authored text carrying `2D Locked=-1` matches the locked mesh envelope and writes Locked=1.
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
        let compiled_locked = run_compile(&locked_mesh, &project, &geometry, Some(wkt)).unwrap();
        let attrs_ds = compiled_locked
            .datasets
            .iter()
            .find(|d| d.name == FLOW_AREAS_TABLE)
            .unwrap();
        assert_eq!(attrs_ds.data[16], 1, "must honor authored Locked=1");

        // Authored `2D Locked=-1` against an unlocked mesh envelope must refuse.
        let unlocked_mesh = sample_standalone_mesh_file(Some(wkt));
        let err = run_compile(&unlocked_mesh, &project, &geometry, Some(wkt)).unwrap_err();
        assert!(
            err.contains("locked in authored geometry"),
            "unexpected err: {err}"
        );
    }

    fn sample_3x3_bare_mesh_and_authored() -> (File, Project, Geometry) {
        use ras_commander_fast_preprocess_hdf::{
            authored_geometry::{FlowArea, Units},
            regions::TextLandCover,
        };
        use std::collections::BTreeSet;

        let mut geometry_files = BTreeSet::new();
        geometry_files.insert("g01".to_string());
        let project = Project {
            title: "Grid3x3".to_string(),
            units: Units::UsCustomary,
            geometry_files,
        };
        let net_nan = f32::from_bits(0xffc0_0000);
        let perimeter = vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, 0.0],
            [30.0, 0.0],
            [30.0, 10.0],
            [30.0, 20.0],
            [30.0, 30.0],
            [20.0, 30.0],
            [10.0, 30.0],
            [0.0, 30.0],
            [0.0, 20.0],
            [0.0, 10.0],
            [0.0, 0.0],
        ];
        let geometry = Geometry {
            title: "Grid3x3Geom".to_string(),
            viewing_extents: [0.0, 30.0, 0.0, 30.0],
            program_version: "7.0.2".to_string(),
            areas: vec![FlowArea {
                name: "AreaA".to_string(),
                perimeter_time: "01Jan2026 00:00:00".to_string(),
                perimeter: perimeter.clone(),
                cell_points: None,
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

        let fp_idx = |ix: usize, iy: usize| -> i32 { (iy * 4 + ix) as i32 };
        let cell_idx = |cx: usize, cy: usize| -> i32 { (cy * 3 + cx) as i32 };

        let mut fp_coords = Vec::new();
        let mut fp_is_perim = Vec::new();
        for iy in 0..=3 {
            for ix in 0..=3 {
                fp_coords.push([10.0 * ix as f64, 10.0 * iy as f64]);
                fp_is_perim.push(if ix == 0 || ix == 3 || iy == 0 || iy == 3 {
                    -1
                } else {
                    0
                });
            }
        }

        let mut cell_centers = Vec::new();
        for cy in 0..3 {
            for cx in 0..3 {
                cell_centers.push([10.0 * cx as f64 + 5.0, 10.0 * cy as f64 + 5.0]);
            }
        }

        let mut face_fps: Vec<[i32; 2]> = Vec::new();
        let mut face_cells: Vec<[i32; 2]> = Vec::new();
        let mut face_normals: Vec<[f32; 3]> = Vec::new();
        let mut h_face = [[0usize; 3]; 4];
        let mut v_face = [[0usize; 4]; 3];

        // Horizontal faces.
        for (iy, row) in h_face.iter_mut().enumerate() {
            for (ix, slot) in row.iter_mut().enumerate() {
                let f = face_fps.len();
                *slot = f;
                if iy == 0 {
                    let ghost = cell_centers.len() as i32;
                    cell_centers.push([10.0 * ix as f64 + 5.0, 0.0]);
                    face_fps.push([fp_idx(ix, 0), fp_idx(ix + 1, 0)]);
                    face_cells.push([cell_idx(ix, 0), ghost]);
                    face_normals.push([0.0, -1.0, 10.0]);
                } else if iy == 3 {
                    let ghost = cell_centers.len() as i32;
                    cell_centers.push([10.0 * ix as f64 + 5.0, 30.0]);
                    face_fps.push([fp_idx(ix + 1, 3), fp_idx(ix, 3)]);
                    face_cells.push([cell_idx(ix, 2), ghost]);
                    face_normals.push([0.0, 1.0, 10.0]);
                } else {
                    face_fps.push([fp_idx(ix, iy), fp_idx(ix + 1, iy)]);
                    face_cells.push([cell_idx(ix, iy), cell_idx(ix, iy - 1)]);
                    face_normals.push([0.0, -1.0, 10.0]);
                }
            }
        }
        // Vertical faces.
        for (iy, row) in v_face.iter_mut().enumerate() {
            for (ix, slot) in row.iter_mut().enumerate() {
                let f = face_fps.len();
                *slot = f;
                if ix == 0 {
                    let ghost = cell_centers.len() as i32;
                    cell_centers.push([0.0, 10.0 * iy as f64 + 5.0]);
                    face_fps.push([fp_idx(0, iy + 1), fp_idx(0, iy)]);
                    face_cells.push([cell_idx(0, iy), ghost]);
                    face_normals.push([-1.0, 0.0, 10.0]);
                } else if ix == 3 {
                    let ghost = cell_centers.len() as i32;
                    cell_centers.push([30.0, 10.0 * iy as f64 + 5.0]);
                    face_fps.push([fp_idx(3, iy), fp_idx(3, iy + 1)]);
                    face_cells.push([cell_idx(2, iy), ghost]);
                    face_normals.push([1.0, 0.0, 10.0]);
                } else {
                    face_fps.push([fp_idx(ix, iy), fp_idx(ix, iy + 1)]);
                    face_cells.push([cell_idx(ix - 1, iy), cell_idx(ix, iy)]);
                    face_normals.push([1.0, 0.0, 10.0]);
                }
            }
        }

        let total_cells = cell_centers.len();
        let mut cell_face_info = Vec::with_capacity(total_cells * 2);
        let mut cell_face_vals = Vec::new();
        let mut cell_fp_idx = Vec::with_capacity(total_cells * 4);
        for cy in 0..3 {
            for cx in 0..3 {
                let start = (cell_face_vals.len() / 2) as i32;
                let bot = h_face[cy][cx] as i32;
                let right = v_face[cy][cx + 1] as i32;
                let top = h_face[cy + 1][cx] as i32;
                let left = v_face[cy][cx] as i32;
                let top_orient = if cy == 2 { 1 } else { -1 };
                let left_orient = if cx == 0 { 1 } else { -1 };
                cell_face_vals.extend_from_slice(&[
                    bot,
                    1,
                    right,
                    1,
                    top,
                    top_orient,
                    left,
                    left_orient,
                ]);
                cell_face_info.extend_from_slice(&[start, 4]);
                cell_fp_idx.extend_from_slice(&[
                    fp_idx(cx, cy),
                    fp_idx(cx + 1, cy),
                    fp_idx(cx + 1, cy + 1),
                    fp_idx(cx, cy + 1),
                ]);
            }
        }
        for ghost in 9..total_cells {
            let f = face_cells
                .iter()
                .position(|&[_, r]| r as usize == ghost)
                .unwrap();
            let start = (cell_face_vals.len() / 2) as i32;
            cell_face_vals.extend_from_slice(&[f as i32, -1]);
            cell_face_info.extend_from_slice(&[start, 1]);
            let [a, b] = face_fps[f];
            cell_fp_idx.extend_from_slice(&[b, a, -1, -1]);
        }

        let mut fp_cell_info = Vec::new();
        let mut fp_cell_vals = Vec::new();
        let mut fp_face_info = Vec::new();
        let mut fp_face_vals = Vec::new();
        for fp in 0..fp_coords.len() {
            let c_start = fp_cell_vals.len() as i32;
            let mut seen_cells = Vec::new();
            let f_start = (fp_face_vals.len() / 2) as i32;
            for (f, &[a, b]) in face_fps.iter().enumerate() {
                if a as usize == fp || b as usize == fp {
                    let orient = if a as usize == fp { 1 } else { -1 };
                    fp_face_vals.extend_from_slice(&[f as i32, orient]);
                    for &c in &face_cells[f] {
                        if !seen_cells.contains(&c) {
                            seen_cells.push(c);
                        }
                    }
                }
            }
            fp_cell_vals.extend_from_slice(&seen_cells);
            fp_cell_info.extend_from_slice(&[c_start, seen_cells.len() as i32]);
            let f_count = (fp_face_vals.len() / 2) as i32 - f_start;
            fp_face_info.extend_from_slice(&[f_start, f_count]);
        }

        let cw_poly: Vec<[f64; 2]> = perimeter.iter().rev().copied().collect();
        let area = format!("{FLOW_AREAS_GROUP}/AreaA");
        let mut file = File::default();
        file.group_attrs.push((
            area.clone(),
            vec![
                scalar("Cell Average Size", F32, &100.0_f32.to_le_bytes()),
                scalar("Cell Maximum Index", I32, &8_i32.to_le_bytes()),
                scalar("Cell Maximum Size", F32, &100.0_f32.to_le_bytes()),
                scalar("Cell Minimum Size", F32, &100.0_f32.to_le_bytes()),
                Attr::text("Data Date", "01Jan2026 00:00:00"),
                Attr::numbers("Extents", F64, 4, f64_bytes(&[0.0, 30.0, 0.0, 30.0])),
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
                i32_bytes(&[0, 9]),
                vec![],
            ),
            dataset(
                &format!("{FLOW_AREAS_GROUP}/Cell Points"),
                F64,
                vec![9, 2],
                f64_bytes(cell_centers[..9].as_flattened()),
                vec![],
            ),
            dataset(
                &format!("{FLOW_AREAS_GROUP}/Polygon Info"),
                I32,
                vec![1, 4],
                i32_bytes(&[0, cw_poly.len() as i32, 0, 1]),
                vec![],
            ),
            dataset(
                &format!("{FLOW_AREAS_GROUP}/Polygon Parts"),
                I32,
                vec![1, 2],
                i32_bytes(&[0, cw_poly.len() as i32]),
                vec![],
            ),
            dataset(
                &format!("{FLOW_AREAS_GROUP}/Polygon Points"),
                F64,
                vec![cw_poly.len() as u64, 2],
                f64_bytes(cw_poly.as_flattened()),
                vec![],
            ),
            dataset(
                &format!("{area}/Perimeter"),
                F64,
                vec![perimeter.len() as u64, 2],
                f64_bytes(perimeter.as_flattened()),
                vec![],
            ),
            dataset(
                &format!("{area}/Cells Center Coordinate"),
                F64,
                vec![total_cells as u64, 2],
                f64_bytes(cell_centers.as_flattened()),
                vec![],
            ),
            dataset(
                &format!("{area}/Cells Face and Orientation Info"),
                I32,
                vec![total_cells as u64, 2],
                i32_bytes(&cell_face_info),
                vec![],
            ),
            dataset(
                &format!("{area}/Cells Face and Orientation Values"),
                I32,
                vec![(cell_face_vals.len() / 2) as u64, 2],
                i32_bytes(&cell_face_vals),
                vec![],
            ),
            dataset(
                &format!("{area}/Cells FacePoint Indexes"),
                I32,
                vec![total_cells as u64, 4],
                i32_bytes(&cell_fp_idx),
                vec![],
            ),
            dataset(
                &format!("{area}/FacePoints Coordinate"),
                F64,
                vec![fp_coords.len() as u64, 2],
                f64_bytes(fp_coords.as_flattened()),
                vec![],
            ),
            dataset(
                &format!("{area}/Faces Cell Indexes"),
                I32,
                vec![face_cells.len() as u64, 2],
                i32_bytes(face_cells.as_flattened()),
                vec![],
            ),
            dataset(
                &format!("{area}/Faces FacePoint Indexes"),
                I32,
                vec![face_fps.len() as u64, 2],
                i32_bytes(face_fps.as_flattened()),
                vec![],
            ),
            dataset(
                &format!("{area}/Faces NormalUnitVector and Length"),
                F32,
                vec![face_normals.len() as u64, 3],
                f32_bytes(face_normals.as_flattened()),
                vec![],
            ),
            dataset(
                &format!("{area}/Faces Perimeter Info"),
                I32,
                vec![face_fps.len() as u64, 2],
                i32_bytes(&vec![0; face_fps.len() * 2]),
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
                vec![fp_coords.len() as u64, 2],
                i32_bytes(&fp_cell_info),
                vec![],
            ),
            dataset(
                &format!("{area}/FacePoints Cell Index Values"),
                I32,
                vec![fp_cell_vals.len() as u64],
                i32_bytes(&fp_cell_vals),
                vec![],
            ),
            dataset(
                &format!("{area}/FacePoints Face and Orientation Info"),
                I32,
                vec![fp_coords.len() as u64, 2],
                i32_bytes(&fp_face_info),
                vec![],
            ),
            dataset(
                &format!("{area}/FacePoints Face and Orientation Values"),
                I32,
                vec![(fp_face_vals.len() / 2) as u64, 2],
                i32_bytes(&fp_face_vals),
                vec![],
            ),
            dataset(
                &format!("{area}/FacePoints Is Perimeter"),
                I32,
                vec![fp_is_perim.len() as u64],
                i32_bytes(&fp_is_perim),
                vec![],
            ),
        ]);
        (file, project, geometry)
    }

    #[test]
    fn compile_classifies_internal_and_external_bc_lines_and_refuses_invalid_or_overlapping() {
        use ras_commander_fast_preprocess_hdf::authored_geometry::BoundaryLine;

        let (mesh_file, project, mut geometry) = sample_3x3_bare_mesh_and_authored();
        // Line 0: internal inflow crossing middle row cells (3, 4, 5) from x=5 to x=25 at y=15.
        // Line 1: external outlet along right perimeter x=30, y=5..25.
        geometry.boundary_lines = vec![
            BoundaryLine {
                name: "InflowInternal".into(),
                area: "AreaA".into(),
                points: vec![[5.0, 15.0], [25.0, 15.0]],
            },
            BoundaryLine {
                name: "OutletExternal".into(),
                area: "AreaA".into(),
                points: vec![[31.0, 5.0], [31.0, 25.0]],
            },
        ];

        let compiled = run_compile(&mesh_file, &project, &geometry, None).unwrap();
        let find_ds = |name: &str| compiled.datasets.iter().find(|d| d.name == name);

        let attrs = find_ds("Geometry/Boundary Condition Lines/Attributes").unwrap();
        assert_eq!(attrs.shape.as_deref(), Some(&[2u64][..]));
        // Row stride is 32 + 16 + 8 + 4 = 60 bytes.
        let row0 = &attrs.data[0..60];
        let row1 = &attrs.data[60..120];
        assert_eq!(&row0[48..56], b"Internal");
        assert_eq!(f32::from_le_bytes(row0[56..60].try_into().unwrap()), 20.0);
        assert_eq!(&row1[48..56], b"External");
        assert_eq!(f32::from_le_bytes(row1[56..60].try_into().unwrap()), 20.0);

        // Internal Cells: 3 rows for BC Line ID 0 (cells 3, 4, 5 with stations [0,5], [5,15], [15,20]).
        let icells = find_ds("Geometry/Boundary Condition Lines/Internal Cells").unwrap();
        assert_eq!(icells.shape.as_deref(), Some(&[3u64][..]));
        let parsed_cells: Vec<(i32, i32, f32, f32)> = icells
            .data
            .as_chunks::<16>()
            .0
            .iter()
            .map(|c| {
                (
                    i32::from_le_bytes(c[0..4].try_into().unwrap()),
                    i32::from_le_bytes(c[4..8].try_into().unwrap()),
                    f32::from_le_bytes(c[8..12].try_into().unwrap()),
                    f32::from_le_bytes(c[12..16].try_into().unwrap()),
                )
            })
            .collect();
        assert_eq!(
            parsed_cells,
            vec![(0, 3, 0.0, 5.0), (0, 4, 5.0, 15.0), (0, 5, 15.0, 20.0)]
        );

        // Internal Faces: verify exact face sequence [(BC Line ID, Face Index, FP Start, FP End)]
        // and .NET NaN (0xffc00000) stations. On this 3x3 10-unit grid, (5,15)->(25,15) starts at
        // nearest facepoint 4 (0,10) and walks interior horizontal faces 3 (4->5) and 4 (5->6).
        let ifaces = find_ds("Geometry/Boundary Condition Lines/Internal Faces").unwrap();
        let parsed_ifaces: Vec<(i32, i32, i32, i32)> = ifaces
            .data
            .as_chunks::<24>()
            .0
            .iter()
            .map(|chunk| {
                let line_id = i32::from_le_bytes(chunk[0..4].try_into().unwrap());
                let face = i32::from_le_bytes(chunk[4..8].try_into().unwrap());
                let fp_start = i32::from_le_bytes(chunk[8..12].try_into().unwrap());
                let fp_end = i32::from_le_bytes(chunk[12..16].try_into().unwrap());
                let s0_bits = u32::from_le_bytes(chunk[16..20].try_into().unwrap());
                let s1_bits = u32::from_le_bytes(chunk[20..24].try_into().unwrap());
                assert_eq!(s0_bits, 0xffc0_0000);
                assert_eq!(s1_bits, 0xffc0_0000);
                (line_id, face, fp_start, fp_end)
            })
            .collect();
        assert_eq!(parsed_ifaces, vec![(0, 3, 4, 5), (0, 4, 5, 6)]);

        // External Faces: all rows belong ONLY to BC Line ID 1 (zero rows for internal line 0).
        let efaces = find_ds("Geometry/Boundary Condition Lines/External Faces").unwrap();
        assert_eq!(efaces.shape.as_deref(), Some(&[3u64][..]));
        for chunk in efaces.data.as_chunks::<24>().0 {
            assert_eq!(i32::from_le_bytes(chunk[0..4].try_into().unwrap()), 1);
        }

        // Multi-segment bent internal line merges cell 4 across the bend at (16, 14).
        geometry.boundary_lines = vec![BoundaryLine {
            name: "BentInternal".into(),
            area: "AreaA".into(),
            points: vec![[6.0, 14.0], [16.0, 14.0], [16.0, 26.0]],
        }];
        let bent = run_compile(&mesh_file, &project, &geometry, None).unwrap();
        assert!(
            bent.datasets
                .iter()
                .all(|d| d.name != "Geometry/Boundary Condition Lines/External Faces"),
            "internal-only geometry must not emit empty External Faces"
        );
        let icells = bent
            .datasets
            .iter()
            .find(|d| d.name == "Geometry/Boundary Condition Lines/Internal Cells")
            .unwrap();
        let bent_cells: Vec<(i32, i32, f32, f32)> = icells
            .data
            .as_chunks::<16>()
            .0
            .iter()
            .map(|c| {
                (
                    i32::from_le_bytes(c[0..4].try_into().unwrap()),
                    i32::from_le_bytes(c[4..8].try_into().unwrap()),
                    f32::from_le_bytes(c[8..12].try_into().unwrap()),
                    f32::from_le_bytes(c[12..16].try_into().unwrap()),
                )
            })
            .collect();
        assert_eq!(
            bent_cells,
            vec![(0, 3, 0.0, 4.0), (0, 4, 4.0, 16.0), (0, 7, 16.0, 22.0)]
        );

        // Tight U-bend: matches native HEC-RAS 7.0.2 `FacesAlongPolyline`, whose start-to-end
        // advancing walk takes the single connecting bottom edge (10,10)->(20,10) (face 4,
        // fp 5->6) while `Internal Cells` traces the full U-bend [4, 7, 4].
        geometry.boundary_lines = vec![BoundaryLine {
            name: "TightUBend".into(),
            area: "AreaA".into(),
            points: vec![[10.1, 10.1], [11.0, 24.0], [19.0, 24.0], [19.9, 10.1]],
        }];
        let ubend = run_compile(&mesh_file, &project, &geometry, None).unwrap();
        let ubend_cells: Vec<i32> = ubend
            .datasets
            .iter()
            .find(|d| d.name == "Geometry/Boundary Condition Lines/Internal Cells")
            .unwrap()
            .data
            .as_chunks::<16>()
            .0
            .iter()
            .map(|c| i32::from_le_bytes(c[4..8].try_into().unwrap()))
            .collect();
        assert_eq!(ubend_cells, vec![4, 7, 4]);
        let ubend_faces: Vec<(i32, i32, i32, i32)> = ubend
            .datasets
            .iter()
            .find(|d| d.name == "Geometry/Boundary Condition Lines/Internal Faces")
            .unwrap()
            .data
            .as_chunks::<24>()
            .0
            .iter()
            .map(|c| {
                (
                    i32::from_le_bytes(c[0..4].try_into().unwrap()),
                    i32::from_le_bytes(c[4..8].try_into().unwrap()),
                    i32::from_le_bytes(c[8..12].try_into().unwrap()),
                    i32::from_le_bytes(c[12..16].try_into().unwrap()),
                )
            })
            .collect();
        assert_eq!(ubend_faces, vec![(0, 4, 5, 6)]);

        // Short excursion into an adjacent cell (shifted by (-20, -20) from
        // [(22,39.9),(22.5,39.9),(23,40.5),(23.5,39.9),(38,39.9)] onto the 3x3 10-unit grid):
        // must preserve the short excursion into cell 6 cleanly in Internal Cells.
        geometry.boundary_lines = vec![BoundaryLine {
            name: "ShortExcursion".into(),
            area: "AreaA".into(),
            points: vec![
                [2.0, 19.9],
                [2.5, 19.9],
                [3.0, 20.5],
                [3.5, 19.9],
                [18.0, 19.9],
            ],
        }];
        let exc = run_compile(&mesh_file, &project, &geometry, None).unwrap();
        let exc_cells: Vec<(i32, f32, f32)> = exc
            .datasets
            .iter()
            .find(|d| d.name == "Geometry/Boundary Condition Lines/Internal Cells")
            .unwrap()
            .data
            .as_chunks::<16>()
            .0
            .iter()
            .map(|c| {
                (
                    i32::from_le_bytes(c[4..8].try_into().unwrap()),
                    f32::from_le_bytes(c[8..12].try_into().unwrap()),
                    f32::from_le_bytes(c[12..16].try_into().unwrap()),
                )
            })
            .collect();
        assert_eq!(
            exc_cells
                .iter()
                .map(|&(cell, _, _)| cell)
                .collect::<Vec<_>>(),
            vec![3, 6, 3, 4],
            "short excursion into cell 6 must be preserved in Internal Cells"
        );
        assert!(exc_cells[1].2 > exc_cells[1].1);
        let exc_faces: Vec<(i32, i32, i32, i32)> = exc
            .datasets
            .iter()
            .find(|d| d.name == "Geometry/Boundary Condition Lines/Internal Faces")
            .unwrap()
            .data
            .as_chunks::<24>()
            .0
            .iter()
            .map(|c| {
                (
                    i32::from_le_bytes(c[0..4].try_into().unwrap()),
                    i32::from_le_bytes(c[4..8].try_into().unwrap()),
                    i32::from_le_bytes(c[8..12].try_into().unwrap()),
                    i32::from_le_bytes(c[12..16].try_into().unwrap()),
                )
            })
            .collect();
        assert_eq!(exc_faces, vec![(0, 6, 8, 9), (0, 7, 9, 10)]);

        // Diagonal internal line crossing interior facepoints (10,10) and (20,20) with
        // strictly interior nearest start/end facepoints.
        geometry.boundary_lines = vec![BoundaryLine {
            name: "DiagInternal".into(),
            area: "AreaA".into(),
            points: vec![[6.0, 6.0], [24.0, 24.0]],
        }];
        let diag = run_compile(&mesh_file, &project, &geometry, None).unwrap();
        let diag_cells: Vec<i32> = diag
            .datasets
            .iter()
            .find(|d| d.name == "Geometry/Boundary Condition Lines/Internal Cells")
            .unwrap()
            .data
            .as_chunks::<16>()
            .0
            .iter()
            .map(|c| i32::from_le_bytes(c[4..8].try_into().unwrap()))
            .collect();
        assert_eq!(diag_cells, vec![0, 4, 8]);

        // Internal line near the perimeter whose face walk steps onto a perimeter face
        // must refuse fail-closed (both alone and alongside an external BC line on that edge).
        geometry.boundary_lines = vec![BoundaryLine {
            name: "NearPerimInternal".into(),
            area: "AreaA".into(),
            points: vec![[1.0, 1.0], [29.0, 1.0]],
        }];
        let err = run_compile(&mesh_file, &project, &geometry, None).unwrap_err();
        assert!(err.contains("perimeter face"), "unexpected err: {err}");

        geometry.boundary_lines = vec![
            BoundaryLine {
                name: "BottomExternal".into(),
                area: "AreaA".into(),
                points: vec![[5.0, -1.0], [25.0, -1.0]],
            },
            BoundaryLine {
                name: "NearPerimInternal".into(),
                area: "AreaA".into(),
                points: vec![[1.0, 1.0], [29.0, 1.0]],
            },
        ];
        let err = run_compile(&mesh_file, &project, &geometry, None).unwrap_err();
        assert!(err.contains("perimeter face"), "unexpected err: {err}");

        geometry.boundary_lines = vec![BoundaryLine {
            name: "DiagCornerPerim".into(),
            area: "AreaA".into(),
            points: vec![[4.0, 4.0], [26.0, 26.0]],
        }];
        let err = run_compile(&mesh_file, &project, &geometry, None).unwrap_err();
        assert!(err.contains("perimeter face"), "unexpected err: {err}");

        // External-only geometry must not emit Internal Cells or Internal Faces.
        geometry.boundary_lines = vec![BoundaryLine {
            name: "OutletOnly".into(),
            area: "AreaA".into(),
            points: vec![[31.0, 5.0], [31.0, 25.0]],
        }];
        let ext_only = run_compile(&mesh_file, &project, &geometry, None).unwrap();
        assert!(ext_only.datasets.iter().all(|d| d.name
            != "Geometry/Boundary Condition Lines/Internal Cells"
            && d.name != "Geometry/Boundary Condition Lines/Internal Faces"));

        // Two external lines meeting cleanly at a shared corner facepoint must be accepted
        // even when one line emits a zero-covered-length endpoint row on the other's face.
        geometry.boundary_lines = vec![
            BoundaryLine {
                name: "MeetRight".into(),
                area: "AreaA".into(),
                points: vec![[31.0, 5.0], [31.0, 30.0]],
            },
            BoundaryLine {
                name: "MeetTop".into(),
                area: "AreaA".into(),
                points: vec![[30.0, 31.0], [15.0, 31.0]],
            },
        ];
        let meeting = run_compile(&mesh_file, &project, &geometry, None).unwrap();
        let meeting_attrs = meeting
            .datasets
            .iter()
            .find(|d| d.name == "Geometry/Boundary Condition Lines/Attributes")
            .unwrap();
        assert_eq!(meeting_attrs.shape.as_deref(), Some(&[2u64][..]));

        // Two external lines meeting mid-face in opposite directions with disjoint covered
        // intervals on the shared face must be accepted.
        geometry.boundary_lines = vec![
            BoundaryLine {
                name: "MidLower".into(),
                area: "AreaA".into(),
                points: vec![[31.0, 2.0], [31.0, 15.0]],
            },
            BoundaryLine {
                name: "MidUpperRev".into(),
                area: "AreaA".into(),
                points: vec![[31.0, 28.0], [31.0, 15.0]],
            },
        ];
        run_compile(&mesh_file, &project, &geometry, None).unwrap();

        // A single wrap-around external line repeating its starting face at its end belongs
        // to the same BC line and must be accepted.
        geometry.boundary_lines = vec![BoundaryLine {
            name: "WrapPerimeter".into(),
            area: "AreaA".into(),
            points: vec![
                [6.0, -1.0],
                [31.0, -1.0],
                [31.0, 31.0],
                [-1.0, 31.0],
                [-1.0, -1.0],
                [4.0, -1.0],
            ],
        }];
        let wrapped = run_compile(&mesh_file, &project, &geometry, None).unwrap();
        let wrap_efaces = wrapped
            .datasets
            .iter()
            .find(|d| d.name == "Geometry/Boundary Condition Lines/External Faces")
            .unwrap();
        let wrap_face_ids: Vec<i32> = wrap_efaces
            .data
            .as_chunks::<24>()
            .0
            .iter()
            .map(|c| i32::from_le_bytes(c[4..8].try_into().unwrap()))
            .collect();
        assert_eq!(wrap_face_ids.len(), 13);
        assert_eq!(wrap_face_ids.first(), wrap_face_ids.last());

        // Overlapping external lines must refuse fail-closed (both same and opposite directions).
        geometry.boundary_lines = vec![
            BoundaryLine {
                name: "ExtA".into(),
                area: "AreaA".into(),
                points: vec![[31.0, 5.0], [31.0, 25.0]],
            },
            BoundaryLine {
                name: "ExtB".into(),
                area: "AreaA".into(),
                points: vec![[31.0, 15.0], [31.0, 28.0]],
            },
        ];
        let err = run_compile(&mesh_file, &project, &geometry, None).unwrap_err();
        assert!(err.contains("overlaps face"), "unexpected err: {err}");

        geometry.boundary_lines = vec![
            BoundaryLine {
                name: "ExtA".into(),
                area: "AreaA".into(),
                points: vec![[31.0, 5.0], [31.0, 25.0]],
            },
            BoundaryLine {
                name: "ExtBRev".into(),
                area: "AreaA".into(),
                points: vec![[31.0, 28.0], [31.0, 15.0]],
            },
        ];
        let err = run_compile(&mesh_file, &project, &geometry, None).unwrap_err();
        assert!(err.contains("overlaps face"), "unexpected err: {err}");

        // Perimeter-crossing BC line must refuse fail-closed (never silently typed External).
        geometry.boundary_lines = vec![BoundaryLine {
            name: "AmbiguousCross".into(),
            area: "AreaA".into(),
            points: vec![[-2.0, 15.0], [15.0, 15.0]],
        }];
        let err = run_compile(&mesh_file, &project, &geometry, None).unwrap_err();
        assert!(err.contains("crosses"), "unexpected err: {err}");

        // Single-cell internal line whose endpoints share a single nearest facepoint must refuse.
        geometry.boundary_lines = vec![BoundaryLine {
            name: "TooShortInternal".into(),
            area: "AreaA".into(),
            points: vec![[11.0, 11.0], [14.0, 14.0]],
        }];
        let err = run_compile(&mesh_file, &project, &geometry, None).unwrap_err();
        assert!(
            err.contains("spans zero internal faces"),
            "unexpected err: {err}"
        );
    }

    #[test]
    fn compile_refuses_stale_mesh_cell_points_and_accepts_matching_cell_points() {
        let (mesh_file, project, mut geometry) = sample_3x3_bare_mesh_and_authored();
        let mut expected_centers = Vec::new();
        for cy in 0..3 {
            for cx in 0..3 {
                expected_centers.push([10.0 * cx as f64 + 5.0, 10.0 * cy as f64 + 5.0]);
            }
        }

        // Exact (and within fixed-width text rounding tolerance) Storage Area 2D Points succeed.
        let mut rounded = expected_centers.clone();
        rounded[0][0] += 5e-7;
        geometry.areas[0].cell_points = Some(rounded);
        run_compile(&mesh_file, &project, &geometry, None).unwrap();

        // Moving one stored cell point in `.g##` by 30 ft while passing the stale mesh refuses.
        let mut moved = expected_centers.clone();
        moved[4][0] += 30.0;
        geometry.areas[0].cell_points = Some(moved);
        let err = run_compile(&mesh_file, &project, &geometry, None).unwrap_err();
        assert!(
            err.contains("Storage Area 2D Points") && err.contains("Cell Points"),
            "unexpected err: {err}"
        );

        // Mismatched cell point count refuses fail-closed.
        let mut truncated = expected_centers;
        truncated.pop();
        geometry.areas[0].cell_points = Some(truncated);
        let err = run_compile(&mesh_file, &project, &geometry, None).unwrap_err();
        assert!(
            err.contains(
                "Storage Area 2D Points (8 points) differ from mesh Cell Points (9 points)"
            ),
            "unexpected err: {err}"
        );
    }
}
