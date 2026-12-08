//! Reader and validator for a bare HEC-RAS 7.0.2 mesh handoff.

use std::{collections::BTreeSet, path::Path};

use anyhow::{Context, Result, ensure};
use hdf5_reader::{ByteOrder, Dataset, Datatype, StringEncoding, StringSize, group::Group};

use crate::{FLOW_AREAS_GROUP, GeometryHdf, reader::names::*};

const GEOMETRY: &str = "Geometry";
const CELL_INFO: &str = "Cell Info";
const CELL_POINTS: &str = "Cell Points";
const POLYGON_INFO: &str = "Polygon Info";
const POLYGON_PARTS: &str = "Polygon Parts";
const POLYGON_POINTS: &str = "Polygon Points";
const PERIMETER: &str = "Perimeter";
const FP_CELL_INFO: &str = "FacePoints Cell Info";
const FP_CELL_VALUES: &str = "FacePoints Cell Index Values";
const FP_FACE_INFO: &str = "FacePoints Face and Orientation Info";
const FP_FACE_VALUES: &str = "FacePoints Face and Orientation Values";
const FP_PERIMETER: &str = "FacePoints Is Perimeter";
const COLLECTION_DATASETS: [&str; 5] = [
    CELL_INFO,
    CELL_POINTS,
    POLYGON_INFO,
    POLYGON_PARTS,
    POLYGON_POINTS,
];
const AREA_DATASETS: [&str; 16] = [
    PERIMETER,
    CELLS_CENTER_COORDINATE,
    CELLS_FACE_ORIENTATION_INFO,
    CELLS_FACE_ORIENTATION_VALUES,
    CELLS_FACEPOINT_INDEXES,
    FACEPOINTS_COORDINATE,
    FACES_CELL_INDEXES,
    FACES_FACEPOINT_INDEXES,
    FACES_NORMAL_UNIT_VECTOR_AND_LENGTH,
    FACES_PERIMETER_INFO,
    FACES_PERIMETER_VALUES,
    FP_CELL_INFO,
    FP_CELL_VALUES,
    FP_FACE_INFO,
    FP_FACE_VALUES,
    FP_PERIMETER,
];

/// A validated mesh-only source. Area order comes from the authored geometry.
pub struct MeshHdf {
    geometry: GeometryHdf,
    physical_cells: Vec<usize>,
    area_names: Vec<String>,
}

impl MeshHdf {
    /// Check the complete native 7.0.2 topology before making it available to writers.
    pub fn open_native_702(path: &Path, area_names: &[String]) -> Result<Self> {
        ensure!(
            !area_names.is_empty(),
            "authored geometry has no 2D flow areas"
        );
        let geometry = GeometryHdf::open(path)?;
        let file = geometry.file();
        let root = file.root_group()?;
        members(&root, "/", &[GEOMETRY], &[])?;
        let geometry_group = file.group(GEOMETRY)?;
        members(&geometry_group, GEOMETRY, &["2D Flow Areas"], &[])?;
        let flow_areas = file.group(FLOW_AREAS_GROUP)?;
        let names: Vec<_> = area_names.iter().map(String::as_str).collect();
        members(&flow_areas, FLOW_AREAS_GROUP, &names, &COLLECTION_DATASETS)?;
        for (group, name) in [
            (&root, "/"),
            (&geometry_group, GEOMETRY),
            (&flow_areas, FLOW_AREAS_GROUP),
        ] {
            ensure!(
                group.attributes()?.is_empty(),
                "{name}: authored attributes in mesh handoff"
            );
        }

        let physical = ints(&flow_areas, CELL_INFO, Columns::Exactly(2))?;
        let centers = coords(&flow_areas, CELL_POINTS)?.len();
        let polygon_info = ints(&flow_areas, POLYGON_INFO, Columns::Exactly(4))?;
        let polygon_parts = ints(&flow_areas, POLYGON_PARTS, Columns::Exactly(2))?;
        let polygon_points = coords(&flow_areas, POLYGON_POINTS)?;
        ensure!(
            physical.len() == names.len() * 2 && polygon_info.len() == names.len() * 4,
            "{FLOW_AREAS_GROUP}: collection rows do not match the authored areas"
        );
        check_spans(&physical, centers, CELL_INFO)?;
        let mut next_point = 0;
        let mut next_part = 0;
        let mut physical_cells = Vec::with_capacity(names.len());
        for (i, name) in names.iter().enumerate() {
            let [point_start, point_count, part_start, part_count] =
                polygon_info.as_chunks::<4>().0[i];
            let points = span([point_start, point_count], polygon_points.len())
                .with_context(|| format!("{name}: invalid polygon point span"))?;
            let parts = span([part_start, part_count], polygon_parts.len() / 2)
                .with_context(|| format!("{name}: invalid polygon part span"))?;
            ensure!(
                points.start == next_point && parts.start == next_part && !parts.is_empty(),
                "{name}: polygon spans do not match the authored area order"
            );
            next_point = points.end;
            next_part = parts.end;
            check_spans(
                &polygon_parts[parts.start * 2..parts.end * 2],
                points.len(),
                POLYGON_PARTS,
            )?;
            let count = usize::try_from(physical[2 * i + 1])?;
            let area = flow_areas.group(name)?;
            validate_area(&area, name, count)?;
            let perimeter = coords(&area, PERIMETER)?;
            let polygon = &polygon_points[points];
            ensure!(
                winding(&perimeter) > 0.0,
                "{name}: mesh perimeter must be CCW"
            );
            ensure!(
                parts.len() == 1,
                "{name}: multipart 2D mesh perimeter is unqualified"
            );
            ensure!(
                winding(polygon) < 0.0
                    && polygon.iter().flatten().map(|v| v.to_bits()).eq(perimeter
                        .iter()
                        .rev()
                        .flatten()
                        .map(|v| v.to_bits())),
                "{name}: polygon points must be the exact clockwise reverse of the mesh perimeter"
            );
            physical_cells.push(count);
        }
        ensure!(
            next_point == polygon_points.len() && next_part * 2 == polygon_parts.len(),
            "{FLOW_AREAS_GROUP}: unreferenced polygon points or parts"
        );
        Ok(Self {
            geometry,
            physical_cells,
            area_names: area_names.to_vec(),
        })
    }

    /// The original read-only HDF can supply the exact pass-through bytes.
    pub fn geometry(&self) -> &GeometryHdf {
        &self.geometry
    }

    /// Area names in the order used to validate the mesh collection tables.
    pub fn area_names(&self) -> &[String] {
        &self.area_names
    }

    /// Perimeter from an area of the validated mesh.
    pub fn perimeter(&self, area: &str) -> Result<Vec<[f64; 2]>> {
        let group = self.geometry.file().group(FLOW_AREAS_GROUP)?.group(area)?;
        coords(&group, PERIMETER)
    }

    /// Physical cell counts in authored area order.
    pub fn physical_cells(&self) -> &[usize] {
        &self.physical_cells
    }
}

fn members(group: &Group, path: &str, groups: &[&str], datasets: &[&str]) -> Result<()> {
    let (actual_groups, actual_datasets) = group.member_names()?;
    let same = |actual: &[String], expected: &[&str]| {
        let left: BTreeSet<_> = actual.iter().map(String::as_str).collect();
        let right: BTreeSet<_> = expected.iter().copied().collect();
        left.len() == expected.len() && left == right
    };
    ensure!(
        same(&actual_groups, groups) && same(&actual_datasets, datasets),
        "{path}: missing or unexpected mesh groups/datasets (groups: {actual_groups:?}, datasets: {actual_datasets:?})"
    );
    Ok(())
}

#[derive(Clone, Copy)]
enum Columns {
    Vector,
    Exactly(u64),
    CellSides,
}

fn dataset(group: &Group, name: &str, columns: Columns) -> Result<Dataset> {
    let ds = group
        .dataset(name)
        .with_context(|| format!("opening {name}"))?;
    ensure!(
        ds.attributes().iter().all(|attr| {
            matches!(
                attr.name.as_str(),
                "Can Plot" | "Column" | "Feature Type" | "Row"
            ) && ascii_dtype(&attr.datatype)
        }),
        "{name}: unexpected mesh dataset attributes"
    );
    let shape = ds.shape();
    let valid_shape = match (columns, shape) {
        (Columns::Vector, [_]) => true,
        (Columns::Exactly(expected), [rows, width]) => {
            *width == expected || (*rows == 0 && *width == 0)
        }
        (Columns::CellSides, [_, 3..=8]) => true,
        _ => false,
    };
    ensure!(valid_shape, "{name}: invalid mesh shape {shape:?}");
    for attr in ds.attributes() {
        ensure!(
            matches!(
                attr.name.as_str(),
                "Can Plot" | "Column" | "Feature Type" | "Row"
            ) && ascii_dtype(&attr.datatype),
            "{name}: unexpected mesh dataset attribute {:?}",
            attr.name
        );
    }
    Ok(ds)
}

fn ints(group: &Group, name: &str, columns: Columns) -> Result<Vec<i32>> {
    let ds = dataset(group, name, columns)?;
    ensure!(
        matches!(
            ds.dtype(),
            Datatype::FixedPoint {
                size: 4,
                signed: true,
                byte_order: ByteOrder::LittleEndian
            }
        ),
        "{name}: mesh values must be little-endian i32"
    );
    Ok(ds.read_array::<i32>()?.into_raw_vec_and_offset().0)
}

fn coords(group: &Group, name: &str) -> Result<Vec<[f64; 2]>> {
    let ds = dataset(group, name, Columns::Exactly(2))?;
    ensure!(
        matches!(
            ds.dtype(),
            Datatype::FloatingPoint {
                size: 8,
                byte_order: ByteOrder::LittleEndian,
                ..
            }
        ),
        "{name}: mesh coordinates must be little-endian f64"
    );
    let values = ds.read_array::<f64>()?.into_raw_vec_and_offset().0;
    ensure!(
        values.iter().all(|v| v.is_finite()),
        "{name}: non-finite mesh coordinates"
    );
    Ok(values.as_chunks::<2>().0.to_vec())
}

fn winding(ring: &[[f64; 2]]) -> f64 {
    let Some(&[x0, y0]) = ring.first() else {
        return 0.0;
    };
    ring.windows(2)
        .map(|pair| {
            let [[x1, y1], [x2, y2]] = [pair[0], pair[1]];
            (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)
        })
        .sum()
}

fn ascii_dtype(dt: &Datatype) -> bool {
    matches!(
        dt,
        Datatype::String {
            size: StringSize::Fixed(_),
            encoding: StringEncoding::Ascii,
            ..
        }
    )
}

fn attrs(group: &Group) -> Result<()> {
    let attrs = group.attributes()?;
    ensure!(
        attrs.len() == 8,
        "expected eight native mesh area attributes"
    );
    for attr in attrs {
        let valid = match (attr.name.as_str(), attr.shape.as_slice(), &attr.datatype) {
            (
                "Cell Average Size" | "Cell Minimum Size" | "Cell Maximum Size",
                [],
                Datatype::FloatingPoint {
                    size: 4,
                    byte_order: ByteOrder::LittleEndian,
                    ..
                },
            )
            | (
                "Min Face Length Ratio",
                [],
                Datatype::FloatingPoint {
                    size: 8,
                    byte_order: ByteOrder::LittleEndian,
                    ..
                },
            ) => crate::attrs::decode_attribute(&attr)
                .as_f64()
                .is_some_and(|v| v.is_finite() && v >= 0.0),
            (
                "Extents",
                [4],
                Datatype::FloatingPoint {
                    size: 8,
                    byte_order: ByteOrder::LittleEndian,
                    ..
                },
            ) => crate::attrs::decode_attribute(&attr)
                .as_f64s()
                .is_some_and(|v| v.iter().all(|x| x.is_finite()) && v[0] <= v[1] && v[2] <= v[3]),
            (
                "Cell Maximum Index",
                [],
                Datatype::FixedPoint {
                    size: 4,
                    signed: true,
                    byte_order: ByteOrder::LittleEndian,
                },
            ) => crate::attrs::decode_attribute(&attr)
                .as_i64()
                .is_some_and(|v| v >= 0),
            ("Version", [], dtype) if ascii_dtype(dtype) => attr.raw_data.as_slice() == b"1.0",
            ("Data Date", [], dtype) if ascii_dtype(dtype) => crate::attrs::decode_attribute(&attr)
                .as_str()
                .is_some_and(|v| !v.trim().is_empty()),
            _ => false,
        };
        ensure!(valid, "invalid mesh attribute {:?}", attr.name);
    }
    Ok(())
}

fn span([start, count]: [i32; 2], total: usize) -> Option<std::ops::Range<usize>> {
    let start = usize::try_from(start).ok()?;
    let end = start.checked_add(usize::try_from(count).ok()?)?;
    (end <= total).then_some(start..end)
}

fn check_spans(info: &[i32], total: usize, name: &str) -> Result<()> {
    let mut next = 0;
    for (row, &pair) in info.as_chunks::<2>().0.iter().enumerate() {
        let range = span(pair, total)
            .with_context(|| format!("{name}[{row}]: invalid mesh span {pair:?}"))?;
        if !range.is_empty() {
            ensure!(
                range.start == next,
                "{name}[{row}]: mesh spans overlap or leave a gap"
            );
            next = range.end;
        }
    }
    ensure!(next == total, "{name}: unreferenced mesh values");
    Ok(())
}

fn index(value: i32, limit: usize) -> bool {
    usize::try_from(value).is_ok_and(|i| i < limit)
}

fn face_orientations(values: &[i32], limit: usize, name: &str) -> Result<()> {
    ensure!(
        values
            .as_chunks::<2>()
            .0
            .iter()
            .all(|&[i, orientation]| { index(i, limit) && matches!(orientation, -1 | 1) }),
        "{name}: invalid face index or orientation"
    );
    Ok(())
}

fn validate_area(area: &Group, name: &str, physical: usize) -> Result<()> {
    validate_area_contents(area, physical).with_context(|| format!("2D mesh area {name:?}"))
}

fn validate_area_contents(area: &Group, physical: usize) -> Result<()> {
    members(area, "area", &[], &AREA_DATASETS)?;
    attrs(area)?;
    ensure!(
        coords(area, PERIMETER)?.len() >= 3,
        "perimeter has fewer than three points"
    );
    let cells = coords(area, CELLS_CENTER_COORDINATE)?.len();
    ensure!(
        (1..=cells).contains(&physical),
        "invalid physical cell count {physical}"
    );
    let facepoints = coords(area, FACEPOINTS_COORDINATE)?.len();
    let faces = ints(area, FACES_CELL_INDEXES, Columns::Exactly(2))?;
    let face_count = faces.len() / 2;
    let endpoints = ints(area, FACES_FACEPOINT_INDEXES, Columns::Exactly(2))?;
    ensure!(
        face_count > 0 && endpoints.len() == faces.len(),
        "face-index tables have different lengths or are empty"
    );
    ensure!(
        faces.as_chunks::<2>().0.iter().all(|&[left, right]| {
            index(left, physical) && index(right, cells) && left != right
        }),
        "{FACES_CELL_INDEXES}: invalid or repeated cell index"
    );
    ensure!(
        endpoints.as_chunks::<2>().0.iter().all(|&[first, last]| {
            index(first, facepoints) && index(last, facepoints) && first != last
        }),
        "{FACES_FACEPOINT_INDEXES}: invalid or repeated facepoint index"
    );
    let normals = dataset(
        area,
        FACES_NORMAL_UNIT_VECTOR_AND_LENGTH,
        Columns::Exactly(3),
    )?;
    ensure!(
        normals.shape()[0] == face_count as u64
            && matches!(
                normals.dtype(),
                Datatype::FloatingPoint {
                    size: 4,
                    byte_order: ByteOrder::LittleEndian,
                    ..
                }
            ),
        "{FACES_NORMAL_UNIT_VECTOR_AND_LENGTH}: expected one little-endian f32 normal and length per face"
    );
    ensure!(
        normals
            .read_array::<f32>()?
            .into_raw_vec_and_offset()
            .0
            .as_chunks::<3>()
            .0
            .iter()
            .all(|&[x, y, length]| {
                x.is_finite() && y.is_finite() && length.is_finite() && length > 0.0
            }),
        "{FACES_NORMAL_UNIT_VECTOR_AND_LENGTH}: invalid face normal or length"
    );
    let perimeter = ints(area, FACES_PERIMETER_INFO, Columns::Exactly(2))?;
    ensure!(
        perimeter.len() == faces.len(),
        "{FACES_PERIMETER_INFO}: expected one span per face"
    );
    check_spans(
        &perimeter,
        coords(area, FACES_PERIMETER_VALUES)?.len(),
        FACES_PERIMETER_INFO,
    )?;

    let incidence = ints(area, CELLS_FACE_ORIENTATION_INFO, Columns::Exactly(2))?;
    let incident_faces = ints(area, CELLS_FACE_ORIENTATION_VALUES, Columns::Exactly(2))?;
    ensure!(
        incidence.len() == cells * 2,
        "{CELLS_FACE_ORIENTATION_INFO}: expected one span per cell"
    );
    check_spans(
        &incidence,
        incident_faces.len() / 2,
        CELLS_FACE_ORIENTATION_INFO,
    )?;
    face_orientations(&incident_faces, face_count, CELLS_FACE_ORIENTATION_VALUES)?;
    let vertices = ints(area, CELLS_FACEPOINT_INDEXES, Columns::CellSides)?;
    let sides = vertices.len() / cells;
    ensure!(
        vertices.len() == cells * sides && (3..=8).contains(&sides),
        "invalid cell vertex matrix"
    );
    let mut seen = vec![[false; 2]; face_count];
    let incident_faces = incident_faces.as_chunks::<2>().0;
    let face_cells = faces.as_chunks::<2>().0;
    let face_vertices = endpoints.as_chunks::<2>().0;
    for (cell, (&cell_span, vertices)) in incidence
        .as_chunks::<2>()
        .0
        .iter()
        .zip(vertices.chunks_exact(sides))
        .enumerate()
    {
        let vertex_count = vertices.iter().take_while(|&&v| v != -1).count();
        ensure!(
            vertices[..vertex_count]
                .iter()
                .all(|&v| index(v, facepoints))
                && vertices[vertex_count..].iter().all(|&v| v == -1),
            "cell {cell}: invalid vertex indices or padding"
        );
        let range = span(cell_span, incident_faces.len()).expect("validated cell span");
        check_cell(
            cell,
            cell < physical,
            &vertices[..vertex_count],
            &incident_faces[range],
            face_cells,
            face_vertices,
            &mut seen,
        )?;
    }
    if let Some(face) = seen.iter().position(|sides| *sides != [true; 2]) {
        anyhow::bail!("face {face}: absent from an adjacent cell's incidence list");
    }

    let fp_cells = ints(area, FP_CELL_VALUES, Columns::Vector)?;
    let fp_faces = ints(area, FP_FACE_VALUES, Columns::Exactly(2))?;
    let cell_rows = ints(area, FP_CELL_INFO, Columns::Exactly(2))?;
    let face_rows = ints(area, FP_FACE_INFO, Columns::Exactly(2))?;
    ensure!(
        cell_rows.len() == facepoints * 2 && face_rows.len() == facepoints * 2,
        "expected one cell span and face span per facepoint"
    );
    check_spans(&cell_rows, fp_cells.len(), FP_CELL_INFO)?;
    check_spans(&face_rows, fp_faces.len() / 2, FP_FACE_INFO)?;
    ensure!(
        fp_cells.iter().all(|&v| index(v, cells)),
        "{FP_CELL_VALUES}: invalid cell index"
    );
    face_orientations(&fp_faces, face_count, FP_FACE_VALUES)?;
    check_facepoint_faces(
        face_rows.as_chunks::<2>().0,
        fp_faces.as_chunks::<2>().0,
        face_vertices,
    )?;
    let flags = ints(area, FP_PERIMETER, Columns::Vector)?;
    ensure!(
        flags.len() == facepoints && flags.iter().all(|&x| matches!(x, -1 | 0)),
        "{FP_PERIMETER}: expected one native signed Boolean per facepoint"
    );
    Ok(())
}

fn check_cell(
    cell: usize,
    physical: bool,
    vertices: &[i32],
    incident: &[[i32; 2]],
    face_cells: &[[i32; 2]],
    face_vertices: &[[i32; 2]],
    seen: &mut [[bool; 2]],
) -> Result<()> {
    if physical {
        ensure!(
            vertices.len() >= 3 && incident.len() == vertices.len(),
            "physical cell {cell}: mismatched counts of faces and vertices"
        );
    } else {
        ensure!(
            vertices.len() == 2 && incident.len() == 1,
            "boundary cell {cell}: expected two vertices and one incident face"
        );
    }
    ensure!(
        vertices
            .iter()
            .enumerate()
            .all(|(i, point)| !vertices[..i].contains(point)),
        "cell {cell}: duplicate vertices"
    );

    let mut directed = [[0; 2]; 8];
    for (row, &[face, orientation]) in directed.iter_mut().zip(incident) {
        let face = face as usize;
        let side = usize::from(orientation == -1);
        ensure!(
            face_cells[face][side] as usize == cell,
            "cell {cell}: face {face} does not reference the cell with this orientation"
        );
        ensure!(
            !std::mem::replace(&mut seen[face][side], true),
            "cell {cell}: duplicate incidence for face {face}"
        );
        let endpoints = face_vertices[face];
        ensure!(
            endpoints.iter().all(|p| vertices.contains(p)),
            "cell {cell}: face {face} endpoints do not match the cell vertices"
        );
        *row = [endpoints[side], endpoints[1 - side]];
    }
    if physical {
        let ring = &directed[..incident.len()];
        ensure!(
            ring.iter()
                .zip(ring.iter().cycle().skip(1))
                .all(|(a, b)| a[1] == b[0]),
            "cell {cell}: incident faces do not form a closed ring in stored order"
        );
        ensure!(
            vertices
                .iter()
                .all(|point| ring.iter().any(|edge| edge[0] == *point)),
            "cell {cell}: cell vertex is absent from its incident faces"
        );
    }
    Ok(())
}

fn check_facepoint_faces(
    rows: &[[i32; 2]],
    values: &[[i32; 2]],
    face_vertices: &[[i32; 2]],
) -> Result<()> {
    for (point, &row) in rows.iter().enumerate() {
        let range = span(row, values.len()).expect("validated facepoint span");
        for &[face, _] in &values[range] {
            ensure!(
                face_vertices[face as usize]
                    .iter()
                    .any(|&p| p as usize == point),
                "facepoint {point}: face {face} does not touch the facepoint"
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cell_faces_must_match_the_vertices_in_cyclic_order() {
        let faces = [[0, 1], [0, 2], [0, 3]];
        let endpoints = [[0, 1], [1, 2], [2, 0]];
        let run = |vertices: &[i32], incident: &[[i32; 2]]| {
            check_cell(
                0,
                true,
                vertices,
                incident,
                &faces,
                &endpoints,
                &mut [[false; 2]; 3],
            )
        };
        assert!(run(&[0, 1, 2], &[[1, 1], [2, 1], [0, 1]]).is_ok());
        for (vertices, incident, error) in [
            ([0, 1, 3], [[0, 1], [1, 1], [2, 1]], "endpoints"),
            ([0, 1, 2], [[0, 1], [0, 1], [2, 1]], "duplicate incidence"),
            ([0, 1, 2], [[0, 1], [2, 1], [1, 1]], "closed ring"),
        ] {
            assert!(
                run(&vertices, &incident)
                    .unwrap_err()
                    .to_string()
                    .contains(error)
            );
        }

        for (verts, ok) in [([1, 0], true), ([0, 3], false)] {
            assert_eq!(
                check_cell(
                    1,
                    false,
                    &verts,
                    &[[0, -1]],
                    &faces,
                    &endpoints,
                    &mut [[false; 2]; 3]
                )
                .is_ok(),
                ok
            );
        }
    }

    #[test]
    fn a_facepoint_can_only_list_faces_that_touch_it() {
        let endpoints = [[1, 0], [1, 2]];
        let spans = [[0, 1], [1, 1], [2, 1]];
        assert!(check_facepoint_faces(&spans, &[[0, -1], [0, 1], [1, -1]], &endpoints).is_ok());
        assert!(check_facepoint_faces(&spans, &[[1, -1], [0, 1], [1, -1]], &endpoints).is_err());
    }
}
