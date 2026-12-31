//! Reader and validator for a bare HEC-RAS 7.0.2 mesh handoff.

use std::{collections::BTreeSet, path::Path};

use anyhow::{Context, Result, ensure};
use hdf5_reader::{
    Attribute, ByteOrder, Dataset, Datatype, StringEncoding, StringPadding, StringSize,
    group::Group,
};

use crate::{
    FLOW_AREAS_GROUP, GeometryHdf, one_d_writeback::FILE_VERSION, packed::PackedTable,
    reader::names::*,
};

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
const ATTRIBUTES: &str = "Attributes";
const FAST_MESH_WRITER_ATTR: &str = "ras-commander-fast-mesh Writer";
const FAST_MESH_WRITER_PREFIX: &str = "ras-commander-fast-mesh ";
const COLLECTION_DATASETS: [&str; 5] = [
    CELL_INFO,
    CELL_POINTS,
    POLYGON_INFO,
    POLYGON_PARTS,
    POLYGON_POINTS,
];
const STANDALONE_COLLECTION_DATASETS: [&str; 6] = [
    ATTRIBUTES,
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

/// Validated standalone `ras-commander-fast-mesh` envelope metadata.
#[derive(Debug, Clone, PartialEq)]
pub struct StandaloneEnvelope {
    pub units_system: String,
    pub projection: Option<String>,
    pub si_units: bool,
    pub extents: [f64; 4],
    pub writer: String,
    pub attributes_raw: Vec<u8>,
}

/// A validated mesh-only source. Area order comes from the authored geometry.
pub struct MeshHdf {
    geometry: GeometryHdf,
    physical_cells: Vec<usize>,
    area_names: Vec<String>,
    standalone_envelope: Option<StandaloneEnvelope>,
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
        ensure!(
            flow_areas.attributes()?.is_empty(),
            "{FLOW_AREAS_GROUP}: authored attributes in mesh handoff"
        );
        let root_attrs = root.attributes()?;
        let geom_attrs = geometry_group.attributes()?;
        let (_, flow_datasets) = flow_areas.member_names()?;
        let has_envelope = !root_attrs.is_empty()
            || !geom_attrs.is_empty()
            || flow_datasets.iter().any(|name| name == ATTRIBUTES);
        if has_envelope {
            members(
                &flow_areas,
                FLOW_AREAS_GROUP,
                &names,
                &STANDALONE_COLLECTION_DATASETS,
            )?;
        } else {
            members(&flow_areas, FLOW_AREAS_GROUP, &names, &COLLECTION_DATASETS)?;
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
        let standalone_envelope = if has_envelope {
            Some(validate_standalone_envelope(
                &root_attrs,
                &geom_attrs,
                &flow_areas,
                &polygon_points,
                names.len(),
            )?)
        } else {
            None
        };
        Ok(Self {
            geometry,
            physical_cells,
            area_names: area_names.to_vec(),
            standalone_envelope,
        })
    }

    /// Validated standalone envelope metadata when the mesh carries the
    /// `ras-commander-fast-mesh` standalone `.mesh.hdf` envelope.
    pub fn standalone_envelope(&self) -> Option<&StandaloneEnvelope> {
        self.standalone_envelope.as_ref()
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

    /// Facepoint-to-face incidence table (`FacePoints Face and Orientation Info/Values`)
    /// in native stored order for an area of the validated mesh.
    pub fn facepoints_face_and_orientation(&self, area: &str) -> Result<PackedTable<i32, 2>> {
        let group = self.geometry.file().group(FLOW_AREAS_GROUP)?.group(area)?;
        let info = ints(&group, FP_FACE_INFO, Columns::Exactly(2))?;
        let values = ints(&group, FP_FACE_VALUES, Columns::Exactly(2))?;
        let table = PackedTable {
            info_path: format!("{FLOW_AREAS_GROUP}/{area}/{FP_FACE_INFO}"),
            values_path: format!("{FLOW_AREAS_GROUP}/{area}/{FP_FACE_VALUES}"),
            info: info.as_chunks::<2>().0.to_vec(),
            values: values.as_chunks::<2>().0.to_vec(),
            value_columns: Vec::new(),
            value_units: Vec::new(),
        };
        table.validate()?;
        Ok(table)
    }

    /// Physical cell counts in authored area order.
    pub fn physical_cells(&self) -> &[usize] {
        &self.physical_cells
    }

    /// Stored cell seed points (`Geometry/2D Flow Areas/Cell Points` sliced by
    /// `Cell Info`) for the flow area at `area_index` in authored area order.
    pub fn cell_points(&self, area_index: usize) -> Result<Vec<[f64; 2]>> {
        let flow_areas = self.geometry.file().group(FLOW_AREAS_GROUP)?;
        let info = ints(&flow_areas, CELL_INFO, Columns::Exactly(2))?;
        let points = coords(&flow_areas, CELL_POINTS)?;
        let pair = info
            .as_chunks::<2>()
            .0
            .get(area_index)
            .copied()
            .with_context(|| format!("missing {CELL_INFO} row for area index {area_index}"))?;
        let range = span(pair, points.len())
            .with_context(|| format!("invalid {CELL_INFO} span for area index {area_index}"))?;
        Ok(points[range].to_vec())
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

fn exact_ascii_attr(attr: &Attribute) -> Result<String> {
    ensure!(
        attr.shape.is_empty(),
        "mesh envelope attribute {:?} must be scalar",
        attr.name
    );
    let Datatype::String {
        size: StringSize::Fixed(len),
        padding,
        encoding: StringEncoding::Ascii,
    } = attr.datatype
    else {
        anyhow::bail!(
            "mesh envelope attribute {:?} must be a fixed-length ASCII string",
            attr.name
        );
    };
    ensure!(
        attr.raw_data.len() == len as usize,
        "mesh envelope attribute {:?} byte length does not match datatype",
        attr.name
    );
    let bytes = match padding {
        StringPadding::NullTerminate => attr.raw_data.strip_suffix(&[0]).unwrap_or(&attr.raw_data),
        StringPadding::NullPad => {
            let end = attr
                .raw_data
                .iter()
                .rposition(|&b| b != 0)
                .map_or(0, |i| i + 1);
            &attr.raw_data[..end]
        }
        StringPadding::SpacePad => {
            let end = attr
                .raw_data
                .iter()
                .rposition(|&b| b != b' ')
                .map_or(0, |i| i + 1);
            &attr.raw_data[..end]
        }
    };
    ensure!(
        bytes.iter().all(|&b| (0x20..=0x7e).contains(&b)),
        "mesh envelope attribute {:?} contains non-printable or NUL bytes",
        attr.name
    );
    Ok(std::str::from_utf8(bytes)?.to_owned())
}

fn valid_fast_mesh_writer(value: &str) -> bool {
    let Some(rest) = value.strip_prefix(FAST_MESH_WRITER_PREFIX) else {
        return false;
    };
    if rest.is_empty() || rest != rest.trim() {
        return false;
    }
    let mut parts = rest.split_whitespace();
    let Some(version) = parts.next() else {
        return false;
    };
    let core = version.split(['-', '+']).next().unwrap_or("");
    let nums: Vec<_> = core.split('.').collect();
    if nums.len() < 2
        || nums
            .iter()
            .any(|part| part.is_empty() || !part.bytes().all(|b| b.is_ascii_digit()))
    {
        return false;
    }
    value.bytes().all(|b| (0x20..=0x7e).contains(&b)) && !rest.contains("  ")
}

fn polygon_bounds(points: &[[f64; 2]]) -> Result<[f64; 4]> {
    let &[x0, y0] = points
        .first()
        .context("cannot compute mesh extents from empty polygon points")?;
    let mut bounds = [x0, x0, y0, y0];
    for &[x, y] in &points[1..] {
        bounds[0] = bounds[0].min(x);
        bounds[1] = bounds[1].max(x);
        bounds[2] = bounds[2].min(y);
        bounds[3] = bounds[3].max(y);
    }
    Ok(bounds)
}

fn validate_attributes_schema(dtype: &Datatype) -> Result<()> {
    let Datatype::Compound { size, fields } = dtype else {
        anyhow::bail!("{FLOW_AREAS_GROUP}/{ATTRIBUTES}: must be a compound dataset");
    };
    ensure!(
        *size == 71 && fields.len() == 17,
        "{FLOW_AREAS_GROUP}/{ATTRIBUTES}: unexpected compound layout (size={size}, fields={})",
        fields.len()
    );
    #[derive(Clone, Copy)]
    enum Kind {
        Str16,
        U8,
        F32,
        I32,
    }
    const EXPECTED: [(&str, u32, Kind); 17] = [
        ("Name", 0, Kind::Str16),
        ("Locked", 16, Kind::U8),
        ("Mann", 17, Kind::F32),
        ("Multiple Face Mann n", 21, Kind::U8),
        ("Composite LC", 22, Kind::U8),
        ("Cell Vol Tol", 23, Kind::F32),
        ("Cell Min Area Fraction", 27, Kind::F32),
        ("Face Profile Tol", 31, Kind::F32),
        ("Face Area Tol", 35, Kind::F32),
        ("Face Conv Ratio", 39, Kind::F32),
        ("Laminar Depth", 43, Kind::F32),
        ("Min Face Length Ratio", 47, Kind::F32),
        ("Spacing dx", 51, Kind::F32),
        ("Spacing dy", 55, Kind::F32),
        ("Shift dx", 59, Kind::F32),
        ("Shift dy", 63, Kind::F32),
        ("Cell Count", 67, Kind::I32),
    ];
    for (actual, (name, offset, kind)) in fields.iter().zip(EXPECTED) {
        let type_ok = matches!(
            (kind, &actual.datatype),
            (
                Kind::Str16,
                Datatype::String {
                    size: StringSize::Fixed(16),
                    padding: StringPadding::NullTerminate,
                    encoding: StringEncoding::Ascii,
                },
            ) | (
                Kind::U8,
                Datatype::FixedPoint {
                    size: 1,
                    signed: false,
                    ..
                },
            ) | (
                Kind::F32,
                Datatype::FloatingPoint {
                    size: 4,
                    byte_order: ByteOrder::LittleEndian,
                    ..
                },
            ) | (
                Kind::I32,
                Datatype::FixedPoint {
                    size: 4,
                    signed: true,
                    byte_order: ByteOrder::LittleEndian,
                },
            )
        );
        ensure!(
            actual.name == name && actual.byte_offset == offset && type_ok,
            "{FLOW_AREAS_GROUP}/{ATTRIBUTES}: field {:?} at offset {} does not match expected schema ({name}@{offset})",
            actual.name,
            actual.byte_offset
        );
    }
    Ok(())
}

fn validate_standalone_envelope(
    root_attrs: &[Attribute],
    geom_attrs: &[Attribute],
    flow_areas: &Group,
    polygon_points: &[[f64; 2]],
    area_count: usize,
) -> Result<StandaloneEnvelope> {
    let mut file_type = None;
    let mut file_version = None;
    let mut units_system = None;
    let mut projection = None;
    let mut writer = None;
    for attr in root_attrs {
        match attr.name.as_str() {
            "File Type" => {
                ensure!(file_type.is_none(), "/: duplicate File Type attribute");
                let text = exact_ascii_attr(attr)?;
                ensure!(
                    text == "HEC-RAS Results",
                    "/: unexpected mesh envelope File Type {text:?}"
                );
                file_type = Some(text);
            }
            "File Version" => {
                ensure!(
                    file_version.is_none(),
                    "/: duplicate File Version attribute"
                );
                let text = exact_ascii_attr(attr)?;
                ensure!(
                    text == FILE_VERSION,
                    "/: unexpected mesh envelope File Version {text:?} (expected {FILE_VERSION:?}; \
                     regenerate the mesh with fast-mesh --profile hec702-exact, newer than 0.1.1)"
                );
                file_version = Some(text);
            }
            "Units System" => {
                ensure!(
                    units_system.is_none(),
                    "/: duplicate Units System attribute"
                );
                let text = exact_ascii_attr(attr)?;
                ensure!(
                    matches!(text.as_str(), "US Customary" | "SI Units"),
                    "/: unexpected mesh envelope Units System {text:?}"
                );
                units_system = Some(text);
            }
            "Projection" => {
                ensure!(projection.is_none(), "/: duplicate Projection attribute");
                let text = exact_ascii_attr(attr)?;
                ensure!(
                    !text.trim().is_empty(),
                    "/: empty mesh envelope Projection attribute"
                );
                projection = Some(text);
            }
            FAST_MESH_WRITER_ATTR => {
                ensure!(
                    writer.is_none(),
                    "/: duplicate {FAST_MESH_WRITER_ATTR} attribute"
                );
                let text = exact_ascii_attr(attr)?;
                ensure!(
                    valid_fast_mesh_writer(&text),
                    "/: invalid mesh envelope {FAST_MESH_WRITER_ATTR} {text:?}"
                );
                writer = Some(text);
            }
            other => anyhow::bail!("/: unexpected attribute {other:?} in mesh handoff"),
        }
    }
    file_type.context("/: missing File Type in standalone mesh envelope")?;
    file_version.context("/: missing File Version in standalone mesh envelope")?;
    let units_system =
        units_system.context("/: missing Units System in standalone mesh envelope")?;
    let writer =
        writer.context("/: missing ras-commander-fast-mesh Writer in standalone mesh envelope")?;

    let mut si_units = None;
    let mut extents = None;
    for attr in geom_attrs {
        match attr.name.as_str() {
            "SI Units" => {
                ensure!(
                    si_units.is_none(),
                    "{GEOMETRY}: duplicate SI Units attribute"
                );
                let text = exact_ascii_attr(attr)?;
                let flag = match text.as_str() {
                    "True" => true,
                    "False" => false,
                    _ => anyhow::bail!("{GEOMETRY}: invalid mesh envelope SI Units {text:?}"),
                };
                si_units = Some(flag);
            }
            "Extents" => {
                ensure!(extents.is_none(), "{GEOMETRY}: duplicate Extents attribute");
                ensure!(
                    attr.shape.as_slice() == [4]
                        && matches!(
                            attr.datatype,
                            Datatype::FloatingPoint {
                                size: 8,
                                byte_order: ByteOrder::LittleEndian,
                                ..
                            }
                        ),
                    "{GEOMETRY}: invalid mesh envelope Extents datatype or shape"
                );
                let values = crate::attrs::decode_attribute(attr)
                    .as_f64s()
                    .context("{GEOMETRY}: unreadable mesh envelope Extents")?;
                ensure!(
                    values.len() == 4
                        && values.iter().all(|v| v.is_finite())
                        && values[0] <= values[1]
                        && values[2] <= values[3],
                    "{GEOMETRY}: non-finite or inverted mesh envelope Extents"
                );
                extents = Some([values[0], values[1], values[2], values[3]]);
            }
            other => anyhow::bail!("{GEOMETRY}: unexpected attribute {other:?} in mesh handoff"),
        }
    }
    let si_units = si_units.context("Geometry: missing SI Units in standalone mesh envelope")?;
    ensure!(
        si_units == (units_system == "SI Units"),
        "{GEOMETRY}: SI Units ({si_units}) disagrees with root Units System ({units_system:?})"
    );
    let extents = extents.context("Geometry: missing Extents in standalone mesh envelope")?;
    let expected_extents = polygon_bounds(polygon_points)?;
    ensure!(
        extents
            .iter()
            .zip(expected_extents)
            .all(|(actual, expected)| actual.to_bits() == expected.to_bits()),
        "{GEOMETRY}: mesh envelope Extents {extents:?} differ from polygon bounds {expected_extents:?}"
    );

    let ds = flow_areas
        .dataset(ATTRIBUTES)
        .with_context(|| format!("opening {FLOW_AREAS_GROUP}/{ATTRIBUTES}"))?;
    ensure!(
        ds.attributes().is_empty(),
        "{FLOW_AREAS_GROUP}/{ATTRIBUTES}: unexpected dataset attributes in mesh envelope"
    );
    ensure!(
        ds.shape() == [area_count as u64],
        "{FLOW_AREAS_GROUP}/{ATTRIBUTES}: shape {:?} does not match area count {area_count}",
        ds.shape()
    );
    validate_attributes_schema(ds.dtype())?;
    let attributes_raw = ds.read_raw_bytes()?;
    ensure!(
        attributes_raw.len() == area_count * 71,
        "{FLOW_AREAS_GROUP}/{ATTRIBUTES}: raw byte length mismatch"
    );

    Ok(StandaloneEnvelope {
        units_system,
        projection,
        si_units,
        extents,
        writer,
        attributes_raw,
    })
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

    #[test]
    fn fast_mesh_writer_requires_prefix_and_numeric_version() {
        for valid in [
            "ras-commander-fast-mesh 0.1.1",
            "ras-commander-fast-mesh 0.1.1-rc.1",
            "ras-commander-fast-mesh 0.1.1 (27f12d9f)",
            "ras-commander-fast-mesh 1.2.3+27f12d9f",
        ] {
            assert!(valid_fast_mesh_writer(valid), "{valid:?}");
        }
        for invalid in [
            "",
            "ras-commander-fast-mesh",
            "ras-commander-fast-mesh ",
            "ras-commander-fast-mesh 0",
            "ras-commander-fast-mesh v0.1.1",
            "ras-commander-fast-mesh 0.1.a",
            "other-writer 0.1.1",
            "ras-commander-fast-mesh 0.1.1 ",
            "ras-commander-fast-mesh 0.1.1\n",
        ] {
            assert!(!valid_fast_mesh_writer(invalid), "{invalid:?}");
        }
    }

    #[test]
    fn attributes_schema_requires_null_terminated_name_padding() {
        use hdf5_reader::CompoundField;

        let make = |padding: StringPadding| {
            let f32_t = Datatype::FloatingPoint {
                size: 4,
                byte_order: ByteOrder::LittleEndian,
            };
            let u8_t = Datatype::FixedPoint {
                size: 1,
                signed: false,
                byte_order: ByteOrder::LittleEndian,
            };
            let i32_t = Datatype::FixedPoint {
                size: 4,
                signed: true,
                byte_order: ByteOrder::LittleEndian,
            };
            let name_t = Datatype::String {
                size: StringSize::Fixed(16),
                padding,
                encoding: StringEncoding::Ascii,
            };
            let fields = [
                ("Name", 0, name_t),
                ("Locked", 16, u8_t.clone()),
                ("Mann", 17, f32_t.clone()),
                ("Multiple Face Mann n", 21, u8_t.clone()),
                ("Composite LC", 22, u8_t),
                ("Cell Vol Tol", 23, f32_t.clone()),
                ("Cell Min Area Fraction", 27, f32_t.clone()),
                ("Face Profile Tol", 31, f32_t.clone()),
                ("Face Area Tol", 35, f32_t.clone()),
                ("Face Conv Ratio", 39, f32_t.clone()),
                ("Laminar Depth", 43, f32_t.clone()),
                ("Min Face Length Ratio", 47, f32_t.clone()),
                ("Spacing dx", 51, f32_t.clone()),
                ("Spacing dy", 55, f32_t.clone()),
                ("Shift dx", 59, f32_t.clone()),
                ("Shift dy", 63, f32_t),
                ("Cell Count", 67, i32_t),
            ]
            .into_iter()
            .map(|(name, byte_offset, datatype)| CompoundField {
                name: name.to_string(),
                byte_offset,
                datatype,
            })
            .collect();
            Datatype::Compound { size: 71, fields }
        };

        assert!(validate_attributes_schema(&make(StringPadding::NullTerminate)).is_ok());
        assert!(validate_attributes_schema(&make(StringPadding::SpacePad)).is_err());
        assert!(validate_attributes_schema(&make(StringPadding::NullPad)).is_err());
    }
}
