//! Native dataset names, compound fields and little-endian pipe products.

use std::collections::BTreeMap;

use anyhow::{Result, ensure};
use hdf5_reader::Hdf5File;
use serde_json::{Value, json};

use crate::input::{Input, NETWORKS};
use crate::mesh::{Mesh, Vertex};
use crate::surface::Surface;
use crate::tables::Tables;
use ras_commander_fast_preprocess_stage4::{stage1::sample_terrain_profiles, terrain::Terrain};

#[derive(Debug)]
pub struct Dataset {
    pub shape: Vec<usize>,
    pub dtype: Value,
    pub bytes: Vec<u8>,
}

pub type Products = BTreeMap<&'static str, Dataset>;

type Field<'a> = (&'a str, &'a str);

pub(crate) fn compound<const N: usize>(
    fields: &[Field<'_>],
    bytes: impl Iterator<Item = [u8; N]>,
) -> Dataset {
    let bytes = bytes.flatten().collect::<Vec<_>>();
    Dataset {
        shape: vec![bytes.len() / N],
        dtype: json!(fields),
        bytes,
    }
}

fn scalar<T: Binary>(rows: impl Iterator<Item = T>) -> Dataset {
    primitive(rows.map(|row| [row]), false)
}

fn matrix<T: Binary, const N: usize>(rows: impl Iterator<Item = [T; N]>) -> Dataset {
    primitive(rows, true)
}

trait Binary: Copy {
    const DTYPE: &'static str;
    fn bytes(self, buffer: &mut Vec<u8>);
}

macro_rules! binary {
    ($ty:ty, $dtype:literal) => {
        impl Binary for $ty {
            const DTYPE: &'static str = $dtype;
            fn bytes(self, buffer: &mut Vec<u8>) {
                buffer.extend(self.to_le_bytes());
            }
        }
    };
}
binary!(f32, "<f4");
binary!(f64, "<f8");
binary!(i32, "<i4");

fn primitive<T: Binary, const N: usize>(
    rows: impl Iterator<Item = [T; N]>,
    matrix: bool,
) -> Dataset {
    let mut bytes = Vec::new();
    let mut count = 0;
    for row in rows {
        for value in row {
            value.bytes(&mut bytes);
        }
        count += 1;
    }
    let mut shape = vec![count];
    if matrix {
        shape.push(N);
    }
    Dataset {
        shape,
        dtype: json!(T::DTYPE),
        bytes,
    }
}

fn packed_paths<'a>(
    features: impl Iterator<Item = impl Iterator<Item = &'a [Vertex]>>,
) -> Result<[Dataset; 3]> {
    let mut info = Vec::new();
    let mut parts = Vec::new();
    let mut points = Vec::new();
    for feature in features {
        let start = points.len();
        let first_part = parts.len();
        for part in feature {
            parts.push([
                i32::try_from(points.len() - start)?,
                i32::try_from(part.len())?,
            ]);
            points.extend_from_slice(part);
        }
        info.push([
            i32::try_from(start)?,
            i32::try_from(points.len() - start)?,
            i32::try_from(first_part)?,
            i32::try_from(parts.len() - first_part)?,
        ]);
    }
    Ok([
        matrix(info.into_iter()),
        matrix(parts.into_iter()),
        matrix(points.into_iter()),
    ])
}

fn packed_faces<'a>(faces: impl Iterator<Item = &'a [usize]>) -> Result<[Dataset; 2]> {
    let mut info = Vec::new();
    let mut values = Vec::new();
    for list in faces {
        info.push([i32::try_from(values.len())?, i32::try_from(list.len())?]);
        for &row in list {
            values.push(i32::try_from(row)?);
        }
    }
    Ok([matrix(info.into_iter()), scalar(values.into_iter())])
}

fn row<const N: usize>(parts: &[[u8; 4]]) -> [u8; N] {
    let mut output = [0; N];
    for (chunk, part) in output.chunks_exact_mut(4).zip(parts) {
        chunk.copy_from_slice(part);
    }
    output
}

pub fn pack(mesh: &Mesh, tables: &Tables, surface: &[Option<Surface>]) -> Result<Products> {
    ensure!(
        mesh.cells.len() == tables.cells.len() && mesh.faces.len() == tables.face_ids.len(),
        "pipe mesh and hydraulic tables have different lengths"
    );
    let [cell_info, cell_parts, cell_points] = packed_paths(
        mesh.cells
            .iter()
            .map(|cell| cell.rings.iter().map(Vec::as_slice)),
    )?;
    let [face_info, face_parts, face_points] = packed_paths(
        mesh.faces
            .iter()
            .map(|face| std::iter::once(face.points.as_slice())),
    )?;
    let [cell_faces_info, cell_faces_values] =
        packed_faces(mesh.cells.iter().map(|c| c.faces.as_slice()))?;
    let [cell_us_info, cell_us_values] =
        packed_faces(mesh.cells.iter().map(|c| c.upstream.as_slice()))?;
    let [cell_ds_info, cell_ds_values] =
        packed_faces(mesh.cells.iter().map(|c| c.downstream.as_slice()))?;
    let indices = |ids: &[usize]| {
        ids.iter()
            .map(|&id| i32::try_from(id))
            .collect::<Result<Vec<_>, _>>()
    };
    let links = indices(&mesh.links)?;
    let nodes = indices(&mesh.nodes)?;
    Ok(BTreeMap::from([
        ("Conduit Indices", scalar(links.into_iter())),
        ("Node Indices", scalar(nodes.into_iter())),
        (
            "Cells Node and Conduit IDs",
            matrix(mesh.cells.iter().map(|cell| {
                [
                    cell.node.map_or(-1, |id| id as i32),
                    cell.link.map_or(-1, |id| id as i32),
                ]
            })),
        ),
        (
            "Cells Minimum Elevations",
            scalar(mesh.cells.iter().map(|cell| cell.minimum)),
        ),
        ("Cells Face Indices Info", cell_faces_info),
        ("Cells Face Indices Values", cell_faces_values),
        ("Cells US Face Indices Info", cell_us_info),
        ("Cells US Face Indices Values", cell_us_values),
        ("Cells DS Face Indices Info", cell_ds_info),
        ("Cells DS Face Indices Values", cell_ds_values),
        ("Cell Polygons Info", cell_info),
        ("Cell Polygons Parts", cell_parts),
        ("Cell Polygons Points", cell_points),
        (
            "Faces Conduit ID and Stations",
            compound(
                &[
                    ("ConduitID", "<i4"),
                    ("ConduitStation", "<f4"),
                    ("CellUS", "<i4"),
                    ("CellDS", "<i4"),
                    ("Elevation", "<f4"),
                ],
                mesh.faces.iter().map(|face| {
                    row::<20>(&[
                        (face.link as i32).to_le_bytes(),
                        face.station.to_le_bytes(),
                        face.cell[0].to_le_bytes(),
                        face.cell[1].to_le_bytes(),
                        face.elevation.to_le_bytes(),
                    ])
                }),
            ),
        ),
        ("Face Polylines Info", face_info),
        ("Face Polylines Parts", face_parts),
        ("Face Polylines Points", face_points),
        (
            "Face Property Table",
            compound(
                &[
                    ("Normal X", "<f4"),
                    ("Normal Y", "<f4"),
                    ("Elevation", "<f4"),
                    ("Info Index", "<i4"),
                    ("Conduit Index", "<i4"),
                ],
                mesh.faces
                    .iter()
                    .zip(&tables.face_ids)
                    .map(|(face, &index)| {
                        let [a, b] = face.points;
                        row::<20>(&[
                            (-((b[1] - a[1]) as f32)).to_le_bytes(),
                            ((b[0] - a[0]) as f32).to_le_bytes(),
                            face.elevation.to_le_bytes(),
                            index.to_le_bytes(),
                            (face.link as i32).to_le_bytes(),
                        ])
                    }),
            ),
        ),
        (
            "Face Property Table Info",
            matrix(tables.face_rows.info.iter().copied()),
        ),
        (
            "Face Property Table Values",
            matrix(tables.face_rows.values.iter().copied()),
        ),
        (
            "Face Shape Points",
            compound(
                &[("Info Index", "<i4")],
                tables.shape_ids.iter().map(|index| index.to_le_bytes()),
            ),
        ),
        (
            "Face Shape Points Info",
            matrix(tables.shape_points.info.iter().copied()),
        ),
        (
            "Face Shape Points Values",
            matrix(tables.shape_points.values.iter().copied()),
        ),
        (
            "Cell Property Table",
            compound(
                &[
                    ("US Face Elevation", "<f4"),
                    ("DS Face Elevation", "<f4"),
                    ("Min Elevation", "<f4"),
                    ("Area", "<f4"),
                    ("Info Index", "<i4"),
                ],
                tables.cells.iter().map(|cell| {
                    row::<20>(&[
                        cell.elevations[0].to_le_bytes(),
                        cell.elevations[1].to_le_bytes(),
                        cell.minimum.to_le_bytes(),
                        cell.area.to_le_bytes(),
                        cell.index.to_le_bytes(),
                    ])
                }),
            ),
        ),
        (
            "Cell Property Table Info",
            matrix(tables.cell_rows.info.iter().copied()),
        ),
        (
            "Cell Property Table Values",
            matrix(tables.cell_rows.values.iter().copied()),
        ),
        (
            "Node Connectivity Info",
            matrix(tables.connectivity.info.iter().copied()),
        ),
        (
            "Node Connectivity Values",
            scalar(tables.connectivity.values.iter().copied()),
        ),
        (
            "Node Surface Connectivity",
            compound(
                &[
                    ("Node ID", "<i4"),
                    ("Layer", "|S12"),
                    ("Layer ID", "<i4"),
                    ("Sublayer ID", "<i4"),
                ],
                mesh.nodes.iter().filter_map(|&id| {
                    surface[id].map(|s| {
                        let mut output = [0; 24];
                        output[..4].copy_from_slice(&(id as i32).to_le_bytes());
                        output[4..4 + s.layer.len()].copy_from_slice(s.layer.as_bytes());
                        output[16..20].copy_from_slice(&s.index.to_le_bytes());
                        output[20..24].copy_from_slice(&s.cell.to_le_bytes());
                        output
                    })
                }),
            ),
        ),
    ]))
}

pub fn compare(file: &Hdf5File, network: &str, products: &Products) -> Result<Value> {
    compare_group(file, &format!("{NETWORKS}/{network}"), products)
}

/// HEC-RAS traces the authored conduit polyline, including instantaneous links.
pub fn terrain_profiles(input: &Input, terrain: &Terrain) -> Result<Products> {
    let lines: Vec<_> = input
        .links
        .iter()
        .map(|link| link.raw_points.as_slice())
        .collect();
    let mut info = Vec::with_capacity(lines.len());
    let mut values = Vec::new();
    for profile in sample_terrain_profiles(terrain, &lines, 0.01)? {
        info.push([i32::try_from(values.len())?, i32::try_from(profile.len())?]);
        values.extend(profile.into_iter().map(|p| [p.x, p.y]));
    }
    Ok(BTreeMap::from([
        ("Terrain Profiles Info", matrix(info.into_iter())),
        ("Terrain Profiles Values", matrix(values.into_iter())),
    ]))
}

pub fn compare_group(file: &Hdf5File, group: &str, products: &Products) -> Result<Value> {
    let mut results = BTreeMap::new();
    for (&name, product) in products {
        let path = format!("{group}/{name}");
        let value = if let Ok(ds) = file.dataset(&path) {
            let native = ds.read_raw_bytes()?;
            let shape_matches = ds
                .shape()
                .iter()
                .copied()
                .eq(product.shape.iter().map(|&n| n as u64));
            let dtype = match ds.dtype() {
                hdf5_reader::Datatype::Compound { fields, .. } => json!(
                    fields
                        .iter()
                        .map(|f| (
                            &f.name,
                            ras_commander_fast_preprocess_hdf::attrs::dtype_name(&f.datatype)
                        ))
                        .collect::<Vec<_>>()
                ),
                primitive => json!(ras_commander_fast_preprocess_hdf::attrs::dtype_name(
                    primitive
                )),
            };
            let byte_matches = product.bytes == native;
            let record_width = product
                .bytes
                .len()
                .checked_div(product.shape[0])
                .unwrap_or(1)
                .max(1);
            let differing_rows = native
                .chunks(record_width)
                .zip(product.bytes.chunks(record_width))
                .filter(|(a, b)| a != b)
                .count()
                + native
                    .len()
                    .div_ceil(record_width)
                    .abs_diff(product.shape[0]);
            json!({"bitwise": shape_matches && dtype == product.dtype && byte_matches,
                "shape_matches": shape_matches, "dtype_matches": dtype == product.dtype,
                "native_shape": ds.shape(), "rust_shape": product.shape, "differing_rows": differing_rows})
        } else {
            json!({"bitwise": false, "status": "native_dataset_missing"})
        };
        results.insert(name, value);
    }
    Ok(json!(results))
}
