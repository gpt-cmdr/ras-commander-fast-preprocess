//! Pack face and cell hydraulic curves in mesh order.

use std::collections::HashMap;

use anyhow::{Context, Result, ensure};

use crate::input::Input;
use crate::mesh::{Hydraulics, Mesh, NAN, circle, polygon_area};
use crate::shape::{self, FaceRow, Point, Shape};
use crate::volume::{self, VolumeRow};

#[derive(Clone, Copy, Debug, Default)]
pub struct Corrections {
    pub conspan_height: bool,
    pub junction_invert: bool,
    pub link_drop: bool,
    pub culvert_volume: bool,
}

#[derive(Debug, Default)]
pub struct Packed<T> {
    pub info: Vec<[i32; 2]>,
    pub values: Vec<T>,
}

impl<T: Copy> Packed<T> {
    fn push(&mut self, values: &[T]) -> Result<i32> {
        let index = i32::try_from(self.info.len())?;
        self.info.push([
            i32::try_from(self.values.len())?,
            i32::try_from(values.len())?,
        ]);
        self.values.extend_from_slice(values);
        Ok(index)
    }
}

#[derive(Debug)]
pub struct CellProperty {
    pub elevations: [f32; 2],
    pub minimum: f32,
    pub area: f32,
    pub index: i32,
}

#[derive(Debug, Default)]
pub struct Tables {
    pub face_ids: Vec<i32>,
    pub face_rows: Packed<FaceRow>,
    pub shape_ids: Vec<i32>,
    pub shape_points: Packed<[f32; 2]>,
    pub cells: Vec<CellProperty>,
    pub cell_rows: Packed<VolumeRow>,
    pub connectivity: Packed<i32>,
}

type ShapeKey = (Shape, u32, u32);

pub fn splay(input: &Input, node: usize) -> (Vec<usize>, Vec<usize>) {
    let mut node_seen = vec![false; input.nodes.len()];
    let mut link_seen = vec![false; input.links.len()];
    let mut nodes = Vec::new();
    let mut links = Vec::new();
    let mut stack = vec![(node, None)];
    while let Some((index, via)) = stack.pop() {
        if let Some(link) = via
            && !std::mem::replace(&mut link_seen[link], true)
        {
            links.push(link);
        }
        if std::mem::replace(&mut node_seen[index], true) {
            continue;
        }
        nodes.push(index);
        stack.extend(
            input.nodes[index]
                .incoming
                .iter()
                .rev()
                .filter_map(|&link| {
                    input.links[link]
                        .instantaneous
                        .then_some((input.links[link].ends[0], Some(link)))
                }),
        );
    }
    (nodes, links)
}

pub fn build(
    input: &Input,
    mesh: &Mesh,
    hydraulic: &Hydraulics,
    gravity: f32,
    corrections: Corrections,
) -> Result<Tables> {
    // Weir / Orifice coefficients are authoring attributes. Native 7.0.2
    // completion leaves those fields in place and writes ordinary pipe tables.
    let mut tables = Tables::default();
    let mut faces = HashMap::new();
    let mut shapes = HashMap::new();
    let mut link_profiles = vec![None; input.links.len()];
    let key = |id: usize| {
        let link = &input.links[id];
        (link.open_shape, link.rise.to_bits(), link.span.to_bits())
    };
    for face in &mesh.faces {
        let id = face.link;
        let link = &input.links[id];
        let shape_key = key(id);
        let face_key = (shape_key, link.roughness.to_bits());
        let (face_index, shape_index) = if let Some(&indices) = faces.get(&face_key) {
            indices
        } else {
            let (points, rows) = shape::section(
                link.open_shape,
                link.rise,
                link.span,
                link.roughness,
                gravity,
                corrections.conspan_height,
            )
            .with_context(|| format!("building section of conduit {:?}", link.name))?;
            let face_index = tables.face_rows.push(&rows)?;
            let shape_index = if let Some(&index) = shapes.get(&shape_key) {
                index
            } else {
                let index = tables.shape_points.push(&points)?;
                shapes.insert(shape_key, index);
                index
            };
            faces.insert(face_key, (face_index, shape_index));
            (face_index, shape_index)
        };
        let start = tables.face_rows.info[face_index as usize][0] as usize;
        link_profiles[id] = Some(tables.face_rows.values[start..start + 17].try_into()?);
        tables.face_ids.push(face_index);
        tables.shape_ids.push(shape_index);
    }
    for &id in &mesh.links {
        let link = &input.links[id];
        if link_profiles[id].is_none() {
            link_profiles[id] = Some(
                shape::section(
                    link.open_shape,
                    link.rise,
                    link.span,
                    link.roughness,
                    gravity,
                    corrections.conspan_height,
                )
                .with_context(|| format!("building section of conduit {:?}", link.name))?
                .1,
            );
        }
    }
    let options = NodeTables {
        input,
        mesh,
        hydraulic,
        profiles: &link_profiles,
        corrections,
    };
    let local_nodes: HashMap<_, _> = mesh
        .nodes
        .iter()
        .enumerate()
        .map(|(i, &id)| (id, i as i32))
        .collect();
    for &id in &mesh.nodes {
        let (nodes, _) = splay(input, id);
        let local: Vec<_> = nodes.iter().map(|node| local_nodes[node]).collect();
        tables.connectivity.push(&local)?;
    }

    let mut link_indices: HashMap<(ShapeKey, u64, u64, u32), i32> = HashMap::new();
    for cell in &mesh.cells {
        let area = cell
            .rings
            .iter()
            .map(|ring| polygon_area(ring))
            .sum::<f64>()
            .abs() as f32;
        let (elevations, minimum, index) = if let Some(link) = cell.link {
            let [us, ds] = [
                &mesh.faces[cell.upstream[0]],
                &mesh.faces[cell.downstream[0]],
            ];
            let length = f64::from(ds.station) - f64::from(us.station);
            ensure!(
                length > 0.0,
                "conduit {:?} has a zero-length cell",
                input.links[link].name
            );
            let [up, down] = hydraulic.inverts[link];
            let round = |value: f64| (value * 1e4).round_ties_even().to_bits();
            let drop = if corrections.link_drop {
                (us.elevation - ds.elevation).abs().to_bits()
            } else {
                0
            };
            let cache_key = (
                key(link),
                round(f64::from((up - down).abs()) / length),
                round(length),
                drop,
            );
            let index = if let Some(&index) = link_indices.get(&cache_key) {
                index
            } else {
                let rows = options.link(link, us.elevation, ds.elevation, length);
                let index = tables.cell_rows.push(&rows)?;
                link_indices.insert(cache_key, index);
                index
            };
            ([us.elevation, ds.elevation], cell.minimum, index)
        } else {
            let (minimum, rows) = options.node(cell)?;
            ([NAN; 2], minimum, tables.cell_rows.push(&rows)?)
        };
        tables.cells.push(CellProperty {
            elevations,
            minimum,
            area,
            index,
        });
    }
    Ok(tables)
}

struct NodeTables<'a> {
    input: &'a Input,
    mesh: &'a Mesh,
    hydraulic: &'a Hydraulics,
    profiles: &'a [Option<[FaceRow; 17]>],
    corrections: Corrections,
}

impl NodeTables<'_> {
    fn link(&self, id: usize, upstream: f32, downstream: f32, length: f64) -> [VolumeRow; 10] {
        volume::link(
            self.input.links[id].rise,
            upstream,
            downstream,
            length,
            self.profiles[id].as_ref().unwrap(),
        )
    }

    fn storage(&self, id: usize) -> [VolumeRow; 10] {
        let node = &self.input.nodes[id];
        let crowns = node
            .incoming
            .iter()
            .map(|&link| self.hydraulic.inverts[link][1] + self.input.links[link].rise)
            .chain(
                node.outgoing
                    .iter()
                    .map(|&link| self.hydraulic.inverts[link][0] + self.input.links[link].rise),
            );
        let crown = crowns.reduce(f32::max).unwrap_or(f32::NAN);
        let height = (node.reference() - node.invert).max(crown - node.invert);
        volume::junction_box(height, node.radius(false))
    }

    fn node(&self, cell: &crate::mesh::Cell) -> Result<(f32, Vec<VolumeRow>)> {
        let id = cell.node.context("cell has neither conduit nor node")?;
        let node = &self.input.nodes[id];
        let base = node.invert;
        // Node volumes use the modified-terrain test; see `Hydraulics::volume_horizontal`.
        let horizontal = self.hydraulic.volume_horizontal[id];
        let radius = node.radius(horizontal);
        let mut parts = Vec::new();
        for (end, faces) in [(1, &cell.upstream), (0, &cell.downstream)] {
            for &face in faces {
                let f = &self.mesh.faces[face];
                let is_boundary = f.cell.contains(&-1);
                if (end == 0 || self.corrections.culvert_volume) && is_boundary {
                    continue;
                }
                let link = &self.input.links[f.link];
                let station = f64::from(f.station);
                let limit = if end == 0 {
                    radius
                } else {
                    link.length - radius
                };
                let width = if end == 0 {
                    station - limit
                } else {
                    limit - station
                };
                if width <= 0.0 {
                    continue;
                }
                let elevation = if radius > 0.0 {
                    self.hydraulic.elevation(self.input, f.link, limit)
                } else {
                    base
                };
                let invert = if radius > 0.0 && (!self.corrections.junction_invert || end == 0) {
                    f.elevation
                } else {
                    f.elevation.min(elevation)
                };
                parts.push((invert, self.link(f.link, f.elevation, elevation, width)));
            }
        }
        if radius > 0.0 {
            parts.push((base, self.storage(id)));
        }

        let (nodes, links) = splay(self.input, id);
        for other in nodes.into_iter().skip(1) {
            let node = &self.input.nodes[other];
            if node.area > 0.0 && !self.hydraulic.horizontal[other] {
                parts.push((node.invert, self.storage(other)));
            }
        }
        for link_id in links {
            let link = &self.input.links[link_id];
            let mut section = [0.0, link.length];
            for (end, station) in section.iter_mut().enumerate() {
                let node = &self.input.nodes[link.ends[end]];
                let radius = self.hydraulic.radii[link_id][end];
                if radius > 0.0 {
                    *station = intersection(&link.points, &circle(node.point, radius))
                        .with_context(|| {
                            format!(
                                "instantaneous conduit {:?} does not cross node {:?} polygon",
                                link.name, node.name
                            )
                        })?;
                }
            }
            let [up, down] =
                section.map(|station| self.hydraulic.elevation(self.input, link_id, station));
            // Native rounds the downstream station before subtracting the upstream
            // intersection in f64. Rounding both changes BeaverLake's splay volumes.
            let length = f64::from(section[1] as f32) - section[0];
            ensure!(
                length > 0.0,
                "instantaneous conduit {:?} has no length between node polygons",
                link.name
            );
            parts.push((up.min(down), self.link(link_id, up, down, length)));
        }
        volume::combine(&parts)
            .with_context(|| format!("pipe node {:?} cell has no volume contribution", node.name))
    }
}

fn intersection(line: &[Point], polygon: &[Point]) -> Option<f64> {
    let sub = |a: Point, b: Point| [a[0] - b[0], a[1] - b[1]];
    let cross = |a: Point, b: Point| a[0] * b[1] - a[1] * b[0];
    let mut station = 0.0;
    for segment in line.windows(2) {
        let direction = sub(segment[1], segment[0]);
        let length = crate::input::distance(segment[0], segment[1]);
        for edge in polygon.windows(2) {
            let side = sub(edge[1], edge[0]);
            let delta = sub(edge[0], segment[0]);
            let denominator = cross(direction, side);
            if denominator == 0.0 {
                continue;
            }
            let t = cross(delta, side) / denominator;
            let u = cross(delta, direction) / denominator;
            if (0.0..=1.0).contains(&t) && (0.0..=1.0).contains(&u) {
                return Some(station + length * t);
            }
        }
        station += length;
    }
    None
}
