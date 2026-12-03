//! Authored pipe features and their endpoint relationships.

use std::collections::{BTreeMap, HashMap};
use std::f64::consts::PI;

use anyhow::{Context, Result, bail, ensure};
use hdf5_reader::{H5Type, Hdf5File};
use ras_commander_fast_preprocess_hdf::attrs::{
    AttrValue, decode_attributes, decode_compound_records,
};
use ras_commander_fast_preprocess_stage4::{stage1::UnmodifiedSampler, terrain::Terrain};

use crate::shape::{Point, Shape};

pub const NETWORKS: &str = "Geometry/Pipe Networks";
pub const CONDUITS: &str = "Geometry/Pipe Conduits";
const NODES: &str = "Geometry/Pipe Nodes";
type Record = BTreeMap<String, AttrValue>;

#[derive(Debug)]
pub struct Input {
    pub networks: Vec<String>,
    pub nodes: Vec<Node>,
    pub links: Vec<Link>,
    pub pinned: bool,
}

#[derive(Debug)]
pub struct Node {
    pub name: String,
    pub point: Point,
    pub invert: f32,
    pub terrain: f32,
    pub terrain_override: f32,
    pub area: f32,
    pub stored_horizontal: bool,
    pub incoming: Vec<usize>,
    pub outgoing: Vec<usize>,
}

impl Node {
    /// Reference elevation of the refreshed node: the override, else the terrain elevation
    /// (resampled with the terrain modifications when the terrain is available).
    pub fn reference(&self) -> f32 {
        if self.terrain_override.is_nan() {
            self.terrain
        } else {
            self.terrain_override
        }
    }

    pub fn connections(&self) -> impl Iterator<Item = usize> + '_ {
        self.incoming.iter().chain(&self.outgoing).copied()
    }

    pub fn count(&self) -> usize {
        self.incoming.len() + self.outgoing.len()
    }

    pub fn radius(&self, horizontal: bool) -> f64 {
        if horizontal {
            0.0
        } else {
            (f64::from(self.area) / PI).sqrt()
        }
    }
}

#[derive(Debug)]
pub struct Link {
    pub name: String,
    pub network: String,
    pub ends: [usize; 2],
    pub points: Vec<Point>,
    pub raw_points: Vec<Point>,
    pub length: f64,
    pub raw_length: f64,
    pub max_cell: f32,
    pub open_shape: Shape,
    pub rise: f32,
    pub span: f32,
    pub roughness: f32,
    pub offsets: [f32; 2],
    pub stored_inverts: [Option<f32>; 2],
    pub instantaneous: bool,
}

impl Link {
    pub fn width(&self) -> f64 {
        f64::from(self.span)
    }
}

impl Input {
    /// Sample terrain for the hydraulic calculations. Keep the authored node records intact.
    ///
    /// Native 7.0.2 refreshes each node in memory from a sample of the level-zero terrain with
    /// the terrain modifications applied, rounded to two decimals (ties to even). Only the node
    /// volume tables use the refresh; the mesh uses the stored `Node Type`. Returns the number of
    /// nodes whose sample differs from the stored `Terrain Elevation`, and the number that the
    /// modifications move.
    pub fn resample_terrain(&mut self, terrain: &Terrain) -> Result<[usize; 2]> {
        if let Some(modifications) = &terrain.modifications {
            ensure!(
                modifications.only_polygon_layers(),
                "pipe-node sampling on ground-line or ellipse terrain modifications has not been qualified"
            );
        }
        let sampler = UnmodifiedSampler::new(terrain)?;
        let round = |z: f64| ((z * 100.0).round_ties_even() / 100.0) as f32;
        let [mut changed, mut modified] = [0, 0];
        for node in &mut self.nodes {
            let [x, y] = node.point;
            let z = sampler.sample_point(x, y)?;
            let unmodified = round(z);
            let elevation = match &terrain.modifications {
                Some(modifications) => round(f64::from(modifications.apply_point(x, y, z as f32))),
                None => unmodified,
            };
            changed += usize::from(elevation.to_bits() != node.terrain.to_bits());
            modified += usize::from(elevation.to_bits() != unmodified.to_bits());
            node.terrain = elevation;
        }
        Ok([changed, modified])
    }

    pub fn read(file: &Hdf5File) -> Result<Option<Self>> {
        let Ok(conduits_table) = file.dataset(&format!("{CONDUITS}/Attributes")) else {
            return Ok(None);
        };
        if conduits_table.shape().first() == Some(&0) {
            return Ok(None);
        }
        let networks = records(file, &format!("{NETWORKS}/Attributes"))?
            .iter()
            .map(|r| text(r, "Name").map(str::to_owned))
            .collect::<Result<Vec<_>>>()?;
        ensure!(
            !networks.is_empty(),
            "pipe conduits exist without a pipe network"
        );
        let mut lookup = HashMap::new();
        let mut nodes = Vec::new();
        let coordinates = rows::<f64, 2>(file, &format!("{NODES}/Points"))?;
        let node_records = records(file, &format!("{NODES}/Attributes"))?;
        ensure!(
            node_records.len() == coordinates.len(),
            "pipe node count does not match the points"
        );
        for (record, point) in node_records.iter().zip(coordinates) {
            let name = text(record, "Name")?.to_owned();
            ensure!(
                lookup
                    .insert(name.to_ascii_lowercase(), nodes.len())
                    .is_none(),
                "duplicate pipe node {name:?}"
            );
            let area = number(record, "Base Area")?;
            ensure!(
                area.is_finite() && area >= 0.0,
                "pipe node {name:?} has invalid Base Area"
            );
            let node_type = text(record, "Node Type")?;
            nodes.push(Node {
                name,
                point,
                area,
                invert: number(record, "Invert Elevation")?,
                terrain: number(record, "Terrain Elevation")?,
                terrain_override: number(record, "Terrain Elevation Override")?,
                stored_horizontal: node_type.eq_ignore_ascii_case("External")
                    || node_type.eq_ignore_ascii_case("Culvert Opening"),
                incoming: Vec::new(),
                outgoing: Vec::new(),
            });
        }
        let coordinates = rows::<f64, 2>(file, &format!("{CONDUITS}/Polyline Points"))?;
        let polylines = rows::<i32, 4>(file, &format!("{CONDUITS}/Polyline Info"))?;
        let conduit_records = records(file, &format!("{CONDUITS}/Attributes"))?;
        ensure!(
            conduit_records.len() == polylines.len(),
            "pipe conduit count does not match the polylines"
        );
        // HEC-RAS 7.0.2 writes the named inlet and gate columns. Older releases stored drop
        // inlets and flap gates in columns that 7.0.2 migrates when it writes the geometry;
        // the engine does not reproduce that migration.
        ensure!(
            node_records
                .first()
                .is_none_or(|node| node.contains_key("Top Inlet Type"))
                && conduit_records
                    .first()
                    .is_none_or(|link| link.contains_key("DS Gate Type")),
            "pipe attributes use a pre-7.0.2 layout (no Top Inlet Type or DS Gate Type column); re-save or convert the project in HEC-RAS 7.0.2 first"
        );
        let mut links = Vec::new();
        for (record, [start, count, _, parts]) in conduit_records.iter().zip(polylines) {
            let name = text(record, "Name")?.to_owned();
            let network = text(record, "System Name")?.to_owned();
            ensure!(
                networks.iter().any(|n| n.eq_ignore_ascii_case(&network)),
                "conduit {name:?} belongs to unknown network {network:?}"
            );
            let endpoint = |key| -> Result<usize> {
                let end = text(record, key)?;
                lookup
                    .get(&end.to_ascii_lowercase())
                    .copied()
                    .with_context(|| format!("conduit {name:?} has unknown {key} {end:?}"))
            };
            let ends = [endpoint("US Node")?, endpoint("DS Node")?];
            let [us, ds] = ends;
            ensure!(
                start >= 0 && count >= 2 && parts == 1,
                "conduit {name:?} has an invalid polyline"
            );
            let raw = coordinates
                .get(start as usize..start as usize + count as usize)
                .with_context(|| format!("conduit {name:?} polyline points are out of range"))?;
            let raw_length = length(raw);
            let mut points = Vec::with_capacity(raw.len() + 2);
            points.push(nodes[us].point);
            points.extend(raw);
            points.push(nodes[ds].point);
            points.dedup();
            let length = length(&points);
            let rise = number(record, "Rise")?;
            let span = number(record, "Span")?;
            let max_cell = number(record, "Max Cell Length")?;
            ensure!(
                [
                    length,
                    f64::from(rise),
                    f64::from(span),
                    f64::from(max_cell)
                ]
                .iter()
                .all(|x| x.is_finite() && *x > 0.0),
                "conduit {name:?} has invalid dimensions"
            );
            let approach = text(record, "Modeling Approach")?;
            let instantaneous = if approach.eq_ignore_ascii_case("Instantaneous") {
                true
            } else if approach.eq_ignore_ascii_case("Hydraulic") {
                false
            } else {
                bail!("conduit {name:?} uses unknown Modeling Approach {approach:?}");
            };
            let open_shape = text(record, "Shape")?
                .parse()
                .with_context(|| format!("pipe conduit {name:?}"))?;
            let index = links.len();
            nodes[us].outgoing.push(index);
            nodes[ds].incoming.push(index);
            links.push(Link {
                name,
                network,
                ends,
                points,
                raw_points: raw.to_vec(),
                length,
                raw_length,
                max_cell,
                open_shape,
                rise,
                span,
                roughness: number(record, "Manning's n")?,
                offsets: [number(record, "US Offset")?, number(record, "DS Offset")?],
                stored_inverts: ["US Elevation", "DS Elevation"].map(|key| {
                    record
                        .get(key)
                        .and_then(AttrValue::as_f64)
                        .map(|v| v as f32)
                }),
                instantaneous,
            });
            // Use the original polyline endpoints for the distance rule after collecting all links.
        }
        for (link, [start, count, ..]) in links
            .iter()
            .zip(rows::<i32, 4>(file, &format!("{CONDUITS}/Polyline Info"))?)
        {
            for (end, coordinate) in [start, start + count - 1].into_iter().enumerate() {
                let node = &nodes[link.ends[end]];
                let radius = node.radius(node.stored_horizontal);
                let buffer = if radius > 0.0 {
                    radius * 0.05
                } else {
                    node.connections()
                        .map(|index| f64::from(links[index].max_cell / 2.0))
                        .fold(0.0, f64::max)
                };
                ensure!(
                    distance(node.point, coordinates[coordinate as usize]) <= radius + buffer,
                    "conduit {:?} endpoint lies outside the connection distance of node {:?}",
                    link.name,
                    node.name
                );
                ensure!(
                    node.connections()
                        .all(|index| links[index].network.eq_ignore_ascii_case(&link.network)),
                    "node {:?} connects conduits from different pipe networks",
                    node.name
                );
            }
        }
        let attributes = decode_attributes(&file.group(NETWORKS)?.attributes()?);
        let pinned = attributes
            .get("Pin Property Tables")
            .and_then(AttrValue::as_i64)
            .is_some_and(|value| value != 0);
        Ok(Some(Self {
            networks,
            nodes,
            links,
            pinned,
        }))
    }
}

pub fn distance(a: Point, b: Point) -> f64 {
    let x = b[0] - a[0];
    let y = b[1] - a[1];
    (x * x + y * y).sqrt()
}

fn length(points: &[Point]) -> f64 {
    points
        .windows(2)
        .map(|pair| distance(pair[0], pair[1]))
        .sum()
}

pub fn rows<T: H5Type + Copy, const N: usize>(file: &Hdf5File, path: &str) -> Result<Vec<[T; N]>> {
    let ds = file.dataset(path).with_context(|| path.to_owned())?;
    ensure!(
        ds.shape().len() == 2 && ds.shape()[1] == N as u64,
        "{path} must have {N} columns"
    );
    let flat = ds.read_array::<T>()?;
    let data = flat.as_slice().context("HDF rows must be contiguous")?;
    Ok(data
        .chunks_exact(N)
        .map(|row| row.try_into().unwrap())
        .collect())
}

pub fn records(file: &Hdf5File, path: &str) -> Result<Vec<Record>> {
    let ds = file.dataset(path).with_context(|| path.to_owned())?;
    decode_compound_records(&ds.read_raw_bytes()?, ds.dtype())
        .with_context(|| format!("{path} must be a compound dataset"))
}

pub fn text<'a>(record: &'a Record, key: &str) -> Result<&'a str> {
    record
        .get(key)
        .and_then(AttrValue::as_str)
        .with_context(|| format!("missing pipe string {key:?}"))
}

fn number(record: &Record, key: &str) -> Result<f32> {
    record
        .get(key)
        .and_then(AttrValue::as_f32)
        .with_context(|| format!("missing pipe number {key:?}"))
}
