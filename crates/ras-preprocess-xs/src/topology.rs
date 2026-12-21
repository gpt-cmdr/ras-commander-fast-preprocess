//! Compiled 1D solver connectivity (workstream S2): `Node Info`, `NODE2ICS`, `IBC_CON`,
//! `Reach Connections`, `Skyline` and `GeomPreprocess/Storage Areas` (`NSAC`, `NSACON`).
//!
//! The tables follow from the authored geometry: the river reaches, their cross sections,
//! the structures, the storage and 2D areas, and the junction endpoint order of the
//! plain-text geometry. The rules reproduce the native 7.0.2 outputs of the S2 fixtures
//! Anything those sources do not
//! cover is refused with a reason instead of guessed.
//!
//! Solver unknowns are numbered reach by reach: two per cross section (discharge, then
//! stage). The row of each 1D storage area follows the last reach that references it (a
//! lateral structure's headwater reach or a reach end at the area); an area no reach
//! references follows the first reach. The `Skyline` profile is the envelope of the
//! equation pattern: `ILEFT` is each row's distance to its lowest column and `IHIGH` each
//! column's distance to its highest row; elimination fill stays inside that envelope.

use std::collections::BTreeMap;

use anyhow::{Context, Result, bail, ensure};
use hdf5_reader::{Dataset, Hdf5File};
use ras_commander_fast_preprocess_hdf::attrs::{decode_attributes, decode_compound_records};
use ras_commander_fast_preprocess_hdf::{AttrValue, GeometryHdf};

use crate::JunctionLayout;

pub const GEOM_PREPROCESS: &str = "Geometry/GeomPreprocess";
/// Groups this module writes, relative to `Geometry/GeomPreprocess`.
pub const TOPOLOGY_GROUPS: [&str; 6] = [
    "IBC_CON",
    "NODE2ICS",
    "Node Info",
    "Reach Connections",
    "Skyline",
    "Storage Areas",
];

type Record = BTreeMap<String, AttrValue>;

/// The element type of a product dataset.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Element {
    I32,
    F32,
    F64,
    /// Fixed-length ASCII, space padded (`H5T_STR_SPACEPAD`), of this width.
    Text(usize),
    /// `Node Info/Node Attributes`: River S16, Reach S16, Station S8, Name S16, Type S16,
    /// `Snet Type` int32 (76 bytes, strings space padded).
    NodeAttributes,
}

impl Element {
    /// The numpy-style type string recorded in the bundle manifest.
    pub fn dtype(&self) -> String {
        match self {
            Self::I32 => "<i4".into(),
            Self::F32 => "<f4".into(),
            Self::F64 => "<f8".into(),
            Self::Text(width) => format!("|S{width}"),
            Self::NodeAttributes => "node-attributes".into(),
        }
    }

    pub fn size(&self) -> usize {
        match self {
            Self::I32 | Self::F32 => 4,
            Self::F64 => 8,
            Self::Text(width) => *width,
            Self::NodeAttributes => NODE_RECORD,
        }
    }
}

/// One computed dataset: its full path, shape, element type and little-endian bytes.
#[derive(Clone, Debug)]
pub struct Product {
    pub path: String,
    pub shape: Vec<usize>,
    pub element: Element,
    pub bytes: Vec<u8>,
}

impl Product {
    fn i32(path: String, shape: Vec<usize>, values: &[i32]) -> Self {
        Self {
            path,
            shape,
            element: Element::I32,
            bytes: values.iter().flat_map(|v| v.to_le_bytes()).collect(),
        }
    }

    fn f32(path: String, shape: Vec<usize>, values: &[f32]) -> Self {
        Self {
            path,
            shape,
            element: Element::F32,
            bytes: values.iter().flat_map(|v| v.to_le_bytes()).collect(),
        }
    }

    pub(crate) fn f64(path: String, values: &[f64]) -> Self {
        Self {
            path,
            shape: vec![values.len()],
            element: Element::F64,
            bytes: values.iter().flat_map(|v| v.to_le_bytes()).collect(),
        }
    }

    fn text(path: String, width: usize, values: &[String]) -> Self {
        let mut bytes = Vec::with_capacity(width * values.len());
        for value in values {
            bytes.extend(padded(value, width));
        }
        Self {
            path,
            shape: vec![values.len()],
            element: Element::Text(width),
            bytes,
        }
    }
}

/// An int32 scalar attribute on a product group.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GroupAttribute {
    pub group: String,
    pub name: String,
    pub value: i32,
}

/// The compiled connectivity of one geometry.
#[derive(Clone, Debug, Default)]
pub struct Topology {
    pub products: Vec<Product>,
    pub attributes: Vec<GroupAttribute>,
    /// Groups below `Geometry/GeomPreprocess` that the products replace whole.
    pub groups: Vec<String>,
    pub nodes: usize,
    pub internal_boundaries: usize,
    pub rows: usize,
}

const NODE_RECORD: usize = 76;

fn padded(value: &str, width: usize) -> Vec<u8> {
    let mut bytes: Vec<u8> = value.bytes().take(width).collect();
    bytes.resize(width, b' ');
    bytes
}

fn truncate(value: &str, width: usize) -> String {
    value.chars().take(width).collect()
}

// ------------------------------------------------------------------ authored inputs

#[derive(Clone, Debug)]
struct ReachInput {
    river: String,
    reach: String,
    us: End,
    ds: End,
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum End {
    External,
    Junction(String),
    StorageArea(String),
    FlowArea2D(String),
}

impl End {
    fn area_name(&self) -> Option<&str> {
        match self {
            Self::StorageArea(name) | Self::FlowArea2D(name) => Some(name),
            Self::External | Self::Junction(_) => None,
        }
    }
}

#[derive(Clone, Debug)]
struct SectionInput {
    river: String,
    reach: String,
    station: String,
    name: String,
}

#[derive(Clone, Debug, Default)]
struct StructureInput {
    kind: String,
    river: String,
    reach: String,
    station: String,
    connection: String,
    us_type: String,
    us_station: String,
    us_area: String,
    ds_type: String,
    ds_river: String,
    ds_reach: String,
    ds_station: String,
    ds_area: String,
    node_name: String,
    mode: String,
    use_rc_family: bool,
}

impl StructureInput {
    /// A connection evaluated through a rating family (WR, SA Conn Sp): native gives
    /// one to a Weir/Gate/Culverts connection with Use RC Family set, culverts or not.
    fn family_connection(&self) -> bool {
        self.kind == "Connection" && self.mode == "Weir/Gate/Culverts" && self.use_rc_family
    }

    fn mesh_bridge_opening(&self) -> bool {
        self.mode == "Bridge Opening" && self.us_type == "2D" && self.ds_type == "2D"
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AreaKind {
    Storage,
    TwoD,
}

/// One end of a pump station: a cross section, or a storage or 2D area.
#[derive(Clone, Debug)]
struct PumpEnd {
    river: String,
    reach: String,
    station: String,
    area: String,
    pipe_node: Option<String>,
    distance: Option<f64>,
}

impl PumpEnd {
    fn is_cross_section(&self, input: &TopologyInput) -> bool {
        self.area.is_empty()
            && self.pipe_node.as_deref() == Some("")
            && self
                .distance
                .is_some_and(|distance| distance == 0.0 || distance.is_nan())
            && input.sections.iter().any(|section| {
                section.river == self.river
                    && section.reach == self.reach
                    && section.station == self.station
            })
    }

    fn is_storage_area(&self, input: &TopologyInput) -> bool {
        self.river.is_empty()
            && self.reach.is_empty()
            && self.station.is_empty()
            && self.pipe_node.as_deref() == Some("")
            && self
                .distance
                .is_some_and(|distance| distance == 0.0 || distance.is_nan())
            && input
                .areas
                .iter()
                .any(|(name, kind)| name == &self.area && *kind == AreaKind::Storage)
    }
}

#[derive(Clone, Debug)]
struct PumpInput {
    name: String,
    inlet: PumpEnd,
    outlet: PumpEnd,
}

/// The authored inputs of the connectivity compiler.
#[derive(Clone, Debug, Default)]
pub struct TopologyInput {
    reaches: Vec<ReachInput>,
    sections: Vec<SectionInput>,
    structures: Vec<StructureInput>,
    areas: Vec<(String, AreaKind)>,
    pumps: Vec<PumpInput>,
    mesh_nsacon_fill: i32,
    // One-based upstream cross-section index and station text of the boundary node.
    ungaged_boundaries: BTreeMap<usize, String>,
}

fn records(dataset: &Dataset) -> Result<Vec<Record>> {
    decode_compound_records(&dataset.read_raw_bytes()?, dataset.dtype())
        .context("expected a compound HDF5 dataset")
}

fn rows_of(file: &Hdf5File, path: &str) -> Result<Vec<Record>> {
    match file.dataset(path) {
        Ok(ds) if ds.shape().first().is_some_and(|n| *n > 0) => records(&ds),
        _ => Ok(Vec::new()),
    }
}

fn text(row: &Record, key: &str) -> Result<String> {
    row.get(key)
        .and_then(AttrValue::as_str)
        .map(|s| s.trim().to_owned())
        .with_context(|| format!("missing text field {key}"))
}

fn integer(row: &Record, key: &str) -> Result<i32> {
    let value = row
        .get(key)
        .and_then(AttrValue::as_i64)
        .with_context(|| format!("missing integer field {key}"))?;
    Ok(i32::try_from(value)?)
}

fn end(kind: &str, name: String) -> Result<End> {
    Ok(match kind {
        "External" => End::External,
        "Junction" => End::Junction(name),
        "Storage Area" => End::StorageArea(name),
        "2D Flow Area" => End::FlowArea2D(name),
        other => bail!("reach end type {other:?} is not qualified"),
    })
}

/// `Storage Area=` names of the plain-text geometry, in text order.
fn text_area_order(text: &str) -> Vec<String> {
    text.lines()
        .filter_map(|line| line.strip_prefix("Storage Area="))
        .map(|rest| rest.split(',').next().unwrap_or_default().trim().to_owned())
        .collect()
}

/// Fill for unused direct mesh slots in the packed storage-connection table.
fn mesh_nsacon_fill(file_version: Option<&str>) -> i32 {
    match file_version {
        Some("HEC-RAS 7.0.1 June 2026") => i32::from_le_bytes([0xcd; 4]),
        _ => 0,
    }
}

/// Read the authored inputs. `text_geometry` is the plain-text `.g##`, used for the area
/// order when the geometry holds both storage and 2D areas.
pub fn read_topology_input(
    hdf: &GeometryHdf,
    text_geometry: Option<&str>,
) -> Result<TopologyInput> {
    let file = hdf.file();
    let reaches = rows_of(file, "Geometry/River Centerlines/Attributes")?
        .iter()
        .map(|row| {
            Ok(ReachInput {
                river: text(row, "River Name")?,
                reach: text(row, "Reach Name")?,
                us: end(&text(row, "US Type")?, text(row, "US Name")?)?,
                ds: end(&text(row, "DS Type")?, text(row, "DS Name")?)?,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let sections = rows_of(file, "Geometry/Cross Sections/Attributes")?
        .iter()
        .map(|row| {
            Ok(SectionInput {
                river: text(row, "River")?,
                reach: text(row, "Reach")?,
                station: text(row, "RS")?,
                name: text(row, "Name")?,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let structures = rows_of(file, "Geometry/Structures/Attributes")?
        .iter()
        .map(|row| {
            Ok(StructureInput {
                kind: text(row, "Type")?,
                river: text(row, "River")?,
                reach: text(row, "Reach")?,
                station: text(row, "RS")?,
                connection: text(row, "Connection")?,
                us_type: text(row, "US Type")?,
                us_station: text(row, "US RS")?,
                us_area: text(row, "US SA/2D")?,
                ds_type: text(row, "DS Type")?,
                ds_river: text(row, "DS River")?,
                ds_reach: text(row, "DS Reach")?,
                ds_station: text(row, "DS RS")?,
                ds_area: text(row, "DS SA/2D")?,
                node_name: text(row, "Node Name")?,
                mode: text(row, "Mode")?,
                use_rc_family: integer(row, "Use RC Family")? != 0,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let storage: Vec<String> = rows_of(file, "Geometry/Storage Areas/Attributes")?
        .iter()
        .map(|row| text(row, "Name"))
        .collect::<Result<_>>()?;
    let two_d: Vec<String> = rows_of(file, "Geometry/2D Flow Areas/Attributes")?
        .iter()
        .map(|row| text(row, "Name"))
        .collect::<Result<_>>()?;
    let mut areas: Vec<(String, AreaKind)> = storage
        .iter()
        .map(|n| (n.clone(), AreaKind::Storage))
        .chain(two_d.iter().map(|n| (n.clone(), AreaKind::TwoD)))
        .collect();
    if !storage.is_empty() && !two_d.is_empty() {
        // Native lists all areas in one sequence; with both kinds only the text gives it.
        let order = text_geometry.map(text_area_order).unwrap_or_default();
        let mut ordered = Vec::new();
        for name in &order {
            if let Some(area) = areas.iter().find(|(n, _)| n == name) {
                ordered.push(area.clone());
            }
        }
        ensure!(
            ordered.len() == areas.len(),
            "the storage and 2D area order needs the plain-text geometry"
        );
        areas = ordered;
    }
    let pumps = rows_of(file, "Geometry/Pump Stations/Attributes")?
        .iter()
        .map(|row| {
            let side = |prefix: &str| -> Result<PumpEnd> {
                Ok(PumpEnd {
                    river: text(row, &format!("{prefix} River"))?,
                    reach: text(row, &format!("{prefix} Reach"))?,
                    station: text(row, &format!("{prefix} RS"))?,
                    area: text(row, &format!("{prefix} SA/2D"))?,
                    pipe_node: text(row, &format!("{prefix} Pipe Node")).ok(),
                    distance: row
                        .get(&format!("{prefix} RS Distance"))
                        .and_then(AttrValue::as_f64),
                })
            };
            Ok(PumpInput {
                name: text(row, "Name")?,
                inlet: side("Inlet")?,
                outlet: side("Outlet")?,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(TopologyInput {
        reaches,
        sections,
        structures,
        areas,
        pumps,
        mesh_nsacon_fill: mesh_nsacon_fill(hdf.root_attributes()?.file_version.as_deref()),
        ungaged_boundaries: BTreeMap::new(),
    })
}

/// Resolve a plan gage to its authored cross section and numeric station.
pub(crate) fn ungaged_gage_section(
    sections: &[crate::Section],
    [river, reach, station]: &[String; 3],
) -> Result<(usize, f64)> {
    let rs = station_value(station)?;
    ensure!(
        rs.is_finite(),
        "ungaged area gage {station}: river station is not finite"
    );
    let index = sections
        .iter()
        .position(|s| {
            &s.reach[0] == river
                && &s.reach[1] == reach
                && station_value(&s.rs).is_ok_and(|value| value == rs)
        })
        .with_context(|| {
            format!("ungaged area gage {river} {reach} {station}: cross section not found")
        })?;
    Ok((index, rs))
}

/// Split a structure-free reach at the authored gage sections of an ungaged inflow plan.
/// Keep the physical section order shared between the property and connectivity inputs.
pub fn apply_ungaged_inflows(
    geometry: &mut crate::Geometry,
    input: &mut TopologyInput,
    gages: &[[String; 3]],
) -> Result<()> {
    ensure!(
        input.reaches.len() == 1
            && input.reaches[0].us == End::External
            && input.reaches[0].ds == End::External
            && input.structures.is_empty()
            && input.areas.is_empty()
            && input.pumps.is_empty(),
        "ungaged area inflow requires a single reach with external ends and no structures"
    );
    ensure!(
        !gages.is_empty()
            && input.ungaged_boundaries.is_empty()
            && input.sections.len() == geometry.sections.len()
            && input
                .sections
                .iter()
                .zip(&geometry.sections)
                .all(|(node, section)| {
                    node.river == section.reach[0]
                        && node.reach == section.reach[1]
                        && node.station == section.rs
                }),
        "inconsistent ungaged inflow geometry"
    );
    let sections = &mut geometry.sections;
    let topology_sections = &mut input.sections;
    let mut positions = BTreeMap::new();
    for gage in gages {
        let (index, rs) = ungaged_gage_section(sections, gage)?;
        let station = &gage[2];
        ensure!(
            index > 0 && index + 1 < sections.len(),
            "ungaged area gage {station}: a routing segment needs two bounding sections"
        );
        let boundary = format!("{:.5}", rs - 0.00001);
        let duplicate = format!("{:.5}", rs - 0.00002);
        ensure!(
            boundary.len() <= 8
                && duplicate.len() <= 8
                && station_value(&duplicate)? > station_value(&sections[index + 1].rs)?,
            "ungaged area gage {station}: insufficient station spacing for the boundary"
        );
        ensure!(
            sections[index]
                .lengths
                .iter()
                .all(|v| v.is_finite() && *v > 1.0),
            "ungaged area gage {station}: downstream reach lengths must exceed one foot"
        );
        ensure!(
            positions.insert(index, (boundary, duplicate)).is_none(),
            "duplicate ungaged area gage {station}"
        );
    }
    ensure!(
        positions
            .keys()
            .zip(positions.keys().skip(1))
            .all(|(a, b)| b - a > 1),
        "adjacent ungaged area gages are not qualified"
    );
    for (offset, (index, (boundary, duplicate))) in positions.into_iter().enumerate() {
        let up = index + offset;
        let mut downstream = sections[up].clone();
        downstream.rs.clone_from(&duplicate);
        downstream.id = format!(
            "{} {} {}",
            downstream.reach[0], downstream.reach[1], duplicate
        );
        downstream.lengths = downstream.lengths.map(|length| length - 1.0);
        sections[up].lengths = [1.0; 3];
        sections.insert(up + 1, downstream);

        let mut topology_downstream = topology_sections[up].clone();
        topology_downstream.station = duplicate;
        topology_downstream.name.clear();
        topology_sections.insert(up + 1, topology_downstream);
        input.ungaged_boundaries.insert(up + 1, boundary);
    }
    Ok(())
}

/// Whether a downstream storage area receives both an SA/SA connection and a lateral
/// structure from the first cross section of a reach with an external head.
pub(crate) fn has_shared_headwater_storage(input: &TopologyInput, name: &str) -> bool {
    input
        .reaches
        .iter()
        .filter(|reach| reach.us == End::External)
        .any(|reach| {
            let head = input
                .sections
                .iter()
                .find(|section| section.river == reach.river && section.reach == reach.reach);
            head.is_some_and(|head| {
                input.structures.iter().any(|lateral| {
                    lateral.kind == "Lateral"
                        && lateral.river == head.river
                        && lateral.reach == head.reach
                        && lateral.us_type == "XS"
                        && lateral.us_station == head.station
                        && lateral.ds_type == "SA"
                        && input.structures.iter().any(|connection| {
                            connection.kind == "Connection"
                                && connection.connection == name
                                && connection.us_type == "SA"
                                && connection.ds_type == "SA"
                                && connection.ds_area == lateral.ds_area
                        })
                })
            })
        })
}

// ------------------------------------------------------------------ compiler

fn station_value(station: &str) -> Result<f64> {
    ras_commander_fast_preprocess_hdf::hec702_text_double::parse_hec702_f64(
        station.trim_end_matches('*'),
    )
    .with_context(|| format!("river station {station:?} is not numeric"))
}

#[derive(Clone, Debug)]
enum NodeKind {
    Area,
    Connection(usize),
    Pump(usize),
    Section,
    Structure(usize),
    UngagedBoundary,
}

#[derive(Clone, Debug)]
struct Node {
    river: String,
    reach: String,
    station: String,
    name: String,
    label: &'static str,
    snet: i32,
    kind: NodeKind,
    /// 1-based physical cross-section index (the upstream bounding section for a structure).
    section: i32,
    /// 0-based reach of a section or structure node.
    reach_index: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Class {
    Sp,
    La,
    Ls,
    Br,
    Cv,
    MeshBridge,
    Wr,
    Pd,
    Uf,
}

impl Class {
    fn code(self) -> &'static str {
        match self {
            Self::Sp => "SP",
            Self::La => "LA",
            Self::Ls => "LS",
            Self::Br => "BR",
            Self::Cv => "CV",
            Self::MeshBridge => "B2",
            Self::Wr => "WR",
            Self::Pd => "PD",
            Self::Uf => "UF",
        }
    }
}

#[derive(Clone, Debug)]
struct Record2 {
    class: Class,
    kind: i32,
    i1: i32,
    n1: i32,
    n2: i32,
    nlscon: i32,
    a: String,
    b: String,
    name: String,
    node: i32,
    snet: i32,
    ix: i32,
    type_pt: i32,
    hc_pt: i32,
    /// A lateral's headwater section and reach, or a connection's two areas.
    coupling: Coupling,
}

#[derive(Clone, Debug)]
enum Coupling {
    None,
    /// Lateral from headwater section `u` to storage area `area` (list index, 0-based).
    LateralToArea {
        u: usize,
        area: usize,
        reach: usize,
    },
    /// Lateral from headwater section `u` to tailwater section `tw`.
    LateralToSection {
        u: usize,
        tw: usize,
    },
    /// Connection between two areas (0-based list indices).
    Areas(usize, usize),
}

/// Staged mixed-topology admission flags for [`compile_with_policy`].
/// Defaults are all `false`, preserving strict 1D-only refusal behavior.
#[derive(Clone, Copy, Debug, Default)]
pub struct TopologyAdmission {
    pub mesh_laterals: bool,
    pub sa_2d_connections: bool,
    pub reach_2d_endpoints: bool,
}

/// Compile the connectivity tables. Unobserved configurations are refused with a reason.
pub fn compile(input: &TopologyInput, junctions: &[JunctionLayout]) -> Result<Topology> {
    compile_with_policy(input, junctions, TopologyAdmission::default())
}

/// Compile the 1D solver connectivity of a 7.0.2 mixed geometry with laterals to the mesh.
pub fn compile_with_mesh_laterals(
    input: &TopologyInput,
    junctions: &[JunctionLayout],
) -> Result<Topology> {
    compile_with_policy(
        input,
        junctions,
        TopologyAdmission {
            mesh_laterals: true,
            ..Default::default()
        },
    )
}

/// Compile the connectivity tables under an explicit staged [`TopologyAdmission`] policy.
pub fn compile_with_policy(
    input: &TopologyInput,
    junctions: &[JunctionLayout],
    admission: TopologyAdmission,
) -> Result<Topology> {
    let refusals = refusals(input, junctions, admission);
    if !refusals.is_empty() {
        return Err(crate::Refused { reasons: refusals }.into());
    }
    compile_unchecked(input, junctions)
}

/// The reasons [compile] would refuse a geometry (empty when it is qualified).
pub fn refusal_reasons(input: &TopologyInput, junctions: &[JunctionLayout]) -> Vec<String> {
    refusals(input, junctions, TopologyAdmission::default())
}

/// Compile without the qualification refusals for comparisons with native output.
/// Errors still stop configurations the compiler cannot represent.
pub fn compile_unchecked(input: &TopologyInput, junctions: &[JunctionLayout]) -> Result<Topology> {
    let area_index = |name: &str| -> Result<usize> {
        input
            .areas
            .iter()
            .position(|(n, _)| n == name)
            .with_context(|| format!("area {name:?} is not a storage or 2D area"))
    };

    // Physical sections per reach, in HDF order.
    let mut reach_sections: Vec<Vec<usize>> = Vec::with_capacity(input.reaches.len());
    for reach in &input.reaches {
        let ids: Vec<usize> = input
            .sections
            .iter()
            .enumerate()
            .filter(|(_, s)| s.river == reach.river && s.reach == reach.reach)
            .map(|(i, _)| i + 1)
            .collect();
        ensure!(
            !ids.is_empty(),
            "reach {} {} has no cross sections",
            reach.river,
            reach.reach
        );
        ensure!(
            ids.windows(2).all(|w| w[1] == w[0] + 1),
            "the cross sections of reach {} {} are not contiguous",
            reach.river,
            reach.reach
        );
        if let Some(previous) = reach_sections.last() {
            ensure!(
                previous.last().is_some_and(|&last| last + 1 == ids[0]),
                "reach {} {} does not follow the previous reach's sections",
                reach.river,
                reach.reach
            );
        }
        reach_sections.push(ids);
    }
    ensure!(
        reach_sections.iter().map(Vec::len).sum::<usize>() == input.sections.len(),
        "cross sections outside the river reaches"
    );
    let section_index = |river: &str, reach: &str, station: &str| -> Option<usize> {
        input
            .sections
            .iter()
            .position(|s| s.river == river && s.reach == reach && s.station == station)
            .map(|i| i + 1)
    };

    // ---- nodes
    let mut nodes: Vec<Node> = Vec::new();
    for (name, kind) in &input.areas {
        nodes.push(Node {
            river: String::new(),
            reach: String::new(),
            station: String::new(),
            name: name.clone(),
            label: match kind {
                AreaKind::Storage => "Storage Area",
                AreaKind::TwoD => "2D Area",
            },
            snet: 8,
            kind: NodeKind::Area,
            section: 0,
            reach_index: 0,
        });
    }
    for (index, structure) in input.structures.iter().enumerate() {
        if structure.kind != "Connection" {
            continue;
        }
        let up = area_index(&structure.us_area)?;
        let down = area_index(&structure.ds_area)?;
        let two_d = [up, down].map(|i| input.areas[i].1 == AreaKind::TwoD);
        let (label, snet) = if up == down && two_d[0] && structure.mesh_bridge_opening() {
            ("", 32)
        } else if two_d.iter().any(|&b| b) {
            ("SA 2D Conn", 6)
        } else if structure.family_connection() {
            ("SA Conn Sp", 11)
        } else {
            ("SA Connection", 10)
        };
        nodes.push(Node {
            river: String::new(),
            reach: String::new(),
            station: String::new(),
            name: structure.connection.clone(),
            label,
            snet,
            kind: NodeKind::Connection(index),
            section: 0,
            reach_index: 0,
        });
    }
    // Pump stations follow the connections; native assigns them no Type label.
    for (index, pump) in input.pumps.iter().enumerate() {
        nodes.push(Node {
            river: String::new(),
            reach: String::new(),
            station: String::new(),
            name: truncate(&pump.name, 16),
            label: "",
            snet: 12,
            kind: NodeKind::Pump(index),
            section: 0,
            reach_index: 0,
        });
    }
    // Observed encoding: a cross section is its index, a storage
    // area minus its index; a 2D area is 0 at the inlet and minus its index at the outlet.
    let pump_end = |end: &PumpEnd, inlet: bool| -> Result<i32> {
        if !end.area.is_empty() {
            let a = area_index(&end.area)?;
            return Ok(match input.areas[a].1 {
                AreaKind::TwoD if inlet => 0,
                _ => -i32::try_from(a + 1)?,
            });
        }
        let x = section_index(&end.river, &end.reach, &end.station).with_context(|| {
            format!(
                "pump end section {} {} {} not found",
                end.river, end.reach, end.station
            )
        })?;
        Ok(i32::try_from(x)?)
    };
    for (reach_index, (reach, ids)) in input.reaches.iter().zip(&reach_sections).enumerate() {
        let in_reach: Vec<usize> = input
            .structures
            .iter()
            .enumerate()
            .filter(|(_, s)| {
                s.kind != "Connection" && s.river == reach.river && s.reach == reach.reach
            })
            .map(|(i, _)| i)
            .collect();
        let mut placed = vec![false; in_reach.len()];
        for (k, &id) in ids.iter().enumerate() {
            let section = &input.sections[id - 1];
            nodes.push(Node {
                river: section.river.clone(),
                reach: section.reach.clone(),
                station: section.station.clone(),
                name: truncate(&section.name, 16),
                label: "Cross Section",
                snet: 1,
                kind: NodeKind::Section,
                section: i32::try_from(id)?,
                reach_index,
            });
            if let Some(station) = input.ungaged_boundaries.get(&id) {
                nodes.push(Node {
                    river: section.river.clone(),
                    reach: section.reach.clone(),
                    station: station.clone(),
                    name: String::new(),
                    label: "Z Q Bound",
                    snet: 7,
                    kind: NodeKind::UngagedBoundary,
                    section: i32::try_from(id)?,
                    reach_index,
                });
            }
            let here = station_value(&section.station)?;
            let next = match ids.get(k + 1) {
                Some(&n) => station_value(&input.sections[n - 1].station)?,
                None => f64::NEG_INFINITY,
            };
            let mut gap = Vec::new();
            for (slot, &s) in in_reach.iter().enumerate() {
                let value = station_value(&input.structures[s].station)?;
                if next < value && value < here {
                    gap.push((value, s));
                    placed[slot] = true;
                }
            }
            // Order multiple structures between two cross sections in descending
            // River Station order (upstream to downstream). Multiple cell-splitting
            // structures in one gap stay refused until split reach lengths are verified.
            gap.sort_by(|a, b| b.0.total_cmp(&a.0));
            let splitting = gap
                .iter()
                .filter(|(_, s)| input.structures[*s].kind != "Lateral")
                .count();
            ensure!(
                splitting <= 1 && gap.windows(2).all(|w| w[0].0 != w[1].0),
                "multiple cell-splitting or coincident structures between the same cross sections of {} {} are not qualified",
                reach.river,
                reach.reach
            );
            for (_, s) in gap {
                ensure!(
                    k + 1 < ids.len(),
                    "structure after the last section of its reach"
                );
                let structure = &input.structures[s];
                let (label, snet) = match structure.kind.as_str() {
                    "Inline" => ("Inline Weir", 5),
                    "Lateral" => ("Lateral Struct", 6),
                    "Bridge" => ("Bridge", 3),
                    "Culvert" => ("Culvert", 2),
                    other => bail!("structure type {other:?} is not qualified"),
                };
                nodes.push(Node {
                    river: section.river.clone(),
                    reach: section.reach.clone(),
                    station: structure.station.clone(),
                    name: truncate(&structure.node_name, 16),
                    label,
                    snet,
                    kind: NodeKind::Structure(s),
                    section: i32::try_from(id)?,
                    reach_index,
                });
            }
        }
        ensure!(
            placed.iter().all(|&p| p),
            "a structure of {} {} lies outside its reach's cross sections",
            reach.river,
            reach.reach
        );
    }

    // ---- NODE2ICS and IBC_CON
    let num = nodes.len();
    let mut node2ics = vec![0i32; num];
    let mut node2ibc = vec![0i32; num];
    let mut node2nrc = vec![0i32; num];
    let mut ics2node = vec![0i32; num];
    let mut records: Vec<Record2> = Vec::new();
    let mut families = 0i32;
    let mut ungaged_boundary_count = 0i32;
    let (mut ix_spla, mut ix_cross) = (0i32, 0i32);
    let (mut tp_sp, mut tp_la, mut tp_wr, mut tp_pd) = (0i32, 0i32, 0i32, 0i32);
    for (k, node) in nodes.iter().enumerate() {
        let number = i32::try_from(k + 1)?;
        node2ics[k] = node.section;
        if matches!(node.kind, NodeKind::Section) {
            ics2node[usize::try_from(node.section)? - 1] = number;
        }
        let record = match &node.kind {
            NodeKind::Structure(s) => {
                let structure = &input.structures[*s];
                let u = node.section;
                let a = format!("{} {}", node.river, node.reach);
                match structure.kind.as_str() {
                    "Inline" => Some((
                        Class::Sp,
                        2,
                        u,
                        u,
                        u + 1,
                        0,
                        a,
                        format!("{} Inl Struct", structure.station),
                        Coupling::None,
                    )),
                    "Bridge" | "Culvert" => {
                        families += 1;
                        node2nrc[k] = families;
                        let class = if structure.kind == "Bridge" {
                            Class::Br
                        } else {
                            Class::Cv
                        };
                        Some((
                            class,
                            5,
                            u,
                            u,
                            u + 1,
                            0,
                            a,
                            format!("{} Inl Struct", structure.station),
                            Coupling::None,
                        ))
                    }
                    "Lateral" => {
                        let b = format!("{} Lat Struct", structure.station);
                        let u_index = usize::try_from(u)?;
                        ensure!(
                            structure.us_type == "XS"
                                && structure.us_station == input.sections[u_index - 1].station,
                            "lateral structure {} {} {}: its headwater is not the bounding upstream section",
                            structure.river,
                            structure.reach,
                            structure.station
                        );
                        match structure.ds_type.as_str() {
                            "SA" | "2D" => {
                                let area = area_index(&structure.ds_area)?;
                                // Native lateral IBC records address both kinds by the shared
                                // area index.
                                let nl = -i32::try_from(area + 1)?;
                                Some((
                                    Class::La,
                                    3,
                                    u,
                                    u,
                                    u,
                                    nl,
                                    a,
                                    b,
                                    Coupling::LateralToArea {
                                        u: u_index,
                                        area,
                                        reach: node.reach_index,
                                    },
                                ))
                            }
                            "XS" => {
                                let tw = section_index(
                                    &structure.ds_river,
                                    &structure.ds_reach,
                                    &structure.ds_station,
                                )
                                .with_context(|| {
                                    format!(
                                        "lateral structure {}: tailwater section not found",
                                        structure.station
                                    )
                                })?;
                                let tw_reach = reach_sections
                                    .iter()
                                    .position(|ids| ids.contains(&tw))
                                    .context("tailwater reach")?;
                                ensure!(
                                    reach_sections[tw_reach].last() != Some(&tw),
                                    "a lateral structure whose tailwater is the last section of a reach is not qualified"
                                );
                                Some((
                                    Class::Ls,
                                    3,
                                    u,
                                    u,
                                    u,
                                    i32::try_from(tw)?,
                                    a,
                                    b,
                                    Coupling::LateralToSection { u: u_index, tw },
                                ))
                            }
                            // No tailwater: the flow leaves the system (Manning's n Calibration).
                            "--" => Some((Class::Ls, 3, u, u, u, 0, a, b, Coupling::None)),
                            other => {
                                bail!("lateral structure tailwater type {other:?} is not qualified")
                            }
                        }
                    }
                    _ => unreachable!("rejected while placing nodes"),
                }
            }
            NodeKind::Connection(s) => {
                let structure = &input.structures[*s];
                let up = area_index(&structure.us_area)?;
                let down = area_index(&structure.ds_area)?;
                let (n1, nl) = (-i32::try_from(up + 1)?, -i32::try_from(down + 1)?);
                let (a, b) = (
                    "SA Connection".to_owned(),
                    truncate(&structure.connection, 16).trim_end().to_owned(),
                );
                match node.snet {
                    32 => {
                        families += 1;
                        node2nrc[k] = families;
                        Some((
                            Class::MeshBridge,
                            32,
                            0,
                            0,
                            0,
                            0,
                            "2D Bridge".to_owned(),
                            b,
                            Coupling::None,
                        ))
                    }
                    // Skip only an internal connection whose two ends are the same area;
                    // connections between two distinct 2D areas keep an LA/3 IBC record.
                    6 if up == down => None,
                    6 => Some((Class::La, 3, 1, n1, 0, nl, a, b, Coupling::Areas(up, down))),
                    11 => {
                        families += 1;
                        node2nrc[k] = families;
                        Some((Class::Wr, 9, 0, n1, 0, nl, a, b, Coupling::Areas(up, down)))
                    }
                    _ => Some((Class::Sp, 8, 1, n1, 0, nl, a, b, Coupling::Areas(up, down))),
                }
            }
            NodeKind::Pump(index) => {
                let pump = &input.pumps[*index];
                let inlet = pump_end(&pump.inlet, true)?;
                let outlet = pump_end(&pump.outlet, false)?;
                Some((
                    Class::Pd,
                    7,
                    inlet,
                    inlet,
                    0,
                    outlet,
                    " Pump Div".to_owned(),
                    truncate(&pump.name, 16).trim_end().to_owned(),
                    Coupling::None,
                ))
            }
            NodeKind::UngagedBoundary => Some((
                Class::Uf,
                10,
                node.section,
                node.section,
                0,
                node.section - 1,
                " Z Q Bound".to_owned(),
                String::new(),
                Coupling::None,
            )),
            _ => None,
        };
        let Some((class, kind, i1, n1, n2, nlscon, a, b, coupling)) = record else {
            continue;
        };
        let (ix, type_pt, hc_pt) = match class {
            Class::Sp => {
                ix_spla += 1;
                tp_sp += 1;
                (ix_spla, tp_sp, 0)
            }
            Class::La | Class::Ls => {
                ix_spla += 1;
                tp_la += 1;
                (ix_spla, tp_la, 0)
            }
            Class::Br | Class::Cv | Class::MeshBridge => {
                ix_cross += 1;
                (ix_cross, 0, 0)
            }
            Class::Wr => {
                // snet_type_pt: SA connections (SP and WR) and inline weirs share one
                // sequence (Manning's n Calibration); snet_hc_pt counts WR records alone.
                ix_cross += 1;
                tp_sp += 1;
                tp_wr += 1;
                (ix_cross, tp_sp, tp_wr)
            }
            Class::Pd => {
                tp_pd += 1;
                (tp_pd, tp_pd, 0)
            }
            Class::Uf => {
                ungaged_boundary_count += 1;
                (ungaged_boundary_count, ungaged_boundary_count, 0)
            }
        };
        records.push(Record2 {
            class,
            kind,
            i1,
            n1,
            n2,
            nlscon,
            a,
            b,
            name: match &node.kind {
                NodeKind::Connection(s) => truncate(&input.structures[*s].connection, 16),
                NodeKind::Pump(index) => truncate(&input.pumps[*index].name, 16),
                _ => node.name.clone(),
            },
            node: number,
            snet: node.snet,
            ix,
            type_pt,
            hc_pt,
            coupling,
        });
        node2ibc[k] = i32::try_from(records.len())?;
    }

    let gp = |rest: &str| format!("{GEOM_PREPROCESS}/{rest}");
    let mut products = Vec::new();
    let mut attributes = Vec::new();
    let mut attribute = |group: &str, name: &str, value: usize| -> Result<()> {
        attributes.push(GroupAttribute {
            group: gp(group),
            name: name.to_owned(),
            value: i32::try_from(value)?,
        });
        Ok(())
    };
    let mut node_bytes = Vec::with_capacity(num * NODE_RECORD);
    for node in &nodes {
        for (value, width) in [
            (&node.river, 16),
            (&node.reach, 16),
            (&node.station, 8),
            (&node.name, 16),
            (&node.label.to_owned(), 16),
        ] {
            node_bytes.extend(padded(value, width));
        }
        node_bytes.extend(node.snet.to_le_bytes());
    }
    products.push(Product {
        path: gp("Node Info/Node Attributes"),
        shape: vec![num],
        element: Element::NodeAttributes,
        bytes: node_bytes,
    });
    attribute("NODE2ICS", "NUM", num)?;
    for (name, values) in [
        ("ICS2NODE", &ics2node),
        ("NODE2IBC", &node2ibc),
        ("NODE2ICS", &node2ics),
        ("NODE2NRC", &node2nrc),
    ] {
        products.push(Product::i32(
            gp(&format!("NODE2ICS/{name}")),
            vec![num],
            values,
        ));
    }
    let msp = records
        .iter()
        .filter(|r| matches!(r.class, Class::Sp | Class::La | Class::Ls))
        .count();
    attribute("IBC_CON", "MSP", msp)?;
    attribute("IBC_CON", "NIBC", records.len())?;
    if !records.is_empty() {
        let n = records.len();
        let strings = |values: Vec<String>| -> (usize, Vec<String>) {
            (
                values.iter().map(String::len).max().unwrap_or(0).max(1),
                values,
            )
        };
        let (width, apart) = strings(records.iter().map(|r| r.a.clone()).collect());
        products.push(Product::text(gp("IBC_CON/APART"), width, &apart));
        if records.iter().any(|r| !r.b.is_empty()) {
            let (width, bpart) = strings(records.iter().map(|r| r.b.clone()).collect());
            products.push(Product::text(gp("IBC_CON/BPART"), width, &bpart));
        }
        products.push(Product::text(
            gp("IBC_CON/CIBCTYP"),
            2,
            &records
                .iter()
                .map(|r| r.class.code().to_owned())
                .collect::<Vec<_>>(),
        ));
        for (name, values) in [
            ("I1IBC", records.iter().map(|r| r.i1).collect::<Vec<_>>()),
            ("IBCIX", records.iter().map(|r| r.ix).collect()),
            ("IBCTYP", records.iter().map(|r| r.kind).collect()),
            ("N1IBC", records.iter().map(|r| r.n1).collect()),
            ("N2IBC", records.iter().map(|r| r.n2).collect()),
        ] {
            products.push(Product::i32(
                gp(&format!("IBC_CON/{name}")),
                vec![n],
                &values,
            ));
        }
        let names: Vec<String> = records
            .iter()
            .map(|r| r.name.trim_end_matches(' ').to_owned())
            .collect();
        let width = names.iter().map(String::len).max().unwrap_or(0);
        if width > 0 {
            products.push(Product::text(gp("IBC_CON/NAME"), width, &names));
        }
        for (name, values) in [
            (
                "NLSCON",
                records.iter().map(|r| r.nlscon).collect::<Vec<_>>(),
            ),
            ("snet_hc_pt", records.iter().map(|r| r.hc_pt).collect()),
            ("snet_node_pt", records.iter().map(|r| r.node).collect()),
            ("snet_node_type", records.iter().map(|r| r.snet).collect()),
            ("snet_type_pt", records.iter().map(|r| r.type_pt).collect()),
        ] {
            products.push(Product::i32(
                gp(&format!("IBC_CON/{name}")),
                vec![n],
                &values,
            ));
        }
    }

    // ---- Reach Connections
    let nr = input.reaches.len();
    let key = |river: &str, reach: &str| -> Result<usize> {
        input
            .reaches
            .iter()
            .position(|r| r.river == river && r.reach == reach)
            .with_context(|| format!("junction reach {river} {reach} not found"))
    };
    let icsu: Vec<i32> = reach_sections.iter().map(|ids| ids[0] as i32).collect();
    let icsd: Vec<i32> = reach_sections
        .iter()
        .map(|ids| *ids.last().unwrap() as i32)
        .collect();
    let mut iustyp = vec![0i32; nr];
    let mut idstyp = vec![0i32; nr];
    let mut nnucon = vec![0i32; nr];
    let mut nndcon = vec![0i32; nr];
    let mut irucon = vec![[0i32; 5]; nr];
    let mut irdcon = vec![[0i32; 5]; nr];
    let mut nucon = vec![[0i32; 5]; nr];
    let mut ndcon = vec![[0i32; 5]; nr];
    let mut qsignu = vec![[0f32; 5]; nr];
    let mut qsignd = vec![[0f32; 5]; nr];
    for layout in junctions {
        let up: Vec<usize> = layout
            .upstream
            .iter()
            .map(|[a, b]| key(a, b))
            .collect::<Result<_>>()?;
        let down: Vec<usize> = layout
            .downstream
            .iter()
            .map(|[a, b]| key(a, b))
            .collect::<Result<_>>()?;
        if down.len() == 1 && up.len() >= 2 {
            let d = down[0];
            iustyp[d] = 2;
            for (slot, &u) in up.iter().enumerate() {
                irucon[d][slot] = i32::try_from(u + 1)?;
                nucon[d][slot] = icsd[u];
                qsignu[d][slot] = 1.0;
                idstyp[u] = 6;
                nndcon[u] = 1;
                irdcon[u][0] = i32::try_from(d + 1)?;
                ndcon[u][0] = icsu[d];
            }
            nucon[d][up.len()] = icsu[d];
            qsignu[d][up.len()] = -1.0;
            nnucon[d] = i32::try_from(up.len())?;
        } else {
            let u = up[0];
            idstyp[u] = 5;
            for (slot, &d) in down.iter().enumerate() {
                irdcon[u][slot] = i32::try_from(d + 1)?;
                ndcon[u][slot] = icsu[d];
                qsignd[u][slot] = -1.0;
                iustyp[d] = 3;
                nnucon[d] = 1;
                irucon[d][0] = i32::try_from(u + 1)?;
                nucon[d][0] = icsd[u];
            }
            ndcon[u][down.len()] = icsd[u];
            qsignd[u][down.len()] = 1.0;
            nndcon[u] = i32::try_from(down.len())?;
        }
    }
    for (i, reach) in input.reaches.iter().enumerate() {
        if let Some(name) = reach.us.area_name() {
            let a = i32::try_from(area_index(name)? + 1)?;
            iustyp[i] = 5;
            nnucon[i] = 1;
            nucon[i][0] = a;
            irucon[i][0] = -a;
        }
        if let Some(name) = reach.ds.area_name() {
            let a = i32::try_from(area_index(name)? + 1)?;
            idstyp[i] = 7;
            nndcon[i] = 1;
            ndcon[i][0] = a;
            irdcon[i][0] = -a;
        }
    }

    // ---- unknown numbering
    // The last reach referencing each area. An area reached only through connections or
    // pumps follows the first reach; an area nothing references gets no row (Manning's n
    // Calibration, area 6356).
    let mut last_reference: Vec<Option<usize>> = vec![None; input.areas.len()];
    let mut refer = |a: usize, reach: usize| {
        last_reference[a] = Some(last_reference[a].map_or(reach, |r| r.max(reach)));
    };
    for (i, reach) in input.reaches.iter().enumerate() {
        for e in [&reach.us, &reach.ds] {
            if let Some(name) = e.area_name() {
                refer(area_index(name)?, i);
            }
        }
    }
    for record in &records {
        match record.coupling {
            Coupling::LateralToArea { area, reach, .. } => refer(area, reach),
            Coupling::Areas(a, b) => {
                refer(a, 0);
                refer(b, 0);
            }
            Coupling::None => {
                for code in [record.n1, record.nlscon] {
                    if record.class == Class::Pd && code < 0 {
                        refer(usize::try_from(-code)? - 1, 0);
                    }
                }
            }
            Coupling::LateralToSection { .. } => {}
        }
    }
    let nxs = input.sections.len();
    let mut col_q = vec![0usize; nxs + 1];
    let mut col_z = vec![0usize; nxs + 1];
    let mut area_row = vec![0usize; input.areas.len()];
    let mut next = 0usize;
    for (i, ids) in reach_sections.iter().enumerate() {
        for &x in ids {
            col_q[x] = next + 1;
            col_z[x] = next + 2;
            next += 2;
        }
        for (a, (_, kind)) in input.areas.iter().enumerate() {
            if *kind == AreaKind::Storage && last_reference[a] == Some(i) {
                next += 1;
                area_row[a] = next;
            }
        }
    }
    let nrow = next;
    attribute("Reach Connections", "NRCH", nr)?;
    attribute("Reach Connections", "NROW", nrow)?;
    let flat = |v: &[[i32; 5]]| v.iter().flatten().copied().collect::<Vec<_>>();
    let flatf = |v: &[[f32; 5]]| v.iter().flatten().copied().collect::<Vec<_>>();
    let rc = |name: &str| gp(&format!("Reach Connections/{name}"));
    products.push(Product::i32(rc("ICSD"), vec![nr], &icsd));
    products.push(Product::i32(rc("ICSU"), vec![nr], &icsu));
    products.push(Product::i32(rc("IDSTYP"), vec![nr], &idstyp));
    products.push(Product::i32(rc("IRDCON"), vec![nr, 5], &flat(&irdcon)));
    products.push(Product::i32(rc("IRUCON"), vec![nr, 5], &flat(&irucon)));
    products.push(Product::i32(rc("IUSTYP"), vec![nr], &iustyp));
    products.push(Product::i32(rc("NDCON"), vec![nr, 5], &flat(&ndcon)));
    products.push(Product::i32(rc("NNDCON"), vec![nr], &nndcon));
    products.push(Product::i32(rc("NNUCON"), vec![nr], &nnucon));
    products.push(Product::i32(rc("NUCON"), vec![nr, 5], &flat(&nucon)));
    products.push(Product::f32(rc("QSIGND"), vec![nr, 5], &flatf(&qsignd)));
    products.push(Product::f32(rc("QSIGNU"), vec![nr, 5], &flatf(&qsignu)));

    // ---- equation pattern and Skyline
    let mut pattern: Vec<Vec<usize>> = (0..=nrow).map(|r| vec![r]).collect();
    let mut add = |r: usize, c: usize| pattern[r].push(c);
    for (i, ids) in reach_sections.iter().enumerate() {
        let (h, t) = (ids[0], *ids.last().unwrap());
        let q = |x: usize| col_q[x];
        let z = |x: usize| col_z[x];
        add(q(h), z(h));
        match iustyp[i] {
            0 | 5 => {
                ensure!(
                    ids.len() >= 2,
                    "a reach with an external or storage-area head needs two sections"
                );
                add(q(h), q(h + 1));
                add(q(h), z(h + 1));
            }
            2 => {
                for &x in &nucon[i][..usize::try_from(nnucon[i])?] {
                    add(q(h), q(usize::try_from(x)?));
                }
            }
            3 => add(q(h), z(usize::try_from(nucon[i][0])?)),
            _ => {}
        }
        if let End::StorageArea(name) = &input.reaches[i].us {
            add(q(h), area_row[area_index(name)?]);
        }
        for x in h..t {
            for r in [z(x), q(x + 1)] {
                for c in [q(x), z(x), q(x + 1), z(x + 1)] {
                    add(r, c);
                }
            }
        }
        // A duplicate cross section starts a new routing segment at the internal
        // boundary. Its first flow equation has the same forward columns as a
        // reach head, while the sections still share the authored reach number.
        for &u in ids
            .iter()
            .filter(|u| input.ungaged_boundaries.contains_key(*u))
        {
            add(q(u + 1), q(u + 2));
            add(q(u + 1), z(u + 2));
        }
        match idstyp[i] {
            0 => add(z(t), q(t)),
            6 => add(z(t), z(usize::try_from(ndcon[i][0])?)),
            5 => {
                add(z(t), q(t));
                for &x in &ndcon[i][..usize::try_from(nndcon[i])?] {
                    add(z(t), q(usize::try_from(x)?));
                }
            }
            7 => {
                match &input.reaches[i].ds {
                    End::StorageArea(name) => add(z(t), area_row[area_index(name)?]),
                    // A direct mesh boundary uses the local discharge in the 1D
                    // row. The mesh has no water-level unknown in the 1D matrix.
                    End::FlowArea2D(_) => add(z(t), q(t)),
                    _ => unreachable!("reach type 7 has an area tailwater"),
                }
            }
            _ => {}
        }
    }
    for (i, reach) in input.reaches.iter().enumerate() {
        for (e, x) in [(&reach.us, icsu[i]), (&reach.ds, icsd[i])] {
            if let End::StorageArea(name) = e {
                let row = area_row[area_index(name)?];
                let x = usize::try_from(x)?;
                add(row, col_q[x]);
                add(row, col_z[x]);
            }
        }
    }
    for record in &records {
        match record.coupling {
            Coupling::LateralToArea { u, area, reach } => {
                if input.areas[area].1 == AreaKind::Storage {
                    let row = area_row[area];
                    // At an external reach head, the first flow equation also
                    // couples to the tailwater of the lateral structure.
                    if iustyp[reach] == 0 && reach_sections[reach][0] == u {
                        add(col_q[u], row);
                    }
                    add(col_z[u], row);
                    add(col_q[u + 1], row);
                    add(row, col_z[u]);
                    add(row, col_z[u + 1]);
                }
            }
            Coupling::LateralToSection { u, tw } => {
                for r in [col_z[u], col_q[u + 1]] {
                    add(r, col_z[tw]);
                    add(r, col_z[tw + 1]);
                }
                for r in [col_z[tw], col_q[tw + 1]] {
                    add(r, col_z[u]);
                    add(r, col_z[u + 1]);
                }
            }
            Coupling::Areas(a, b) => {
                if input.areas[a].1 == AreaKind::Storage && input.areas[b].1 == AreaKind::Storage {
                    add(area_row[a], area_row[b]);
                    add(area_row[b], area_row[a]);
                }
            }
            Coupling::None => {}
        }
    }
    let mut ileft = vec![0i32; nrow];
    let mut min_row: Vec<usize> = (0..=nrow).collect();
    for r in 1..=nrow {
        let low = pattern[r].iter().copied().min().unwrap_or(r);
        ileft[r - 1] = i32::try_from(r - low)?;
        for &c in &pattern[r] {
            if c > r && r < min_row[c] {
                min_row[c] = r;
            }
        }
    }
    let ihigh: Vec<i32> = (1..=nrow)
        .map(|c| i32::try_from(c - min_row[c]))
        .collect::<Result<_, _>>()?;
    let mut idia = vec![0i32; nrow];
    if nrow > 0 {
        idia[0] = 1 + ihigh[0];
        for k in 1..nrow {
            idia[k] = idia[k - 1] + ileft[k - 1] + ihigh[k] + 1;
        }
    }
    let mut iright = vec![0i32; nrow];
    for (i, ids) in reach_sections.iter().enumerate() {
        for &x in ids {
            iright[col_q[x] - 1] = 1;
            iright[col_z[x] - 1] = 2;
        }
        if idstyp[i] == 0 || matches!(input.reaches[i].ds, End::FlowArea2D(_)) {
            iright[col_z[*ids.last().unwrap()] - 1] = 0;
        }
    }
    let mut icsprw = vec![0i32; nrow];
    let mut icidx = vec![1i32];
    let mut icsp: Vec<i32> = Vec::new();
    let mut previous: Option<Vec<i32>> = None;
    let mut group = 0i32;
    for r in 1..=nrow {
        let start = r + usize::try_from(iright[r - 1])? + 1;
        let far: Vec<i32> = (start..=nrow)
            .filter(|&c| min_row[c] <= r)
            .map(|c| c as i32)
            .collect();
        if previous.as_ref() != Some(&far) {
            group += 1;
            icsp.extend(&far);
            icidx.push(i32::try_from(icsp.len() + 1)?);
            previous = Some(far);
        }
        icsprw[r - 1] = group;
    }
    icsp.push(0);
    let irowz: Vec<i32> = (1..=nxs).map(|x| col_z[x] as i32).collect();
    let irowzsa: Vec<i32> = area_row.iter().map(|&r| r as i32).collect();
    attribute("Skyline", "NROW", nrow)?;
    let sk = |name: &str| gp(&format!("Skyline/{name}"));
    products.push(Product::i32(sk("ICIDX"), vec![icidx.len()], &icidx));
    products.push(Product::i32(sk("ICSP"), vec![icsp.len()], &icsp));
    products.push(Product::i32(sk("ICSPRW"), vec![nrow], &icsprw));
    products.push(Product::i32(sk("IDIA"), vec![nrow], &idia));
    products.push(Product::i32(sk("IHIGH"), vec![nrow], &ihigh));
    products.push(Product::i32(sk("ILEFT"), vec![nrow], &ileft));
    products.push(Product::i32(sk("IRIGHT"), vec![nrow], &iright));
    products.push(Product::i32(sk("IROWZ"), vec![nxs], &irowz));
    products.push(Product::i32(sk("IROWZSA"), vec![irowzsa.len()], &irowzsa));

    // ---- Storage Areas
    let mut groups: Vec<String> = TOPOLOGY_GROUPS[..5]
        .iter()
        .map(|g| (*g).to_owned())
        .collect();
    if !input.areas.is_empty() {
        let mut nsac = vec![0i32; input.areas.len()];
        let mut lists: Vec<Vec<i32>> = vec![Vec::new(); input.areas.len()];
        for (i, reach) in input.reaches.iter().enumerate() {
            if let Some(name) = reach.us.area_name() {
                let a = area_index(name)?;
                nsac[a] += 1;
                lists[a].push(-icsu[i]);
            }
            if let Some(name) = reach.ds.area_name() {
                let a = area_index(name)?;
                nsac[a] += 1;
                lists[a].push(icsd[i]);
            }
        }
        products.push(Product::i32(
            gp("Storage Areas/NSAC"),
            vec![nsac.len()],
            &nsac,
        ));
        let mut nsacon: Vec<i32> = input
            .areas
            .iter()
            .zip(&lists)
            .filter(|((_, kind), _)| *kind == AreaKind::Storage)
            .flat_map(|(_, list)| list.iter().copied())
            .collect();
        let connection_count = lists.iter().map(Vec::len).sum();
        if connection_count > 0 {
            // Native reserves a slot for every area connection and only fills
            // the packed 1D storage connections. The unused mesh slots carry
            // a version-dependent fill value.
            nsacon.resize(connection_count, input.mesh_nsacon_fill);
            products.push(Product::i32(
                gp("Storage Areas/NSACON"),
                vec![nsacon.len()],
                &nsacon,
            ));
        }
        groups.push(TOPOLOGY_GROUPS[5].to_owned());
    }
    Ok(Topology {
        products,
        attributes,
        groups,
        nodes: num,
        internal_boundaries: records.len(),
        rows: nrow,
    })
}

/// Configurations the S2 fixtures do not cover. The compiler refuses them.
fn refusals(
    input: &TopologyInput,
    junctions: &[JunctionLayout],
    admission: TopologyAdmission,
) -> Vec<String> {
    let mut out = Vec::new();
    if input.reaches.is_empty() {
        let storage = input
            .areas
            .iter()
            .filter(|(_, k)| *k == AreaKind::Storage)
            .count();
        out.push(if storage > 0 {
            format!(
                "storage-areas: {storage} storage area(s) without river reaches are not qualified"
            )
        } else {
            "a geometry without river reaches has no qualified solver connectivity".to_owned()
        });
    }
    if !input.pumps.is_empty() {
        // Pump stations add zero Skyline couplings and zero storage-connection
        // entries; any number of 1D stations connecting storage areas and/or
        // zero-offset cross sections across any reach compiles independently.
        let all_storage = input
            .areas
            .iter()
            .all(|(_, kind)| *kind == AreaKind::Storage);
        let qualified_end =
            |end: &PumpEnd| end.is_storage_area(input) || end.is_cross_section(input);
        let qualified = all_storage
            && input
                .pumps
                .iter()
                .all(|pump| qualified_end(&pump.inlet) && qualified_end(&pump.outlet));
        if !qualified {
            out.push(
                "pump-stations: 1D connectivity requires storage-area or zero-offset \
                 cross-section endpoints without pipe nodes or 2D areas"
                    .to_owned(),
            );
        }
    }
    for s in &input.structures {
        let label = if s.kind == "Connection" {
            s.connection.clone()
        } else {
            format!("{} {} {}", s.river, s.reach, s.station)
        };
        match s.kind.as_str() {
            "Inline" | "Bridge" | "Culvert" => {}
            "Lateral" => {
                if s.us_type != "XS" {
                    out.push(format!(
                        "lateral structure {label}: headwater type {:?} is not qualified",
                        s.us_type
                    ));
                }
                if !matches!(s.ds_type.as_str(), "SA" | "XS" | "--")
                    && !(admission.mesh_laterals && s.ds_type == "2D")
                {
                    out.push(format!(
                        "lateral structure {label}: tailwater type {:?} is not qualified",
                        s.ds_type
                    ));
                }
            }
            "Connection" if s.mode.starts_with("Bridge Opening") => {
                out.push(format!(
                    "sa-connections: connection {label:?} uses bridge mode {:?}, whose hydraulic products are not computed",
                    s.mode
                ));
            }
            "Connection" => {
                let kinds = [&s.us_area, &s.ds_area]
                    .map(|n| input.areas.iter().find(|(a, _)| a == n).map(|(_, k)| *k));
                match kinds {
                    // Gates are evaluated by the solver; the gated Dummy Connection of
                    // RuleAndTimeSeries is bitwise.
                    [Some(AreaKind::Storage), Some(AreaKind::Storage)] => {}
                    [Some(AreaKind::TwoD), Some(AreaKind::TwoD)] => {}
                    [Some(_), Some(_)] if admission.sa_2d_connections => {}
                    [Some(_), Some(_)] => out.push(format!(
                        "storage-area connection {label}: SA/2D connection topology is not qualified on a HEC-RAS 7.0.2 fixture"
                    )),
                    _ => out.push(format!("storage-area connection {label}: an endpoint is not a storage or 2D area")),
                }
            }
            other => out.push(format!(
                "structure {label}: type {other:?} is not qualified"
            )),
        }
    }
    for reach in &input.reaches {
        if !admission.reach_2d_endpoints
            && (matches!(reach.us, End::FlowArea2D(_)) || matches!(reach.ds, End::FlowArea2D(_)))
        {
            out.push(format!(
                "reach {} {}: 2D flow-area endpoint topology is not qualified",
                reach.river, reach.reach
            ));
        }
    }
    let mut junction_names: Vec<&str> = Vec::new();
    for e in input.reaches.iter().flat_map(|r| [&r.us, &r.ds]) {
        if let End::Junction(n) = e
            && !junction_names.contains(&n.as_str())
        {
            junction_names.push(n);
        }
    }
    for name in &junction_names {
        if !junctions.iter().any(|j| j.name == *name) {
            out.push(format!(
                "junction {name}: its endpoint order needs the plain-text geometry"
            ));
        }
    }
    for layout in junctions {
        let (u, d) = (layout.upstream.len(), layout.downstream.len());
        let ok = (d == 1 && (2..=4).contains(&u)) || (u == 1 && (2..=4).contains(&d));
        if !ok {
            out.push(format!(
                "junction {}: {u} upstream and {d} downstream reaches are not a qualified confluence or split",
                layout.name
            ));
            continue;
        }
        for (names, downstream_side) in [(&layout.upstream, false), (&layout.downstream, true)] {
            for [river, reach] in names {
                let found = input
                    .reaches
                    .iter()
                    .find(|r| &r.river == river && &r.reach == reach);
                let matches = found.is_some_and(|r| {
                    let e = if downstream_side { &r.us } else { &r.ds };
                    *e == End::Junction(layout.name.clone())
                });
                if !matches {
                    out.push(format!(
                        "junction {}: reach {river} {reach} does not end at it",
                        layout.name
                    ));
                }
            }
        }
    }
    out
}

/// Compare the products with the native datasets and attributes of a geometry or plan
/// HDF. Returns `(path, status)` per dataset and attribute, plus native datasets in the
/// replaced groups that the engine does not produce.
pub fn compare(hdf: &GeometryHdf, topology: &Topology) -> Result<Vec<(String, String)>> {
    let file = hdf.file();
    let mut out = Vec::new();
    for product in &topology.products {
        let status = match file.dataset(&product.path) {
            Ok(ds) => {
                let shape: Vec<usize> = ds.shape().iter().map(|&n| n as usize).collect();
                if shape != product.shape {
                    format!(
                        "different shape: native {shape:?}, engine {:?}",
                        product.shape
                    )
                } else {
                    let raw = ds.read_raw_bytes()?;
                    if element_size(ds.dtype()) != Some(product.element.size()) {
                        "different element size".to_owned()
                    } else if raw == product.bytes {
                        "bitwise".to_owned()
                    } else {
                        let size = product.element.size().max(1);
                        let unequal = raw
                            .chunks(size)
                            .zip(product.bytes.chunks(size))
                            .filter(|(a, b)| a != b)
                            .count();
                        format!("different: {unequal} of {} elements", raw.len() / size)
                    }
                }
            }
            Err(_) => "missing in native".to_owned(),
        };
        out.push((product.path.clone(), status));
    }
    for group in &topology.groups {
        let path = format!("{GEOM_PREPROCESS}/{group}");
        let Ok(handle) = file.group(&path) else {
            out.push((path, "group missing in native".to_owned()));
            continue;
        };
        let (_, datasets) = handle.member_names()?;
        for name in datasets {
            let full = format!("{path}/{name}");
            if !topology.products.iter().any(|p| p.path == full) {
                out.push((full, "native only".to_owned()));
            }
        }
    }
    for attribute in &topology.attributes {
        let native = file
            .group(&attribute.group)
            .ok()
            .and_then(|g| g.attributes().ok())
            .and_then(|attrs| {
                decode_attributes(&attrs)
                    .get(&attribute.name)
                    .and_then(AttrValue::as_i64)
            });
        let status = match native {
            Some(v) if v == i64::from(attribute.value) => "bitwise".to_owned(),
            Some(v) => format!("different: native {v}, engine {}", attribute.value),
            None => "missing in native".to_owned(),
        };
        out.push((format!("{}@{}", attribute.group, attribute.name), status));
    }
    Ok(out)
}

fn element_size(dtype: &hdf5_reader::Datatype) -> Option<usize> {
    use hdf5_reader::Datatype as D;
    match dtype {
        D::FixedPoint { size, .. } | D::FloatingPoint { size, .. } => Some(usize::from(*size)),
        D::String {
            size: hdf5_reader::StringSize::Fixed(n),
            ..
        } => usize::try_from(*n).ok(),
        D::Compound { size, .. } => usize::try_from(*size).ok(),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mesh_nsacon_preserves_the_packed_storage_connection_and_uses_version_fill() -> Result<()> {
        let mut input = TopologyInput {
            reaches: vec![ReachInput {
                river: "River".to_owned(),
                reach: "Reach".to_owned(),
                us: End::StorageArea("Storage".to_owned()),
                ds: End::FlowArea2D("Mesh".to_owned()),
            }],
            sections: ["20", "10"]
                .into_iter()
                .map(|station| SectionInput {
                    river: "River".to_owned(),
                    reach: "Reach".to_owned(),
                    station: station.to_owned(),
                    name: String::new(),
                })
                .collect(),
            areas: vec![
                ("Mesh".to_owned(), AreaKind::TwoD),
                ("Storage".to_owned(), AreaKind::Storage),
            ],
            ..Default::default()
        };
        for (version, mesh_fill) in [
            ("HEC-RAS 7.0.1 June 2026", [0xcd; 4]),
            ("HEC-RAS 7.0.2 October 2026", [0; 4]),
        ] {
            input.mesh_nsacon_fill = mesh_nsacon_fill(Some(version));
            let topology = compile_unchecked(&input, &[])?;
            let nsacon = topology
                .products
                .iter()
                .find(|p| p.path.ends_with("/NSACON"))
                .context("storage connection table")?;
            assert_eq!(nsacon.shape, [2]);
            assert_eq!(nsacon.bytes, [(-1i32).to_le_bytes(), mesh_fill].concat());
        }
        // The strict writer still requires mixed geometry qualification.
        assert!(compile(&input, &[]).is_err());
        Ok(())
    }

    #[test]
    fn storage_connection_bridge_modes_are_refused() {
        let mut input = TopologyInput {
            areas: vec![
                ("Upstream".to_owned(), AreaKind::Storage),
                ("Downstream".to_owned(), AreaKind::Storage),
            ],
            structures: vec![StructureInput {
                kind: "Connection".to_owned(),
                river: String::new(),
                reach: String::new(),
                station: String::new(),
                connection: "Crossing".to_owned(),
                us_type: "SA".to_owned(),
                us_station: String::new(),
                us_area: "Upstream".to_owned(),
                ds_type: "SA".to_owned(),
                ds_river: String::new(),
                ds_reach: String::new(),
                ds_station: String::new(),
                ds_area: "Downstream".to_owned(),
                node_name: String::new(),
                mode: "Weir/Gate/Culverts".to_owned(),
                use_rc_family: false,
            }],
            ..TopologyInput::default()
        };
        let weir_reasons = refusal_reasons(&input, &[]);
        for mode in ["Bridge Opening", "Bridge Opening (2D)"] {
            input.structures[0].mode = mode.to_owned();
            let reasons = refusal_reasons(&input, &[]);
            assert_eq!(reasons.len(), weir_reasons.len() + 1);
            assert!(
                reasons
                    .iter()
                    .any(|r| r.contains("Crossing") && r.contains(mode))
            );
        }
    }

    fn external_reach(stations: &[&str]) -> TopologyInput {
        TopologyInput {
            reaches: vec![ReachInput {
                river: "River".into(),
                reach: "Reach".into(),
                us: End::External,
                ds: End::External,
            }],
            sections: stations
                .iter()
                .map(|station| SectionInput {
                    river: "River".into(),
                    reach: "Reach".into(),
                    station: (*station).into(),
                    name: String::new(),
                })
                .collect(),
            ..Default::default()
        }
    }

    fn integers(topology: &Topology, path: &str) -> Vec<i32> {
        let path = format!("{GEOM_PREPROCESS}/{path}");
        topology
            .products
            .iter()
            .find(|p| p.path == path)
            .unwrap()
            .bytes
            .chunks_exact(4)
            .map(|bytes| i32::from_le_bytes(bytes.try_into().unwrap()))
            .collect()
    }

    #[test]
    fn ungaged_boundary_starts_a_routing_segment_in_the_same_reach() {
        let mut input = external_reach(&["90", "80", "79.99998", "70", "60"]);
        input.ungaged_boundaries.insert(2, "79.99999".into());
        let topology = compile(&input, &[]).unwrap();
        assert_eq!(integers(&topology, "NODE2ICS/NODE2ICS"), [1, 2, 2, 3, 4, 5]);
        assert_eq!(integers(&topology, "NODE2ICS/ICS2NODE"), [1, 2, 4, 5, 6, 0]);
        assert_eq!(integers(&topology, "IBC_CON/IBCTYP"), [10]);
        assert_eq!(integers(&topology, "IBC_CON/NLSCON"), [1]);
        assert_eq!(integers(&topology, "Skyline/ICSP"), [3, 4, 7, 8, 0]);
    }

    #[test]
    fn external_reach_head_couples_to_lateral_storage_tailwater() {
        let mut input = external_reach(&["90", "80", "70"]);
        input.areas = vec![
            ("A".into(), AreaKind::Storage),
            ("B".into(), AreaKind::Storage),
        ];
        input.structures = vec![
            StructureInput {
                kind: "Lateral".into(),
                river: "River".into(),
                reach: "Reach".into(),
                station: "85".into(),
                us_type: "XS".into(),
                us_station: "90".into(),
                ds_type: "SA".into(),
                ds_area: "B".into(),
                ..Default::default()
            },
            StructureInput {
                kind: "Connection".into(),
                connection: "Connection".into(),
                us_type: "SA".into(),
                us_area: "A".into(),
                ds_type: "SA".into(),
                ds_area: "B".into(),
                ..Default::default()
            },
        ];
        assert!(has_shared_headwater_storage(&input, "Connection"));
        assert!(!has_shared_headwater_storage(&input, "Other"));
        let topology = compile(&input, &[]).unwrap();
        assert_eq!(integers(&topology, "Skyline/IHIGH").last(), Some(&7));
        assert_eq!(integers(&topology, "Skyline/ICSP")[..3], [3, 4, 8]);
    }

    #[test]
    fn sa_2d_connection_allocates_storage_area_solver_row_under_policy() {
        let mut input = external_reach(&["90", "80"]);
        input.areas = vec![
            ("Pool".into(), AreaKind::Storage),
            ("Mesh".into(), AreaKind::TwoD),
        ];
        input.structures = vec![StructureInput {
            kind: "Connection".into(),
            connection: "Dam".into(),
            mode: "Weir/Gate/Culverts".into(),
            us_type: "SA".into(),
            us_area: "Pool".into(),
            ds_type: "2D".into(),
            ds_area: "Mesh".into(),
            ..Default::default()
        }];
        // Default policy stays fail-closed for SA/2D connections.
        assert!(compile(&input, &[]).is_err());
        // Enabling sa_2d_connections compiles and assigns a solver row to the SA endpoint only.
        let topology = compile_with_policy(
            &input,
            &[],
            TopologyAdmission {
                sa_2d_connections: true,
                ..Default::default()
            },
        )
        .unwrap();
        let irowzsa = integers(&topology, "Skyline/IROWZSA");
        assert_eq!(irowzsa.len(), 2);
        assert!(
            irowzsa[0] > 0,
            "storage area must receive a solver row: {irowzsa:?}"
        );
        assert_eq!(irowzsa[1], 0, "2D area must not receive a 1D solver row");
    }

    #[test]
    fn distinct_2d_connection_emits_ibc_while_internal_2d_skips() {
        let mut distinct = TopologyInput {
            areas: vec![
                ("Upper2D".into(), AreaKind::TwoD),
                ("Lower2D".into(), AreaKind::TwoD),
            ],
            structures: vec![StructureInput {
                kind: "Connection".into(),
                connection: "Inter2DWeir".into(),
                mode: "Weir/Gate/Culverts".into(),
                us_type: "2D".into(),
                us_area: "Upper2D".into(),
                ds_type: "2D".into(),
                ds_area: "Lower2D".into(),
                ..Default::default()
            }],
            ..Default::default()
        };
        let topology = compile_unchecked(&distinct, &[]).unwrap();
        assert_eq!(integers(&topology, "IBC_CON/IBCTYP"), [3]);
        assert_eq!(integers(&topology, "IBC_CON/N1IBC"), [-1]);
        assert_eq!(integers(&topology, "IBC_CON/NLSCON"), [-2]);

        distinct.structures[0].ds_area = "Upper2D".into();
        let internal = compile_unchecked(&distinct, &[]).unwrap();
        assert!(
            !internal
                .products
                .iter()
                .any(|p| p.path.ends_with("/IBC_CON/IBCTYP")),
            "internal 2D connection within one area must emit no IBC record"
        );
    }

    #[test]
    fn mesh_bridge_opening_consumes_the_first_crossing_rating_slot() {
        let mut input = external_reach(&["90", "80"]);
        input.areas = vec![("Mesh".into(), AreaKind::TwoD)];
        input.structures = vec![
            StructureInput {
                kind: "Connection".into(),
                connection: "Road".into(),
                mode: "Bridge Opening".into(),
                us_type: "2D".into(),
                us_area: "Mesh".into(),
                ds_type: "2D".into(),
                ds_area: "Mesh".into(),
                ..Default::default()
            },
            StructureInput {
                kind: "Culvert".into(),
                river: "River".into(),
                reach: "Reach".into(),
                station: "85".into(),
                ..Default::default()
            },
        ];

        let topology = compile_unchecked(&input, &[]).unwrap();
        assert_eq!(integers(&topology, "IBC_CON/IBCTYP"), [32, 5]);
        assert_eq!(integers(&topology, "IBC_CON/IBCIX"), [1, 2]);
        assert_eq!(integers(&topology, "IBC_CON/N1IBC"), [0, 1]);
        assert_eq!(integers(&topology, "NODE2ICS/NODE2NRC"), [0, 1, 0, 2, 0]);
        assert_eq!(integers(&topology, "NODE2ICS/NODE2IBC"), [0, 1, 0, 2, 0]);
        assert!(
            refusal_reasons(&input, &[])
                .iter()
                .any(|reason| reason.contains("Bridge Opening"))
        );
    }

    #[test]
    fn connection_and_pump_bpart_truncates_to_16_chars_trimmed() {
        let mut input = external_reach(&["90", "80"]);
        input.areas = vec![
            ("A".into(), AreaKind::Storage),
            ("B".into(), AreaKind::Storage),
        ];
        input.structures = vec![StructureInput {
            kind: "Connection".into(),
            connection: "Long Connection Name Over 16".into(),
            mode: "Weir/Gate/Culverts".into(),
            us_type: "SA".into(),
            us_area: "A".into(),
            ds_type: "SA".into(),
            ds_area: "B".into(),
            ..Default::default()
        }];
        let conn_only = compile_unchecked(&input, &[]).unwrap();
        let conn_bpart = conn_only
            .products
            .iter()
            .find(|p| p.path.ends_with("/IBC_CON/BPART"))
            .unwrap();
        assert_eq!(conn_bpart.element.size(), 15);
        assert_eq!(conn_bpart.bytes, b"Long Connection");
        let conn_name = conn_only
            .products
            .iter()
            .find(|p| p.path.ends_with("/IBC_CON/NAME"))
            .unwrap();
        assert_eq!(conn_name.element.size(), 15);
        assert_eq!(conn_name.bytes, b"Long Connection");

        input.pumps = vec![PumpInput {
            name: "VeryLongPumpStationName".into(),
            inlet: PumpEnd {
                river: String::new(),
                reach: String::new(),
                station: String::new(),
                area: "A".into(),
                pipe_node: Some(String::new()),
                distance: Some(0.0),
            },
            outlet: PumpEnd {
                river: String::new(),
                reach: String::new(),
                station: String::new(),
                area: "B".into(),
                pipe_node: Some(String::new()),
                distance: Some(0.0),
            },
        }];
        let topology = compile_unchecked(&input, &[]).unwrap();
        let bpart = topology
            .products
            .iter()
            .find(|p| p.path.ends_with("/IBC_CON/BPART"))
            .unwrap();
        assert_eq!(bpart.element.size(), 16);
        assert_eq!(bpart.bytes, b"Long Connection VeryLongPumpStat");
    }
}
