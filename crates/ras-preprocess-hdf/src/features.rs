//! Authored geometry features outside the 2D flow areas: 1D river reaches and cross sections,
//! structures, storage areas and their connections, pipe networks and pump stations.
//!
//! Every count is a count of authored records: the rows of a feature table in the geometry HDF
//! (`Geometry/Cross Sections/Attributes`, `Geometry/Structures/Attributes`,...), or, when the
//! HDF does not hold that table at all, the records of the plain-text geometry (`.g##`) beside
//! it. A table that is present with zero rows counts zero, and a group without its `Attributes`
//! table holds no records: a reserved placeholder group is never a feature.
//!
//! The HDF paths were taken from HEC-RAS example projects (`RasExamples.extract_project`;
//! HEC-RAS 6.2 to 7.0.1 geometry HDFs): Balde Eagle Creek, Bridge Hydraulics, Culvert
//! Hydraulics, Example 5 - Multiple Openings, Inline Structure with Gated Spillways, Lateral
//! Structure connected to a River Reach, Storage Area Hydraulic Connection, Pumping Station,
//! Example 23 - Urban Modeling, BaldEagleCrkMulti2D, Muncie and Davis. `Structures/Attributes`
//! `Type` is `Bridge`, `Culvert`, `Multiple Opening`, `Inline`, `Lateral` or `Connection`; a
//! `Connection` joins the areas named by `US SA/2D` and `DS SA/2D`, each a storage area or a 2D
//! flow area. The plain text writes `Type RM Length L Ch R = <code>` with codes 1 (cross
//! section), 2 (culvert), 3 (bridge), 4 (multiple opening), 5 (inline structure) and 6 (lateral
//! structure); 2D flow areas are `Storage Area=` records with `Storage Area Is2D=-1`. Pipe
//! networks, conduits and nodes are stored only in the HDF.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use serde::Serialize;

use crate::attrs::{AttrValue, decode_compound_records, dtype_name};
use crate::error::{Error, Result};
use crate::reader::{FLOW_AREAS_GROUP, GeometryHdf};

/// `Geometry/Structures/Attributes`: one record per bridge, culvert, multiple opening, inline
/// structure, lateral structure and SA/2D or 2D/2D connection.
pub const STRUCTURES_TABLE: &str = "Geometry/Structures/Attributes";

/// One kind of authored feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
pub enum Component {
    RiverReaches,
    CrossSections,
    Junctions,
    Bridges,
    Culverts,
    MultipleOpenings,
    InlineStructures,
    LateralStructures,
    StorageAreas,
    StorageAreaConnections,
    TwoDConnections,
    OtherStructures,
    PipeNetworks,
    PipeConduits,
    PipeNodes,
    PumpStations,
}

impl Component {
    /// Every component, in report order.
    pub const ALL: [Component; 16] = [
        Self::RiverReaches,
        Self::CrossSections,
        Self::Junctions,
        Self::Bridges,
        Self::Culverts,
        Self::MultipleOpenings,
        Self::InlineStructures,
        Self::LateralStructures,
        Self::StorageAreas,
        Self::StorageAreaConnections,
        Self::TwoDConnections,
        Self::OtherStructures,
        Self::PipeNetworks,
        Self::PipeConduits,
        Self::PipeNodes,
        Self::PumpStations,
    ];

    /// Stable identifier (JSON reports, `--allow-unqualified-component`).
    pub fn id(self) -> &'static str {
        match self {
            Self::RiverReaches => "river-reaches",
            Self::CrossSections => "cross-sections",
            Self::Junctions => "junctions",
            Self::Bridges => "bridges",
            Self::Culverts => "culverts",
            Self::MultipleOpenings => "multiple-openings",
            Self::InlineStructures => "inline-structures",
            Self::LateralStructures => "lateral-structures",
            Self::StorageAreas => "storage-areas",
            Self::StorageAreaConnections => "sa-connections",
            Self::TwoDConnections => "2d-connections",
            Self::OtherStructures => "other-structures",
            Self::PipeNetworks => "pipe-networks",
            Self::PipeConduits => "pipe-conduits",
            Self::PipeNodes => "pipe-nodes",
            Self::PumpStations => "pump-stations",
        }
    }

    /// Plural noun for messages.
    pub fn label(self) -> &'static str {
        match self {
            Self::RiverReaches => "1D river reaches",
            Self::CrossSections => "1D cross sections",
            Self::Junctions => "1D junctions",
            Self::Bridges => "1D bridges",
            Self::Culverts => "1D culverts",
            Self::MultipleOpenings => "1D multiple-opening structures",
            Self::InlineStructures => "inline structures",
            Self::LateralStructures => "lateral structures",
            Self::StorageAreas => "storage areas",
            Self::StorageAreaConnections => "SA/SA and SA/2D connections",
            Self::TwoDConnections => "2D/2D connections",
            Self::OtherStructures => "structures of another type",
            Self::PipeNetworks => "pipe networks",
            Self::PipeConduits => "pipe conduits",
            Self::PipeNodes => "pipe nodes",
            Self::PumpStations => "pump stations",
        }
    }

    pub fn from_id(id: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|c| c.id() == id)
    }

    /// The HDF table whose rows are this component's records.
    pub fn hdf_table(self) -> &'static str {
        match self {
            Self::RiverReaches => "Geometry/River Centerlines/Attributes",
            Self::CrossSections => "Geometry/Cross Sections/Attributes",
            Self::Junctions => "Geometry/Junctions/Attributes",
            Self::StorageAreas => "Geometry/Storage Areas/Attributes",
            Self::PipeNetworks => "Geometry/Pipe Networks/Attributes",
            Self::PipeConduits => "Geometry/Pipe Conduits/Attributes",
            Self::PipeNodes => "Geometry/Pipe Nodes/Attributes",
            Self::PumpStations => "Geometry/Pump Stations/Attributes",
            _ => STRUCTURES_TABLE,
        }
    }

    fn is_structure(self) -> bool {
        self.hdf_table() == STRUCTURES_TABLE
    }

    /// Where the count is read in the HDF, for messages (`Geometry/Structures/Attributes` with
    /// the `Type` it selects).
    pub fn hdf_location(self) -> String {
        let t = self.hdf_table();
        match self {
            Self::Bridges => format!("{t} Type=Bridge"),
            Self::Culverts => format!("{t} Type=Culvert"),
            Self::MultipleOpenings => format!("{t} Type=Multiple Opening"),
            Self::InlineStructures => format!("{t} Type=Inline"),
            Self::LateralStructures => format!("{t} Type=Lateral"),
            Self::StorageAreaConnections => {
                format!("{t} Type=Connection, a storage area on either side")
            }
            Self::TwoDConnections => format!("{t} Type=Connection, a 2D flow area on both sides"),
            Self::OtherStructures => format!("{t} other Type"),
            _ => t.to_string(),
        }
    }

    /// Where the count is read in the plain text, for messages.
    pub fn text_location(self) -> &'static str {
        match self {
            Self::RiverReaches => "River Reach=",
            Self::CrossSections => "Type RM Length L Ch R = 1",
            Self::Junctions => "Junct Name=",
            Self::Bridges => "Type RM Length L Ch R = 3",
            Self::Culverts => "Type RM Length L Ch R = 2",
            Self::MultipleOpenings => "Type RM Length L Ch R = 4",
            Self::InlineStructures => "Type RM Length L Ch R = 5",
            Self::LateralStructures => "Type RM Length L Ch R = 6",
            Self::StorageAreas => "Storage Area= (Storage Area Is2D other than -1)",
            Self::StorageAreaConnections => "Connection= (a storage area on either side)",
            Self::TwoDConnections => "Connection= (a 2D flow area on both sides)",
            Self::OtherStructures => "Type RM Length L Ch R = other code",
            Self::PumpStations => "Pump Station=",
            // Not written to the plain text.
            Self::PipeNetworks | Self::PipeConduits | Self::PipeNodes => "",
        }
    }
}

/// Where a count was read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Source {
    /// A feature table of the geometry HDF.
    Hdf,
    /// The plain-text geometry, because the HDF has no such table.
    Text,
}

/// The authored records of one component.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct FeatureCount {
    /// [`Component::id`].
    pub id: &'static str,
    #[serde(skip)]
    pub component: Component,
    /// [`Component::label`].
    pub label: &'static str,
    pub count: u64,
    pub source: Source,
    /// The HDF table (with the structure `Type` it selects) or the plain-text file and record
    /// key the count was read.
    pub location: String,
    /// Other structure types found, for [`Component::OtherStructures`].
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub types: Vec<String>,
}

/// The authored features of a geometry: every component with at least one record.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct GeometryFeatures {
    pub features: Vec<FeatureCount>,
    /// The plain-text geometry consulted, when one was needed and found.
    pub text_file: Option<PathBuf>,
}

impl GeometryFeatures {
    pub fn count(&self, c: Component) -> u64 {
        self.features
            .iter()
            .filter(|f| f.component == c)
            .map(|f| f.count)
            .sum()
    }
}

/// Counts from the plain-text geometry.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TextCounts {
    pub counts: BTreeMap<Component, u64>,
    pub other_types: BTreeSet<String>,
}

/// Return whether an authored connection line declares a culvert.
pub fn is_connection_culvert_record(line: &str) -> bool {
    let line = line.trim_start();
    line.starts_with("Culvert=")
        || line.starts_with("Connection Culv=")
        || line.starts_with("Conn Culv")
}

/// The plain-text geometry beside a geometry HDF: `<name>.g##` for `<name>.g##.hdf`, and for a
/// renamed copy such as `<name>.g##.oracle.hdf` the `<name>.g##` in the same folder.
pub fn text_geometry_path(g_hdf: &Path) -> Option<PathBuf> {
    let name = g_hdf.file_name()?.to_str()?;
    let lower = name.to_ascii_lowercase();
    let bytes = lower.as_bytes();
    // The last `.g##` (two digits) in the name, followed by the end or a `.`.
    let mut cut = None;
    for i in 0..bytes.len().saturating_sub(3) {
        if bytes[i] == b'.'
            && bytes[i + 1] == b'g'
            && bytes[i + 2].is_ascii_digit()
            && bytes[i + 3].is_ascii_digit()
            && (i + 4 == bytes.len() || bytes[i + 4] == b'.')
        {
            cut = Some(i + 4);
        }
    }
    let p = g_hdf.with_file_name(&name[..cut?]);
    p.is_file().then_some(p)
}

/// Parse plain-text geometry records. `areas_2d` names the 2D flow areas known from the HDF;
/// `Storage Area=` records with `Storage Area Is2D=-1` are added to it.
pub fn parse_text(text: &str, areas_2d: &BTreeSet<String>) -> TextCounts {
    fn bump(c: Component, out: &mut TextCounts) {
        *out.counts.entry(c).or_insert(0) += 1;
    }
    let mut out = TextCounts::default();
    // Storage-area records with their Is2D flag; connections with their two sides.
    let mut storage: Vec<(String, bool)> = Vec::new();
    let mut connections: Vec<(Option<String>, Option<String>)> = Vec::new();
    let value = |line: &str, key: &str| line.strip_prefix(key).map(|v| v.trim().to_string());
    let name_of = |v: &str| v.split(',').next().unwrap_or("").trim().to_string();
    for raw in text.lines() {
        let line = raw.trim_end_matches(['\r', '\n']);
        if value(line, "River Reach=").is_some() {
            bump(Component::RiverReaches, &mut out);
        } else if let Some(v) = value(line, "Type RM Length L Ch R =") {
            let code = v.split(',').next().unwrap_or("").trim();
            match code {
                "1" => bump(Component::CrossSections, &mut out),
                "2" => bump(Component::Culverts, &mut out),
                "3" => bump(Component::Bridges, &mut out),
                "4" => bump(Component::MultipleOpenings, &mut out),
                "5" => bump(Component::InlineStructures, &mut out),
                "6" => bump(Component::LateralStructures, &mut out),
                other => {
                    bump(Component::OtherStructures, &mut out);
                    out.other_types
                        .insert(format!("Type RM Length L Ch R = {other}"));
                }
            }
        } else if value(line, "Junct Name=").is_some() {
            bump(Component::Junctions, &mut out);
        } else if let Some(v) = value(line, "Storage Area Is2D=") {
            if let Some(last) = storage.last_mut() {
                last.1 = v.trim() == "-1";
            }
        } else if let Some(v) = value(line, "Storage Area=") {
            storage.push((name_of(&v), false));
        } else if let Some(v) = value(line, "Connection Up SA=") {
            if let Some(last) = connections.last_mut() {
                last.0 = Some(v.trim().to_string());
            }
        } else if let Some(v) = value(line, "Connection Dn SA=") {
            if let Some(last) = connections.last_mut() {
                last.1 = Some(v.trim().to_string());
            }
        } else if value(line, "Connection=").is_some() {
            connections.push((None, None));
        } else if value(line, "Pump Station=").is_some() {
            bump(Component::PumpStations, &mut out);
        }
    }
    let mut areas: BTreeSet<String> = areas_2d.clone();
    for (name, is2d) in &storage {
        if *is2d {
            areas.insert(name.clone());
        } else {
            bump(Component::StorageAreas, &mut out);
        }
    }
    for (up, dn) in &connections {
        let both_2d =
            matches!((up, dn), (Some(u), Some(d)) if areas.contains(u) && areas.contains(d));
        bump(
            if both_2d {
                Component::TwoDConnections
            } else {
                Component::StorageAreaConnections
            },
            &mut out,
        );
    }
    out
}

/// One `Geometry/Structures/Attributes` record, classified.
pub fn classify_structure(
    kind: &str,
    us: &str,
    ds: &str,
    areas_2d: &BTreeSet<String>,
) -> Component {
    match kind.trim() {
        "Bridge" => Component::Bridges,
        "Culvert" => Component::Culverts,
        "Multiple Opening" => Component::MultipleOpenings,
        "Inline" => Component::InlineStructures,
        "Lateral" => Component::LateralStructures,
        "Connection" if areas_2d.contains(us.trim()) && areas_2d.contains(ds.trim()) => {
            Component::TwoDConnections
        }
        "Connection" => Component::StorageAreaConnections,
        _ => Component::OtherStructures,
    }
}

/// Rows of a dataset, or `None` when the HDF has no such dataset.
fn table_rows(g: &GeometryHdf, path: &str) -> Option<u64> {
    let ds = g.file().dataset(path).ok()?;
    Some(ds.shape().first().copied().unwrap_or(0))
}

/// Names of the 2D flow areas: the area groups and the `2D Flow Areas/Attributes` names.
fn flow_area_names(g: &GeometryHdf) -> BTreeSet<String> {
    let mut names: BTreeSet<String> = g
        .area_names()
        .unwrap_or_default()
        .into_iter()
        .map(|n| n.trim().to_string())
        .collect();
    if let Ok(records) = g.flow_area_records() {
        names.extend(
            records
                .into_iter()
                .map(|r| r.name.trim().to_string())
                .filter(|n| !n.is_empty()),
        );
    }
    names
}

fn text_of(r: &BTreeMap<String, AttrValue>, k: &str) -> String {
    r.get(k)
        .and_then(AttrValue::as_str)
        .unwrap_or_default()
        .to_string()
}

/// Count the authored features of an open geometry HDF (see the module documentation).
pub fn scan(g: &GeometryHdf) -> Result<GeometryFeatures> {
    let areas_2d = flow_area_names(g);
    let mut counts: BTreeMap<Component, (u64, Source, String)> = BTreeMap::new();
    let mut other_types: BTreeSet<String> = BTreeSet::new();
    let mut need_text: Vec<Component> = Vec::new();

    for c in Component::ALL.into_iter().filter(|c| !c.is_structure()) {
        match table_rows(g, c.hdf_table()) {
            Some(n) => {
                counts.insert(c, (n, Source::Hdf, c.hdf_location()));
            }
            None => need_text.push(c),
        }
    }
    match g.file().dataset(STRUCTURES_TABLE) {
        Ok(ds) => {
            let rows = ds.shape().first().copied().unwrap_or(0);
            if rows > 0 {
                let raw = ds
                    .read_raw_bytes()
                    .map_err(|e| Error::hdf5(STRUCTURES_TABLE, e))?;
                let records =
                    decode_compound_records(&raw, ds.dtype()).ok_or_else(|| Error::Dtype {
                        path: STRUCTURES_TABLE.into(),
                        expected: "compound".into(),
                        found: dtype_name(ds.dtype()),
                    })?;
                for r in &records {
                    let kind = text_of(r, "Type");
                    let c = classify_structure(
                        &kind,
                        &text_of(r, "US SA/2D"),
                        &text_of(r, "DS SA/2D"),
                        &areas_2d,
                    );
                    if c == Component::OtherStructures {
                        other_types.insert(if kind.is_empty() {
                            "(no Type)".into()
                        } else {
                            kind
                        });
                    }
                    counts
                        .entry(c)
                        .or_insert((0, Source::Hdf, c.hdf_location()))
                        .0 += 1;
                }
            }
        }
        Err(_) => need_text.extend(Component::ALL.into_iter().filter(|c| c.is_structure())),
    }

    let mut text_file = None;
    // Pipes are not written to the plain text: there is nothing to fall back.
    need_text.retain(|c| !c.text_location().is_empty());
    if !need_text.is_empty()
        && g.allow_text_fallback()
        && let Some(path) = text_geometry_path(g.path())
    {
        let bytes = std::fs::read(&path).map_err(|e| {
            Error::invalid(
                path.display().to_string(),
                format!("reading the plain-text geometry: {e}"),
            )
        })?;
        let parsed = parse_text(&String::from_utf8_lossy(&bytes), &areas_2d);
        let file = path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        for c in &need_text {
            if let Some(n) = parsed.counts.get(c) {
                counts.insert(
                    *c,
                    (*n, Source::Text, format!("{file}: {}", c.text_location())),
                );
            }
        }
        if need_text.contains(&Component::OtherStructures) {
            other_types.extend(parsed.other_types);
        }
        text_file = Some(path);
    }

    let features = Component::ALL
        .into_iter()
        .filter_map(|c| {
            let (count, source, location) = counts.remove(&c)?;
            (count > 0).then(|| FeatureCount {
                id: c.id(),
                component: c,
                label: c.label(),
                count,
                source,
                location,
                types: if c == Component::OtherStructures {
                    other_types.iter().cloned().collect()
                } else {
                    Vec::new()
                },
            })
        })
        .collect();
    Ok(GeometryFeatures {
        features,
        text_file,
    })
}

/// Whether a `Geometry/2D Flow Areas` group exists (the geometry has 2D flow areas at all).
pub fn has_flow_areas(g: &GeometryHdf) -> bool {
    g.file().group(FLOW_AREAS_GROUP).is_ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn areas(names: &[&str]) -> BTreeSet<String> {
        names.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn ids_round_trip_and_are_unique() {
        let ids: BTreeSet<&str> = Component::ALL.iter().map(|c| c.id()).collect();
        assert_eq!(ids.len(), Component::ALL.len());
        for c in Component::ALL {
            assert_eq!(Component::from_id(c.id()), Some(c));
        }
        assert_eq!(Component::from_id("nope"), None);
    }

    #[test]
    fn structures_are_classified_by_type_and_sides() {
        let a = areas(&["BaldEagleCr", "Upper"]);
        assert_eq!(classify_structure("Bridge", "", "", &a), Component::Bridges);
        assert_eq!(
            classify_structure("Culvert", "", "", &a),
            Component::Culverts
        );
        assert_eq!(
            classify_structure("Multiple Opening", "", "", &a),
            Component::MultipleOpenings
        );
        assert_eq!(
            classify_structure("Inline", "", "", &a),
            Component::InlineStructures
        );
        assert_eq!(
            classify_structure("Lateral", "", "", &a),
            Component::LateralStructures
        );
        assert_eq!(
            classify_structure("Connection", "BaldEagleCr", "BaldEagleCr", &a),
            Component::TwoDConnections
        );
        assert_eq!(
            classify_structure("Connection", "BaldEagleCr ", "Upper", &a),
            Component::TwoDConnections
        );
        assert_eq!(
            classify_structure("Connection", "Reservoir Pool", "BaldEagleCr", &a),
            Component::StorageAreaConnections
        );
        assert_eq!(
            classify_structure("Connection", "146", "148", &a),
            Component::StorageAreaConnections
        );
        assert_eq!(
            classify_structure("Gizmo", "", "", &a),
            Component::OtherStructures
        );
    }

    const TEXT: &str = "\
Geom Title=Synthetic
River Reach=White           ,Muncie
Type RM Length L Ch R = 1 ,15696.24,140,140,140
Type RM Length L Ch R = 1 ,15550.0 ,100,100,100
Type RM Length L Ch R = 3 ,15500   ,1,1,1
Type RM Length L Ch R = 2 ,15400   ,1,1,1
Type RM Length L Ch R = 4 ,15300   ,1,1,1
Type RM Length L Ch R = 5 ,15200   ,1,1,1
Type RM Length L Ch R = 6 ,15100   ,1,1,1
Type RM Length L Ch R = 6 ,15000   ,1,1,1
Junct Name=J1
Storage Area=2D Interior Area,1,2
Storage Area Is2D=-1
Storage Area=Pond            ,1,2
Storage Area Is2D=0
Storage Area=Old             ,1,2
Connection=C1              ,1,2
Connection Up SA=Pond
Connection Dn SA=2D Interior Area
Connection=C2              ,1,2
Connection Up SA=2D Interior Area
Connection Dn SA=2D Interior Area
Pump Station=P1              ,1,2
";

    #[test]
    fn plain_text_records_are_counted() {
        let t = parse_text(TEXT, &BTreeSet::new());
        let n = |c| t.counts.get(&c).copied().unwrap_or(0);
        assert_eq!(n(Component::RiverReaches), 1);
        assert_eq!(n(Component::CrossSections), 2);
        assert_eq!(n(Component::Bridges), 1);
        assert_eq!(n(Component::Culverts), 1);
        assert_eq!(n(Component::MultipleOpenings), 1);
        assert_eq!(n(Component::InlineStructures), 1);
        assert_eq!(n(Component::LateralStructures), 2);
        assert_eq!(n(Component::Junctions), 1);
        // `2D Interior Area` is a 2D flow area; `Old` has no Is2D line (pre-2D text): a storage area.
        assert_eq!(n(Component::StorageAreas), 2);
        assert_eq!(n(Component::StorageAreaConnections), 1);
        assert_eq!(n(Component::TwoDConnections), 1);
        assert_eq!(n(Component::PumpStations), 1);
        assert_eq!(n(Component::OtherStructures), 0);
    }

    #[test]
    fn a_2d_only_text_counts_nothing_but_its_connections() {
        let t = parse_text(
            "Storage Area=A,1,2\nStorage Area Is2D=-1\nConnection=Dam,1,2\nConnection Up SA=A\nConnection Dn SA=A\nBreakLine Name=b\n",
            &BTreeSet::new(),
        );
        assert_eq!(t.counts.len(), 1, "{t:?}");
        assert_eq!(t.counts[&Component::TwoDConnections], 1);
    }

    #[test]
    fn unknown_type_codes_are_other_structures() {
        let t = parse_text("Type RM Length L Ch R = 9 ,1,1,1,1\n", &BTreeSet::new());
        assert_eq!(t.counts[&Component::OtherStructures], 1);
        assert!(t.other_types.contains("Type RM Length L Ch R = 9"));
    }

    #[test]
    fn text_path_of_renamed_copies() {
        let dir =
            std::env::temp_dir().join(format!("ras-preprocess-features-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("M.g02"), "").unwrap();
        assert_eq!(
            text_geometry_path(&dir.join("M.g02.hdf")),
            Some(dir.join("M.g02"))
        );
        assert_eq!(
            text_geometry_path(&dir.join("M.g02.oracle.hdf")),
            Some(dir.join("M.g02"))
        );
        assert_eq!(text_geometry_path(&dir.join("M.g03.hdf")), None);
        assert_eq!(text_geometry_path(&dir.join("geometry.hdf")), None);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
