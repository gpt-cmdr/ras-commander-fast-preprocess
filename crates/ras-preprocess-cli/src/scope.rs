//! The geometry scope check: refuse geometry with components the engine is not qualified for.
//!
//! Pipe networks are qualified for HEC-RAS 7.0.2 only: a geometry with pipe networks, conduits or
//! nodes whose root `File Version` is not `HEC-RAS 7.0.2 October 2026` is refused with reason
//! [`PIPE_VERSION_REASON`], and `--allow-unqualified-component` does not lift that refusal.
//!
//! The engine computes the 2D flow-area property tables; the 1D cross-section tables of
//! 1D-only HEC-RAS 7.0.2 geometries, with their storage areas, lateral structures, SA/SA
//! connections, qualified pump stations and compiled solver connectivity. The engine also computes
//! HEC-RAS 7.0.2 pipe-network and pump tables (`all --rebuild-pipes`, `pipes --out`) and
//! culvert rating tables for qualified 1D unsteady layouts. Unsupported inline structures,
//! bridges, unqualified culvert layouts, multiple openings, SA/2D connections, and pumps or
//! other 1D components outside qualified layouts require native preprocessing. Every subcommand
//! counts the authored records of each component ([`ras_commander_fast_preprocess_hdf::features`]): `inspect` reports
//! them, and `stage1`, `stage4` and `all` refuse, before anything is written, a geometry that
//! has unqualified components or 1D components outside qualified layouts.
//!
//! A refusal exits with [`EXIT_REFUSED`] (3), prints one `refused:` line on stderr naming each
//! component with its count and where it was read, and prints the JSON report (also written to
//! `--report`) with `"status": "refused"` and a `refused` record. A run that is not refused
//! carries `components` (every component found) and `"refused": null`.
//!
//! The check is lifted one component at a time by adding it to [`QUALIFIED`] once it is proven
//! equivalent. `--allow-unqualified-component <ID>` (repeatable; `all` for every component)
//! processes the 2D tables of such a geometry for validation only, with a warning: the engine
//! still writes no table for the component, and native HEC-RAS must preprocess it.

use std::fmt;
use std::path::Path;

use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_hdf::features::{
    self, Component, FeatureCount, GeometryFeatures,
};
use ras_commander_fast_preprocess_stage4::terrain::TerrainError;
use ras_commander_fast_preprocess_structures::{
    culvert::compare_default_barrel, inventory::has_unrated_storage_to_2d_products,
};
use serde_json::{Value, json};

use crate::version::{V66, V702, VersionCheck};

/// Read when `--allow-unqualified-component` is not given (validation scripts).
pub const ALLOW_ENV: &str = "RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS";

/// Exit code of a refusal (1 is any other error, 2 a usage error).
pub const EXIT_REFUSED: u8 = 3;

/// The `refused` record's `reason` for this check.
pub const REASON: &str = "unqualified-geometry-components";

/// The `refused` record's `reason` when a mixed Storage Area + 2D geometry uses a
/// storage-area or SA-connection form the engine does not compute (association tables,
/// unsupported storage mode, or a connection evaluated through a rating family).
pub const SA_2D_REASON: &str = "sa-2d-refused";

/// Components the engine is qualified to process with a geometry, because the 2D stages
/// already reproduce native output on geometries that hold them.
///
/// - `2d-connections`: an SA/2D connection whose both sides are 2D flow areas (a 2D/2D
///   connection, or one inside a single area such as a dam), weir or bridge-opening mode. Its
///   line is a mesh breakline; the native 2D tables do not depend on the structure, and the
///   engine is bitwise on Scott AFB (37), Vermilion (615), Bald Eagle g02, g03, g09 and
///   g11. Its own tables are kept as stored: Ras.exe writes `Default Weir Connectivity` at text
///   conversion; for a 2D bridge, RAS Mapper writes the `2DBR *` tables at geometry
///   completion and RasGeomPreprocess the family of curves. `structures` regenerates the six
///   `2DBR *` tables and `Default Weir Connectivity`, bitwise on every native fixture, for
///   comparison and write-back (workstream S1); the family of curves stays native.
///
/// - `river-reaches`, `cross-sections` and `junctions`: the 1D cross-section tables (HTAB,
///   reach and junction cells, flow-distribution slices and section properties) of a
///   **1D-only** geometry labelled HEC-RAS 7.0.2 ([`Scope::one_d_qualified`]). Every computed
///   dataset is bitwise on the five 7.0.2 fixtures, `xs-htab --out` and `all --out` write
///   them for `scripts/xs_tables/write_back.py`, and HEC-RAS 7.0.2 computes plans from the
///   written files (workstream D1). A geometry with any section, cell, junction or slice
///   section the kernel refuses (for example overlapping ineffective-flow blocks) is refused
///   as a whole by `all`, before anything is written.
///
/// - `storage-areas`, `lateral-structures` and `sa-connections` (workstream S2), in the same
///   1D-only HEC-RAS 7.0.2 scope and only beside cross sections: `Polygon Area` and the
///   compiled solver connectivity (`Node Info`, `NODE2ICS`, `IBC_CON`, `Reach Connections`,
///   `Skyline`, `NSAC`, `NSACON`) are computed and written with the 1D bundle. Every computed
///   dataset is bitwise on the S2 fixtures. A connection with culverts (its rating family) and
///   storage-area association tables are refused by `all` before anything is written. Inline
///   structures and bridges stay unqualified. The 7.0.2 unsteady culvert predicate
///   uses authored group and structure options in all and write-back-1d.
///
/// - `storage-areas` and `sa-connections` in a **mixed Storage Area + 2D** geometry (2D flow
///   areas without 1D river reaches, cross sections, junctions, or lateral structures;
///   [`Scope::sa_2d_qualified`], issue #2): `all` computes the 2D tables and
///   `Geometry/Storage Areas/Polygon Area`, keeping authored `Volume Elevation` curves,
///   `Default Weir Connectivity`, and `GeomPreprocess` as stored. Validated bitwise on Bald Eagle
///   g01, g12, and g13 in both HEC-RAS 7.0.1 and 7.0.2, and g12 in HEC-RAS 6.6. Like pure 2D and
///   `2d-connections`, root `File Version` warnings and strict `--require-supported-version`
///   enforcement are handled by [`crate::version`]. RAS Mapper recomputes can retain 6.x labels.
///   Completed US survey foot geometries can also regenerate Deficit & Constant infiltration
///   from a single soils dependency and percent impervious from a land-cover raster.
///   Other association forms, unsupported storage-area modes, undecodable attribute tables,
///   and SA connections with culverts, rating families (`Use RC Family`), or bridge modes
///   are refused before anything is written ([`SA_2D_REASON`]). The sole exception is a single
///   7.0.2 storage-to-2D weir with retained LA/3 products and either no culvert or a
///   single supported default box-culvert barrel.
///
/// - `pipe-networks`, `pipe-conduits`, `pipe-nodes`: HEC-RAS 7.0.2 pipe networks, in a geometry
///   labelled `HEC-RAS 7.0.2 October 2026` only ([`pipe_version_refusal`]). On every 7.0.2
///   fixture of two independent networks (Davis, six variants; BeaverLake, two) each regenerated
///   pipe dataset and each pipe dataset after write-back is bitwise equal to native 7.0.2, except
///   a pinned 1-ULP (5.7e-14 ft) display-ring station on one Davis variant. `pipes --out` and
///   `write_back.py` write the tables; `all` retains current native tables.
/// - `pump-stations`: pumps in a 7.0.2 pipe geometry, or one station with a storage-area
///   or same-reach cross-section inlet and a cross-section outlet in a 7.0.2 1D-only geometry.
///   The 1D bundle includes the compiled pump connectivity. Pump geometry and rules are authored.
pub const QUALIFIED: &[Component] = &[
    Component::TwoDConnections,
    Component::RiverReaches,
    Component::CrossSections,
    Component::Junctions,
    Component::InlineStructures,
    Component::StorageAreas,
    Component::LateralStructures,
    Component::StorageAreaConnections,
    Component::PipeNetworks,
    Component::PipeConduits,
    Component::PipeNodes,
    Component::PumpStations,
];

/// The 1D river components qualified only in a 1D-only HEC-RAS 7.0.2 geometry (never beside
/// 2D flow areas).
pub const ONE_D_RIVER_COMPONENTS: [Component; 5] = [
    Component::RiverReaches,
    Component::CrossSections,
    Component::Junctions,
    Component::InlineStructures,
    Component::LateralStructures,
];

/// Storage-area components qualified either in a 1D-only HEC-RAS 7.0.2 geometry (beside cross
/// sections) or in a mixed Storage Area + 2D geometry (beside 2D flow areas, without 1D river
/// components).
pub const SA_COMPONENTS: [Component; 2] =
    [Component::StorageAreas, Component::StorageAreaConnections];

/// The 1D components qualified in a 1D-only HEC-RAS 7.0.2 geometry: the river
/// components of workstream D1 and the storage and structure components of workstream S2.
pub const XS_COMPONENTS: [Component; 7] = [
    Component::RiverReaches,
    Component::CrossSections,
    Component::Junctions,
    Component::InlineStructures,
    Component::StorageAreas,
    Component::LateralStructures,
    Component::StorageAreaConnections,
];

/// The only `File Version` label in which the engine accepts 1D river components.
pub const XS_FILE_VERSION: &str = V702;

pub(crate) fn flow_area_count(g: &GeometryHdf) -> anyhow::Result<usize> {
    let group_count = match g.area_names() {
        Ok(names) => names.len(),
        Err(ras_commander_fast_preprocess_hdf::Error::Missing(_)) => 0,
        Err(error) => return Err(error.into()),
    };
    let attr_count = g.flow_area_records()?.len();
    Ok(group_count.max(attr_count))
}

/// Whether the geometry is a mixed Storage Area + 2D geometry (2D flow areas with storage areas
/// and/or SA connections, and no 1D river reaches, cross sections, junctions, inline or lateral
/// structures).
fn is_mixed_sa_2d(features: &GeometryFeatures, has_2d_areas: bool) -> bool {
    if !has_2d_areas {
        return false;
    }
    let has_river = features
        .features
        .iter()
        .any(|f| ONE_D_RIVER_COMPONENTS.contains(&f.component) && f.count > 0);
    let has_sa = features
        .features
        .iter()
        .any(|f| SA_COMPONENTS.contains(&f.component) && f.count > 0);
    !has_river && has_sa
}

/// Staged fail-closed admission gates for mixed 1D/2D river geometries.
/// All fields default to `false` until per-target verification lifts them.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct MixedRiverAdmission {
    pub allow_multi_2d_areas: bool,
    pub allow_storage_areas: bool,
    pub allow_inline_structures: bool,
    pub allow_qualified_bridges: bool,
    pub allow_sa_2d_connections: bool,
}

/// Mixed river write-back is admitted provisionally for the single-reach,
/// single-mesh 7.0.2 layout. The computed 1D tables and lateral map are then
/// checked against the completed geometry before any bundle is written.
fn mixed_river_candidate(
    features: &GeometryFeatures,
    file_version: Option<&str>,
    areas: usize,
    qualified: QualifiedStructures,
    policy: MixedRiverAdmission,
) -> bool {
    file_version == Some(XS_FILE_VERSION)
        && (areas == 1 || (policy.allow_multi_2d_areas && areas > 1))
        && features.count(Component::RiverReaches) == 1
        && features.count(Component::CrossSections) > 0
        && features.count(Component::LateralStructures) > 0
        && features.features.iter().all(|f| {
            f.count == 0
                || matches!(
                    f.component,
                    Component::RiverReaches
                        | Component::CrossSections
                        | Component::LateralStructures
                )
                || (policy.allow_storage_areas && f.component == Component::StorageAreas)
                || (policy.allow_inline_structures && f.component == Component::InlineStructures)
                || (policy.allow_qualified_bridges
                    && qualified.bridge
                    && f.component == Component::Bridges)
                || (policy.allow_sa_2d_connections
                    && matches!(
                        f.component,
                        Component::StorageAreaConnections | Component::TwoDConnections
                    ))
        })
}

/// The proved mixed bridge layout has one mesh, one inline structure, one storage
/// area and two lateral weirs. Structure and bridge properties are checked separately.
pub(crate) fn mixed_bridge_layout(features: &GeometryFeatures, areas: usize) -> bool {
    areas == 1
        && features.count(Component::RiverReaches) == 1
        && features.count(Component::CrossSections) > 0
        && features.count(Component::InlineStructures) == 1
        && features.count(Component::StorageAreas) == 1
        && features.count(Component::LateralStructures) == 2
        && features.count(Component::Bridges) == 1
        && features.features.iter().all(|f| {
            f.count == 0
                || matches!(
                    f.component,
                    Component::RiverReaches
                        | Component::CrossSections
                        | Component::InlineStructures
                        | Component::StorageAreas
                        | Component::LateralStructures
                        | Component::Bridges
                )
        })
}

/// Why the 1D river components of a geometry are outside the qualified scope, if it has any:
/// a `File Version` other than HEC-RAS 7.0.2, or 2D flow areas in the same geometry (the mixed
/// 1D/2D layout is not qualified). Pure Storage Area + 2D geometries (no 1D river components)
/// are handled by the mixed SA/2D scope instead. Such components are refused like unqualified
/// ones, and `--allow-unqualified-component` admits them for validation only (no 1D tables are
/// written).
fn xs_scope_reason(
    features: &GeometryFeatures,
    file_version: Option<&str>,
    has_2d_areas: bool,
) -> Option<String> {
    if is_mixed_sa_2d(features, has_2d_areas) {
        return None;
    }
    let one_d = features
        .features
        .iter()
        .any(|f| XS_COMPONENTS.contains(&f.component) && f.count > 0);
    if !one_d {
        return None;
    }
    let cross_sections = features
        .features
        .iter()
        .any(|f| f.component == Component::CrossSections && f.count > 0);
    let why = if file_version != Some(XS_FILE_VERSION) {
        let label = file_version.map_or_else(|| "missing".to_string(), |v| format!("\"{v}\""));
        format!(
            "the File Version is {label}: the engine reproduces 1D cross-section tables for \
             HEC-RAS 7.0.2 only (\"{XS_FILE_VERSION}\")"
        )
    } else if has_2d_areas {
        "the geometry also has 2D flow areas: mixed 1D/2D geometries are not qualified".to_string()
    } else if !cross_sections {
        "the geometry has no cross sections or 2D flow areas: storage areas and their connections \
         are qualified only with the 1D river tables (HEC-RAS 7.0.2) or 2D flow areas"
            .to_string()
    } else {
        return None;
    };
    Some(why)
}

/// Storage-area and SA-connection forms inside a mixed SA + 2D geometry that the engine does
/// not compute and must refuse before anything is written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Sa2dRefusalItem {
    pub component: Component,
    pub reason: String,
}

/// Plain-text boolean flag (`False` / `0` / blank => false; `True` / `-1` / `1` / unknown => true
/// so unrecognized values fail closed).
fn parse_text_bool_flag(v: &str) -> bool {
    !matches!(v.trim().to_ascii_lowercase().as_str(), "" | "0" | "false")
}

struct TextSa {
    name: String,
    is_2d: bool,
    sa_type: Option<String>,
    mode: Option<String>,
}

struct TextConn {
    name: String,
    up: Option<String>,
    dn: Option<String>,
    has_culvert: bool,
    use_rc: bool,
    routing_type: Option<String>,
    mode: Option<String>,
}

struct ParsedTextSa2d {
    storage_areas: Vec<TextSa>,
    connections: Vec<TextConn>,
}

fn parse_text_sa_2d(text: &str) -> ParsedTextSa2d {
    enum Section {
        None,
        Storage(TextSa),
        Connection(TextConn),
    }
    let mut storage_areas = Vec::new();
    let mut connections = Vec::new();
    let mut cur = Section::None;
    let flush = |sec: Section, sas: &mut Vec<TextSa>, conns: &mut Vec<TextConn>| match sec {
        Section::None => {}
        Section::Storage(s) => sas.push(s),
        Section::Connection(c) => conns.push(c),
    };
    for raw in text.lines() {
        let line = raw.trim_end_matches(['\r', '\n']);
        if let Some(v) = line.strip_prefix("Storage Area=") {
            flush(
                std::mem::replace(&mut cur, Section::None),
                &mut storage_areas,
                &mut connections,
            );
            let name = v.split(',').next().unwrap_or("").trim().to_string();
            cur = Section::Storage(TextSa {
                name,
                is_2d: false,
                sa_type: None,
                mode: None,
            });
        } else if let Some(v) = line.strip_prefix("Connection=") {
            flush(
                std::mem::replace(&mut cur, Section::None),
                &mut storage_areas,
                &mut connections,
            );
            let name = v.split(',').next().unwrap_or("").trim().to_string();
            cur = Section::Connection(TextConn {
                name,
                up: None,
                dn: None,
                has_culvert: false,
                use_rc: false,
                routing_type: None,
                mode: None,
            });
        } else if line.starts_with("River Reach=")
            || line.starts_with("Junct Name=")
            || line.starts_with("Pump Station=")
            || line.starts_with("BC Line Name=")
        {
            flush(
                std::mem::replace(&mut cur, Section::None),
                &mut storage_areas,
                &mut connections,
            );
        } else {
            match &mut cur {
                Section::Storage(sa) => {
                    if let Some(v) = line.strip_prefix("Storage Area Is2D=") {
                        sa.is_2d = v.trim() == "-1";
                    } else if let Some(v) = line.strip_prefix("Storage Area Type=") {
                        sa.sa_type = Some(v.trim().to_string());
                    } else if let Some(v) = line.strip_prefix("Storage Area Mode=") {
                        sa.mode = Some(v.trim().to_string());
                    }
                }
                Section::Connection(c) => {
                    if let Some(v) = line
                        .strip_prefix("Connection Up SA=")
                        .or_else(|| line.strip_prefix("From Storage Area="))
                        .or_else(|| line.strip_prefix("From 2D Area="))
                    {
                        c.up = Some(v.trim().to_string());
                    } else if let Some(v) = line
                        .strip_prefix("Connection Dn SA=")
                        .or_else(|| line.strip_prefix("To Storage Area="))
                        .or_else(|| line.strip_prefix("To 2D Area="))
                    {
                        c.dn = Some(v.trim().to_string());
                    } else if ras_commander_fast_preprocess_hdf::features::is_connection_culvert_record(line) {
                        c.has_culvert = true;
                    } else if let Some(v) = line
                        .strip_prefix("Conn Use RC Family=")
                        .or_else(|| line.strip_prefix("Connection Use RC Family="))
                    {
                        c.use_rc = parse_text_bool_flag(v);
                    } else if let Some(v) = line.strip_prefix("Conn Routing Type=") {
                        c.routing_type = Some(v.trim().to_string());
                    } else if let Some(v) = line.strip_prefix("Connection Mode=") {
                        c.mode = Some(v.trim().to_string());
                    }
                }
                Section::None => {}
            }
        }
    }
    flush(cur, &mut storage_areas, &mut connections);
    ParsedTextSa2d {
        storage_areas,
        connections,
    }
}

fn sa_2d_refusals(
    g: &GeometryHdf,
    features: &GeometryFeatures,
    file_version: Option<&str>,
) -> anyhow::Result<Vec<Sa2dRefusalItem>> {
    use anyhow::Context;
    use ras_commander_fast_preprocess_hdf::attrs::{AttrValue, decode_compound_records};
    use std::collections::{BTreeMap, BTreeSet};

    let mut items = Vec::new();
    let file = g.file();

    let text_parsed = match &features.text_file {
        Some(path) => {
            let bytes = std::fs::read(path)
                .with_context(|| format!("reading plain-text geometry {}", path.display()))?;
            let text = String::from_utf8_lossy(&bytes);
            Some(parse_text_sa_2d(&text))
        }
        None => None,
    };

    let mut storage_names = BTreeSet::new();

    // Storage-area Mode must be authored (`Elev Vol RC`, `Area x Depth`, or blank).
    if let Ok(ds) = file.dataset("Geometry/Storage Areas/Attributes") {
        let row_count = ds.shape().first().copied().unwrap_or(0);
        if row_count > 0 {
            match decode_compound_records(&ds.read_raw_bytes()?, ds.dtype()) {
                Some(rows) => {
                    for (idx, row) in rows.iter().enumerate() {
                        let name = row
                            .get("Name")
                            .and_then(AttrValue::as_str)
                            .unwrap_or_default()
                            .trim();
                        storage_names.insert(name.to_owned());
                        let Some(mode) = row.get("Mode").and_then(AttrValue::as_str).map(str::trim)
                        else {
                            items.push(Sa2dRefusalItem {
                                component: Component::StorageAreas,
                                reason: format!(
                                    "storage-areas: storage area {name:?} (row {idx}) is missing a \
                                     string Mode attribute"
                                ),
                            });
                            continue;
                        };
                        if !matches!(mode, "" | "Elev Vol RC" | "Area x Depth") {
                            items.push(Sa2dRefusalItem {
                                component: Component::StorageAreas,
                                reason: format!(
                                    "storage-areas: storage area {name:?} uses unsupported mode \
                                     {mode:?}"
                                ),
                            });
                        }
                    }
                }
                None => {
                    items.push(Sa2dRefusalItem {
                        component: Component::StorageAreas,
                        reason: "storage-areas: Geometry/Storage Areas/Attributes could not be \
                                 decoded as a compound table"
                            .to_string(),
                    });
                }
            }
        }
    } else if let Some(parsed) = &text_parsed {
        for sa in &parsed.storage_areas {
            if sa.is_2d {
                continue;
            }
            if let Some(sa_type) = &sa.sa_type
                && !matches!(sa_type.as_str(), "" | "0" | "1")
            {
                items.push(Sa2dRefusalItem {
                    component: Component::StorageAreas,
                    reason: format!(
                        "storage-areas: storage area {:?} uses unsupported Storage Area Type {:?}",
                        sa.name, sa_type
                    ),
                });
            }
            if let Some(mode) = &sa.mode
                && !matches!(mode.as_str(), "" | "Elev Vol RC" | "Area x Depth")
            {
                items.push(Sa2dRefusalItem {
                    component: Component::StorageAreas,
                    reason: format!(
                        "storage-areas: storage area {:?} uses unsupported mode {:?}",
                        sa.name, mode
                    ),
                });
            }
        }
    }

    // 3. SA connections (SA/2D or SA/SA — at least one side not a 2D area) with culverts,
    //    rating families (`Use RC Family`), or unsupported modes are refused.
    let mut areas_2d: BTreeSet<String> = g
        .area_names()
        .unwrap_or_default()
        .into_iter()
        .map(|n| n.trim().to_string())
        .collect();
    if let Ok(records) = g.flow_area_records() {
        areas_2d.extend(
            records
                .into_iter()
                .map(|r| r.name.trim().to_string())
                .filter(|n| !n.is_empty()),
        );
    }
    if let Some(parsed) = &text_parsed {
        areas_2d.extend(
            parsed
                .storage_areas
                .iter()
                .filter(|s| s.is_2d)
                .map(|s| s.name.clone()),
        );
    }

    if let Ok(ds) = file.dataset(features::STRUCTURES_TABLE) {
        let row_count = ds.shape().first().copied().unwrap_or(0);
        if row_count > 0 {
            let text_use_rc: BTreeMap<&str, bool> = text_parsed
                .as_ref()
                .map(|p| {
                    p.connections
                        .iter()
                        .map(|c| (c.name.as_str(), c.use_rc))
                        .collect()
                })
                .unwrap_or_default();
            let strict_rc_col =
                file_version.is_some_and(|v| crate::version::SUPPORTED_FILE_VERSIONS.contains(&v));
            match decode_compound_records(&ds.read_raw_bytes()?, ds.dtype()) {
                Some(rows) => {
                    for (idx, row) in rows.iter().enumerate() {
                        let Some(kind) = row.get("Type").and_then(AttrValue::as_str).map(str::trim)
                        else {
                            items.push(Sa2dRefusalItem {
                                component: Component::StorageAreaConnections,
                                reason: format!(
                                    "sa-connections: Geometry/Structures/Attributes row {idx} is \
                                     missing a string Type attribute"
                                ),
                            });
                            continue;
                        };
                        if kind != "Connection" {
                            continue;
                        }
                        let conn = row
                            .get("Connection")
                            .and_then(AttrValue::as_str)
                            .unwrap_or_default()
                            .trim();
                        let (Some(us), Some(ds_side)) = (
                            row.get("US SA/2D")
                                .and_then(AttrValue::as_str)
                                .map(str::trim),
                            row.get("DS SA/2D")
                                .and_then(AttrValue::as_str)
                                .map(str::trim),
                        ) else {
                            items.push(Sa2dRefusalItem {
                                component: Component::StorageAreaConnections,
                                reason: format!(
                                    "sa-connections: connection {conn:?} (row {idx}) is missing \
                                     US SA/2D or DS SA/2D attributes"
                                ),
                            });
                            continue;
                        };
                        if areas_2d.contains(us) && areas_2d.contains(ds_side) {
                            continue;
                        }
                        let Some(mode) = row.get("Mode").and_then(AttrValue::as_str).map(str::trim)
                        else {
                            items.push(Sa2dRefusalItem {
                                component: Component::StorageAreaConnections,
                                reason: format!(
                                    "sa-connections: connection {conn:?} is missing a string Mode \
                                     attribute"
                                ),
                            });
                            continue;
                        };
                        let Some(culverts) = row.get("Culvert Groups").and_then(AttrValue::as_i64)
                        else {
                            items.push(Sa2dRefusalItem {
                                component: Component::StorageAreaConnections,
                                reason: format!(
                                    "sa-connections: connection {conn:?} is missing an integer \
                                     Culvert Groups attribute"
                                ),
                            });
                            continue;
                        };
                        let use_rc = match row.get("Use RC Family") {
                            Some(v) => match v.as_i64() {
                                Some(n) => n != 0,
                                None => {
                                    items.push(Sa2dRefusalItem {
                                        component: Component::StorageAreaConnections,
                                        reason: format!(
                                            "sa-connections: connection {conn:?} has a non-integer \
                                             Use RC Family attribute"
                                        ),
                                    });
                                    continue;
                                }
                            },
                            None if strict_rc_col => {
                                items.push(Sa2dRefusalItem {
                                    component: Component::StorageAreaConnections,
                                    reason: format!(
                                        "sa-connections: connection {conn:?} is missing an integer \
                                         Use RC Family attribute"
                                    ),
                                });
                                continue;
                            }
                            None => text_use_rc.get(conn).copied().unwrap_or(false),
                        };
                        // Native 7.0.2 can compile a single storage-to-2D weir as LA/3
                        // without a rating family even when the flag or a culvert is present.
                        // The bundle keeps those native products after validating their layout.
                        if (use_rc || culverts > 0)
                            && mode == "Weir/Gate/Culverts"
                            && file_version == Some(XS_FILE_VERSION)
                            && rows.len() == 1
                            && !conn.is_empty()
                            && storage_names.contains(us)
                            && !areas_2d.contains(us)
                            && areas_2d.contains(ds_side)
                            && row.get("US Type").and_then(AttrValue::as_str) == Some("SA")
                            && row.get("DS Type").and_then(AttrValue::as_str) == Some("2D")
                            && has_unrated_storage_to_2d_products(file, conn)?
                            && (culverts == 0
                                || (culverts == 1
                                    && compare_default_barrel(file, file)
                                        .is_ok_and(|parity| parity == Some(true))))
                        {
                            continue;
                        }
                        if culverts > 0 {
                            items.push(Sa2dRefusalItem {
                                component: Component::StorageAreaConnections,
                                reason: format!(
                                    "sa-connections: connection {conn:?} has {culverts} culvert \
                                     group(s) outside the qualified default-barrel layout"
                                ),
                            });
                        } else if mode == "Weir/Gate/Culverts" && use_rc {
                            items.push(Sa2dRefusalItem {
                                component: Component::StorageAreaConnections,
                                reason: format!(
                                    "sa-connections: connection {conn:?} is evaluated through a \
                                     rating family (Use RC Family), which the engine does not \
                                     compute"
                                ),
                            });
                        } else if !matches!(mode, "" | "Weir/Gate/Culverts" | "Linear Routing") {
                            items.push(Sa2dRefusalItem {
                                component: Component::StorageAreaConnections,
                                reason: format!(
                                    "sa-connections: connection {conn:?} uses unsupported mode \
                                     {mode:?}"
                                ),
                            });
                        }
                    }
                }
                None => {
                    items.push(Sa2dRefusalItem {
                        component: Component::StorageAreaConnections,
                        reason: "sa-connections: Geometry/Structures/Attributes could not be \
                                 decoded as a compound table"
                            .to_string(),
                    });
                }
            }
        }
    } else if let Some(parsed) = &text_parsed {
        for c in &parsed.connections {
            let both_2d = matches!((&c.up, &c.dn), (Some(u), Some(d)) if areas_2d.contains(u) && areas_2d.contains(d));
            if both_2d {
                continue;
            }
            if c.has_culvert {
                items.push(Sa2dRefusalItem {
                    component: Component::StorageAreaConnections,
                    reason: format!(
                        "sa-connections: connection {:?} has culverts evaluated through a \
                         rating family, which the engine does not compute",
                        c.name
                    ),
                });
            } else if c.use_rc {
                items.push(Sa2dRefusalItem {
                    component: Component::StorageAreaConnections,
                    reason: format!(
                        "sa-connections: connection {:?} is evaluated through a rating \
                         family (Use RC Family), which the engine does not compute",
                        c.name
                    ),
                });
            } else if let Some(rt) = &c.routing_type
                && !matches!(rt.as_str(), "" | "1" | "2")
            {
                items.push(Sa2dRefusalItem {
                    component: Component::StorageAreaConnections,
                    reason: format!(
                        "sa-connections: connection {:?} uses unsupported Conn Routing Type {:?}",
                        c.name, rt
                    ),
                });
            } else if let Some(mode) = &c.mode
                && !matches!(mode.as_str(), "" | "Weir/Gate/Culverts" | "Linear Routing")
            {
                items.push(Sa2dRefusalItem {
                    component: Component::StorageAreaConnections,
                    reason: format!(
                        "sa-connections: connection {:?} uses unsupported mode {:?}",
                        c.name, mode
                    ),
                });
            }
        }
    }

    Ok(items)
}

/// Whether a component is qualified. The 1D river components are qualified only in a 1D-only
/// HEC-RAS 7.0.2 geometry ([`Scope::one_d_qualified`]).
pub fn is_qualified(c: Component) -> bool {
    QUALIFIED.contains(&c)
}

/// The pipe-network components. HEC-RAS pipe networks are new and their stored layout and
/// tables change between releases, so the engine accepts them only in a geometry whose root
/// `File Version` is [`PIPE_FILE_VERSION`]; see [`pipe_version_refusal`].
pub const PIPE_COMPONENTS: [Component; 3] = [
    Component::PipeNetworks,
    Component::PipeConduits,
    Component::PipeNodes,
];

/// The only `File Version` label in which the engine accepts pipe-network components.
pub const PIPE_FILE_VERSION: &str = V702;

/// The `refused` record's `reason` for a pipe network in a geometry not labelled 7.0.2.
pub const PIPE_VERSION_REASON: &str = "pipe-network-file-version";

/// The refusal message for pipe components in a geometry not labelled HEC-RAS 7.0.2, or `None`
/// when the geometry has no pipe component or carries the 7.0.2 label.
///
/// `--allow-unqualified-component` does not lift this refusal. The engine reproduces the 7.0.2
/// pipe layout and tables only. A 7.0.1 or 6.x geometry stores pipe attributes in an older
/// layout that HEC-RAS 7.0.2 migrates when it writes the geometry.
pub fn pipe_version_refusal(
    g_hdf: &Path,
    features: &GeometryFeatures,
    file_version: Option<&str>,
) -> Option<String> {
    let pipes = features
        .features
        .iter()
        .filter(|f| PIPE_COMPONENTS.contains(&f.component) && f.count > 0)
        .collect::<Vec<_>>();
    if pipes.is_empty() || file_version == Some(PIPE_FILE_VERSION) {
        return None;
    }
    let label = file_version.map_or_else(|| "missing".to_string(), |v| format!("\"{v}\""));
    Some(format!(
        "refused: {}: the geometry has a pipe network ({}) but its File Version is {label}. \
         This engine supports pipe networks for HEC-RAS 7.0.2 only (\"{PIPE_FILE_VERSION}\"). \
         Re-save or convert the project in HEC-RAS 7.0.2 first, for example by running its \
         geometry preprocessor in 7.0.2 through RAS Commander (nothing was written)",
        g_hdf.display(),
        pipes
            .iter()
            .map(|f| describe(f))
            .collect::<Vec<_>>()
            .join("; "),
    ))
}

/// Refuse plan features that can change the geometry before 1D preprocessing.
pub fn enforce_1d_plan_geometry(
    g: &GeometryHdf,
    plan: Option<&Path>,
    command: &str,
) -> anyhow::Result<Vec<[String; 3]>> {
    let plan = ras_commander_fast_preprocess_xs::plan_geometry_for_plan(g, plan)?;
    let items = plan.refusals;
    if items.is_empty() {
        return Ok(plan.ungaged_gages);
    }
    let message = format!(
        "refused: {}: {} (nothing was written)",
        g.path().display(),
        items.join("; "),
    );
    let report = json!({
        "status": "refused",
        "command": command,
        "geometry": g.path().display().to_string(),
        "refused": {
            "reason": "1d-plan-geometry-refused",
            "message": message,
            "items": items,
        },
    });
    Err(Refused { report, message }.into())
}

/// A refused geometry: the report to print and the stderr message.
#[derive(Debug)]
pub struct Refused {
    pub report: Value,
    pub message: String,
}

impl fmt::Display for Refused {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for Refused {}

/// Parse `--allow-unqualified-component` values (component ids, or `all`).
pub fn parse_allowed(values: &[String]) -> anyhow::Result<Vec<Component>> {
    let mut out: Vec<Component> = Vec::new();
    for v in values
        .iter()
        .flat_map(|v| v.split(','))
        .map(str::trim)
        .filter(|v| !v.is_empty())
    {
        if v == "all" {
            // These components are qualified only in specific geometry configurations.
            out.extend(Component::ALL.into_iter().filter(|c| {
                !is_qualified(*c) || XS_COMPONENTS.contains(c) || *c == Component::PumpStations
            }));
            continue;
        }
        match Component::from_id(v) {
            Some(c) => out.push(c),
            None => anyhow::bail!(
                "--allow-unqualified-component: unknown component `{v}`; known: all, {}",
                Component::ALL
                    .iter()
                    .map(|c| c.id())
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
        }
    }
    out.sort();
    out.dedup();
    Ok(out)
}

/// The outcome of the check.
#[derive(Debug, Clone)]
pub struct Scope {
    pub features: GeometryFeatures,
    /// Components found that are neither qualified nor allowed.
    pub refused: Vec<FeatureCount>,
    /// Unqualified components found and processed under `--allow-unqualified-component`.
    pub allowed: Vec<FeatureCount>,
    /// Why the 1D river components are not qualified in this geometry
    /// ([`Scope::one_d_qualified`]), when it has some.
    pub one_d_note: Option<String>,
    /// Candidate for mixed river write-back through the all subcommand.
    pub mixed_river: bool,
    /// Whether this geometry is in the qualified mixed Storage Area + 2D scope
    /// (2D flow areas + storage areas / SA connections, no 1D river components, and no
    /// refused storage-area or SA-connection forms).
    pub sa_2d_qualified: bool,
    /// Storage-area association and mixed SA / 2D form refusals after component overrides.
    pub sa_2d_refusals: Vec<Sa2dRefusalItem>,
    pub(crate) storage_associations: crate::storage_associations::Products,
}

#[derive(Clone, Copy, Default)]
pub(crate) struct QualifiedStructures {
    pub culverts: bool,
    pub bridge: bool,
}

impl Scope {
    /// Count the components of an open geometry and classify them.
    pub fn of(g: &GeometryHdf, allow: &[Component]) -> anyhow::Result<Self> {
        Self::classify(g, allow, false, QualifiedStructures::default(), false)
    }

    /// Inspect the same provisional mixed reach layout admitted by the all command.
    pub(crate) fn for_inspect(g: &GeometryHdf, allow: &[Component]) -> anyhow::Result<Self> {
        Self::classify(g, allow, true, QualifiedStructures::default(), false)
    }

    fn classify(
        g: &GeometryHdf,
        allow: &[Component],
        accept_mixed: bool,
        qualified: QualifiedStructures,
        storage_association_replay: bool,
    ) -> anyhow::Result<Self> {
        let features = features::scan(g)?;
        let file_version = g.root_attributes()?.file_version;
        // A diagnostic component override cannot qualify legacy 1D or structure layouts.
        // The version check accepts a padded label, so this must recognize one too.
        let legacy = VersionCheck::classify(g.path(), file_version.as_deref()).legacy_2d();
        let allow = if legacy { &[][..] } else { allow };
        let area_count = flow_area_count(g)?;
        let has_2d_areas = area_count != 0;
        let mixed_sa_2d = is_mixed_sa_2d(&features, has_2d_areas);
        // The 1D river components are qualified only in a 1D-only 7.0.2 geometry; pure SA + 2D
        // geometries (no 1D river components) are qualified in 6.6, 7.0.1 and 7.0.2 subject to
        // `sa_2d_refusals`.
        let mixed_bridge = accept_mixed
            && allow.is_empty()
            && file_version.as_deref() == Some(XS_FILE_VERSION)
            && qualified.bridge
            && mixed_bridge_layout(&features, area_count);
        let mixed_river = accept_mixed
            && allow.is_empty()
            && (mixed_bridge
                || mixed_river_candidate(
                    &features,
                    file_version.as_deref(),
                    area_count,
                    qualified,
                    MixedRiverAdmission::default(),
                ));
        let one_d_note = if mixed_river {
            None
        } else {
            xs_scope_reason(&features, file_version.as_deref(), has_2d_areas)
        };
        let mut all_sa_2d_refusals = if mixed_sa_2d {
            sa_2d_refusals(g, &features, file_version.as_deref())?
        } else {
            Vec::new()
        };
        let mut storage_associations = crate::storage_associations::Products::default();
        if features.count(Component::StorageAreas) > 0 {
            let one_d_sa = !has_2d_areas
                && one_d_note.is_none()
                && features.count(Component::CrossSections) > 0;
            match crate::storage_associations::compute(
                g,
                mixed_sa_2d,
                one_d_sa,
                storage_association_replay,
            ) {
                Ok(products) if legacy && !products.datasets.is_empty() => {
                    all_sa_2d_refusals.push(Sa2dRefusalItem {
                        component: Component::StorageAreas,
                        reason:
                            "storage-area associations require native preprocessing in HEC-RAS 6.6"
                                .into(),
                    })
                }
                Ok(products) => storage_associations = products,
                Err(error) => all_sa_2d_refusals.push(Sa2dRefusalItem {
                    component: Component::StorageAreas,
                    reason: format!("storage-areas: {error:#}"),
                }),
            }
        }
        let sa_2d_qualified = mixed_sa_2d && all_sa_2d_refusals.is_empty();
        // The pipe path computes pump cells. The 1D path checks endpoint support and computes
        // the pump's solver connectivity with the cross-section bundle.
        let one_d_pumps = file_version.as_deref() == Some(XS_FILE_VERSION)
            && !has_2d_areas
            && features.count(Component::CrossSections) > 0;
        let pipe_pumps = features
            .features
            .iter()
            .any(|f| f.component == Component::PumpStations)
            && features
                .features
                .iter()
                .any(|f| f.component == Component::PipeConduits && f.count > 0)
            && file_version.as_deref() == Some(PIPE_FILE_VERSION);
        let (mut refused, mut allowed) = (Vec::new(), Vec::new());
        for f in &features.features {
            if (qualified.bridge && f.component == Component::Bridges)
                || (mixed_bridge && f.component == Component::InlineStructures)
            {
                continue;
            }
            let sa_form_refused = all_sa_2d_refusals
                .iter()
                .any(|r| r.component == f.component);
            if qualified.culverts && f.component == Component::Culverts {
                continue;
            }
            if is_qualified(f.component)
                && !(one_d_note.is_some() && XS_COMPONENTS.contains(&f.component))
                && (f.component != Component::PumpStations || pipe_pumps || one_d_pumps)
                && !sa_form_refused
            {
                continue;
            }
            if allow.contains(&f.component) {
                allowed.push(f.clone());
            } else if !sa_form_refused {
                refused.push(f.clone());
            }
        }
        let sa_2d_refusals = all_sa_2d_refusals
            .into_iter()
            .filter(|r| !allow.contains(&r.component))
            .collect();
        Ok(Self {
            features,
            refused,
            allowed,
            one_d_note,
            mixed_river,
            sa_2d_qualified,
            sa_2d_refusals,
            storage_associations,
        })
    }

    /// The `refused` record, or `None` when the geometry is in scope.
    pub fn refusal(&self, g_hdf: &Path) -> Option<Value> {
        if !self.refused.is_empty() {
            return Some(json!({
                "reason": REASON,
                "message": self.message(g_hdf),
                "components": self.refused,
            }));
        }
        if !self.sa_2d_refusals.is_empty() {
            let reasons: Vec<&str> = self
                .sa_2d_refusals
                .iter()
                .map(|r| r.reason.as_str())
                .collect();
            let comps: Vec<&FeatureCount> = self
                .features
                .features
                .iter()
                .filter(|f| {
                    self.sa_2d_refusals
                        .iter()
                        .any(|r| r.component == f.component)
                })
                .collect();
            let message = format!(
                "refused: {}: {} (nothing was written)",
                g_hdf.display(),
                reasons.join("; "),
            );
            return Some(json!({
                "reason": SA_2D_REASON,
                "message": message,
                "items": reasons,
                "components": comps,
            }));
        }
        None
    }

    /// Whether the 1D river components of this geometry are qualified (none, or a 1D-only
    /// HEC-RAS 7.0.2 geometry) rather than allowed or refused.
    pub fn one_d_qualified(&self) -> bool {
        self.one_d_note.is_none()
    }

    /// Whether the geometry is in the qualified mixed Storage Area + 2D scope.
    pub fn sa_2d_qualified(&self) -> bool {
        self.sa_2d_qualified
    }

    /// The refusal message, with the reason the 1D river components are refused, if they are.
    pub fn message(&self, g_hdf: &Path) -> String {
        let mut m = refusal_message(g_hdf, &self.refused);
        if let Some(note) = &self.one_d_note
            && self
                .refused
                .iter()
                .any(|f| XS_COMPONENTS.contains(&f.component))
        {
            m.push_str(". 1D river components are refused here because ");
            m.push_str(note);
        }
        m
    }

    /// Convert unsupported terrain modification forms to the CLI refusal contract.
    pub fn terrain_result<T>(
        &self,
        result: anyhow::Result<T>,
        g_hdf: &Path,
        command: &str,
        version: &VersionCheck,
        report_path: Option<&Path>,
    ) -> anyhow::Result<T> {
        let Err(error) = result else {
            return result;
        };
        if !matches!(
            error.downcast_ref::<TerrainError>(),
            Some(TerrainError::UnsupportedModification(_))
        ) {
            return Err(error);
        }
        let message = format!("refused: {error:#}");
        let mut report = json!({
            "status": "refused",
            "command": command,
            "geometry": g_hdf.display().to_string(),
        });
        version.record(&mut report);
        self.record(g_hdf, &mut report);
        report["refused"] = json!({
            "reason": "terrain-modification-refused",
            "message": message,
        });
        if let Some(path) = report_path {
            std::fs::write(path, serde_json::to_string_pretty(&report)?)?;
        }
        Err(Refused { report, message }.into())
    }

    /// Add `components`, `refused` and `unqualified_components_allowed` to a JSON report.
    pub fn record(&self, g_hdf: &Path, report: &mut Value) {
        if let Some(obj) = report.as_object_mut() {
            obj.insert("components".into(), json!(self.features.features));
            // The engine's qualified scope, for callers that surface it (some entries are
            // conditional: see [`QUALIFIED`]).
            obj.insert(
                "qualified_components".into(),
                json!(
                    QUALIFIED
                        .iter()
                        .filter(|&&c| {
                            obj.get("file_version").and_then(Value::as_str) != Some(V66)
                                || c == Component::TwoDConnections
                                || SA_COMPONENTS.contains(&c)
                        })
                        .map(|c| c.id())
                        .collect::<Vec<_>>()
                ),
            );
            obj.insert("refused".into(), self.refusal(g_hdf).unwrap_or(Value::Null));
            obj.insert(
                "unqualified_components_allowed".into(),
                json!(self.allowed.iter().map(|f| f.id).collect::<Vec<_>>()),
            );
        }
    }
}

fn describe(f: &FeatureCount) -> String {
    let types = if f.types.is_empty() {
        String::new()
    } else {
        format!(": {}", f.types.join(", "))
    };
    format!("{} {} [{}] ({}{types})", f.count, f.label, f.id, f.location)
}

/// The refusal message: the file, each refused component with its count and source, and what
/// to do instead.
pub fn refusal_message(g_hdf: &Path, refused: &[FeatureCount]) -> String {
    format!(
        "refused: {}: the geometry has components this engine is not qualified to preprocess: {}. \
         The engine computes 2D flow-area tables (including mixed Storage Area + 2D geometries), \
         the 1D tables (cross sections, storage areas, lateral structures, SA/SA connections) of \
         1D-only HEC-RAS 7.0.2 geometry, including qualified pumps, and HEC-RAS 7.0.2 pipe networks; \
         preprocess this geometry with native HEC-RAS (nothing was written)",
        g_hdf.display(),
        refused.iter().map(describe).collect::<Vec<_>>().join("; "),
    )
}

/// Check a geometry before a processing subcommand writes anything. Refuses with [`Refused`]
/// (after writing the report to `report_path`, when given); otherwise warns about allowed
/// unqualified components and returns the scope for the report.
pub fn enforce(
    g: &GeometryHdf,
    g_hdf: &Path,
    command: &str,
    common: &crate::Common,
    version: &VersionCheck,
    report_path: Option<&Path>,
    qualified_culverts: bool,
) -> anyhow::Result<Scope> {
    enforce_with_structures(
        g,
        g_hdf,
        command,
        common,
        version,
        report_path,
        QualifiedStructures {
            culverts: qualified_culverts,
            ..QualifiedStructures::default()
        },
    )
}

pub fn enforce_with_structures(
    g: &GeometryHdf,
    g_hdf: &Path,
    command: &str,
    common: &crate::Common,
    version: &VersionCheck,
    report_path: Option<&Path>,
    qualified: QualifiedStructures,
) -> anyhow::Result<Scope> {
    let scope = Scope::classify(
        g,
        &common.allow_unqualified,
        command == "all",
        qualified,
        common.storage_association_replay && command == "all",
    )?;
    if let Some(message) =
        pipe_version_refusal(g_hdf, &scope.features, version.file_version.as_deref())
    {
        let mut report = json!({
            "status": "refused",
            "command": command,
            "geometry": g_hdf.display().to_string(),
        });
        version.record(&mut report);
        scope.record(g_hdf, &mut report);
        report["refused"] = json!({
            "reason": PIPE_VERSION_REASON,
            "message": message,
            "required_file_version": PIPE_FILE_VERSION,
            "components": scope.features.features.iter()
                .filter(|f| PIPE_COMPONENTS.contains(&f.component) && f.count > 0)
                .collect::<Vec<_>>(),
        });
        if let Some(p) = report_path {
            std::fs::write(p, serde_json::to_string_pretty(&report)?)?;
        }
        return Err(Refused { report, message }.into());
    }
    if let Some(refused) = scope.refusal(g_hdf) {
        let mut report = json!({
            "status": "refused", "wrote": false,
            "command": command,
            "geometry": g_hdf.display().to_string(),
        });
        version.record(&mut report);
        scope.record(g_hdf, &mut report);
        let message = refused["message"].as_str().unwrap_or_default().to_string();
        if let Some(p) = report_path {
            std::fs::write(p, serde_json::to_string_pretty(&report)?)?;
        }
        return Err(Refused { report, message }.into());
    }
    if !scope.allowed.is_empty() && command == "pipes" {
        eprintln!(
            "ras-preprocess: warning: {}: computing candidate pipe tables for validation only \
             (--allow-unqualified-component: {}); native HEC-RAS must preprocess production \
             pipe networks",
            g_hdf.display(),
            scope
                .allowed
                .iter()
                .map(describe)
                .collect::<Vec<_>>()
                .join("; "),
        );
    } else if !scope.allowed.is_empty() {
        eprintln!(
            "ras-preprocess: warning: {}: processing the 2D tables of a geometry with unqualified \
             components ({}) for validation only (--allow-unqualified-component); the engine \
             writes no table for them, and native HEC-RAS must preprocess them",
            g_hdf.display(),
            scope
                .allowed
                .iter()
                .map(describe)
                .collect::<Vec<_>>()
                .join("; "),
        );
    }
    Ok(scope)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ras_commander_fast_preprocess_hdf::features::Source;

    fn fc(c: Component, n: u64) -> FeatureCount {
        FeatureCount {
            id: c.id(),
            component: c,
            label: c.label(),
            count: n,
            source: Source::Hdf,
            location: c.hdf_location(),
            types: vec![],
        }
    }

    #[test]
    fn only_2d_connections_pipes_pipe_pumps_and_1d_components_are_qualified() {
        for c in Component::ALL {
            let expected = matches!(c, Component::TwoDConnections | Component::PumpStations)
                || PIPE_COMPONENTS.contains(&c)
                || XS_COMPONENTS.contains(&c);
            assert_eq!(is_qualified(c), expected, "{c:?}");
        }
    }

    /// Release guard (0.1.0): the 1D structure classes stay unqualified, so `stage1`, `stage4`
    /// and `all` refuse them before writing anything (docs/known-gaps.md).
    #[test]
    fn bridges_culverts_and_other_1d_structures_are_not_qualified() {
        for c in [
            Component::Bridges,
            Component::Culverts,
            Component::MultipleOpenings,
            Component::OtherStructures,
        ] {
            assert!(!is_qualified(c), "{c:?}");
            assert!(!QUALIFIED.contains(&c), "{c:?}");
        }
    }

    fn features(found: &[(Component, u64)]) -> GeometryFeatures {
        GeometryFeatures {
            features: found.iter().map(|(c, n)| fc(*c, *n)).collect(),
            ..Default::default()
        }
    }

    #[test]
    fn single_reach_and_mesh_can_be_checked_for_mixed_river_writeback() {
        let supported = [
            (Component::RiverReaches, 1),
            (Component::CrossSections, 12),
            (Component::LateralStructures, 2),
        ];
        let input = features(&supported);
        let default_q = QualifiedStructures::default();
        let default_p = MixedRiverAdmission::default();
        assert!(mixed_river_candidate(
            &input,
            Some(XS_FILE_VERSION),
            1,
            default_q,
            default_p
        ));
        assert!(!mixed_river_candidate(
            &input,
            Some("HEC-RAS 7.0.1 June 2026"),
            1,
            default_q,
            default_p
        ));
        assert!(!mixed_river_candidate(
            &input,
            Some(XS_FILE_VERSION),
            2,
            default_q,
            default_p
        ));
        for component in [
            Component::Bridges,
            Component::InlineStructures,
            Component::StorageAreas,
        ] {
            let mut counts = supported.to_vec();
            counts.push((component, 1));
            assert!(!mixed_river_candidate(
                &features(&counts),
                Some(XS_FILE_VERSION),
                1,
                default_q,
                default_p
            ));
        }
    }

    #[test]
    fn mixed_bridge_layout_requires_one_reach_mesh_and_bridge() {
        let counts = [
            (Component::RiverReaches, 1),
            (Component::CrossSections, 89),
            (Component::InlineStructures, 1),
            (Component::StorageAreas, 1),
            (Component::LateralStructures, 2),
            (Component::Bridges, 1),
        ];
        assert!(mixed_bridge_layout(&features(&counts), 1));
        assert!(!mixed_bridge_layout(&features(&counts), 2));

        for (component, unsupported) in [
            (Component::RiverReaches, 2),
            (Component::Bridges, 2),
            (Component::Bridges, 8),
            (Component::InlineStructures, 0),
            (Component::StorageAreas, 0),
            (Component::LateralStructures, 1),
        ] {
            let mut altered = counts;
            altered.iter_mut().find(|(c, _)| *c == component).unwrap().1 = unsupported;
            assert!(
                !mixed_bridge_layout(&features(&altered), 1),
                "{component:?}: {unsupported}"
            );
        }
        let mut with_connection = counts.to_vec();
        with_connection.push((Component::StorageAreaConnections, 1));
        assert!(!mixed_bridge_layout(&features(&with_connection), 1));
    }

    #[test]
    fn pipe_networks_need_the_702_label() {
        let pipes = features(&[(Component::PipeConduits, 16), (Component::PipeNodes, 17)]);
        let g = Path::new("B.g01.hdf");
        assert!(pipe_version_refusal(g, &pipes, Some(PIPE_FILE_VERSION)).is_none());
        for label in [
            Some("HEC-RAS 7.0.1 June 2026"),
            Some("HEC-RAS 6.7 Beta 3 Development"),
            Some("HEC-RAS 6.6 September 2024"),
            None,
        ] {
            let m = pipe_version_refusal(g, &pipes, label).expect("refused");
            assert!(m.starts_with("refused: B.g01.hdf:"), "{m}");
            assert!(
                m.contains("HEC-RAS 7.0.2 only") && m.contains("Re-save or convert"),
                "{m}"
            );
            assert!(m.contains("16 pipe conduits [pipe-conduits]"), "{m}");
        }
        let two_d = features(&[
            (Component::TwoDConnections, 3),
            (Component::PipeConduits, 0),
        ]);
        assert!(pipe_version_refusal(g, &two_d, Some("HEC-RAS 7.0.1 June 2026")).is_none());
    }

    #[test]
    fn one_d_rivers_need_a_1d_only_702_geometry() {
        let rivers = features(&[
            (Component::RiverReaches, 1),
            (Component::CrossSections, 178),
        ]);
        assert!(xs_scope_reason(&rivers, Some(XS_FILE_VERSION), false).is_none());
        for label in [
            Some("HEC-RAS 7.0.1 June 2026"),
            Some("HEC-RAS 6.6 September 2024"),
            None,
        ] {
            let m = xs_scope_reason(&rivers, label, false).expect("refused");
            assert!(m.contains("HEC-RAS 7.0.2 only"), "{m}");
        }
        let m = xs_scope_reason(&rivers, Some(XS_FILE_VERSION), true).expect("refused");
        assert!(m.contains("mixed 1D/2D"), "{m}");
        let two_d = features(&[
            (Component::TwoDConnections, 3),
            (Component::CrossSections, 0),
        ]);
        assert!(xs_scope_reason(&two_d, Some("HEC-RAS 7.0.1 June 2026"), true).is_none());
    }

    #[test]
    fn inline_structures_require_a_1d_only_702_geometry() {
        let inline = features(&[
            (Component::CrossSections, 2),
            (Component::InlineStructures, 1),
        ]);
        assert!(xs_scope_reason(&inline, Some(XS_FILE_VERSION), false).is_none());
        for version in ["HEC-RAS 6.6 September 2024", "HEC-RAS 6.4.1 June 2023"] {
            assert!(xs_scope_reason(&inline, Some(version), false).is_some());
        }
        let mixed = features(&[
            (Component::StorageAreas, 1),
            (Component::InlineStructures, 1),
        ]);
        assert!(!is_mixed_sa_2d(&mixed, true));
        assert!(xs_scope_reason(&mixed, Some(XS_FILE_VERSION), true).is_some());
        assert!(xs_scope_reason(&mixed, Some(XS_FILE_VERSION), false).is_some());
    }

    #[test]
    fn mixed_sa_2d_is_qualified_in_701_and_702_without_1d_rivers() {
        let sa_2d = features(&[
            (Component::StorageAreas, 1),
            (Component::StorageAreaConnections, 1),
            (Component::TwoDConnections, 3),
        ]);
        assert!(is_mixed_sa_2d(&sa_2d, true));
        for label in [
            Some("HEC-RAS 7.0.1 June 2026"),
            Some(XS_FILE_VERSION),
            Some("HEC-RAS 6.2.0 March 2022"),
        ] {
            assert!(xs_scope_reason(&sa_2d, label, true).is_none(), "{label:?}");
        }
        // Without 2D flow areas (SA-only, no cross sections), still refused.
        assert!(!is_mixed_sa_2d(&sa_2d, false));
        assert!(xs_scope_reason(&sa_2d, Some(XS_FILE_VERSION), false).is_some());
        // With 1D river components alongside 2D flow areas (mixed 1D/2D), still refused.
        let mixed_1d_2d = features(&[
            (Component::RiverReaches, 1),
            (Component::CrossSections, 20),
            (Component::StorageAreas, 1),
            (Component::StorageAreaConnections, 1),
        ]);
        assert!(!is_mixed_sa_2d(&mixed_1d_2d, true));
        let m = xs_scope_reason(&mixed_1d_2d, Some(XS_FILE_VERSION), true).expect("refused");
        assert!(m.contains("mixed 1D/2D"), "{m}");
    }

    #[test]
    fn allowed_ids_parse() {
        let v = parse_allowed(&[
            "cross-sections,lateral-structures".into(),
            "cross-sections".into(),
        ])
        .unwrap();
        assert_eq!(
            v,
            vec![Component::CrossSections, Component::LateralStructures]
        );
        let all = parse_allowed(&["all".into()]).unwrap();
        // Conditionally qualified components (1D, pump stations) are still allowable.
        assert_eq!(
            all.len(),
            Component::ALL.len() - QUALIFIED.len() + XS_COMPONENTS.len() + 1
        );
        assert!(
            parse_allowed(&["pipes".into()])
                .unwrap_err()
                .to_string()
                .contains("pipe-conduits")
        );
    }

    #[test]
    fn message_names_every_component_count_and_source() {
        let m = refusal_message(
            Path::new("M.g02.hdf"),
            &[
                fc(Component::CrossSections, 61),
                fc(Component::LateralStructures, 2),
            ],
        );
        assert!(m.starts_with("refused: M.g02.hdf:"), "{m}");
        assert!(
            m.contains(
                "61 1D cross sections [cross-sections] (Geometry/Cross Sections/Attributes)"
            ),
            "{m}"
        );
        assert!(m.contains("2 lateral structures [lateral-structures] (Geometry/Structures/Attributes Type=Lateral)"), "{m}");
        assert!(
            m.contains("native HEC-RAS") && m.contains("nothing was written"),
            "{m}"
        );
    }
}
