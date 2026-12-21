//! HEC-RAS 7.0.2 pump stations in a pipe-network geometry.
//!
//! [`build`] regenerates the two managed (RAS Mapper `CompleteGeometry`) products,
//! `Pump Groups/Pumps/Inlet Cells` and `Outlet Cells`. For each pump, the end segment of its
//! group width, perpendicular to the centerline at the inlet (outlet) end, is cut by the cells
//! of the station's inlet (outlet) 2D area. Rows follow pump order and range order, and a side
//! with no rows has no dataset.
//!
//! [`connection_tables`] regenerates the pump records of the stage-C tables that
//! `RasGeomPreprocess.exe` writes during a `Ras.exe` geometry preprocess
//! (`Geometry/GeomPreprocess/Node Info`, `NODE2ICS` and `IBC_CON`). The engine does not write
//! them, because `Ras.exe` rewrites them at plan compute; they are compared with the stored
//! tables.

use anyhow::{Context, Result, bail, ensure};
use ras_commander_fast_preprocess_hdf::{GeometryHdf, attrs::AttrValue, reader::AreaParts};
use ras_commander_fast_preprocess_stage4::stage1::FacePolylines;

use crate::input::{records, rows, text};
use crate::offset::{plain_sides, pow_length};
use crate::output::{Dataset, Products, compound};
use crate::shape::Point;
use crate::surface::{cell_edges, contains_cell};

const STATIONS: &str = "Geometry/Pump Stations";
const GROUPS: &str = "Geometry/Pump Stations/Pump Groups";
pub const PUMPS: &str = "Geometry/Pump Stations/Pump Groups/Pumps";
pub const CELL_DATASETS: [&str; 2] = ["Inlet Cells", "Outlet Cells"];

type Record = std::collections::BTreeMap<String, AttrValue>;

/// Rebuild both side tables from authored routes and the current 2D mesh.
/// Missing side products represent an absent dataset in the native geometry.
pub fn build(geom: &GeometryHdf) -> Result<Option<Products>> {
    let file = geom.file();
    if file.dataset(&format!("{STATIONS}/Attributes")).is_err() {
        return Ok(None);
    }
    let stations = records(file, &format!("{STATIONS}/Attributes"))?;
    if stations.is_empty() {
        return Ok(None);
    }
    let groups = records(file, &format!("{GROUPS}/Attributes"))?;
    let pumps = records(file, &format!("{PUMPS}/Attributes"))?;
    // `Ras.exe` writes no centerline rows for a pump without a `Pump Station Group Pump
    // Centerline=` block (`Default Centerline` = 1); with no such pump the datasets are absent.
    let info = if file.dataset(&format!("{PUMPS}/Centerline Info")).is_ok() {
        rows::<i32, 4>(file, &format!("{PUMPS}/Centerline Info"))?
    } else {
        Vec::new()
    };
    let points = if info.is_empty() {
        Vec::new()
    } else {
        rows::<f64, 2>(file, &format!("{PUMPS}/Centerline Points"))?
    };
    let areas = geom.flow_area_records()?;
    let mut cells = [Vec::new(), Vec::new()];
    for (index, pump) in pumps.iter().enumerate() {
        let pump_name = text(pump, "Name")?;
        // There is no default route: the flag only records a missing centerline, and the
        // managed connectivity reads the stored polyline whatever the flag says.
        let has_default = pump
            .get("Default Centerline")
            .and_then(AttrValue::as_i64)
            .unwrap_or(0)
            != 0;
        let centerline = info
            .get(index)
            .filter(|&&[_, count, ..]| count > 0 && !(has_default && count < 2))
            .copied();
        let group_id = usize::try_from(id(pump, "Pump Group ID")?)?;
        let group = groups.get(group_id).context("invalid Pump Group ID")?;
        let station_id = usize::try_from(id(group, "Pump Station ID")?)?;
        let station = stations
            .get(station_id)
            .context("invalid Pump Station ID")?;
        refuse_inlet_below_inline_structure(geom, station)?;
        for (end, side) in ["Inlet SA/2D", "Outlet SA/2D"].into_iter().enumerate() {
            let area_name = text(station, side)?;
            let Some(area) = areas
                .iter()
                .find(|a| a.name.eq_ignore_ascii_case(area_name))
            else {
                continue;
            };
            let Some([start, count, _, parts]) = centerline else {
                bail!(
                    "pump {pump_name:?} has a {side} end on 2D area {area_name:?} but no stored centerline; native 7.0.2 rejects it (\"does not have GIS centerline data\")"
                );
            };
            let width = group
                .get("Width")
                .and_then(AttrValue::as_f32)
                .filter(|w| w.is_finite() && *w > 0.0)
                .with_context(|| format!("pump {pump_name:?} has an invalid Width"))?;
            ensure!(
                parts == 1 && count >= 2,
                "pump {pump_name:?} needs a single-part 2D centerline"
            );
            let start = usize::try_from(start)?;
            let line = points
                .get(start..start + usize::try_from(count)?)
                .context("invalid pump centerline point range")?;
            let ranges = cell_ranges(geom, &area.name, area.cell_count, line, end == 0, width)
                .with_context(|| format!("pump {pump_name:?} {side} ({area_name:?})"))?;
            for (cell, stations) in ranges {
                let ids = [
                    i32::try_from(station_id)?,
                    i32::try_from(group_id)?,
                    i32::try_from(index)?,
                    cell,
                ];
                cells[end].push((ids, stations));
            }
        }
    }
    Ok(Some(
        CELL_DATASETS
            .into_iter()
            .zip(cells)
            .filter(|(_, rows)| !rows.is_empty())
            .map(|(name, rows)| (name, pack(rows)))
            .collect(),
    ))
}

/// Native 7.0.2 rejects a pump station whose inlet ("from" part) is on the first cross section
/// downstream of an inline structure: "The \"from\" part of the connection is on a cross section
/// that is downstream of a IS, this is not allowed." The outlet is not restricted by that
/// message, and no outlet case has been observed.
pub(crate) fn refuse_inlet_below_inline_structure(
    geom: &GeometryHdf,
    station: &Record,
) -> Result<()> {
    let field = |name: &str| {
        station
            .get(name)
            .and_then(AttrValue::as_str)
            .unwrap_or("")
            .trim()
            .to_owned()
    };
    let (river, reach, rs) = (
        field("Inlet River"),
        field("Inlet Reach"),
        field("Inlet RS"),
    );
    if river.is_empty() {
        return Ok(());
    }
    let name = field("Name");
    let file = geom.file();
    let Ok(structures) = records(file, "Geometry/Structures/Attributes") else {
        return Ok(());
    };
    let numeric = |rs: &str| -> Result<f64> {
        ras_commander_fast_preprocess_hdf::hec702_text_double::parse_hec702_f64(
            rs.trim().trim_end_matches('*'),
        )
        .with_context(|| format!("river station {rs:?} of pump station {name:?} is not numeric"))
    };
    let same_reach = |record: &Record| {
        text(record, "River").is_ok_and(|r| r.trim().eq_ignore_ascii_case(&river))
            && text(record, "Reach").is_ok_and(|r| r.trim().eq_ignore_ascii_case(&reach))
    };
    let sections = records(file, "Geometry/Cross Sections/Attributes")?
        .iter()
        .filter(|record| same_reach(record))
        .map(|record| numeric(text(record, "RS")?))
        .collect::<Result<Vec<_>>>()?;
    let inlet = numeric(&rs)?;
    for structure in structures.iter().filter(|record| {
        same_reach(record) && text(record, "Type").is_ok_and(|t| t.trim() == "Inline")
    }) {
        let at = numeric(text(structure, "RS")?)?;
        let below = sections
            .iter()
            .copied()
            .filter(|&section| section < at)
            .reduce(f64::max);
        ensure!(
            below != Some(inlet),
            "pump station {name:?} takes its inlet from cross section {rs} on {river}/{reach}, the first cross section downstream of inline structure {at}; native 7.0.2 rejects it (\"The from part of the connection is on a cross section that is downstream of a IS, this is not allowed\")"
        );
    }
    Ok(())
}

fn id(record: &std::collections::BTreeMap<String, AttrValue>, name: &str) -> Result<i64> {
    record
        .get(name)
        .and_then(AttrValue::as_i64)
        .with_context(|| format!("pump attributes missing integer {name:?}"))
}

fn end_segment(deduped: &[Point], upstream: bool, width: f64) -> Result<[Point; 2]> {
    let [left, right] = plain_sides(deduped, width)?;
    let (a, b) = if upstream {
        (
            left.first().context("empty left pump offset")?,
            right.first().context("empty right pump offset")?,
        )
    } else {
        (
            left.last().context("empty left pump offset")?,
            right.last().context("empty right pump offset")?,
        )
    };
    Ok([[a[0], a[1]], [b[0], b[1]]])
}

fn cell_ranges(
    geom: &GeometryHdf,
    area_name: &str,
    real_cells: Option<i64>,
    line: &[Point],
    upstream: bool,
    width: f32,
) -> Result<Vec<(i32, [f32; 2])>> {
    let area = geom.read_area_parts(Some(area_name), AreaParts::TOPOLOGY)?;
    let faces = FacePolylines::from_area(&area)?;
    let count = usize::try_from(
        real_cells
            .or_else(|| {
                area.infer_real_cell_count()
                    .and_then(|n| i64::try_from(n).ok())
            })
            .context("missing real 2D cell count")?,
    )?;
    let spans = area
        .cells_face_and_orientation
        .info
        .get(..count)
        .context("2D cell count exceeds topology")?;
    let mut deduped = Vec::with_capacity(line.len());
    for &p in line {
        if deduped
            .last()
            .is_none_or(|&q: &Point| pow_length(p[0] - q[0], p[1] - q[1]) >= f64::from(0.001f32))
        {
            deduped.push(p);
        }
    }
    ensure!(
        deduped.len() >= 2,
        "invalid pump centerline after deduplication"
    );
    let [a, b] = end_segment(&deduped, upstream, f64::from(width))?;
    let length = pow_length(b[0] - a[0], b[1] - a[1]);
    let ab = sub(b, a);
    ensure!(
        length > 0.0,
        "pump width collapsed at the centerline endpoint"
    );

    let mut ranges = Vec::new();
    let mut cuts = Vec::new();
    for (index, &span) in spans.iter().enumerate() {
        cuts.clear();
        cuts.extend([0.0, 1.0]);
        for [p, q] in cell_edges(&area, &faces, span)? {
            let pq = sub(q, p);
            let ap = sub(p, a);
            let denom = det(ab, pq);
            if denom == 0.0 {
                continue;
            }
            let t = det(ap, pq) / denom;
            let u = det(ap, ab) / denom;
            if t > 0.0 && t < 1.0 && (0.0..=1.0).contains(&u) {
                cuts.push(t);
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let index = i32::try_from(index)?;
        // Emit at most one station interval per cell using the extremes of
        // intersecting subintervals, matching native concave-cell clipping.
        let mut cell_span: Option<[f64; 2]> = None;
        for interval in cuts.windows(2) {
            let [start, finish] = [interval[0], interval[1]];
            let mid = (start + finish) / 2.0;
            let p = [a[0] + mid * ab[0], a[1] + mid * ab[1]];
            if contains_cell(&area, &faces, span, p)? {
                let s = start * length;
                let f = finish * length;
                cell_span = Some(match cell_span {
                    Some([lo, hi]) => [lo.min(s), hi.max(f)],
                    None => [s, f],
                });
            }
        }
        if let Some(span_m) = cell_span {
            ranges.push((index, span_m));
        }
    }
    let covered: f64 = ranges.iter().map(|(_, [a, b])| b - a).sum();
    ensure!(
        (covered - length).abs() <= 0.001,
        "2D cells cover {covered} ft/m of the {length} ft/m pump endpoint segment"
    );
    ranges.sort_by(|(_, a), (_, b)| a[0].total_cmp(&b[0]));
    Ok(ranges
        .into_iter()
        .map(|(i, ends)| (i, ends.map(|m| m as f32)))
        .collect())
}

fn sub(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1]]
}

fn det(a: Point, b: Point) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn pack(rows: Vec<([i32; 4], [f32; 2])>) -> Dataset {
    compound(
        &[
            ("Pump Station ID", "<i4"),
            ("Pump Group ID", "<i4"),
            ("Pump ID", "<i4"),
            ("Cell Index", "<i4"),
            ("Station Start", "<f4"),
            ("Station End", "<f4"),
        ],
        rows.into_iter().map(|(ids, [start, finish])| {
            let mut bytes = [0; 24];
            for (value, field) in ids.into_iter().zip(bytes.chunks_exact_mut(4)) {
                field.copy_from_slice(&value.to_le_bytes());
            }
            bytes[16..20].copy_from_slice(&start.to_le_bytes());
            bytes[20..24].copy_from_slice(&finish.to_le_bytes());
            bytes
        }),
    )
}

/// `Geometry/GeomPreprocess`, written by `RasGeomPreprocess.exe`.
pub const GEOM_PREPROCESS: &str = "Geometry/GeomPreprocess";

/// Stage-C connection tables for a 2D, pipe and pump geometry, with their group attributes.
#[derive(Debug)]
pub struct ConnectionTables {
    pub datasets: Products,
    /// `(group relative to GeomPreprocess, attribute, value)`.
    pub attributes: Vec<(&'static str, &'static str, i32)>,
}

/// Rebuild the stage-C `Node Info`, `NODE2ICS` and `IBC_CON` tables of a geometry whose only
/// 1D-system records are pump stations. Returns `Ok(None)` without pump stations, and an error
/// naming the reason for anything outside the observed 7.0.2 rules.
///
/// Rules:
/// - `Node Info`: the 2D areas in `2D Flow Areas/Attributes` order (`2D Area`, Snet 8), then one
///   row per station (blank River, Reach, Station and Type; Snet 12), then, only when the
///   geometry has no river reaches, the placeholder reach `Fake River`/`Fake Reach` with sections
///   `100` and `0` (`Cross Section`, Snet 1). In a geometry with storage-area connections the
///   pump rows follow the connection rows; such geometries are not generated here.
/// - `IBC_CON`: one `PD` record per station; `IBCIX` and `snet_type_pt` count stations from 1.
///   Each end has a code ([`EndCode`]): `I1IBC` = `N1IBC` = the inlet code, `NLSCON` = the
///   outlet code, `N2IBC` = 0. `MSP` counts the storage-area connections and never the pumps
///   (0 here). Each string dataset is as wide as its longest value and shorter values are
///   NUL-filled, although the type declares space padding; 16 is only `NAME`'s truncation limit.
/// An `IBC_CON` string dataset: as wide as its longest value (at least 1), shorter values
/// filled with NUL bytes although the type declares space padding.
pub fn nul_filled_strings(values: &[String]) -> Dataset {
    let width = values.iter().map(String::len).max().unwrap_or(0).max(1);
    Dataset {
        shape: vec![values.len()],
        dtype: serde_json::json!(format!("|S{width}")),
        bytes: values
            .iter()
            .flat_map(|v| {
                let mut bytes = v.as_bytes().to_vec();
                bytes.resize(width, 0);
                bytes
            })
            .collect(),
    }
}

/// The stage-C code of one pump end.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EndCode {
    /// A river cross section, by its 1-based index in the `NODE2ICS` numbering.
    CrossSection(usize),
    /// A storage area or 2D area, by its 1-based index in the combined storage-area/2D-area list.
    Area(usize),
    /// A pipe node.
    PipeNode,
}

impl EndCode {
    /// +cross-section index, −area index, or 0 for a pipe node.
    pub fn code(self) -> Result<i32> {
        Ok(match self {
            Self::CrossSection(index) => i32::try_from(index)?,
            Self::Area(index) => -i32::try_from(index)?,
            Self::PipeNode => 0,
        })
    }
}

pub fn connection_tables(geom: &GeometryHdf) -> Result<Option<ConnectionTables>> {
    use ras_commander_fast_preprocess_hdf::features::Component;
    let file = geom.file();
    let path = format!("{STATIONS}/Attributes");
    let Ok(dataset) = file.dataset(&path) else {
        return Ok(None);
    };
    if dataset.shape().first().copied().unwrap_or(0) == 0 {
        return Ok(None);
    }
    let stations = records(file, &path)?;
    let scan = ras_commander_fast_preprocess_hdf::features::scan(geom)?;
    if let Some(other) = scan.features.iter().find(|f| {
        f.count > 0
            && !matches!(
                f.component,
                Component::PipeNetworks
                    | Component::PipeConduits
                    | Component::PipeNodes
                    | Component::PumpStations
            )
    }) {
        anyhow::bail!(
            "stage-C pump records are qualified only for 2D, pipe and pump geometries ({} present)",
            other.component.label()
        );
    }
    let areas: Vec<String> = geom
        .flow_area_records()?
        .into_iter()
        .map(|a| a.name.trim().to_owned())
        .collect();
    let end = |record: &Record, side: &str, station: &str| -> Result<i32> {
        let field = |name: &str| {
            record
                .get(&format!("{side} {name}"))
                .and_then(AttrValue::as_str)
                .unwrap_or("")
                .trim()
                .to_owned()
        };
        let (area, node, river) = (field("SA/2D"), field("Pipe Node"), field("River"));
        match (area.is_empty(), node.is_empty(), river.is_empty()) {
            (false, true, true) => {
                let index = areas
                    .iter()
                    .position(|a| *a == area)
                    .or_else(|| areas.iter().position(|a| a.eq_ignore_ascii_case(&area)))
                    .with_context(|| {
                        format!("pump station {station:?} {side} area {area:?} is not a 2D area")
                    })?;
                EndCode::Area(index + 1).code()
            }
            (true, false, true) => EndCode::PipeNode.code(),
            // A river end is +its cross-section index; this table is built only for
            // geometries without cross sections, so a river end cannot resolve here.
            _ => anyhow::bail!(
                "pump station {station:?} {side} is not one 2D area or pipe node; its stage-C encoding needs the full 1D node numbering"
            ),
        }
    };
    let mut names = Vec::new();
    let mut codes = Vec::new();
    for record in &stations {
        let name = text(record, "Name")?.trim().to_owned();
        ensure!(!name.is_empty(), "pump station without a name");
        codes.push([end(record, "Inlet", &name)?, end(record, "Outlet", &name)?]);
        names.push(name);
    }

    let index = |n: usize| i32::try_from(n).expect("stage-C index fits i32");
    let fixed = |value: &str, width: usize| {
        // `Node Info` strings are fixed at their declared width and space-padded.
        let mut bytes = value.as_bytes()[..value.len().min(width)].to_vec();
        bytes.resize(width, b' ');
        bytes
    };
    let node_row = |river: &str, reach: &str, rs: &str, name: &str, kind: &str, snet: i32| {
        let mut row = [0u8; 76];
        let mut at = 0;
        for (value, width) in [(river, 16), (reach, 16), (rs, 8), (name, 16), (kind, 16)] {
            row[at..at + width].copy_from_slice(&fixed(value, width));
            at += width;
        }
        row[72..].copy_from_slice(&snet.to_le_bytes());
        row
    };
    let ints = |values: Vec<i32>| Dataset {
        shape: vec![values.len()],
        dtype: serde_json::json!("<i4"),
        bytes: values.iter().flat_map(|v| v.to_le_bytes()).collect(),
    };
    let strings = |values: &[String]| nul_filled_strings(values);

    // `Ras.exe` adds the placeholder reach exactly when the geometry has no river reaches.
    let reaches = scan
        .features
        .iter()
        .filter(|f| f.component == Component::RiverReaches)
        .map(|f| f.count)
        .sum::<u64>();
    let fake: &[&str] = if reaches == 0 { &["100", "0"] } else { &[] };
    let (area_count, station_count) = (areas.len(), names.len());
    let node_count = area_count + station_count + fake.len();
    let mut rows = Vec::with_capacity(node_count);
    rows.extend(areas.iter().map(|a| node_row("", "", "", a, "2D Area", 8)));
    rows.extend(names.iter().map(|n| node_row("", "", "", n, "", 12)));
    rows.extend(
        fake.iter()
            .map(|rs| node_row("Fake River", "Fake Reach", rs, "", "Cross Section", 1)),
    );
    let (mut node2ics, mut node2ibc, mut ics2node) = (
        vec![0; node_count],
        vec![0; node_count],
        vec![0; node_count],
    );
    for k in 0..fake.len() {
        let node = area_count + station_count + k;
        node2ics[node] = index(k + 1);
        ics2node[k] = index(node + 1);
    }
    for k in 0..station_count {
        node2ibc[area_count + k] = index(k + 1);
    }
    let ordinals: Vec<i32> = (1..=station_count).map(index).collect();
    let truncated: Vec<String> = names.iter().map(|n| n.chars().take(16).collect()).collect();

    let mut datasets = Products::new();
    datasets.insert(
        "Node Info/Node Attributes",
        compound(
            &[
                ("River", "|S16"),
                ("Reach", "|S16"),
                ("Station", "|S8"),
                ("Name", "|S16"),
                ("Type", "|S16"),
                ("Snet Type", "<i4"),
            ],
            rows.into_iter(),
        ),
    );
    datasets.insert("NODE2ICS/ICS2NODE", ints(ics2node));
    datasets.insert("NODE2ICS/NODE2IBC", ints(node2ibc));
    datasets.insert("NODE2ICS/NODE2ICS", ints(node2ics));
    datasets.insert("NODE2ICS/NODE2NRC", ints(vec![0; node_count]));
    datasets.insert(
        "IBC_CON/APART",
        strings(&vec![" Pump Div".to_owned(); station_count]),
    );
    datasets.insert("IBC_CON/BPART", strings(&names));
    datasets.insert("IBC_CON/NAME", strings(&truncated));
    datasets.insert(
        "IBC_CON/CIBCTYP",
        strings(&vec!["PD".to_owned(); station_count]),
    );
    datasets.insert("IBC_CON/IBCTYP", ints(vec![7; station_count]));
    datasets.insert("IBC_CON/IBCIX", ints(ordinals.clone()));
    datasets.insert("IBC_CON/I1IBC", ints(codes.iter().map(|c| c[0]).collect()));
    datasets.insert("IBC_CON/N1IBC", ints(codes.iter().map(|c| c[0]).collect()));
    datasets.insert("IBC_CON/N2IBC", ints(vec![0; station_count]));
    datasets.insert("IBC_CON/NLSCON", ints(codes.iter().map(|c| c[1]).collect()));
    datasets.insert("IBC_CON/snet_node_type", ints(vec![12; station_count]));
    datasets.insert(
        "IBC_CON/snet_node_pt",
        ints(
            (0..station_count)
                .map(|k| index(area_count + k + 1))
                .collect(),
        ),
    );
    datasets.insert("IBC_CON/snet_type_pt", ints(ordinals));
    datasets.insert("IBC_CON/snet_hc_pt", ints(vec![0; station_count]));
    Ok(Some(ConnectionTables {
        datasets,
        attributes: vec![
            ("NODE2ICS", "NUM", index(node_count)),
            ("IBC_CON", "NIBC", index(station_count)),
            ("IBC_CON", "MSP", 0),
        ],
    }))
}

/// Compare [`connection_tables`] with the geometry's stored stage-C tables: every product, every
/// stored dataset of the three groups (a stored dataset without a product is reported), and the
/// group attributes.
pub fn compare_connection_tables(
    file: &hdf5_reader::Hdf5File,
    tables: &ConnectionTables,
) -> Result<serde_json::Value> {
    use serde_json::json;
    if file.group(GEOM_PREPROCESS).is_err() {
        return Ok(json!({"status": "no_stored_stage_c_tables"}));
    }
    let mut parity = crate::output::compare_group(file, GEOM_PREPROCESS, &tables.datasets)?;
    for group in ["Node Info", "NODE2ICS", "IBC_CON"] {
        let Ok(stored) = file.group(&format!("{GEOM_PREPROCESS}/{group}")) else {
            continue;
        };
        for name in stored.member_names()?.1 {
            let key = format!("{group}/{name}");
            if !tables.datasets.contains_key(key.as_str()) {
                parity[key] = json!({"bitwise": false, "status": "not_generated"});
            }
        }
    }
    for (group, name, value) in &tables.attributes {
        let stored = file
            .group(&format!("{GEOM_PREPROCESS}/{group}"))
            .ok()
            .map(|g| g.attributes())
            .transpose()?
            .map(|attrs| ras_commander_fast_preprocess_hdf::attrs::decode_attributes(&attrs))
            .and_then(|attrs| attrs.get(*name).and_then(AttrValue::as_i64));
        parity[format!("{group}@{name}")] =
            json!({"bitwise": stored == Some(i64::from(*value)), "stored": stored, "rust": value});
    }
    Ok(parity)
}

#[cfg(test)]
#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

#[cfg(test)]
mod tests {
    use super::*;

    /// Third-pass records (`pumps-rev`, `dam-pumps2`, `Pumps`, `c-davis*`): river ends are
    /// +XS index, storage and 2D areas -area index, pipe nodes 0.
    #[test]
    fn end_codes_follow_the_one_rule() -> Result<()> {
        assert_eq!(EndCode::CrossSection(17).code()?, 17);
        assert_eq!(EndCode::Area(1).code()?, -1);
        assert_eq!(EndCode::Area(4).code()?, -4);
        assert_eq!(EndCode::PipeNode.code()?, 0);
        Ok(())
    }

    /// `dam-pumps2`: `PumpSA` in S16 is the six characters and ten NUL bytes.
    #[test]
    fn ibc_con_strings_are_nul_filled_to_the_longest_value() {
        let names = ["PumpSA", "River To SA Pump", "RivRiv"].map(str::to_owned);
        let dataset = nul_filled_strings(&names);
        assert_eq!(dataset.dtype, serde_json::json!("|S16"));
        assert_eq!(&dataset.bytes[..16], b"PumpSA\0\0\0\0\0\0\0\0\0\0");
        assert_eq!(&dataset.bytes[16..32], b"River To SA Pump");
        assert_eq!(
            nul_filled_strings(&["Pumps".to_owned()]).dtype,
            serde_json::json!("|S5")
        );
    }

    /// BaldEagle g01 has an inline structure at 81500 on Bald Eagle / Loc Hav. A pump inlet on
    /// the first cross section below it is refused; one on the next is accepted.
    #[test]
    fn pump_inlet_below_an_inline_structure_is_refused() -> Result<()> {
        let path = std::env::var_os("RAS_PREPROCESS_BRIDGE_FIXTURES")
            .map(std::path::PathBuf::from)
            .unwrap_or_else(|| {
                std::path::PathBuf::from(r"<fixture root: set the environment variable>")
            })
            .join("bald-eagle")
            .join("BaldEagle.g01.hdf");
        if !path.is_file() {
            fixture_policy::missing(format_args!("{} not found", path.display()));
            return Ok(());
        }
        let geom = GeometryHdf::open(&path)?;
        let sections = records(geom.file(), "Geometry/Cross Sections/Attributes")?;
        let below = sections
            .iter()
            .filter(|r| text(r, "Reach").is_ok_and(|t| t.trim() == "Loc Hav"))
            .filter_map(|r| text(r, "RS").ok()?.trim().parse::<f64>().ok())
            .filter(|&rs| rs < 81500.0)
            .collect::<Vec<_>>();
        let first = below.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let second = below
            .iter()
            .copied()
            .filter(|&rs| rs < first)
            .fold(f64::NEG_INFINITY, f64::max);
        let station = |rs: f64| -> Record {
            [
                ("Name", "P"),
                ("Inlet River", "Bald Eagle"),
                ("Inlet Reach", "Loc Hav"),
                ("Inlet RS", &rs.to_string()),
            ]
            .into_iter()
            .map(|(k, v)| (k.to_owned(), AttrValue::Text(v.to_owned())))
            .collect()
        };
        let error = refuse_inlet_below_inline_structure(&geom, &station(first)).unwrap_err();
        assert!(
            format!("{error:#}").contains("downstream of a IS"),
            "{error:#}"
        );
        refuse_inlet_below_inline_structure(&geom, &station(second))?;
        Ok(())
    }
}
