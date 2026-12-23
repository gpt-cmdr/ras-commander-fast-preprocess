//! HEC-RAS 7.0.2 2D-structure connectivity tables.
//!
//! Three writers fill a fresh 7.0.2 geometry HDF: Ras.exe writes
//! the structure attributes, profiles, gates and `Default Weir Connectivity`; RAS Mapper writes
//! the six `2DBR *` tables; RasGeomPreprocess writes `Property Tables`, `GeomPreprocess/*` and
//! the placeholder 1D network. This crate regenerates:
//!
//! - the six `2DBR *` tables of 2D bridges ([`bridge`]);
//! - `Default Weir Connectivity` of SA/2D connections and the supported lateral structures,
//!   including the river cross-section stations and 2D face points;
//!
//! and checks the RasGeomPreprocess inventory rules ([`inventory`]). The 2D-bridge family of
//! curves (`Property Tables/<area>, <bridge>`) is not regenerated: it is the 1D four-section
//! bridge problem, and the 1D bridge engine does not reproduce a whole native table yet.

pub mod bridge;
pub mod culvert;
pub mod input;
pub mod inventory;
pub mod output;
pub mod rating_geometry;
mod river;
pub mod walk;
pub mod weir;
pub mod x87;

use std::collections::BTreeMap;
use std::rc::Rc;

use anyhow::Result;
use hdf5_reader::Hdf5File;
use serde_json::{Value, json};

use crate::bridge::{BridgeTables, CellGeometry};
use crate::input::{Input, STRUCTURES};
use crate::output::{Dataset, Products};

/// Why the 2D-bridge family of curves is not regenerated.
pub const HTAB_REFUSAL: &str = "2D-bridge family of curves (Property Tables/<area>, <bridge>) is \
    not regenerated: it is the 1D four-section bridge problem, and the 1D bridge engine \
    (feat/1d-bridges-r8, 8841aa0) reproduces no whole native bridge table yet; native \
    RasGeomPreprocess must compute it";

/// Datasets qualified for write-back: bitwise on every native 7.0.2 fixture that has them (all six
/// 2DBR tables on BaldEagleCrkMulti2D p05, after the containment test fixed the
/// Highway 150 Lowe US Cells row pair).
pub const QUALIFIED_BRIDGE_TABLES: [&str; 6] = output::BRIDGE_TABLES;

pub struct Outcome {
    pub report: Value,
    pub bridge_products: Option<Products>,
    /// The whole `Default Weir Connectivity`, when every structure's rows are reproduced.
    pub weir_product: Option<Dataset>,
}

fn by_structure(raw: &[u8], width: usize) -> BTreeMap<i32, Vec<&[u8]>> {
    let mut out: BTreeMap<i32, Vec<&[u8]>> = BTreeMap::new();
    for rec in raw.chunks(width) {
        let id = i32::from_le_bytes(rec[..4].try_into().unwrap());
        out.entry(id).or_default().push(rec);
    }
    out
}

/// Row-level parity of one structure's rows of one table.
fn structure_parity(native: &Hdf5File, table: &str, product: &Dataset, id: usize) -> Value {
    let path = format!("{STRUCTURES}/{table}");
    let width = product
        .bytes
        .len()
        .checked_div(product.shape[0])
        .unwrap_or(0);
    let rows_of = |raw: &[u8]| -> Vec<Vec<u8>> {
        if width == 0 {
            return Vec::new();
        }
        by_structure(raw, width)
            .remove(&(id as i32))
            .unwrap_or_default()
            .into_iter()
            .map(<[u8]>::to_vec)
            .collect()
    };
    let ours = rows_of(&product.bytes);
    let raw = native
        .dataset(&path)
        .and_then(|d| d.read_raw_bytes())
        .unwrap_or_default();
    let theirs = rows_of(&raw);
    let differing = ours.iter().zip(&theirs).filter(|(a, b)| a != b).count()
        + ours.len().abs_diff(theirs.len());
    json!({"bitwise": differing == 0, "rows": ours.len(), "native_rows": theirs.len(), "differing_rows": differing})
}

/// One `Default Weir Connectivity` row after resolving its face point or river station.
#[derive(Debug, Clone)]
struct NativeRow {
    side: String,
    facepoint: String,
    station: Option<f32>,
}

impl From<&weir::Row> for NativeRow {
    fn from(row: &weir::Row) -> Self {
        Self {
            side: row.side.into(),
            facepoint: row.facepoint.to_string(),
            station: row.station,
        }
    }
}

fn facepoints_match(ours: &[NativeRow], theirs: &[NativeRow]) -> bool {
    ours.len() == theirs.len()
        && ours
            .iter()
            .zip(theirs)
            .all(|(a, b)| a.side == b.side && a.facepoint == b.facepoint)
}

fn stations_match(ours: &[NativeRow], theirs: &[NativeRow]) -> bool {
    facepoints_match(ours, theirs)
        && ours
            .iter()
            .zip(theirs)
            .all(|(a, b)| a.station.map(f32::to_bits) == b.station.map(f32::to_bits))
}

/// Per-side row counts and bitwise outcome.
fn side_parity(ours: &[NativeRow], theirs: &[NativeRow]) -> Value {
    let mut out = serde_json::Map::new();
    for side in ["HW", "TW"] {
        let a = ours
            .iter()
            .filter(|r| r.side == side)
            .cloned()
            .collect::<Vec<_>>();
        let b = theirs
            .iter()
            .filter(|r| r.side == side)
            .cloned()
            .collect::<Vec<_>>();
        if a.is_empty() && b.is_empty() {
            continue;
        }
        let differing = a
            .iter()
            .zip(&b)
            .filter(|(x, y)| {
                x.facepoint != y.facepoint
                    || x.station.map(f32::to_bits) != y.station.map(f32::to_bits)
            })
            .count()
            + a.len().abs_diff(b.len());
        out.insert(
            side.into(),
            json!({
                "rows": a.len(),
                "native_rows": b.len(),
                "facepoints_identical": facepoints_match(&a, &b),
                "stations_reproduced": a.iter().all(|r| r.station.is_some()),
                "differing_rows": differing,
            }),
        );
    }
    Value::Object(out)
}

/// Return the default weir connectivity for an authored single-reach,
/// weir-only lateral layout. This path has no native comparison input.
pub fn compile_lateral_weir_map(file: &Hdf5File) -> Result<Dataset> {
    compile_weir_map_with_filter(file, false)
}

/// Return the default weir connectivity for a mixed 1D/2D multi-structure
/// geometry (1D crossings, XS->SA laterals, XS->2D laterals, SA/2D and 2D/2D
/// connections). Structures without a 2D or cross-section weir face map emit
/// zero rows, matching native `Geometry/Structures/Default Weir Connectivity`.
pub fn compile_mixed_weir_map(file: &Hdf5File) -> Result<Dataset> {
    compile_weir_map_with_filter(file, true)
}

fn compile_weir_map_with_filter(file: &Hdf5File, allow_multi_structure: bool) -> Result<Dataset> {
    use anyhow::{Context, ensure};

    let input = Input::read(file)?.context("missing lateral structure inputs")?;
    ensure!(!input.structures.is_empty(), "missing structure rows");
    if !allow_multi_structure {
        ensure!(
            input
                .structures
                .iter()
                .all(|structure| structure.kind == "Lateral"
                    && structure.us.kind == "XS"
                    && structure.ds.is_2d()),
            "expected only lateral weirs from a cross section to a 2D flow area"
        );
    }
    let headwater = river::read(file, &input)?;
    let maps = weir::build_with_headwaters(&input, |id| {
        headwater.get(&id).and_then(|row| row.as_ref().ok())
    });
    let mut rows = Vec::new();
    let mut count = 0;
    for map in maps {
        let structure = &input.structures[map.structure];
        let one_d_crossing = matches!(structure.kind.as_str(), "Inline" | "Bridge" | "Culvert")
            && structure.us.kind == "XS"
            && structure.ds.kind == "XS";
        if allow_multi_structure && one_d_crossing {
            continue;
        }
        if allow_multi_structure
            && structure.kind == "Lateral"
            && structure.us.kind == "XS"
            && structure.ds.kind == "SA"
        {
            continue;
        }
        ensure!(
            map.refused.is_none() && map.stations_refused.is_none(),
            "lateral {:?} connectivity: {:?} {:?}",
            map.name,
            map.refused,
            map.stations_refused
        );
        if let Some(head) = headwater.get(&map.structure) {
            let head = head
                .as_ref()
                .map_err(|error| anyhow::anyhow!("{error:#}"))?;
            rows.extend(
                head.stations
                    .iter()
                    .map(|(id, station)| (map.structure, "HW", id.clone(), Some(*station))),
            );
        }
        rows.extend(map.rows.into_iter().map(|row| {
            (
                map.structure,
                row.side,
                row.facepoint.to_string(),
                row.station,
            )
        }));
        count += 1;
    }
    ensure!(
        allow_multi_structure || count == input.structures.len(),
        "missing lateral connectivity rows"
    );
    output::weir_product_records(rows).context("could not serialize lateral weir map")
}

/// Build the river-side default connectivity of a single, undrawn
/// free-outflow lateral weir.
pub fn compile_free_lateral_weir_map(file: &Hdf5File) -> Result<Dataset> {
    use anyhow::{Context, ensure};

    let input = Input::read(file)?.context("missing lateral structure inputs")?;
    ensure!(
        input.structures.len() == 1,
        "expected one free-outflow lateral"
    );
    let structure = &input.structures[0];
    ensure!(
        structure.kind == "Lateral"
            && structure.us.kind == "XS"
            && structure.ds.kind == "--"
            && structure.centerline.iter().all(Vec::is_empty),
        "expected an undrawn free-outflow lateral weir"
    );
    let mut headwaters = river::read(file, &input)?;
    let headwater = headwaters
        .remove(&structure.id)
        .context("missing lateral headwater")??;
    output::weir_product_records(
        headwater
            .stations
            .into_iter()
            .map(|(station, distance)| (structure.id, "HW", station, Some(distance))),
    )
    .context("could not serialize free-outflow lateral weir map")
}

/// Regenerate and compare. `native` is the completed geometry to compare against (often the
/// input itself).
pub fn run(file: &Hdf5File, native: &Hdf5File) -> Result<Option<Outcome>> {
    let Some(input) = Input::read(file)? else {
        return Ok(None);
    };
    let mut cache: BTreeMap<String, Rc<CellGeometry>> = BTreeMap::new();
    let mut geometry = |m: &input::Mesh| {
        cache
            .entry(m.name.clone())
            .or_insert_with(|| Rc::new(CellGeometry::of(m)))
            .clone()
    };
    let bridges = bridge::build(&input, &mut geometry);
    let tables = bridges
        .iter()
        .filter_map(|b| b.tables.clone())
        .collect::<Vec<BridgeTables>>();
    let refused_bridges = bridges.iter().filter(|b| b.refused.is_some()).count();
    let bridge_products =
        (!bridges.is_empty() && refused_bridges == 0).then(|| output::bridge_products(&tables));
    let all_tables = output::bridge_products(&tables);
    let mut bridge_rows = Vec::new();
    for b in &bridges {
        let mut row = json!({"structure": b.structure, "name": b.name, "refused": b.refused});
        if b.tables.is_some() {
            let mut parity = serde_json::Map::new();
            for (&name, product) in &all_tables {
                parity.insert(
                    name.into(),
                    structure_parity(native, name, product, b.structure),
                );
            }
            row["tables"] = Value::Object(parity);
        }
        bridge_rows.push(row);
    }
    let bridge_datasets = if bridges.is_empty() {
        Value::Null
    } else {
        output::compare_group(native, STRUCTURES, &all_tables)?
    };

    let river_headwaters = river::read(file, &input)?;
    let maps = weir::build_with_headwaters(&input, |id| {
        river_headwaters.get(&id).and_then(|r| r.as_ref().ok())
    });
    // Inline structures and 1D road crossings do not contribute weir-map rows.
    // Keep their diagnostic refusals while comparing the complete weir-map dataset.
    let complete = maps.iter().zip(&input.structures).all(|(map, structure)| {
        let one_d_crossing = matches!(structure.kind.as_str(), "Inline" | "Bridge" | "Culvert")
            && structure.us.kind == "XS"
            && structure.ds.kind == "XS";
        (!river_headwaters.is_empty() && one_d_crossing)
            || (map.refused.is_none() && map.stations_refused.is_none())
    });
    let weir_path = format!("{STRUCTURES}/{}", output::WEIR_CONNECTIVITY);
    let native_weir = native
        .dataset(&weir_path)
        .ok()
        .map(|_| input::records(native, &weir_path))
        .transpose()?
        .unwrap_or_default();
    let mut weir_rows = Vec::new();
    let mut product_rows = Vec::new();
    for m in &maps {
        let theirs = native_weir
            .iter()
            .filter(|r| {
                r.get("SID")
                    .and_then(ras_commander_fast_preprocess_hdf::AttrValue::as_i64)
                    == Some(m.structure as i64)
            })
            .map(|r| NativeRow {
                side: input::text(r, "HW/TW"),
                facepoint: input::text(r, "RS/FP"),
                station: r
                    .get("Station")
                    .and_then(ras_commander_fast_preprocess_hdf::AttrValue::as_f32),
            })
            .collect::<Vec<_>>();
        let mut row = json!({
            "structure": m.structure,
            "name": m.name,
            "path": m.path,
            "refused": m.refused,
            "stations_refused": m.stations_refused,
            "notes": m.notes,
            "native_rows": theirs.len(),
        });
        if let Some(headwater) = river_headwaters.get(&m.structure) {
            row["river_headwater"] = match headwater {
                Ok(headwater) => {
                    let stations = &headwater.stations;
                    let target = theirs.iter().filter(|r| r.side == "HW");
                    let native_count = target.clone().count();
                    let unequal = stations
                        .iter()
                        .zip(target)
                        .filter(|((id, z), r)| {
                            id != &r.facepoint || Some(z.to_bits()) != r.station.map(f32::to_bits)
                        })
                        .count()
                        + stations.len().abs_diff(native_count);
                    json!({
                        "status": if unequal == 0 { "bitwise" } else { "different" },
                        "rows": stations.len(),
                        "native_rows": native_count,
                        "differing_rows": unequal,
                    })
                }
                Err(error) => json!({"status": "refused", "reason": error.to_string()}),
            };
        }
        if m.refused.is_none() {
            let ours = river_headwaters
                .get(&m.structure)
                .and_then(|r| r.as_ref().ok())
                .into_iter()
                .flat_map(|headwater| &headwater.stations)
                .map(|(id, station)| NativeRow {
                    side: "HW".into(),
                    facepoint: id.clone(),
                    station: Some(*station),
                })
                .chain(m.rows.iter().map(NativeRow::from))
                .collect::<Vec<_>>();
            row["rows"] = json!(ours.len());
            row["sides"] = side_parity(&ours, &theirs);
            row["facepoints_identical"] = json!(facepoints_match(&ours, &theirs));
            if m.stations_refused.is_none() {
                row["stations_bitwise"] = json!(stations_match(&ours, &theirs));
            }
            if complete {
                product_rows.extend(ours.into_iter().map(|row| (m.structure, row)));
            }
        } else if !m.diagnostic_rows.is_empty() {
            let sides = m
                .diagnostic_rows
                .iter()
                .map(|r| r.side)
                .collect::<std::collections::BTreeSet<_>>();
            let native_2d = theirs
                .iter()
                .filter(|t| sides.contains(t.side.as_str()))
                .cloned()
                .collect::<Vec<_>>();
            let ours = m
                .diagnostic_rows
                .iter()
                .map(NativeRow::from)
                .collect::<Vec<_>>();
            row["diagnostic_2d_sides"] = side_parity(&ours, &native_2d);
            row["diagnostic_2d_facepoints_identical"] = json!(facepoints_match(&ours, &native_2d));
            if m.stations_refused.is_none() {
                row["diagnostic_2d_stations_bitwise"] = json!(stations_match(&ours, &native_2d));
            }
        }
        weir_rows.push(row);
    }
    let mut weir_product = complete
        .then(|| {
            output::weir_product_records(
                product_rows
                    .iter()
                    .map(|(id, row)| (*id, row.side.as_str(), row.facepoint.as_str(), row.station)),
            )
        })
        .flatten();
    let weir_dataset = match &weir_product {
        Some(p) => output::compare_dataset(native, &weir_path, p)?,
        None => json!({"status": "not_reproduced", "reason": "some structure's rows are refused"}),
    };
    if !river_headwaters.is_empty() && weir_dataset["bitwise"] != true {
        weir_product = None;
    }
    let report = json!({
        "two_d_bridges": {
            "structures": bridge_rows,
            "datasets": bridge_datasets,
            "qualified_tables": QUALIFIED_BRIDGE_TABLES,
            "family_of_curves": {"status": "refused", "reason": HTAB_REFUSAL},
        },
        "default_weir_connectivity": {
            "structures": weir_rows,
            "dataset": weir_dataset,
        },
        "inventory": inventory::check_against(file, native, &input)?,
        "default_culvert_barrel_bitwise": culvert::compare_default_barrel(file, native)?,
    });
    Ok(Some(Outcome {
        report,
        bridge_products,
        weir_product,
    }))
}
