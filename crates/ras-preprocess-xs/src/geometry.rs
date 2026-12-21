use std::collections::BTreeMap;

use anyhow::{Context, Result, ensure};
use hdf5_reader::{Dataset, Hdf5File};
use ras_commander_fast_preprocess_hdf::{AttrValue, GeometryHdf, attrs::decode_compound_records};

use crate::friction::{check_authored_friction, usable_roughness_stations};
use crate::inline::{InlineSection, auxiliary_section};
use crate::lid::{clip_ground, closed_lid};
use crate::text::x_value;
use crate::{ElevationGrid, IneffectiveBlock, Levee, Lid, ObstructionBlock, Pilot, Section};

pub(crate) const XS: &str = "Geometry/Cross Sections";
pub(crate) type Record = BTreeMap<String, AttrValue>;

#[derive(Debug)]
pub struct Geometry {
    pub sections: Vec<Section>,
    pub unsupported: Vec<&'static str>,
    /// River reaches in `Geometry/River Centerlines/Attributes` order.
    pub reaches: Vec<Reach>,
    /// Junction names in `Geometry/Junctions/Attributes` order.
    pub junctions: Vec<String>,
    /// Inline structures in node order, each with its auxiliary HTAB section.
    pub inline: Vec<InlineSection>,
}

/// The sections that own an `XSEC Info` row, in row order: the cross
/// sections, then one auxiliary section per inline structure.
pub fn htab_sections(geometry: &Geometry) -> Vec<&Section> {
    geometry
        .sections
        .iter()
        .chain(geometry.inline.iter().map(|i| &i.section))
        .collect()
}

/// Structure types whose effect on the 1D tables is established: bridges and
/// culverts add no row, laterals and SA connections lie outside the reaches,
/// and inline structures add an auxiliary row and split their reach cell.
const KNOWN_STRUCTURES: [&str; 5] = ["Bridge", "Culvert", "Inline", "Lateral", "Connection"];

/// Label of a geometry-level refusal for an inline structure the engine
/// cannot place.
pub(crate) const INLINE_UNPLACED: &str = "inline structure without adjacent bounding sections";
/// Label for inline structures that share one pair of bounding sections.
pub(crate) const INLINE_SHARED_CELL: &str = "multiple inline structures in one reach cell";
/// Label of a geometry-level refusal for an unrecognised structure type.
pub(crate) const UNKNOWN_STRUCTURE: &str = "structure type not established for the 1D tables";

fn push_once(unsupported: &mut Vec<&'static str>, label: &'static str) {
    if !unsupported.contains(&label) {
        unsupported.push(label);
    }
}

/// Read the inline structures and build their auxiliary sections.
fn read_inline(
    file: &Hdf5File,
    sections: &[Section],
    unsupported: &mut Vec<&'static str>,
) -> Result<Vec<InlineSection>> {
    let path = "Geometry/Structures/Attributes";
    if !nonempty(file, path) {
        return Ok(Vec::new());
    }
    let structures = records(&file.dataset(path)?)?;
    let table = if nonempty(file, "Geometry/Structures/Table Info") {
        records(&file.dataset("Geometry/Structures/Table Info")?)?
    } else {
        Vec::new()
    };
    let profile: Vec<[f32; 2]> = if nonempty(file, "Geometry/Structures/Profile Data") {
        let ds = file.dataset("Geometry/Structures/Profile Data")?;
        ensure!(
            matches!(ds.shape(), [_, 2]),
            "unexpected Profile Data shape"
        );
        ds.read_array::<f32>()?
            .into_raw_vec_and_offset()
            .0
            .chunks_exact(2)
            .map(|r| [r[0], r[1]])
            .collect()
    } else {
        Vec::new()
    };
    let mut out = Vec::new();
    for (index, row) in structures.iter().enumerate() {
        let kind = text(row, "Type")?;
        if !KNOWN_STRUCTURES.contains(&kind) {
            push_once(unsupported, UNKNOWN_STRUCTURE);
            continue;
        }
        if kind != "Inline" {
            continue;
        }
        let find = |keys: [&str; 3]| -> Result<Option<usize>> {
            let [river, reach, rs] = [
                text(row, keys[0])?,
                text(row, keys[1])?,
                text(row, keys[2])?,
            ];
            Ok(sections
                .iter()
                .position(|s| s.reach[0] == river && s.reach[1] == reach && s.rs == rs))
        };
        let up = find(["US River", "US Reach", "US RS"])?;
        let down = find(["DS River", "DS Reach", "DS RS"])?;
        let (Some(up), Some(down)) = (up, down) else {
            push_once(unsupported, INLINE_UNPLACED);
            continue;
        };
        if down != up + 1 || sections[up].reach != sections[down].reach {
            push_once(unsupported, INLINE_UNPLACED);
            continue;
        }
        let name = format!(
            "{}, {} ({})",
            text(row, "River")?,
            text(row, "Reach")?,
            text(row, "RS")?
        );
        let weir: std::result::Result<&[[f32; 2]], &'static str> = match table.get(index) {
            None => Err("inline structure: no Table Info record"),
            Some(record) => match (
                integer(record, "Centerline Profile (Index)"),
                integer(record, "Centerline Profile (Count)"),
            ) {
                (Ok(start), Ok(count)) if count > 0 => slice(&profile, [start, count])
                    .map_err(|_| "inline structure: weir profile out of range"),
                _ => Err("inline structure: no weir crest profile"),
            },
        };
        let section = auxiliary_section(name.clone(), &sections[up], weir);
        out.push(InlineSection {
            name,
            upstream: up,
            downstream: down,
            section,
        });
    }
    // Node order: along the reaches, in section order.
    out.sort_by_key(|i| i.upstream);
    if out
        .windows(2)
        .any(|pair| pair[0].upstream == pair[1].upstream)
    {
        push_once(unsupported, INLINE_SHARED_CELL);
    }
    Ok(out)
}

/// One reach record and its junction connections.
#[derive(Debug, Clone)]
pub struct Reach {
    pub name: [String; 2],
    /// Upstream junction name, when the reach starts at a junction.
    pub upstream_junction: Option<String>,
    /// Downstream junction name, when the reach ends at a junction.
    pub downstream_junction: Option<String>,
    /// Length from the upstream junction to the first section.
    pub junction_to_upstream_section: f32,
    /// Length from the last section to the downstream junction.
    pub downstream_section_to_junction: f32,
}

fn read_reaches(file: &Hdf5File) -> Result<(Vec<Reach>, Vec<String>)> {
    let path = "Geometry/River Centerlines/Attributes";
    let reaches = if nonempty(file, path) {
        records(&file.dataset(path)?)?
            .iter()
            .map(|row| {
                let junction = |kind: &str, name: &str| -> Result<Option<String>> {
                    Ok((text(row, kind)? == "Junction")
                        .then(|| text(row, name).unwrap_or_default().to_owned()))
                };
                Ok(Reach {
                    name: [
                        text(row, "River Name")?.to_owned(),
                        text(row, "Reach Name")?.to_owned(),
                    ],
                    upstream_junction: junction("US Type", "US Name")?,
                    downstream_junction: junction("DS Type", "DS Name")?,
                    junction_to_upstream_section: floats(row, "Junction to US XS")?,
                    downstream_section_to_junction: floats(row, "DS XS to Junction")?,
                })
            })
            .collect::<Result<Vec<_>>>()?
    } else {
        Vec::new()
    };
    let path = "Geometry/Junctions/Attributes";
    let junctions = if nonempty(file, path) {
        records(&file.dataset(path)?)?
            .iter()
            .map(|row| Ok(text(row, "Name")?.to_owned()))
            .collect::<Result<Vec<_>>>()?
    } else {
        Vec::new()
    };
    Ok((reaches, junctions))
}

pub(crate) fn records(dataset: &Dataset) -> Result<Vec<Record>> {
    decode_compound_records(&dataset.read_raw_bytes()?, dataset.dtype())
        .context("expected a compound HDF5 dataset")
}

pub(crate) fn floats(row: &Record, key: &str) -> Result<f32> {
    row.get(key)
        .and_then(AttrValue::as_f32)
        .with_context(|| format!("missing float32 field {key}"))
}

/// A real field as the preprocessor reads it: through the `.x##` text
/// Ras.exe writes every real field of the run file
/// through one 8-character routine, so values that are not short decimals
/// (computed or GIS-cut stations, HDF-only edits) change on the way.
fn x_floats(row: &Record, key: &str) -> Result<f32> {
    floats(row, key).map(x_value)
}

fn x_pair(pair: [f32; 2]) -> [f32; 2] {
    pair.map(x_value)
}

pub(crate) fn integer(row: &Record, key: &str) -> Result<i32> {
    let value = row
        .get(key)
        .and_then(AttrValue::as_i64)
        .with_context(|| format!("missing integer field {key}"))?;
    Ok(i32::try_from(value)?)
}

pub(crate) fn text<'a>(row: &'a Record, key: &str) -> Result<&'a str> {
    row.get(key)
        .and_then(AttrValue::as_str)
        .map(str::trim)
        .with_context(|| format!("missing text field {key}"))
}

pub(crate) fn ranges(file: &Hdf5File, name: &str, sections: usize) -> Result<Vec<[i32; 2]>> {
    let ds = file.dataset(&format!("{XS}/{name}"))?;
    ensure!(
        ds.shape() == [sections as u64, 2],
        "unexpected shape for {name}: {:?}",
        ds.shape()
    );
    Ok(ds
        .read_array::<i32>()?
        .into_raw_vec_and_offset()
        .0
        .chunks_exact(2)
        .map(|r| [r[0], r[1]])
        .collect())
}

pub(crate) fn slice<T>(values: &[T], [start, count]: [i32; 2]) -> Result<&[T]> {
    let count = usize::try_from(count)?;
    if count == 0 {
        return Ok(&[]);
    }
    let start = usize::try_from(start)?;
    values
        .get(
            start
                ..start
                    .checked_add(count)
                    .context("packed cross-section index overflow")?,
        )
        .context("cross-section packed range is outside its values")
}

pub(crate) fn pairs(file: &Hdf5File, name: &str) -> Result<Vec<[f32; 2]>> {
    let ds = file.dataset(&format!("{XS}/{name}"))?;
    ensure!(
        matches!(ds.shape(), [_, 2]),
        "unexpected shape for {name}: {:?}",
        ds.shape()
    );
    Ok(ds
        .read_array::<f32>()?
        .into_raw_vec_and_offset()
        .0
        .chunks_exact(2)
        .map(|r| [r[0], r[1]])
        .collect())
}

fn nonempty(file: &Hdf5File, path: &str) -> bool {
    file.dataset(path)
        .is_ok_and(|ds| ds.shape().first().is_some_and(|n| *n > 0))
}

fn manning_values(mut rows: &[[f32; 2]]) -> Vec<[f32; 2]> {
    // Junction Hydraulics stores an empty basic-Manning triplet before the
    // horizontal records at one section. The placeholder has no roughness.
    if let [first, left, right, values @ ..] = rows
        && !values.is_empty()
        && first[1] == 0.0
        && left[0].is_nan()
        && left[1] == 0.0
        && right[0].is_nan()
        && right[1] == 0.0
    {
        rows = values;
    }
    if rows.windows(2).all(|pair| pair[0][0] <= pair[1][0]) {
        return rows.to_vec();
    }

    // Repeated copies can restart at the left edge, and legacy tables can store
    // breakpoints out of station order. Collapse identical pairs and sort by
    // station only when all finite stations are distinct and unambiguous.
    let mut unique = Vec::new();
    for &row in rows {
        if !unique.contains(&row) {
            unique.push(row);
        }
    }
    if unique.iter().all(|row| row[0].is_finite()) {
        unique.sort_by(|a, b| a[0].total_cmp(&b[0]));
    }
    if unique.windows(2).all(|pair| pair[0][0] < pair[1][0]) {
        unique
    } else {
        rows.to_vec()
    }
}

/// Omit blank roughness values that have no usable interval. The legacy
/// horizontal table can also store a zero placeholder immediately before the
/// actual roughness at the first ground station, or at the last ground
/// station where there is no following interval.
fn drop_unused_manning_rows(rows: Vec<[f32; 2]>, points: &[[f32; 2]]) -> Vec<[f32; 2]> {
    let (Some(first), Some(last)) = (points.first(), points.last()) else {
        return rows;
    };
    let keep: Vec<bool> = (0..rows.len())
        .map(|k| {
            let [station, n] = rows[k];
            let next = rows.get(k + 1);
            let repeated_station = next.is_some_and(|next| next[0] == station);
            let blank = n.is_nan() && (repeated_station || station >= last[0]);
            let first_placeholder = station == first[0]
                && next
                    .is_some_and(|next| next[0] == station && next[1].is_finite() && next[1] > 0.0);
            let last_placeholder = station == last[0] && next.is_none() && k > 0;
            !(blank
                || n == 0.0 && first_placeholder
                || n.is_finite() && n <= 0.0 && last_placeholder)
        })
        .collect();
    rows.into_iter()
        .zip(keep)
        .filter_map(|(row, keep)| keep.then_some(row))
        .collect()
}

fn legacy_missing_roughness_pair(rows: &[[f32; 2]]) -> Option<usize> {
    rows.windows(3).position(|window| {
        matches!(window, [previous, blank, marker]
            if previous[0].is_finite() && marker[0].is_finite()
                && previous[0] < blank[0] && blank[0] < marker[0]
                && previous[1].is_finite() && previous[1] > 0.0
                && blank[1].is_nan() && marker[1] == -9999.0)
    })
}

pub(crate) fn prepare_manning_rows(
    authored: &[[f32; 2]],
    rows: &[[f32; 2]],
    points: &[[f32; 2]],
    friction_mode: &str,
) -> (Vec<[f32; 2]>, bool) {
    let mut manning = drop_unused_manning_rows(manning_values(rows), points);
    // The retained horizontal table stores a blank coefficient immediately
    // before the missing-value marker. Both rows inherit the preceding roughness.
    // Identify the exact marker before text rounding and match the same rows
    // after normal preparation.
    if friction_mode == "Horiz Mann n"
        && let Some(raw_index) = legacy_missing_roughness_pair(authored)
        && let Some(index) = legacy_missing_roughness_pair(&manning)
        && manning[index..index + 3]
            .iter()
            .zip(&rows[raw_index..raw_index + 3])
            .all(|(prepared, rounded)| prepared.map(f32::to_bits) == rounded.map(f32::to_bits))
    {
        manning.drain(index + 1..index + 3);
        (manning, true)
    } else {
        (manning, false)
    }
}

#[cfg(test)]
mod manning_tests {
    use super::{drop_unused_manning_rows, manning_values};

    #[test]
    fn out_of_order_distinct_manning_stations_are_sorted() {
        let rows = [
            [0.0, 0.09],
            [150.0, 0.029],
            [3000.0, 0.028],
            [2700.0, 0.09],
            [6957.0, 0.03],
        ];
        assert_eq!(
            manning_values(&rows),
            vec![
                [0.0, 0.09],
                [150.0, 0.029],
                [2700.0, 0.09],
                [3000.0, 0.028],
                [6957.0, 0.03],
            ]
        );

        // Conflicting roughness values at the same station remain unsorted so
        // PreparedSection refuses them.
        let conflicting = [[0.0, 0.09], [200.0, 0.03], [100.0, 0.04], [100.0, 0.05]];
        assert_eq!(manning_values(&conflicting), conflicting);
    }

    #[test]
    fn zero_at_unused_endpoint_is_a_placeholder() {
        let points = [[0.0, 10.0], [0.0, 0.0], [20.0, 0.0], [20.0, 10.0]];
        let rows = vec![[0.0, 0.0], [0.0, 0.015], [20.0, 0.0]];
        assert_eq!(drop_unused_manning_rows(rows, &points), [[0.0, 0.015]]);

        let zero_width_unknown = vec![[0.0, 0.0], [0.0, -0.015]];
        assert_eq!(
            drop_unused_manning_rows(zero_width_unknown.clone(), &points),
            zero_width_unknown
        );

        let active_zero = vec![[0.0, 0.0], [10.0, 0.015]];
        assert_eq!(
            drop_unused_manning_rows(active_zero.clone(), &points),
            active_zero
        );
    }
}

pub fn read_geometry(hdf: &GeometryHdf) -> Result<Geometry> {
    read_geometry_with_roughness_omissions(hdf).map(|(geometry, _)| geometry)
}

/// Read production geometry and identify the sections whose legacy horizontal
/// roughness rows were omitted.
pub fn read_geometry_with_roughness_omissions(
    hdf: &GeometryHdf,
) -> Result<(Geometry, Vec<String>)> {
    let file = hdf.file();
    let a = records(&file.dataset(&format!("{XS}/Attributes"))?)?;
    ensure!(!a.is_empty(), "geometry contains no cross sections");
    let station_ranges = ranges(file, "Station Elevation Info", a.len())?;
    let raw_station_elevation = pairs(file, "Station Elevation Values")?;
    let station_elevation: Vec<[f32; 2]> =
        raw_station_elevation.iter().copied().map(x_pair).collect();
    let (manning_ranges, raw_manning_values) =
        if file.dataset(&format!("{XS}/Manning's n Info")).is_err()
            && file.dataset(&format!("{XS}/Manning's n Values")).is_err()
        {
            (vec![[0, 0]; a.len()], Vec::new())
        } else {
            (
                ranges(file, "Manning's n Info", a.len())?,
                pairs(file, "Manning's n Values")?,
            )
        };
    let manning: Vec<[f32; 2]> = raw_manning_values.iter().copied().map(x_pair).collect();

    let (ineff_ranges, ineffectives) = if nonempty(file, &format!("{XS}/Ineffective Blocks")) {
        let values = records(&file.dataset(&format!("{XS}/Ineffective Blocks"))?)?;
        (ranges(file, "Ineffective Info", a.len())?, values)
    } else {
        (vec![[0, 0]; a.len()], Vec::new())
    };

    let mut unsupported = Vec::new();
    for (path, label) in [
        ("Geometry/Structures/Attributes", "hydraulic structures"),
        (
            "Geometry/SA Connections/Attributes",
            "storage-area connections",
        ),
        ("Geometry/Storage Areas/Attributes", "storage areas"),
        ("Geometry/2D Flow Areas/Attributes", "mixed 1D/2D geometry"),
        ("Geometry/Pipe Networks/Attributes", "pipe networks"),
        ("Geometry/Pumps/Attributes", "pump stations"),
    ] {
        if nonempty(file, path) {
            unsupported.push(label);
        }
    }
    if hdf.root_attributes()?.is_us_customary() != Some(true) {
        unsupported.push("units other than US Customary");
    }

    let has_ice = file.group(XS)?.member_names().map(|(groups, datasets)| {
        groups
            .iter()
            .chain(&datasets)
            .any(|name| name.starts_with("Ice"))
    })?;
    if has_ice {
        unsupported.push("cross-section ice inputs");
    }

    let (obstruction_ranges, obstruction_blocks) =
        if nonempty(file, &format!("{XS}/Obstruction Blocks")) {
            let blocks = records(&file.dataset(&format!("{XS}/Obstruction Blocks"))?)?;
            (ranges(file, "Obstruction Info", a.len())?, blocks)
        } else {
            (vec![[0, 0]; a.len()], Vec::new())
        };

    // Lidded cross sections (closed conduits) carry `Deck Low Info` and
    // `Deck High Info` rows: the low chord (piece 2) and the high chord
    // (piece 3) of the multi-piece evaluation.
    let deck = |name: &str| -> Result<(Vec<[i32; 2]>, Vec<[f32; 2]>)> {
        if nonempty(file, &format!("{XS}/{name} Info")) {
            Ok((
                ranges(file, &format!("{name} Info"), a.len())?,
                pairs(file, &format!("{name} Values"))?
                    .into_iter()
                    .map(x_pair)
                    .collect(),
            ))
        } else {
            Ok((vec![[0, 0]; a.len()], Vec::new()))
        }
    };
    let (low_ranges, low_values) = deck("Deck Low")?;
    let (high_ranges, high_values) = deck("Deck High")?;

    let mut sections = Vec::with_capacity(a.len());
    let mut roughness_omissions = Vec::new();
    for (index, row) in a.iter().enumerate() {
        let reach = [
            text(row, "River")?.to_owned(),
            text(row, "Reach")?.to_owned(),
        ];
        let id = format!("{}, {} ({})", reach[0], reach[1], text(row, "RS")?);
        let mut features = Vec::new();
        let low = slice(&low_values, low_ranges[index])?;
        let high = slice(&high_values, high_ranges[index])?;
        let lid = (!low.is_empty() || !high.is_empty()).then(|| Lid {
            low: low.to_vec(),
            high: high.to_vec(),
            slot: row
                .get("Deck Preissman Slot")
                .and_then(AttrValue::as_i64)
                .is_some_and(|v| v != 0),
            piece: None,
        });
        let pilot = row
            .get("PC Invert")
            .and_then(AttrValue::as_f32)
            .filter(|z| z.is_finite())
            .map(|invert| Pilot {
                invert: x_value(invert),
                width: row
                    .get("PC Width")
                    .and_then(AttrValue::as_f32)
                    .map_or(f32::NAN, x_value),
                mann: row
                    .get("PC Mann")
                    .and_then(AttrValue::as_f32)
                    .map_or(f32::NAN, x_value),
            });
        let has_ice_thickness = ["Ice Thick L", "Ice Thick C", "Ice Thick R"]
            .iter()
            .any(|key| {
                row.get(*key)
                    .and_then(AttrValue::as_f32)
                    .is_some_and(|v| v > 0.0)
            });
        let has_ice_jam = ["Ice Jam Chan", "Ice Jam OB"]
            .iter()
            .any(|key| row.get(*key).and_then(AttrValue::as_bool) == Some(true));
        if has_ice_thickness || has_ice_jam {
            features.push("cross-section ice inputs");
        }
        let raw_levees = [
            ["Left Levee Sta", "Left Levee Elev"],
            ["Right Levee Sta", "Right Levee Elev"],
        ]
        .map(|[station_key, crest_key]| {
            row.get(station_key)
                .and_then(AttrValue::as_f32)
                .filter(|station| station.is_finite())
                .map(|station| Levee {
                    station,
                    elevation: row
                        .get(crest_key)
                        .and_then(AttrValue::as_f32)
                        .unwrap_or(f32::NAN),
                })
        });
        let levees = raw_levees.map(|entry| {
            entry.map(|levee| Levee {
                station: x_value(levee.station),
                elevation: if levee.elevation.is_finite() {
                    x_value(levee.elevation)
                } else {
                    f32::NAN
                },
            })
        });
        let mut raw_obstructions = slice(&obstruction_blocks, obstruction_ranges[index])?
            .iter()
            .map(|record| {
                Ok(ObstructionBlock {
                    left: floats(record, "Left Sta")?,
                    right: floats(record, "Right Sta")?,
                    elevation: floats(record, "Elevation")?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let mut obstructions: Vec<ObstructionBlock> = raw_obstructions
            .iter()
            .map(|b| ObstructionBlock {
                left: x_value(b.left),
                right: x_value(b.right),
                elevation: x_value(b.elevation),
            })
            .collect();
        let obstr_mode = integer(row, "Obstr Block Mode")?;
        if let Some(reason) = obstruction_count_refusal(obstr_mode, raw_obstructions.len()) {
            features.push(reason);
        }
        if let Some(reason) = order_obstructions(obstr_mode, &mut raw_obstructions) {
            features.push(reason);
        } else if let Some(reason) = order_obstructions(obstr_mode, &mut obstructions) {
            features.push(reason);
        }
        let friction_mode = text(row, "Friction Mode").unwrap_or_default();

        let mut raw_ineffective = slice(&ineffectives, ineff_ranges[index])?
            .iter()
            .map(|record| {
                Ok(IneffectiveBlock {
                    left: floats(record, "Left Sta")?,
                    right: floats(record, "Right Sta")?,
                    elevation: floats(record, "Elevation")?,
                    permanent: integer(record, "Permanent")? != 0,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let mut ineffective: Vec<IneffectiveBlock> = raw_ineffective
            .iter()
            .map(|b| IneffectiveBlock {
                left: x_value(b.left),
                right: x_value(b.right),
                elevation: x_value(b.elevation),
                permanent: b.permanent,
            })
            .collect();
        if let Some(reason) = order_blocks(&mut raw_ineffective) {
            features.push(reason);
        } else if let Some(reason) = order_blocks(&mut ineffective) {
            features.push(reason);
        }
        let ineff_mode = integer(row, "Ineff Block Mode")?;
        if unsupported_ineffective_mode(ineff_mode, &raw_ineffective) {
            features.push("unsupported ineffective-flow block mode");
        }
        let rse = slice(&raw_station_elevation, station_ranges[index])?;
        let raw_banks = ["Left Bank", "Right Bank"]
            .map(|key| row.get(key).and_then(AttrValue::as_f32).unwrap_or(f32::NAN));
        let banks = [x_value(raw_banks[0]), x_value(raw_banks[1])];
        let raw_first_last = rse.first().map(|p| p[0]).zip(rse.last().map(|p| p[0]));
        check_ineffective_data_errors(
            ineff_mode,
            &raw_ineffective,
            raw_banks,
            raw_first_last,
            &mut features,
        );
        let raw_manning_authored = slice(&raw_manning_values, manning_ranges[index])?;
        let raw_manning = slice(&manning, manning_ranges[index])?;
        let manning_irregular = if raw_manning.iter().any(|row| row[0].is_nan()) {
            Some("missing Manning's n stations")
        } else if raw_manning
            .iter()
            .enumerate()
            .any(|(i, row)| raw_manning[..i].iter().any(|other| other[0] == row[0]))
        {
            Some("repeated Manning's n stations")
        } else {
            None
        };
        check_authored_friction(
            file,
            (a.len(), index, &id),
            friction_mode,
            raw_manning_authored,
            rse,
            &mut features,
        );
        let rounded_se = slice(&station_elevation, station_ranges[index])?;
        let mut points = rounded_se.to_vec();
        let mut closed = false;
        if let Some(lid) = &lid {
            if !ineffective.is_empty()
                || !obstructions.is_empty()
                || levees.iter().any(Option::is_some)
                || pilot.is_some()
            {
                features.push("lid combined with blocks, levees or a pilot channel requires native preprocessing");
            } else if points.is_empty() {
                features.push("lid without ground points requires native preprocessing");
            } else if let Some(reason) = closed_lid(&points, lid) {
                features.push(reason);
            } else {
                // Piece 1: the ground clipped to the soffit.
                points = clip_ground(&points, lid);
                closed = true;
            }
        }
        let contr_expan = [
            row.get("Contr").map(|v| v.as_f32().unwrap_or(f32::NAN)),
            row.get("Expan").map(|v| v.as_f32().unwrap_or(f32::NAN)),
        ];
        // Run GUI-equivalent cross-section data checks on authored binary32 values before
        // `.x##` 8-character text rounding, and apply the run-file duplicate/vertical-wall
        // checks to the rounded ground profile before lid clipping or hydraulic stamping.
        check_section_data_errors(
            rse,
            rounded_se,
            raw_banks,
            friction_mode,
            raw_manning_authored,
            contr_expan,
            &mut features,
        );
        check_levee_and_point_limits(
            raw_banks,
            raw_levees,
            rse.len(),
            raw_obstructions.len(),
            &mut features,
        );
        let (section_manning, omitted) =
            prepare_manning_rows(raw_manning_authored, raw_manning, rounded_se, friction_mode);
        if omitted {
            roughness_omissions.push(id.clone());
        }
        let mut section = Section {
            id,
            reach,
            points,
            manning: section_manning,
            banks,
            flow_slices: [
                integer(row, "HP LOB Slices")?,
                integer(row, "HP Chan Slices")?,
                integer(row, "HP ROB Slices")?,
            ],
            levees,
            // The preprocessor reads the HTAB request from the 8-character
            // `.x##` text, not the HDF attribute.
            grid: ras_exe_grid(
                ElevationGrid {
                    start: x_floats(row, "HP Start Elev")?,
                    increment: x_floats(row, "HP Vert Incr")?,
                    count: integer(row, "HP Count")?,
                },
                slice(&station_elevation, station_ranges[index])?,
            ),
            lengths: [
                x_floats(row, "Len Left")?,
                x_floats(row, "Len Channel")?,
                x_floats(row, "Len Right")?,
            ],
            ineffective,
            obstructions,
            unsupported: features,
            manning_irregular,
            pilot,
            rs: text(row, "RS")?.to_owned(),
            inline_auxiliary: false,
            lid: None,
            walls_above_both_ends: false,
        };
        if let Some(lid) = lid {
            if closed {
                lid.attach(&mut section);
            } else {
                section.lid = Some(lid);
            }
        }
        sections.push(section);
    }
    let (reaches, junctions) = read_reaches(file)?;
    let inline = read_inline(file, &sections, &mut unsupported)?;
    Ok((
        Geometry {
            sections,
            unsupported,
            reaches,
            junctions,
            inline,
        },
        roughness_omissions,
    ))
}

/// The HTAB request Ras.exe hands to the preprocessor.
///
/// A requested start below the section's bed minimum is not passed on:
/// Ras.exe writes its defaults into the `.x##` instead, start = bed minimum
/// + 0.5, increment 1 and 20 points, and the geometry HDF follows the run
/// file. A native HDF therefore never holds such a start (none of the 28
/// retained 7.0.2 geometries does); the rule matters for an HDF whose
/// attributes were authored elsewhere. A start equal to the minimum is kept
/// (Orleans holds six) and raised by the `ZMN` rule.
pub(crate) fn ras_exe_grid(grid: ElevationGrid, points: &[[f32; 2]]) -> ElevationGrid {
    let bed = points.iter().map(|p| p[1]).fold(f32::INFINITY, f32::min);
    if bed.is_finite() && grid.start < bed {
        ElevationGrid {
            start: x_value(bed + 0.5),
            increment: 1.0,
            count: 20,
        }
    } else {
        grid
    }
}

/// Put a section's ineffective-flow blocks in station order, or give the
/// reason they are refused.
///
/// HEC-RAS 7.0.2 hands disjoint blocks to the preprocessor sorted by station,
/// whatever their order in the text, and the native HDF
/// stores them sorted. Disjoint blocks have one station order. Native stops
/// with a data error on overlapping blocks; abutting blocks are accepted.
pub(crate) fn order_blocks(blocks: &mut [IneffectiveBlock]) -> Option<&'static str> {
    let unbounded = blocks
        .iter()
        .any(|block| !block.left.is_finite() || !block.right.is_finite());
    let overlapping = blocks.iter().enumerate().any(|(i, block)| {
        blocks[i + 1..]
            .iter()
            .any(|other| block.left < other.right && other.left < block.right)
    });
    if unbounded || overlapping {
        return Some(
            "overlapping or unbounded ineffective-flow blocks require native preprocessing",
        );
    }
    blocks.sort_by(|a, b| a.left.total_cmp(&b.left));
    None
}

fn obstruction_count_refusal(mode: i32, count: usize) -> Option<&'static str> {
    // The authored editor cap and the qualified production count are independent.
    match (mode, count) {
        (1, 21..) => Some("more than 20 Multiple blocked obstructions is a data error"),
        (0 | 1, 0..=2) => None,
        _ => Some("unsupported obstruction block layout"),
    }
}

fn station_is_set(station: f32) -> bool {
    station.is_finite() && station != f32::MAX
}

/// Native geometry data check refuses Normal-mode left/right blocked obstructions
/// that meet or overlap, and Multiple-mode blocks that overlap (abutting blocks
/// are accepted).
pub(crate) fn order_obstructions(
    mode: i32,
    blocks: &mut [ObstructionBlock],
) -> Option<&'static str> {
    let overlapping = if mode == 0 {
        matches!(blocks, [l, r] if l.right >= r.left)
    } else {
        blocks.iter().enumerate().any(|(i, a)| {
            blocks[i + 1..]
                .iter()
                .any(|b| a.left < b.right && b.left < a.right)
        })
    };
    if overlapping {
        return Some("overlapping blocked obstructions are a HEC-RAS data error");
    }
    blocks.sort_by(|a, b| a.left.total_cmp(&b.left));
    None
}

fn unsupported_ineffective_mode(mode: i32, blocks: &[IneffectiveBlock]) -> bool {
    !matches!(mode, 0 | 1) && !blocks.is_empty()
}

fn check_ineffective_data_errors(
    mode: i32,
    ineffective: &[IneffectiveBlock],
    banks: [f32; 2],
    first_last: Option<(f32, f32)>,
    features: &mut Vec<&'static str>,
) {
    if mode == 1 && ineffective.len() > 10 {
        features.push("more than 10 blocked ineffective areas is a HEC-RAS data error");
    }
    if mode == 0
        && let Some((first, last)) = first_last
    {
        if ineffective
            .iter()
            .any(|b| b.left <= first && station_is_set(b.right) && b.right >= banks[1])
        {
            features.push(
                "Normal left ineffective-flow limit at or past the right bank is a data error",
            );
        }
        // The right limit is compared with the stored left bank, including its blank marker.
        if ineffective
            .iter()
            .any(|b| b.right >= last && station_is_set(b.left) && b.left <= banks[0])
        {
            features.push(
                "Normal right ineffective-flow limit at or past the left bank is a data error",
            );
        }
        let left = ineffective.iter().find(|b| b.left <= first);
        let right = ineffective.iter().rev().find(|b| b.right >= last);
        if let (Some(l), Some(r)) = (left, right)
            && !std::ptr::eq(l, r)
            && l.right >= r.left
        {
            features.push(
                "Normal ineffective left limit at or past the right limit is a HEC-RAS data error",
            );
        }
    }
}

fn has_consecutive_duplicate(se: &[[f32; 2]]) -> bool {
    se.windows(2)
        .any(|w| w[0][0] == w[1][0] && w[0][1] == w[1][1])
}

fn has_zero_width_extremum(se: &[[f32; 2]]) -> bool {
    se.windows(3).any(|w| {
        w[0][0] == w[1][0]
            && w[1][0] == w[2][0]
            && ((w[1][1] < w[0][1] && w[1][1] < w[2][1])
                || (w[1][1] > w[0][1] && w[1][1] > w[2][1]))
    })
}

fn check_section_data_errors(
    se: &[[f32; 2]],
    rounded_se: &[[f32; 2]],
    banks: [f32; 2],
    friction_mode: &str,
    raw_manning: &[[f32; 2]],
    contr_expan: [Option<f32>; 2],
    features: &mut Vec<&'static str>,
) {
    if se.windows(2).any(|w| w[1][0] < w[0][0]) {
        features.push("decreasing cross-section stations are a HEC-RAS data error");
    }
    if se.is_empty() {
        features.push("missing cross-section station-elevation profile");
    }
    let [left_set, right_set] = banks.map(station_is_set);
    if !left_set {
        features.push("unset left bank station is a data error");
    }
    if !right_set {
        features.push("unset right bank station is a data error");
    }
    if !se.is_empty()
        && banks
            .into_iter()
            .zip([left_set, right_set])
            .any(|(bank, set)| set && !se.iter().any(|p| p[0] == bank))
    {
        features.push("bank station not in station-elevation data is a HEC-RAS data error");
    }
    if left_set && right_set && banks[0] >= banks[1] {
        features.push("left bank station must precede the right bank station");
    }
    if has_consecutive_duplicate(se) || has_consecutive_duplicate(rounded_se) {
        features.push("consecutive duplicate station-elevation points are a HEC-RAS data error");
    }
    if has_zero_width_extremum(se) || has_zero_width_extremum(rounded_se) {
        features.push("zero-width vertical wall spike or dip is a HEC-RAS data error");
    }
    if se.len() >= 2
        && ((se[0][0] == se[1][0] && se[0][1] < se[1][1])
            || (se[se.len() - 2][0] == se[se.len() - 1][0]
                && se[se.len() - 2][1] > se[se.len() - 1][1]))
    {
        features
            .push("vertical rising first segment or falling last segment is a HEC-RAS data error");
    }
    for (value, reason) in contr_expan.into_iter().zip([
        "unset contraction coefficient is a data error",
        "unset expansion coefficient is a data error",
    ]) {
        if value.is_some_and(|x| !x.is_finite() || x == f32::MAX) {
            features.push(reason);
        }
    }
    if matches!(friction_mode, "Basic Mann n" | "Horiz Mann n" | "") && raw_manning.is_empty() {
        features.push("missing Manning's n and friction-height data");
    }
    if matches!(friction_mode, "Basic Mann n" | "Horiz Mann n")
        && !raw_manning.is_empty()
        && let (Some(first), Some(last)) = (se.first(), se.last())
    {
        let stations = usable_roughness_stations(raw_manning, first[0], last[0]);
        if friction_mode == "Horiz Mann n" {
            if stations.len() > 20 {
                features.push("more than 20 authored horizontal Manning's n rows is a data error");
            }
        } else {
            let slots = [
                (
                    left_set && first[0] < banks[0],
                    first[0],
                    "missing Basic Manning's n for the left overbank",
                ),
                (
                    left_set && right_set && banks[0] < banks[1],
                    banks[0],
                    "missing Basic Manning's n for the channel",
                ),
                (
                    right_set && banks[1] < last[0],
                    banks[1],
                    "missing Basic Manning's n for the right overbank",
                ),
            ];
            for (active, start, reason) in slots {
                if active && !stations.contains(&start) {
                    features.push(reason);
                }
            }
        }
    }
    if friction_mode == "Horiz Mann n"
        && let (Some(first_se), Some(first_n)) = (se.first(), raw_manning.first())
        && first_n[0] != first_se[0]
    {
        features.push(
            "horizontal Manning's n table not starting at first station is a HEC-RAS data error",
        );
    }
}

fn check_levee_and_point_limits(
    banks: [f32; 2],
    levees: [Option<Levee>; 2],
    raw_points: usize,
    obstruction_count: usize,
    features: &mut Vec<&'static str>,
) {
    let [left, right] = levees.map(|l| l.filter(|l| station_is_set(l.station)));
    if station_is_set(banks[1]) && left.is_some_and(|l| l.station >= banks[1])
        || station_is_set(banks[0]) && right.is_some_and(|r| r.station <= banks[0])
    {
        features.push("levee station past the opposite bank is a HEC-RAS data error");
    }
    if matches!((left, right), (Some(l), Some(r)) if l.station > r.station) {
        features.push("left levee station exceeds the right levee station");
    }
    let levee_points = levees.iter().filter(|levee| levee.is_some()).count();
    if raw_points + 4 * obstruction_count + levee_points > 500 {
        features.push(
            "more than 500 station-elevation, obstruction and levee points is a HEC-RAS data error",
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn block(left: f32, right: f32, elevation: f32) -> IneffectiveBlock {
        IneffectiveBlock {
            left,
            right,
            elevation,
            permanent: false,
        }
    }

    // Round 6, section 5: an HTAB start below the bed minimum is replaced by
    // the Ras.exe defaults (Right Branch 10 of the zmn6 run: `60,0.5,80`
    // over a 68.2 bed is written `68.7, 1, 20`).
    #[test]
    fn start_below_the_bed_takes_the_ras_exe_defaults() {
        let points = [[100.0, 80.0], [180.0, 68.2], [300.0, 80.0]];
        let request = ElevationGrid {
            start: 60.0,
            increment: 0.5,
            count: 80,
        };
        let grid = ras_exe_grid(request, &points);
        assert_eq!((grid.start, grid.increment, grid.count), (68.7, 1.0, 20));
        let kept = ras_exe_grid(
            ElevationGrid {
                start: 68.2,
                ..request
            },
            &points,
        );
        assert_eq!((kept.start, kept.count), (68.2, 80));
    }

    // Round 4, section 3 (Right Branch 7): disjoint blocks written out of
    // station order are used sorted by station.
    #[test]
    fn disjoint_blocks_out_of_order_are_sorted() {
        let mut blocks = [block(230.0, 260.0, 85.0), block(118.0, 140.0, 86.0)];
        assert_eq!(order_blocks(&mut blocks), None);
        assert_eq!(
            blocks.map(|b| (b.left, b.right, b.elevation)),
            [(118.0, 140.0, 86.0), (230.0, 260.0, 85.0)]
        );
        // Abutting blocks are accepted; overlapping ones stay refused.
        let mut abutting = [block(140.0, 170.0, 86.0), block(118.0, 140.0, 85.0)];
        assert_eq!(order_blocks(&mut abutting), None);
        assert_eq!(abutting[0].left, 118.0);
        let mut nested = [block(118.0, 170.0, 86.0), block(125.0, 165.0, 85.0)];
        assert!(order_blocks(&mut nested).is_some());
    }

    #[test]
    fn geometry_data_check_boundaries_d1_through_d5() {
        let obs = |left: f32, right: f32| ObstructionBlock {
            left,
            right,
            elevation: 100.0,
        };
        // D1: Normal mode refuses meeting/overlapping; Multiple mode accepts abutting.
        let mut normal_touch = [obs(0.0, 50.0), obs(50.0, 100.0)];
        assert!(order_obstructions(0, &mut normal_touch).is_some());
        let mut mult_abut = [obs(50.0, 100.0), obs(0.0, 50.0)];
        assert_eq!(order_obstructions(1, &mut mult_abut), None);
        assert_eq!(mult_abut[0].left, 0.0);
        let mut mult_overlap = [obs(0.0, 51.0), obs(50.0, 100.0)];
        assert!(order_obstructions(1, &mut mult_overlap).is_some());

        // D2: Multiple-mode ineffective count cap is 10 (10 ok, 11 refused).
        let ten: Vec<_> = (0..10)
            .map(|i| block(i as f32 * 10.0, i as f32 * 10.0 + 5.0, 90.0))
            .collect();
        let mut f_ok = Vec::new();
        check_ineffective_data_errors(1, &ten, [20.0, 80.0], Some((0.0, 100.0)), &mut f_ok);
        assert!(f_ok.is_empty());
        let mut eleven = ten;
        eleven.push(block(100.0, 105.0, 90.0));
        let mut f_err = Vec::new();
        check_ineffective_data_errors(1, &eleven, [20.0, 80.0], Some((0.0, 110.0)), &mut f_err);
        assert_eq!(f_err.len(), 1);

        // D3: Normal-mode ineffective limit at/past opposite bank is refused.
        let mut f_norm_ok = Vec::new();
        check_ineffective_data_errors(
            0,
            &[block(0.0, 79.0, 90.0)],
            [20.0, 80.0],
            Some((0.0, 100.0)),
            &mut f_norm_ok,
        );
        assert!(f_norm_ok.is_empty());
        let mut f_norm_err = Vec::new();
        check_ineffective_data_errors(
            0,
            &[block(0.0, 80.0, 90.0)],
            [20.0, 80.0],
            Some((0.0, 100.0)),
            &mut f_norm_err,
        );
        assert_eq!(f_norm_err.len(), 1);

        // D4 & D5: Levee past opposite bank and combined 500-point cap.
        let lv = |station: f32| {
            Some(Levee {
                station,
                elevation: 95.0,
            })
        };
        let mut f_lp_ok = Vec::new();
        check_levee_and_point_limits([20.0, 80.0], [lv(21.0), lv(79.0)], 490, 2, &mut f_lp_ok);
        assert!(f_lp_ok.is_empty());
        let mut f_lp_err = Vec::new();
        check_levee_and_point_limits([20.0, 80.0], [lv(80.0), None], 496, 1, &mut f_lp_err);
        assert_eq!(f_lp_err.len(), 2);
    }

    #[test]
    fn geometry_data_check_recheck_boundaries() {
        // DIFF-1: Normal-mode ineffective left == right is refused; strict L < R accepted.
        let mut f_ok = Vec::new();
        check_ineffective_data_errors(
            0,
            &[block(0.0, 119.0, 20.5), block(120.0, 250.0, 20.5)],
            [100.0, 145.0],
            Some((0.0, 250.0)),
            &mut f_ok,
        );
        assert!(f_ok.is_empty());
        let mut f_eq = Vec::new();
        check_ineffective_data_errors(
            0,
            &[block(0.0, 120.0, 20.5), block(120.0, 250.0, 20.5)],
            [100.0, 145.0],
            Some((0.0, 250.0)),
            &mut f_eq,
        );
        assert_eq!(f_eq.len(), 1);

        // Clean baseline passes all section data checks.
        let clean = [[0.0, 10.0], [10.0, 2.0], [20.0, 2.0], [30.0, 10.0]];
        let mann = [[0.0, 0.05], [10.0, 0.04], [20.0, 0.03]];
        let ce = [Some(0.1), Some(0.3)];
        let mut f = Vec::new();
        check_section_data_errors(
            &clean,
            &clean,
            [10.0, 20.0],
            "Horiz Mann n",
            &mann,
            ce,
            &mut f,
        );
        assert!(f.is_empty());

        // DIFF-4: Bank not on an exact station point.
        f.clear();
        check_section_data_errors(
            &clean,
            &clean,
            [5.0, 25.0],
            "Basic Mann n",
            &[[0.0, 0.05], [5.0, 0.04], [25.0, 0.03]],
            ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);

        // DIFF-5: Consecutive duplicate points.
        let dup = [[0.0, 10.0], [5.0, 2.0], [5.0, 2.0], [10.0, 10.0]];
        f.clear();
        check_section_data_errors(&dup, &dup, [0.0, 10.0], "Basic Mann n", &mann, ce, &mut f);
        assert_eq!(f.len(), 1);

        // DIFF-6: Zero-width vertical wall spike/dip.
        let spike = [
            [0.0, 10.0],
            [5.0, 2.0],
            [5.0, 8.0],
            [5.0, 3.0],
            [10.0, 10.0],
        ];
        f.clear();
        check_section_data_errors(
            &spike,
            &spike,
            [0.0, 10.0],
            "Basic Mann n",
            &mann,
            ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);

        // DIFF-7: First two points rising vertically, or last two falling vertically.
        let rise_first = [[0.0, 2.0], [0.0, 10.0], [10.0, 10.0]];
        f.clear();
        check_section_data_errors(
            &rise_first,
            &rise_first,
            [0.0, 10.0],
            "Basic Mann n",
            &mann,
            ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);
        let fall_last = [[0.0, 10.0], [10.0, 10.0], [10.0, 2.0]];
        f.clear();
        check_section_data_errors(
            &fall_last,
            &fall_last,
            [0.0, 10.0],
            "Basic Mann n",
            &mann,
            ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);
        // First two falling vertically and last two rising vertically are allowed.
        let valid_walls = [[0.0, 10.0], [0.0, 2.0], [10.0, 2.0], [10.0, 10.0]];
        f.clear();
        check_section_data_errors(
            &valid_walls,
            &valid_walls,
            [0.0, 10.0],
            "Basic Mann n",
            &mann,
            ce,
            &mut f,
        );
        assert!(f.is_empty());

        // DIFF-8: Unset contraction or expansion coefficient (f32::MAX or NaN).
        f.clear();
        let unset_ce = [Some(f32::MAX), Some(0.3)];
        check_section_data_errors(
            &clean,
            &clean,
            [10.0, 20.0],
            "Basic Mann n",
            &mann,
            unset_ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);

        // DIFF-9: Horizontal Manning's n table not starting at the first ground station.
        let late_mann = [[10.0, 0.05], [20.0, 0.03]];
        f.clear();
        check_section_data_errors(
            &clean,
            &clean,
            [10.0, 20.0],
            "Horiz Mann n",
            &late_mann,
            ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);

        // Recheck #2 Finding 1: authored binary32 values that collapse under `.x##` 8-char
        // formatting (12_340_000.0 vs 12_340_001.0) still fail raw bank & Horiz Mann checks.
        let large_se = [
            [12_340_000.0, 10.0],
            [12_440_000.0, 2.0],
            [12_540_000.0, 2.0],
            [12_640_000.0, 10.0],
        ];
        let round_se = |pts: &[[f32; 2]]| -> Vec<[f32; 2]> {
            pts.iter().map(|p| [x_value(p[0]), x_value(p[1])]).collect()
        };
        assert_eq!(x_value(12_340_000.0), x_value(12_340_001.0));
        let large_se_r = round_se(&large_se);
        let large_mann_ok = [
            [12_340_000.0, 0.04],
            [12_340_001.0, 0.04],
            [12_540_000.0, 0.03],
        ];
        let large_mann_bad = [[12_340_001.0, 0.04], [12_540_000.0, 0.03]];
        f.clear();
        check_section_data_errors(
            &large_se,
            &large_se_r,
            [12_340_001.0, 12_540_000.0],
            "Basic Mann n",
            &large_mann_ok,
            ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);
        f.clear();
        check_section_data_errors(
            &large_se,
            &large_se_r,
            [12_340_000.0, 12_540_000.0],
            "Horiz Mann n",
            &large_mann_bad,
            ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);

        // Recheck #3 Finding 1: authored decreasing stations that collapse under `.x##`
        // rounding are refused, while a lawful authored vertical face still passes.
        let wall_mann = [[12_000_000.0, 0.04], [12_440_000.0, 0.03]];
        let raw_dec = [
            [12_000_000.0, 20.0],
            [12_340_001.0, 10.0],
            [12_340_000.0, 9.0],
            [12_440_000.0, 8.0],
            [12_600_000.0, 20.0],
        ];
        let raw_dec_r = round_se(&raw_dec);
        f.clear();
        check_section_data_errors(
            &raw_dec,
            &raw_dec_r,
            [12_000_000.0, 12_440_000.0],
            "Basic Mann n",
            &wall_mann,
            ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);
        let raw_vert = [
            [12_000_000.0, 20.0],
            [12_340_000.0, 10.0],
            [12_340_000.0, 9.0],
            [12_440_000.0, 8.0],
            [12_600_000.0, 20.0],
        ];
        let raw_vert_r = round_se(&raw_vert);
        f.clear();
        check_section_data_errors(
            &raw_vert,
            &raw_vert_r,
            [12_000_000.0, 12_440_000.0],
            "Basic Mann n",
            &wall_mann,
            ce,
            &mut f,
        );
        assert!(f.is_empty());

        // Recheck #3 Finding 2: strictly increasing authored points that collapse under `.x##`
        // rounding into duplicate points or zero-width spikes/dips are refused, while a
        // rounded monotone vertical wall passes.
        let r_dup = [
            [12_000_000.0, 20.0],
            [12_340_000.0, 10.0],
            [12_340_001.0, 10.0],
            [12_440_000.0, 8.0],
            [12_600_000.0, 20.0],
        ];
        let r_dup_r = round_se(&r_dup);
        f.clear();
        check_section_data_errors(
            &r_dup,
            &r_dup_r,
            [12_000_000.0, 12_440_000.0],
            "Basic Mann n",
            &wall_mann,
            ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);

        let r_spike = [
            [12_000_000.0, 20.0],
            [12_340_000.0, 10.0],
            [12_340_001.0, 15.0],
            [12_340_002.0, 10.0],
            [12_440_000.0, 8.0],
            [12_600_000.0, 20.0],
        ];
        let r_spike_r = round_se(&r_spike);
        f.clear();
        check_section_data_errors(
            &r_spike,
            &r_spike_r,
            [12_000_000.0, 12_440_000.0],
            "Basic Mann n",
            &wall_mann,
            ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);

        let r_dip = [
            [12_000_000.0, 20.0],
            [12_340_000.0, 10.0],
            [12_340_001.0, 5.0],
            [12_340_002.0, 10.0],
            [12_440_000.0, 8.0],
            [12_600_000.0, 20.0],
        ];
        let r_dip_r = round_se(&r_dip);
        f.clear();
        check_section_data_errors(
            &r_dip,
            &r_dip_r,
            [12_000_000.0, 12_440_000.0],
            "Basic Mann n",
            &wall_mann,
            ce,
            &mut f,
        );
        assert_eq!(f.len(), 1);

        let r_mono = [
            [12_000_000.0, 20.0],
            [12_340_000.0, 10.0],
            [12_340_001.0, 12.0],
            [12_340_002.0, 15.0],
            [12_440_000.0, 8.0],
            [12_600_000.0, 20.0],
        ];
        let r_mono_r = round_se(&r_mono);
        f.clear();
        check_section_data_errors(
            &r_mono,
            &r_mono_r,
            [12_000_000.0, 12_440_000.0],
            "Basic Mann n",
            &wall_mann,
            ce,
            &mut f,
        );
        assert!(f.is_empty());
    }
}

#[cfg(test)]
#[path = "geometry_census_tests.rs"]
mod census_tests;
