use std::collections::BTreeMap;

use anyhow::{Context, Result, ensure};
use hdf5_reader::{Dataset, Hdf5File};
use ras_commander_fast_preprocess_hdf::{AttrValue, GeometryHdf, attrs::decode_compound_records};

use crate::inline::{InlineSection, auxiliary_section};
use crate::lid::{clip_ground, closed_lid};
use crate::text::x_value;
use crate::{ElevationGrid, IneffectiveBlock, Levee, Lid, ObstructionBlock, Pilot, Section};

const XS: &str = "Geometry/Cross Sections";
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

fn ranges(file: &Hdf5File, name: &str, sections: usize) -> Result<Vec<[i32; 2]>> {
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

fn pairs(file: &Hdf5File, name: &str) -> Result<Vec<[f32; 2]>> {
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
            !(blank || n == 0.0 && (first_placeholder || last_placeholder))
        })
        .collect();
    rows.into_iter()
        .zip(keep)
        .filter_map(|(row, keep)| keep.then_some(row))
        .collect()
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
    let file = hdf.file();
    let a = records(&file.dataset(&format!("{XS}/Attributes"))?)?;
    ensure!(!a.is_empty(), "geometry contains no cross sections");
    let station_ranges = ranges(file, "Station Elevation Info", a.len())?;
    let station_elevation: Vec<[f32; 2]> = pairs(file, "Station Elevation Values")?
        .into_iter()
        .map(x_pair)
        .collect();
    let manning_ranges = ranges(file, "Manning's n Info", a.len())?;
    let manning: Vec<[f32; 2]> = pairs(file, "Manning's n Values")?
        .into_iter()
        .map(x_pair)
        .collect();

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
        let levees = [
            ["Left Levee Sta", "Left Levee Elev"],
            ["Right Levee Sta", "Right Levee Elev"],
        ]
        .map(|[station_key, crest_key]| {
            row.get(station_key)
                .and_then(AttrValue::as_f32)
                .filter(|station| station.is_finite())
                .map(|station| Levee {
                    station: x_value(station),
                    elevation: row
                        .get(crest_key)
                        .and_then(AttrValue::as_f32)
                        .map_or(f32::NAN, x_value),
                })
        });
        let obstructions = slice(&obstruction_blocks, obstruction_ranges[index])?
            .iter()
            .map(|record| {
                Ok(ObstructionBlock {
                    left: x_floats(record, "Left Sta")?,
                    right: x_floats(record, "Right Sta")?,
                    elevation: x_floats(record, "Elevation")?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        if !matches!(
            (integer(row, "Obstr Block Mode")?, obstructions.len()),
            (0, 0..=2) | (1, 1)
        ) {
            features.push("unsupported obstruction block layout");
        }
        if !matches!(text(row, "Friction Mode")?, "Basic Mann n" | "Horiz Mann n") {
            features.push("Manning's n friction mode");
        }
        let mut ineffective = slice(&ineffectives, ineff_ranges[index])?
            .iter()
            .map(|record| {
                Ok(IneffectiveBlock {
                    left: x_floats(record, "Left Sta")?,
                    right: x_floats(record, "Right Sta")?,
                    elevation: x_floats(record, "Elevation")?,
                    permanent: integer(record, "Permanent")? != 0,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        if let Some(reason) = order_blocks(&mut ineffective) {
            features.push(reason);
        }
        if !matches!(integer(row, "Ineff Block Mode")?, 0 | 1) && !ineffective.is_empty() {
            features.push("unsupported ineffective-flow block mode");
        }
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
        let mut points = slice(&station_elevation, station_ranges[index])?.to_vec();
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
        let mut section = Section {
            id,
            reach,
            points,
            manning: drop_unused_manning_rows(
                manning_values(slice(&manning, manning_ranges[index])?),
                slice(&station_elevation, station_ranges[index])?,
            ),
            banks: [x_floats(row, "Left Bank")?, x_floats(row, "Right Bank")?],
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
    Ok(Geometry {
        sections,
        unsupported,
        reaches,
        junctions,
        inline,
    })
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
}
