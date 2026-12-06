//! Authored HDF geometry for a 1D multiple-opening crossing.
//!
//! Each row is one conveyance opening, culvert opening, or bridge opening.
//! The four stations bound the search for stagnation points on the two
//! approach sections. Adjacent openings may have overlapping search limits.

use anyhow::{Context, Result, bail, ensure};
use ras_commander_fast_preprocess_hdf::GeometryHdf;

use crate::bridge::geometry::{pairs, profile, rectangular_face, rectangular_window};
use crate::geometry::{Record, floats, integer, read_geometry, records, text};

const STRUCTURES: &str = "Geometry/Structures";
const ATTRIBUTES: &str = "Geometry/Structures/Attributes";
const OPENINGS: &str = "Geometry/Structures/Multiple Opening Attributes";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OpeningKind {
    Conveyance,
    Culvert,
    Bridge,
}

/// Authored stagnation-search bounds in the source cross section's stations.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StagnationLimits {
    pub left: f32,
    pub right: f32,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Opening {
    pub kind: OpeningKind,
    pub upstream: StagnationLimits,
    pub downstream: StagnationLimits,
}

/// A crossing and its openings in authored order. The structure index is
/// the row in the parent Attributes table and the foreign key used by the
/// bridge coefficient and culvert group tables.
#[derive(Clone, Debug, PartialEq)]
pub struct MultipleOpening {
    pub structure_index: usize,
    pub name: String,
    pub openings: Vec<Opening>,
}

/// Read authored opening geometry. This only reads geometry inputs and can
/// be used with HDFs that have no computed hydraulic property tables.
pub fn read_multiple_openings(hdf: &GeometryHdf) -> Result<Vec<MultipleOpening>> {
    let file = hdf.file();
    let Ok(structures) = file.group(STRUCTURES) else {
        return Ok(Vec::new());
    };
    let (_, datasets) = structures.member_names()?;
    let has_openings = datasets
        .iter()
        .any(|name| name == "Multiple Opening Attributes");
    if !datasets.iter().any(|name| name == "Attributes") {
        ensure!(
            !has_openings,
            "multiple-opening table has no structure attributes"
        );
        return Ok(Vec::new());
    }
    let attributes = records(&file.dataset(ATTRIBUTES)?)?;
    let openings = if has_openings {
        records(&file.dataset(OPENINGS)?)?
    } else {
        Vec::new()
    };
    decode(&attributes, &openings)
}

fn decode(structures: &[Record], openings: &[Record]) -> Result<Vec<MultipleOpening>> {
    let mut crossings = structures
        .iter()
        .enumerate()
        .map(|(structure_index, record)| {
            if text(record, "Type")? != "Multiple Opening" {
                return Ok(None);
            }
            Ok(Some(MultipleOpening {
                structure_index,
                name: text(record, "Groupname")?.to_owned(),
                openings: Vec::new(),
            }))
        })
        .collect::<Result<Vec<_>>>()?;
    for row in openings {
        let owner = usize::try_from(integer(row, "Structure ID")?)?;
        let crossing = crossings
            .get_mut(owner)
            .and_then(Option::as_mut)
            .with_context(|| {
                format!("multiple-opening row references invalid structure {owner}")
            })?;
        let opening = read_opening(row).with_context(|| {
            format!("{}: opening {}", crossing.name, crossing.openings.len() + 1)
        })?;
        crossing.openings.push(opening);
    }
    let crossings: Vec<_> = crossings.into_iter().flatten().collect();
    for crossing in &crossings {
        ensure!(
            (1..=7).contains(&crossing.openings.len()),
            "{}: expected 1 to 7 opening records, found {}",
            crossing.name,
            crossing.openings.len(),
        );
    }
    Ok(crossings)
}

fn read_opening(row: &Record) -> Result<Opening> {
    let kind = match integer(row, "Type")? {
        1 => OpeningKind::Conveyance,
        2 => OpeningKind::Culvert,
        3 => OpeningKind::Bridge,
        kind => bail!("unknown opening type {kind}"),
    };
    let limits = |end, left, right| {
        let left = floats(row, left)?;
        let right = floats(row, right)?;
        ensure!(
            left.is_finite() && right.is_finite() && left <= right,
            "{end} stagnation limits are invalid: {left}, {right}",
        );
        Ok(StagnationLimits { left, right })
    };
    Ok(Opening {
        kind,
        upstream: limits("upstream", "US Sta L", "US Sta R")?,
        downstream: limits("downstream", "DS Sta L", "DS Sta R")?,
    })
}

/// Internal station-elevation profiles of one rectangular bridge opening.
/// Both arrays hold the upstream face first and downstream face second.
#[derive(Debug)]
pub struct BridgeFaceProfiles {
    pub opening_index: usize,
    pub open: [Vec<[f32; 2]>; 2],
    pub with_piers: [Vec<[f32; 2]>; 2],
}

/// Build the rectangular bridge-face profiles from the crossing deck, piers
/// and bounding sections. The deck windows delimit the bridge faces. The
/// authored stagnation limits bound the flow split at the approach sections.
pub fn bridge_face_profiles(hdf: &GeometryHdf) -> Result<Vec<(String, Vec<BridgeFaceProfiles>)>> {
    let crossings = read_multiple_openings(hdf)?;
    if !crossings
        .iter()
        .flat_map(|crossing| &crossing.openings)
        .any(|opening| opening.kind == OpeningKind::Bridge)
    {
        return Ok(crossings
            .into_iter()
            .map(|crossing| (crossing.name, Vec::new()))
            .collect());
    }

    let file = hdf.file();
    let attributes = records(&file.dataset(ATTRIBUTES)?)?;
    let table = records(&file.dataset(&format!("{STRUCTURES}/Table Info"))?)?;
    let profiles = pairs(file, "Profile Data")?;
    let (piers, pier_data) = match file.dataset(&format!("{STRUCTURES}/Pier Attributes")) {
        Ok(dataset) => (records(&dataset)?, pairs(file, "Pier Data")?),
        Err(_) => (Vec::new(), Vec::new()),
    };
    let geometry = read_geometry(hdf)?;
    crossings
        .into_iter()
        .map(|crossing| {
            let bridges: Vec<_> = crossing
                .openings
                .iter()
                .enumerate()
                .filter(|(_, opening)| opening.kind == OpeningKind::Bridge)
                .collect();
            if bridges.is_empty() {
                return Ok((crossing.name, Vec::new()));
            }
            let row = &attributes[crossing.structure_index];
            let info = table
                .get(crossing.structure_index)
                .context("missing Table Info")?;
            let build = |face: &str, upstream: bool| {
                ensure!(
                    integer(info, &format!("{face} BR Profile (Count)"))? == 0
                        && integer(info, &format!("{face} XS Profile (Count)"))? == 0,
                    "{}: explicit {face} bridge ground profile",
                    crossing.name,
                );
                let id = format!(
                    "{}, {} ({})",
                    text(row, &format!("{face} River"))?,
                    text(row, &format!("{face} Reach"))?,
                    text(row, &format!("{face} RS"))?,
                );
                let approach = geometry
                    .sections
                    .iter()
                    .find(|s| s.id == id)
                    .with_context(|| format!("missing {face} approach {id}"))?;
                let deck = profile(&profiles, info, &format!("{face} BR Lid Profile"))?;
                let windows: Vec<_> = deck
                    .windows(4)
                    .filter_map(|points| <&[[f32; 2]; 4]>::try_from(points).ok())
                    .filter(|points| rectangular_window(points))
                    .collect();
                ensure!(
                    windows.len() == bridges.len(),
                    "{}: {face} deck has {} rectangular windows for {} bridge openings",
                    crossing.name,
                    windows.len(),
                    bridges.len(),
                );
                let mut selected = vec![Vec::new(); windows.len()];
                for pier in &piers {
                    if usize::try_from(integer(pier, "Structure ID")?)? != crossing.structure_index
                    {
                        continue;
                    }
                    let station = floats(pier, &format!("{face} Station"))?;
                    let index = windows
                        .iter()
                        .position(|p| p[1][0] < station && station < p[2][0])
                        .with_context(|| {
                            format!(
                                "{}: {face} pier at {station} is outside the bridge windows",
                                crossing.name
                            )
                        })?;
                    selected[index].push(pier);
                }
                windows
                    .into_iter()
                    .zip(selected)
                    .zip(&bridges)
                    .map(|((window, local_piers), (index, opening))| {
                        let limits = if upstream {
                            opening.upstream
                        } else {
                            opening.downstream
                        };
                        ensure!(
                            limits.left <= window[1][0] && window[2][0] <= limits.right,
                            "{}: {face} deck window is outside the limits of opening {}",
                            crossing.name,
                            index + 1,
                        );
                        rectangular_face(
                            approach,
                            window,
                            local_piers.into_iter(),
                            &pier_data,
                            face,
                        )
                    })
                    .collect::<Result<Vec<_>>>()
            };
            let upstream = build("US", true)?;
            let downstream = build("DS", false)?;
            let faces = upstream
                .into_iter()
                .zip(downstream)
                .zip(bridges)
                .map(|((us, ds), (opening_index, _))| BridgeFaceProfiles {
                    opening_index,
                    open: [us.open.points, ds.open.points],
                    with_piers: [us.section.points, ds.section.points],
                })
                .collect();
            Ok((crossing.name, faces))
        })
        .collect()
}

/// Discharge coordinates of the 7.0.2 multiple-opening free-flow grid.
///
/// The hydraulic range search supplies the maximum discharge and, when
/// present, the discharge at the 70% point. The first three nonzero points
/// use fractions of point five in both grid layouts.
pub fn free_flow_discharges(requested: u32, lower: Option<f32>, maximum: f32) -> Result<Vec<f32>> {
    ensure!(
        (8..=100).contains(&requested),
        "invalid free-flow point count"
    );
    ensure!(
        maximum.is_finite() && maximum > 0.0,
        "invalid maximum discharge"
    );
    ensure!(
        lower.is_none_or(|flow| flow.is_finite() && flow > 0.0 && flow < maximum),
        "expected two positive increasing discharges",
    );

    let count = requested as usize;
    let mut flows = vec![0.0; count];
    let (hinge, hinge_flow) = lower.map_or((count, maximum), |flow| {
        ((requested as f32 * 0.7) as usize, flow)
    });
    for (index, flow) in flows.iter_mut().enumerate().take(hinge - 1).skip(4) {
        *flow = ((index - 2) as f32 / (hinge - 3) as f32) * hinge_flow;
    }
    flows[hinge - 1] = hinge_flow;
    let fifth = flows[4];
    flows[1..4].copy_from_slice(&[fifth * 0.1, fifth * 0.25, fifth * 0.6]);

    if hinge < count {
        let upper_steps = (count - hinge) as f32;
        let upper_span = maximum - hinge_flow;
        for (index, flow) in flows[hinge..count - 1].iter_mut().enumerate() {
            *flow = ((index + 1) as f32 / upper_steps) * upper_span + hinge_flow;
        }
        flows[count - 1] = maximum;
    }
    Ok(flows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ras_commander_fast_preprocess_hdf::AttrValue::{F32, I64, Text};

    fn structure(kind: &str) -> Record {
        [
            ("Type".into(), Text(kind.into())),
            ("Groupname".into(), Text("crossing".into())),
        ]
        .into_iter()
        .collect()
    }

    fn opening(owner: i64, kind: i64, stations: [f32; 4]) -> Record {
        [
            ("Structure ID".into(), I64(owner)),
            ("Type".into(), I64(kind)),
            ("US Sta L".into(), F32(stations[0])),
            ("US Sta R".into(), F32(stations[1])),
            ("DS Sta L".into(), F32(stations[2])),
            ("DS Sta R".into(), F32(stations[3])),
        ]
        .into_iter()
        .collect()
    }

    #[test]
    fn retains_authored_opening_order_and_independent_face_limits() {
        let crossings = decode(
            &[structure("Bridge"), structure("Multiple Opening")],
            &[
                opening(1, 2, [0.0, 50.0, 1.0, 50.0]),
                opening(1, 3, [40.0, 90.0, 45.0, 95.0]),
                opening(1, 3, [85.0, 130.0, 80.0, 125.0]),
            ],
        )
        .unwrap();
        assert_eq!(crossings.len(), 1);
        let crossing = &crossings[0];
        assert_eq!(crossing.structure_index, 1);
        assert_eq!(crossing.openings[0].kind, OpeningKind::Culvert);
        assert_eq!(crossing.openings[1].kind, OpeningKind::Bridge);
        assert_eq!(
            crossing.openings[1].upstream,
            StagnationLimits {
                left: 40.0,
                right: 90.0
            }
        );
        assert_eq!(
            crossing.openings[1].downstream,
            StagnationLimits {
                left: 45.0,
                right: 95.0
            }
        );
        assert_eq!(crossing.openings[2].upstream.left, 85.0);
    }

    #[test]
    fn free_flow_grid_uses_one_or_two_linear_segments() {
        assert_eq!(
            free_flow_discharges(10, Some(40.0), 100.0).unwrap(),
            [0.0, 2.0, 5.0, 12.0, 20.0, 30.0, 40.0, 60.0, 80.0, 100.0],
        );
        assert_eq!(
            free_flow_discharges(11, None, 80.0).unwrap(),
            [
                0.0, 2.0, 5.0, 12.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0
            ],
        );
        assert!(free_flow_discharges(7, None, 100.0).is_err());
        assert!(free_flow_discharges(10, Some(40.0), 40.0).is_err());
    }

    #[test]
    fn refuses_missing_or_malformed_opening_records() {
        let structures = [structure("Multiple Opening"), structure("Bridge")];
        assert!(decode(&structures, &[]).is_err());
        assert!(decode(&structures, &[opening(1, 2, [0.0, 1.0, 0.0, 1.0])]).is_err());
        assert!(decode(&structures, &[opening(0, 99, [0.0, 1.0, 0.0, 1.0])]).is_err());
        assert!(decode(&structures, &[opening(0, 2, [1.0, 0.0, 0.0, 1.0])]).is_err());
        assert!(decode(&structures, &[opening(0, 2, [0.0, 1.0, f32::NAN, 1.0])]).is_err());
    }
}
