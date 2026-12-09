//! Authored HDF geometry for a 1D multiple-opening crossing.
//!
//! Each row is one conveyance opening, culvert opening, or bridge opening.
//! The four stations bound the search for stagnation points on the two
//! approach sections. Adjacent openings may have overlapping search limits.

use std::collections::BTreeMap;

use anyhow::{Context, Result, bail, ensure};
use ras_commander_fast_preprocess_hdf::GeometryHdf;

use crate::bridge::geometry::{
    BridgeInputs, Face, approach_transition, build_bridge, multiple_opening_windows, pairs,
    pier_face_profile, profile, rectangular_face, structure_bridge_coefficients,
};
use crate::bridge::{BridgeGeometry, Friction, SectionHydraulics, tailwaters};
use crate::culvert::{
    Barrel, PointSolve, Range, RatingRangeInputs, assign_reference_discharge, find_rating_range,
    read_group, reference_discharge_bounds, upstream_stage,
};
use crate::geometry::{Geometry, Record, floats, integer, read_geometry, records, text};
use crate::hydraulic::sum_f32;
use crate::{IneffectiveBlock, Section};

mod balance;
mod crossing;
mod culvert;
mod stagnation;

pub use balance::{
    OpeningActivation, OpeningBalance, OpeningBalanceLimits, balance_opening_flows,
    balance_opening_flows_from_trials, opening_wetting_stages, reconcile_opening_activation,
};
pub use crossing::{
    AuthoredCrossing, AuthoredOpening, BridgeOpening, CrossingEvaluator, CrossingPoint,
    CrossingSettings, CulvertOpening, CulvertOpeningRoadwayInputs, OpeningSolver,
    opening_receiving, read_authored_crossing,
};
pub use culvert::{CulvertOpeningRoadway, solve_culvert_opening};
pub use stagnation::{ApproachFace, STAGNATION_STATION_TOLERANCE, StagnationStations};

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

impl MultipleOpening {
    /// Resolve the upstream and downstream section limits for the
    /// single-active-opening partition. An outside opening extends to
    /// the corresponding surveyed section end.
    pub fn single_active_limits(
        &self,
        active: usize,
        section_extents: [StagnationLimits; 2],
    ) -> Result<[StagnationLimits; 2]> {
        let opening = self
            .openings
            .get(active)
            .context("active opening index is outside the crossing")?;
        let mut limits = [opening.upstream, opening.downstream];
        for (limits, extent) in limits.iter_mut().zip(section_extents) {
            ensure!(
                extent.left.is_finite() && extent.right.is_finite() && extent.left < extent.right,
                "invalid approach section extent"
            );
            if active == 0 {
                limits.left = extent.left;
            }
            if active + 1 == self.openings.len() {
                limits.right = extent.right;
            }
            ensure!(
                extent.left <= limits.left
                    && limits.left <= limits.right
                    && limits.right <= extent.right,
                "single-active opening limits are outside the approach section"
            );
        }
        Ok(limits)
    }

    /// Prepare the upstream and downstream approaches for a single active
    /// opening. Stations and banks remain in the surveyed reference frame.
    /// Exterior ground is ineffective and its boundary adds no wall.
    pub fn single_active_approaches(
        &self,
        active: usize,
        approaches: [&Section; 2],
    ) -> Result<[Section; 2]> {
        let [upstream, downstream] = approaches.map(|section| {
            let (first, last) = section
                .points
                .first()
                .zip(section.points.last())
                .context("missing approach section endpoints")?;
            Ok::<_, anyhow::Error>(StagnationLimits {
                left: first[0],
                right: last[0],
            })
        });
        let extents = [upstream?, downstream?];
        let limits = self.single_active_limits(active, extents)?;
        Ok(std::array::from_fn(|side| {
            stagnation::opening_section(approaches[side], extents[side], limits[side])
        }))
    }

    /// Prepare the two approaches for every opening in authored order
    /// when adjacent station limits meet on both faces. In this layout
    /// the interior stagnation stations remain fixed as discharge changes.
    pub fn fixed_partition_approaches(
        &self,
        approaches: [&Section; 2],
    ) -> Result<Vec<[Section; 2]>> {
        ensure!(
            !self.openings.is_empty()
                && self.openings.windows(2).all(|pair| {
                    pair[0].upstream.right == pair[1].upstream.left
                        && pair[0].downstream.right == pair[1].downstream.left
                }),
            "fixed partition requires adjacent opening limits to meet on both approaches"
        );
        (0..self.openings.len())
            .map(|opening| self.single_active_approaches(opening, approaches))
            .collect()
    }
}

fn opening_ineffective_limits(
    authored: &[IneffectiveBlock],
    extent: StagnationLimits,
    kept: StagnationLimits,
) -> Vec<IneffectiveBlock> {
    let outside = |left, right| IneffectiveBlock {
        left,
        right,
        elevation: f32::NAN,
        permanent: true,
    };
    // The integrator's station lookup requires disjoint blocks. Intersect
    // authored blocks with the opening before adding its exterior exclusions.
    let mut blocks = Vec::with_capacity(authored.len() + 2);
    if extent.left < kept.left {
        blocks.push(outside(extent.left, kept.left));
    }
    blocks.extend(authored.iter().filter_map(|block| {
        let left = block.left.max(kept.left);
        let right = block.right.min(kept.right);
        (left < right).then_some(IneffectiveBlock {
            left,
            right,
            ..*block
        })
    }));
    if kept.right < extent.right {
        blocks.push(outside(kept.right, extent.right));
    }
    blocks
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
    let faces = bridge_faces(hdf, &crossings, None)?;
    Ok(crossings
        .into_iter()
        .zip(faces)
        .map(|(crossing, faces)| {
            let profiles = faces
                .into_iter()
                .map(|(opening_index, [us, ds])| BridgeFaceProfiles {
                    opening_index,
                    open: [us.open.points, ds.open.points],
                    with_piers: [us.section.points, ds.section.points],
                })
                .collect();
            (crossing.name, profiles)
        })
        .collect())
}

/// The bridge candidates in one crossing, indexed in authored opening order.
pub type OpeningBridges = Vec<(usize, BridgeGeometry)>;

/// One pier face from authored geometry, with full width at each elevation.
#[derive(Debug, PartialEq)]
pub struct BridgePierFace {
    pub station: f32,
    pub width_elevations: Vec<[f32; 2]>,
}

/// Read the pier profiles for a single multiple-opening crossing in authored
/// order. Each pair contains the upstream and downstream faces. A width step
/// retains its two distinct widths at the same elevation.
pub fn read_bridge_piers_at(
    hdf: &GeometryHdf,
    structure_index: usize,
) -> Result<Vec<[BridgePierFace; 2]>> {
    ensure!(
        read_multiple_openings(hdf)?
            .iter()
            .any(|crossing| crossing.structure_index == structure_index),
        "structure is not an authored multiple-opening crossing"
    );
    let (piers, data) = bridge_pier_data(hdf)?;
    let mut profiles = Vec::new();
    for pier in &piers {
        if usize::try_from(integer(pier, "Structure ID")?)? == structure_index {
            profiles.push(decode_pier_faces(&data, pier)?);
        }
    }
    Ok(profiles)
}

fn decode_pier_faces(data: &[[f32; 2]], pier: &Record) -> Result<[BridgePierFace; 2]> {
    let read = |face| -> Result<BridgePierFace> {
        let (station, points) = pier_face_profile(data, pier, face)?;
        Ok(BridgePierFace {
            station,
            width_elevations: points.to_vec(),
        })
    };
    Ok([read("US")?, read("DS")?])
}

fn bridge_pier_data(hdf: &GeometryHdf) -> Result<(Vec<Record>, Vec<[f32; 2]>)> {
    let file = hdf.file();
    let structures = file.group(STRUCTURES)?;
    let (_, datasets) = structures.member_names()?;
    if !datasets.iter().any(|name| name == "Pier Attributes") {
        return Ok((Vec::new(), Vec::new()));
    }
    Ok((
        records(&file.dataset(&format!("{STRUCTURES}/Pier Attributes"))?)?,
        pairs(file, "Pier Data")?,
    ))
}

/// Read experimental bridge solvers directly from the multiple-opening geometry.
/// Each bridge uses its own coefficient record and face profiles, with the
/// crossing's whole approaches and roadway. The caller must partition the
/// approaches and roadway at the trial stagnation stations before balancing
/// more than one opening.
pub fn bridge_candidates(
    hdf: &GeometryHdf,
    friction: Friction,
) -> Result<Vec<(String, OpeningBridges)>> {
    build_opening_bridges(hdf, friction, read_multiple_openings(hdf)?)
}

/// Read experimental bridge candidates for a single authored crossing.
pub fn bridge_candidates_at(
    hdf: &GeometryHdf,
    friction: Friction,
    structure_index: usize,
) -> Result<OpeningBridges> {
    let (_, bridges) =
        build_opening_bridges(hdf, friction, vec![crossing_at(hdf, structure_index)?])?
            .pop()
            .context("bridge candidates for the selected crossing are missing")?;
    Ok(bridges)
}

/// Read experimental bridge candidates with opening-local approach masks.
///
/// Standard Step and Momentum evaluate the four working sections directly.
/// The authored masks stay fixed for the replay. The caller still supplies
/// the receiving state and handles the shared roadway, discharge allocation,
/// and recovery of the headwater in the whole upstream section.
pub fn direct_masked_bridge_candidates_at(
    hdf: &GeometryHdf,
    friction: Friction,
    structure_index: usize,
) -> Result<OpeningBridges> {
    let crossing = crossing_at(hdf, structure_index)?;
    let (_, bridges) = build_opening_bridges(hdf, friction, vec![crossing.clone()])?
        .pop()
        .context("bridge candidates for the selected crossing are missing")?;
    bridges
        .into_iter()
        .map(|(index, bridge)| {
            let sections = bridge.sections();
            let approaches =
                crossing.single_active_approaches(index, [&sections[3], &sections[0]])?;
            Ok((index, bridge.with_direct_opening_approaches(approaches)?))
        })
        .collect()
}

fn crossing_at(hdf: &GeometryHdf, structure_index: usize) -> Result<MultipleOpening> {
    read_multiple_openings(hdf)?
        .into_iter()
        .find(|crossing| crossing.structure_index == structure_index)
        .context("structure is not an authored multiple-opening crossing")
}

fn build_opening_bridges(
    hdf: &GeometryHdf,
    friction: Friction,
    crossings: Vec<MultipleOpening>,
) -> Result<Vec<(String, OpeningBridges)>> {
    if !has_bridge(&crossings) {
        return Ok(crossings
            .into_iter()
            .map(|c| (c.name, Vec::new()))
            .collect());
    }
    let file = hdf.file();
    let geometry = read_geometry(hdf)?;
    let attributes = records(&file.dataset(ATTRIBUTES)?)?;
    let table_info = records(&file.dataset(&format!("{STRUCTURES}/Table Info"))?)?;
    let profiles = pairs(file, "Profile Data")?;
    let coefficients =
        records(&file.dataset(&format!("{STRUCTURES}/Bridge Coefficient Attributes"))?)?;
    let section_attributes = records(&file.dataset("Geometry/Cross Sections/Attributes")?)?;
    ensure!(
        section_attributes.len() == geometry.sections.len(),
        "cross-section attribute length mismatch"
    );
    let faces = bridge_faces(hdf, &crossings, Some(&geometry))?;

    crossings
        .into_iter()
        .zip(faces)
        .map(|(crossing, faces)| {
            let row = &attributes[crossing.structure_index];
            let coefficients =
                structure_bridge_coefficients(&coefficients, crossing.structure_index);
            ensure!(
                coefficients.len() == faces.len(),
                "{}: expected one coefficient record per bridge opening",
                crossing.name
            );
            if faces.is_empty() {
                return Ok((crossing.name, Vec::new()));
            }
            let info = table_info
                .get(crossing.structure_index)
                .context("missing Table Info")?;
            let approach = |face| approach_index(&geometry, row, face);
            let [ds, us] = [approach("DS")?, approach("US")?];
            let transitions = [
                approach_transition(&section_attributes[ds])?,
                approach_transition(&section_attributes[us])?,
            ];
            let roadway = [
                profile(&profiles, info, "DS BR Weir Profile")?,
                profile(&profiles, info, "US BR Weir Profile")?,
            ];
            let bridges = faces
                .into_iter()
                .zip(coefficients)
                .map(|((index, [us_face, ds_face]), c)| {
                    let bridge = build_bridge(BridgeInputs {
                        structure: row,
                        coefficients: c,
                        approaches: [geometry.sections[ds].clone(), geometry.sections[us].clone()],
                        faces: [ds_face, us_face],
                        transitions,
                        roadway,
                        upstream_lid: None,
                        friction,
                    })
                    .with_context(|| format!("{}: bridge opening {}", crossing.name, index + 1))?;
                    Ok((index, bridge))
                })
                .collect::<Result<_>>()?;
            Ok((crossing.name, bridges))
        })
        .collect()
}

type IndexedFaces = (usize, [Face; 2]);

fn has_bridge(crossings: &[MultipleOpening]) -> bool {
    crossings
        .iter()
        .flat_map(|crossing| &crossing.openings)
        .any(|opening| opening.kind == OpeningKind::Bridge)
}

fn approach_index(geometry: &Geometry, row: &Record, face: &str) -> Result<usize> {
    let id = format!(
        "{}, {} ({})",
        text(row, &format!("{face} River"))?,
        text(row, &format!("{face} Reach"))?,
        text(row, &format!("{face} RS"))?,
    );
    geometry
        .sections
        .iter()
        .position(|section| section.id == id)
        .with_context(|| format!("missing {face} approach {id}"))
}

fn bridge_faces(
    hdf: &GeometryHdf,
    crossings: &[MultipleOpening],
    geometry: Option<&Geometry>,
) -> Result<Vec<Vec<IndexedFaces>>> {
    if !has_bridge(crossings) {
        return Ok(crossings.iter().map(|_| Vec::new()).collect());
    }

    let file = hdf.file();
    let attributes = records(&file.dataset(ATTRIBUTES)?)?;
    let table = records(&file.dataset(&format!("{STRUCTURES}/Table Info"))?)?;
    let profiles = pairs(file, "Profile Data")?;
    let (piers, pier_data) = bridge_pier_data(hdf)?;
    let loaded;
    let geometry = match geometry {
        Some(geometry) => geometry,
        None => {
            loaded = read_geometry(hdf)?;
            &loaded
        }
    };
    crossings
        .iter()
        .map(|crossing| {
            let bridges: Vec<_> = crossing
                .openings
                .iter()
                .enumerate()
                .filter(|(_, opening)| opening.kind == OpeningKind::Bridge)
                .collect();
            if bridges.is_empty() {
                return Ok(Vec::new());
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
                let approach = &geometry.sections[approach_index(geometry, row, face)?];
                let deck = profile(&profiles, info, &format!("{face} BR Lid Profile"))?;
                let windows = multiple_opening_windows(&approach.points, deck, bridges.len())
                    .with_context(|| format!("{}: {face} bridge lid", crossing.name))?;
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
                            &window,
                            local_piers.into_iter(),
                            &pier_data,
                            face,
                        )
                    })
                    .collect::<Result<Vec<_>>>()
            };
            let upstream = build("US", true)?;
            let downstream = build("DS", false)?;
            Ok(upstream
                .into_iter()
                .zip(downstream)
                .zip(bridges)
                .map(|((us, ds), (index, _))| (index, [us, ds]))
                .collect())
        })
        .collect()
}

/// Estimate the initial opening flows from the wetted areas on the upstream
/// face of each opening. The stage is the common projected water surface;
/// bridge openings are capped at the soffit and culvert groups at their crowns.
/// Flows are returned in the authored opening order.
pub fn initial_flow_distribution(
    hdf: &GeometryHdf,
    stage: f32,
    discharge: f32,
) -> Result<Vec<(String, Vec<f32>)>> {
    ensure!(stage.is_finite(), "projected stage must be finite");
    ensure!(
        discharge.is_finite() && discharge >= 0.0,
        "discharge must be finite and nonnegative"
    );
    let crossings = read_multiple_openings(hdf)?;
    if crossings.is_empty() {
        return Ok(Vec::new());
    }
    ensure!(
        hdf.root_attributes()?.is_us_customary() == Some(true),
        "multiple-opening flow initialization requires US customary units"
    );
    let mut groups: BTreeMap<usize, Vec<Record>> = BTreeMap::new();
    if crossings
        .iter()
        .flat_map(|crossing| &crossing.openings)
        .any(|opening| opening.kind == OpeningKind::Culvert)
    {
        let dataset = hdf
            .file()
            .dataset(&format!("{STRUCTURES}/Culvert Groups/Attributes"))?;
        for row in records(&dataset)? {
            let index = usize::try_from(integer(&row, "Structure ID")?)?;
            groups.entry(index).or_default().push(row);
        }
    }

    let faces = bridge_faces(hdf, &crossings, None)?;
    crossings
        .into_iter()
        .zip(faces)
        .map(|(crossing, faces)| {
            let mut areas = vec![0.0; crossing.openings.len()];
            for (index, [mut us, _]) in faces {
                // Opening area is geometric. Use the entire face as one
                // subsection even when both approach banks lie outside it.
                let points = &us.section.points;
                us.section.banks = [points[0][0], points[points.len() - 1][0]];
                let row = crate::bridge::section_row(&us.section, stage.min(us.soffit))?;
                areas[index] = sum_f32(row[4..7].iter().copied());
            }
            let mut culverts = groups
                .remove(&crossing.structure_index)
                .unwrap_or_default()
                .into_iter();
            for (area, opening) in areas.iter_mut().zip(&crossing.openings) {
                match opening.kind {
                    OpeningKind::Bridge => {}
                    OpeningKind::Culvert => {
                        let row = culverts.next().context("missing authored culvert group")?;
                        let (group, _) = read_group(&row, &[])?;
                        let depth = stage - group.run.inlet_invert;
                        *area = culvert_wetting_area(&group.run.barrel, depth, group.barrels);
                    }
                    OpeningKind::Conveyance => {
                        bail!(
                            "{}: conveyance opening area is not implemented",
                            crossing.name
                        );
                    }
                }
            }
            ensure!(
                culverts.next().is_none(),
                "{}: extra culvert groups",
                crossing.name
            );
            let split = if crossing
                .openings
                .iter()
                .all(|o| o.kind == OpeningKind::Culvert)
            {
                split_culvert_wetting_flows(&areas, discharge)
            } else {
                split_by_area(&areas, discharge)
            };
            let flows = split.with_context(|| crossing.name.clone())?;
            Ok((crossing.name, flows))
        })
        .collect()
}

fn split_by_area(areas: &[f32], discharge: f32) -> Result<Vec<f32>> {
    if discharge == 0.0 {
        return Ok(vec![0.0; areas.len()]);
    }
    let total = sum_f32(areas.iter().copied());
    ensure!(total.is_finite() && total > 0.0, "no wetted opening area");
    Ok(areas
        .iter()
        .map(|area| (area / total) * discharge)
        .collect())
}

fn culvert_wetting_area(barrel: &Barrel, depth: f32, count: u32) -> f32 {
    if depth <= 0.0 {
        return 0.0;
    }
    let area = barrel.at(depth.min(barrel.rise())).area;
    // Each barrel contributes in order, with one rounding after each addition.
    sum_f32(std::iter::repeat_n(area, count as usize))
}

/// The culvert-only trial uses a common velocity through the inlet areas.
/// If the wet area or a positive trial flow is too small, seed all groups
/// equally so the balance can evaluate a valid split.
fn split_culvert_wetting_flows(areas: &[f32], discharge: f32) -> Result<Vec<f32>> {
    let total_area = sum_f32(areas.iter().copied());
    ensure!(
        !areas.is_empty() && total_area.is_finite(),
        "invalid culvert inlet areas"
    );
    if total_area > 0.01 {
        let velocity = discharge / total_area;
        let flows: Vec<_> = areas.iter().map(|area| area * velocity).collect();
        if flows.iter().all(|&flow| flow == 0.0 || flow >= 0.015) {
            return Ok(flows);
        }
    }
    Ok(vec![discharge / areas.len() as f32; areas.len()])
}

/// Allocate the residual discharge in a trial split. The reference opening's
/// input retains its previous trial flow. Other openings supply their
/// updated, bounded discharges, with zero for dry openings.
pub fn rebalance_opening_discharge(
    provisional: &[f32],
    reference: usize,
    total: f32,
    iteration: usize,
    reference_limits: [f32; 2],
    active_count_changed: bool,
) -> Result<Vec<f32>> {
    let [lower, upper] = reference_limits;
    ensure!(
        reference < provisional.len()
            && total.is_finite()
            && total > 0.0
            && provisional.iter().all(|flow| (0.0..=total).contains(flow))
            && 0.0 <= lower
            && lower <= upper
            && upper <= total,
        "invalid multiple-opening trial discharges"
    );
    let bounds = reference_discharge_bounds(
        provisional[reference],
        iteration,
        reference_limits,
        active_count_changed,
    );
    let other_total = sum_f32(
        provisional
            .iter()
            .enumerate()
            .filter_map(|(index, &flow)| (index != reference).then_some(flow)),
    );
    let mut adjusted = provisional.to_vec();
    assign_reference_discharge(&mut adjusted, reference, total, other_total, bounds);
    ensure!(
        adjusted.iter().all(|flow| (0.0..=total).contains(flow)),
        "unbalanced multiple-opening trial discharges"
    );
    Ok(adjusted)
}

/// Upstream headwater of the entire approach section for a settled opening split.
/// Inputs are pairs of opening discharge and upstream energy.
pub fn flow_weighted_headwater(
    upstream: &SectionHydraulics<'_>,
    openings: &[(f32, f32)],
) -> Result<f32> {
    ensure!(
        openings
            .iter()
            .all(|&(flow, energy)| flow.is_finite() && flow >= 0.0 && energy.is_finite()),
        "invalid opening discharge or upstream energy"
    );
    let flow = sum_f32(openings.iter().map(|&(flow, _)| flow));
    ensure!(
        flow.is_finite() && flow > 0.0,
        "no flow through the crossing"
    );
    let energy = sum_f32(openings.iter().map(|&(q, e)| q * e)) / flow;
    ensure!(energy.is_finite(), "invalid flow-weighted energy");
    Ok(upstream_stage(upstream, energy, flow)?.0)
}

/// Search the free-flow range with a combined crossing point solver.
///
/// The trial seeds use the combined opening area and the roadway discharge.
/// The callback must evaluate all openings at each discharge and return the
/// crossing's headwater and upstream energy. The authored maximum discharge
/// is not used by this search.
pub fn search_combined_range(
    hw_max: f32,
    lower_energy: Option<f32>,
    opening_area: f32,
    roadway_flow: impl FnMut(f32) -> Result<f32>,
    solve: impl FnMut(f32) -> Result<PointSolve>,
) -> Result<Range> {
    ensure!(
        hw_max.is_finite()
            && lower_energy.is_none_or(f32::is_finite)
            && opening_area.is_finite()
            && opening_area >= 0.0,
        "invalid multiple-opening range inputs"
    );
    find_rating_range(
        RatingRangeInputs {
            hw_max,
            lower_energy,
            authored_maximum: None,
            opening_area,
        },
        roadway_flow,
        solve,
    )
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

/// Generate the stored prefix of an experimental multiple-opening free-flow
/// curve. The requested point count defines the discharge grid. A sample at
/// or above the headwater limit ends the curve before that sample is stored.
/// After sampling, flatten headwater dips in the retained prefix.
pub fn sample_free_flow(
    requested: u32,
    lower: Option<f32>,
    maximum_flow: f32,
    zero_flow_headwater: f32,
    maximum_headwater: f32,
    mut headwater: impl FnMut(f32) -> Result<f32>,
) -> Result<Vec<[f32; 2]>> {
    ensure!(
        zero_flow_headwater.is_finite() && maximum_headwater.is_finite(),
        "invalid multiple-opening headwater limits"
    );
    let flows = free_flow_discharges(requested, lower, maximum_flow)?;
    let mut stages = Vec::with_capacity(flows.len());
    stages.push(zero_flow_headwater);
    for &flow in flows.iter().skip(1) {
        let stage = headwater(flow)?;
        ensure!(stage.is_finite(), "invalid multiple-opening headwater");
        if stage >= maximum_headwater {
            break;
        }
        stages.push(stage);
    }
    crate::bridge::cleanup_headwater(&mut stages);
    Ok(flows
        .into_iter()
        .zip(stages)
        .map(|(flow, stage)| [flow, stage])
        .collect())
}

/// Sample one experimental multiple-opening submerged curve on its supplied
/// positive-discharge grid. The first stored row is the zero-flow tailwater.
/// Each following headwater is at least 0.01 ft above the preceding stored row.
pub fn sample_submerged_curve(
    tailwater: f32,
    discharges: &[f32],
    mut headwater: impl FnMut(f32) -> Result<f32>,
) -> Result<Vec<[f32; 2]>> {
    ensure!(tailwater.is_finite(), "invalid multiple-opening tailwater");
    let mut curve = Vec::with_capacity(discharges.len() + 1);
    let mut previous = tailwater;
    curve.push([0.0, previous]);
    for &flow in discharges {
        ensure!(
            flow.is_finite() && flow > 0.0,
            "invalid multiple-opening submerged discharge"
        );
        let stage = headwater(flow)?;
        ensure!(stage.is_finite(), "invalid multiple-opening headwater");
        previous = stage.max(previous + 0.01_f32);
        curve.push([flow, previous]);
    }
    Ok(curve)
}

/// Submerged-curve tailwaters when the authored tailwater limit is unset.
/// The lower endpoint is halfway from the downstream bed plus 0.01 ft to
/// critical stage at the first nonzero free-flow discharge. The upper
/// endpoint is 0.5 ft below the final free-flow headwater.
pub fn default_submerged_tailwaters(
    downstream: &SectionHydraulics<'_>,
    first_discharge: f32,
    last_headwater: f32,
    count: u32,
) -> Result<Vec<f32>> {
    ensure!(
        first_discharge.is_finite() && first_discharge > 0.0 && count > 0,
        "invalid submerged grid request"
    );
    let critical = downstream.critical(first_discharge, 0.01).stage;
    submerged_tailwater_requests(
        downstream.section().invert(),
        critical,
        last_headwater,
        count,
    )
}

/// Stored zero-flow stages for the submerged curves, using the receiving stage
/// from the first nonzero free-flow solve. The hydraulic solves use the uniform
/// tailwater requests. The table raises the zero-flow stages to the crossing's
/// minimum headwater and keeps adjacent labels at least 0.01 ft apart.
pub fn submerged_tailwater_labels(
    downstream_bed: f32,
    first_receiving_stage: f32,
    minimum_headwater: f32,
    last_headwater: f32,
    count: u32,
) -> Result<Vec<f32>> {
    ensure!(minimum_headwater.is_finite(), "invalid minimum headwater");
    let mut stages =
        submerged_tailwater_requests(downstream_bed, first_receiving_stage, last_headwater, count)?;
    let mut previous = f32::NEG_INFINITY;
    for stage in &mut stages {
        *stage = stage.max(minimum_headwater).max(previous + 0.01);
        previous = *stage;
    }
    Ok(stages)
}

fn submerged_tailwater_requests(
    downstream_bed: f32,
    first_receiving_stage: f32,
    last_headwater: f32,
    count: u32,
) -> Result<Vec<f32>> {
    let bed = downstream_bed + 0.01;
    let lower = 0.5 * (first_receiving_stage - bed) + bed;
    let upper = last_headwater - 0.5;
    ensure!(
        count > 0 && lower.is_finite() && upper.is_finite() && upper > lower,
        "invalid submerged tailwater range"
    );
    Ok(tailwaters(lower, upper, count))
}

#[cfg(test)]
mod tests {
    use super::*;
    use ras_commander_fast_preprocess_hdf::AttrValue::{F32, I64, Text};

    /// A flat rectangular approach of the given width with uniform roughness.
    pub(crate) fn flat_section(width: f32, bed: f32) -> Section {
        Section {
            id: "approach".into(),
            reach: ["River".into(), "Reach".into()],
            rs: "1".into(),
            points: vec![[0.0, bed], [width, bed]],
            manning: vec![[0.0, 0.03]],
            banks: [0.0, width],
            flow_slices: [1; 3],
            levees: [None; 2],
            grid: crate::ElevationGrid {
                start: bed,
                increment: 1.0,
                count: 10,
            },
            lengths: [100.0; 3],
            ineffective: Vec::new(),
            obstructions: Vec::new(),
            unsupported: Vec::new(),
            manning_irregular: None,
            pilot: None,
            inline_auxiliary: false,
            lid: None,
            walls_above_both_ends: false,
        }
    }

    fn section_from(
        id: &str,
        points: &[f32],
        manning: &[[f32; 2]],
        banks: [f32; 2],
        ineffective: &[[f32; 3]],
    ) -> Section {
        let mut section = flat_section(1.0, 0.0);
        section.id = id.into();
        section.points = points.as_chunks::<2>().0.to_vec();
        section.manning = manning.to_vec();
        section.banks = banks;
        section.ineffective = ineffective
            .iter()
            .map(|&[left, right, elevation]| IneffectiveBlock {
                left,
                right,
                elevation,
                permanent: false,
            })
            .collect();
        section
    }

    /// Kentwood `MULTOPEN.g02` (HEC-RAS 7.0.1 authored text): the opening
    /// records of `Beaver Creek, Kentwood (5.4)` in authored order.
    pub(crate) fn kentwood_crossing() -> MultipleOpening {
        let opening = |kind, s: [f32; 4]| Opening {
            kind,
            upstream: StagnationLimits {
                left: s[0],
                right: s[1],
            },
            downstream: StagnationLimits {
                left: s[2],
                right: s[3],
            },
        };
        MultipleOpening {
            structure_index: 0,
            name: "Beaver Creek, Kentwood (5.4)".into(),
            openings: vec![
                opening(OpeningKind::Culvert, [0.0, 390.0, 0.0, 390.0]),
                opening(OpeningKind::Bridge, [310.0, 880.0, 310.0, 880.0]),
                opening(OpeningKind::Bridge, [700.0, 1850.0, 700.0, 1824.0]),
            ],
        }
    }

    /// Kentwood upstream approach, RS 5.41 (authored station-elevation,
    /// roughness, banks and ineffective areas).
    pub(crate) fn kentwood_upstream() -> Section {
        #[rustfmt::skip]
        let points = [
            0.0, 217.55, 12.0, 216.05, 39.5, 214.32, 76.4, 213.13, 161.5, 211.17,
            180.4, 211.04, 244.8, 211.13, 315.2, 212.0, 355.0, 212.5, 450.0, 213.4,
            456.6, 212.9, 459.8, 211.6, 466.4, 210.1, 469.7, 209.3, 476.2, 208.9,
            479.5, 208.6, 486.1, 208.7, 489.4, 207.9, 495.9, 208.8, 499.2, 208.6,
            505.8, 207.8, 509.1, 207.6, 515.6, 206.9, 518.9, 204.3, 525.5, 203.6,
            528.7, 203.4, 535.3, 203.1, 538.6, 202.9, 545.1, 203.0, 548.4, 202.7,
            555.0, 203.1, 561.6, 204.4, 564.8, 203.8, 571.4, 203.0, 574.7, 202.9,
            581.2, 203.6, 584.5, 204.0, 591.1, 204.7, 594.4, 205.8, 600.9, 206.5,
            604.2, 207.5, 610.8, 208.0, 614.1, 208.7, 620.6, 209.0, 623.9, 209.3,
            630.5, 209.6, 633.7, 211.3, 640.3, 212.2, 643.6, 213.1, 647.0, 213.5,
            670.0, 212.0, 748.0, 213.0, 814.0, 213.4, 886.0, 213.1, 958.0, 213.1,
            1011.0, 212.3, 1083.0, 211.6, 1161.0, 211.6, 1240.0, 212.9, 1326.0, 213.5,
            1375.0, 214.0, 1444.0, 213.9, 1552.0, 214.3, 1660.0, 215.0, 1847.0, 216.0,
            1850.0, 220.5,
        ];
        section_from(
            "Beaver Creek, Kentwood (5.41)",
            &points,
            &[[0.0, 0.15], [450.0, 0.04], [647.0, 0.06], [1375.0, 0.15]],
            [450.0, 647.0],
            &[
                [0.0, 177.0, 216.4],
                [303.0, 420.0, 216.4],
                [677.0, 930.0, 216.4],
                [1270.0, 1850.0, 216.4],
            ],
        )
    }

    /// Kentwood downstream approach, RS 5.39. The last authored ineffective
    /// area (1270-1850) is clipped to the section end at 1824.
    pub(crate) fn kentwood_downstream() -> Section {
        #[rustfmt::skip]
        let points = [
            0.0, 216.8, 89.0, 213.6, 210.0, 211.2, 285.0, 210.8, 367.0, 211.9,
            443.0, 210.8, 450.0, 213.4, 456.6, 212.9, 459.8, 211.6, 466.4, 210.1,
            469.7, 209.3, 476.2, 208.9, 479.5, 208.6, 486.1, 208.7, 489.4, 207.9,
            495.9, 208.8, 499.2, 208.6, 505.8, 207.8, 509.1, 207.6, 515.6, 206.9,
            518.9, 204.3, 525.5, 203.6, 528.7, 203.4, 535.3, 203.1, 538.6, 202.9,
            545.1, 203.0, 548.4, 202.7, 555.0, 203.1, 561.6, 204.4, 564.8, 203.8,
            571.4, 203.0, 574.7, 202.9, 581.2, 203.6, 584.5, 204.0, 591.1, 204.7,
            594.4, 205.8, 600.9, 206.5, 604.2, 207.5, 610.8, 208.0, 614.1, 208.7,
            620.6, 209.0, 623.9, 209.3, 630.5, 209.6, 633.7, 211.3, 640.3, 212.2,
            643.6, 213.1, 647.0, 213.5, 692.0, 211.9, 824.0, 212.8, 896.0, 213.3,
            961.0, 213.2, 1040.0, 212.0, 1093.0, 211.7, 1116.0, 210.0, 1243.0, 211.1,
            1309.0, 210.2, 1371.0, 211.5, 1421.0, 211.7, 1486.0, 213.3, 1558.0, 213.7,
            1660.0, 214.7, 1723.0, 215.4, 1824.0, 217.1,
        ];
        section_from(
            "Beaver Creek, Kentwood (5.39)",
            &points,
            &[
                [0.0, 0.15],
                [450.0, 0.04],
                [647.0, 0.2],
                [824.0, 0.06],
                [1371.0, 0.2],
            ],
            [450.0, 647.0],
            &[
                [0.0, 177.0, 216.0],
                [303.0, 420.0, 216.0],
                [677.0, 930.0, 216.0],
                [1270.0, 1824.0, 216.0],
            ],
        )
    }

    #[test]
    fn free_flow_flattens_dips_after_applying_the_headwater_cutoff() -> Result<()> {
        let mut samples = [10.0, 9.5, 9.75, 11.0, 10.75, 12.0].into_iter();
        let curve = sample_free_flow(8, None, 90.0, 9.0, 12.0, |_| {
            samples.next().context("sampled above the cutoff")
        })?;
        let flows = free_flow_discharges(8, None, 90.0)?;
        let expected = [9.0, 10.0, 10.0, 10.0, 11.0, 11.0];
        assert_eq!(
            curve,
            flows
                .into_iter()
                .zip(expected)
                .map(|(q, z)| [q, z])
                .collect::<Vec<_>>(),
        );
        Ok(())
    }

    #[test]
    fn submerged_curve_spaces_each_headwater_from_the_stored_row() -> Result<()> {
        let discharges = [1.0, 1.0, 3.0, 4.0];
        let mut stages = [-0.1, -0.1, 1.0, 1.0].into_iter();
        let curve = sample_submerged_curve(-0.01, &discharges, |_| {
            Ok(stages.next().expect("one solve at each positive discharge"))
        })?;
        assert_eq!(
            curve,
            [
                [0.0, -0.01],
                [1.0, 0.0],
                [1.0, 0.01],
                [3.0, 1.0],
                [4.0, 1.01]
            ]
        );
        assert_eq!(curve[1][1].to_bits(), 0.0_f32.to_bits());
        Ok(())
    }

    #[test]
    fn submerged_labels_floor_only_the_stored_zero_flow_points() -> Result<()> {
        let requests = submerged_tailwater_requests(10.0, 10.99, 14.5, 7)?;
        assert_eq!(requests, [11.0, 11.5, 12.0, 12.5, 13.0, 13.5, 14.0]);
        let labels = submerged_tailwater_labels(10.0, 10.99, 12.0, 14.5, 7)?;
        let next = 12.0f32 + 0.01;
        assert_eq!(labels, [12.0, next, next + 0.01, 12.5, 13.0, 13.5, 14.0]);
        assert_eq!(
            submerged_tailwater_labels(10.0, 10.99, 10.75, 14.5, 7)?,
            requests
        );
        assert!(submerged_tailwater_labels(10.0, 10.99, 12.0, 14.5, 0).is_err());
        Ok(())
    }

    #[test]
    fn culvert_wetting_area_accumulates_barrels_in_binary32() -> Result<()> {
        let barrel = Barrel::new(crate::culvert::Shape::Box, 1.0, 1.0)?;
        assert_eq!(culvert_wetting_area(&barrel, 0.1, 7), 0.70000005);
        assert_eq!(culvert_wetting_area(&barrel, 1.5, 7), 7.0);
        assert_eq!(culvert_wetting_area(&barrel, 0.0, 7), 0.0);
        Ok(())
    }

    #[test]
    fn culvert_wetting_seed_multiplies_by_common_velocity() -> Result<()> {
        let flows = split_culvert_wetting_flows(&[1.0, 2.0], 100.0)?;
        assert_eq!(flows, [100.0f32 / 3.0, 2.0 * (100.0f32 / 3.0)]);
        assert_ne!(flows, split_by_area(&[1.0, 2.0], 100.0)?);
        assert_eq!(split_culvert_wetting_flows(&[0.0, 2.0], 10.0)?, [0.0, 10.0]);
        assert_eq!(
            split_culvert_wetting_flows(&[0.005, 0.0], 10.0)?,
            [5.0, 5.0]
        );
        assert_eq!(split_culvert_wetting_flows(&[0.001, 1.0], 1.0)?, [0.5, 0.5]);
        assert_eq!(
            split_culvert_wetting_flows(&[0.015, 0.985], 1.0)?,
            [0.015, 0.985]
        );
        Ok(())
    }

    #[test]
    fn reads_independent_pier_faces_with_a_variable_width() -> Result<()> {
        let record = [
            ("US Station".into(), F32(30.0)),
            ("US Profile (Index)".into(), I64(2)),
            ("US Profile (Count)".into(), I64(4)),
            ("DS Station".into(), F32(31.0)),
            ("DS Profile (Index)".into(), I64(0)),
            ("DS Profile (Count)".into(), I64(2)),
        ]
        .into_iter()
        .collect();
        let mut data = [
            [2.0, 0.0],
            [2.0, 10.0],
            [2.0, 0.0],
            [2.0, 4.0],
            [6.0, 4.0],
            [6.0, 10.0],
        ];
        let [upstream, downstream] = decode_pier_faces(&data, &record)?;
        assert_eq!(upstream.station, 30.0);
        assert_eq!(upstream.width_elevations, data[2..]);
        assert_eq!(downstream.station, 31.0);
        assert_eq!(downstream.width_elevations, data[..2]);
        data[4][1] = 3.0;
        assert!(decode_pier_faces(&data, &record).is_err());
        Ok(())
    }

    #[test]
    fn decodes_flat_lid_panels_separated_by_missing_elevations() -> Result<()> {
        let ground = [[0.0, 5.0], [10.0, 5.0]];
        let lid = [
            [1.0, 9.0],
            [3.0, 9.0],
            [3.0, f32::NAN],
            [6.0, f32::NAN],
            [6.0, 8.0],
            [9.0, 8.0],
        ];
        let windows = multiple_opening_windows(&ground, &lid, 2)?;
        assert_eq!(
            windows,
            [
                [[1.0, 5.0], [1.0, 9.0], [3.0, 9.0], [3.0, 5.0]],
                [[6.0, 5.0], [6.0, 8.0], [9.0, 8.0], [9.0, 5.0]],
            ]
        );
        Ok(())
    }

    #[test]
    fn a_headwater_limit_trims_the_requested_free_flow_grid() -> Result<()> {
        let grid = free_flow_discharges(50, Some(500.0), 1000.0)?;
        let shortened = sample_free_flow(50, Some(500.0), 1000.0, 200.0, 210.0, |flow| {
            Ok(if flow < 1000.0 { 205.0 } else { 210.0 })
        })?;
        assert_eq!(shortened.len(), 49);
        for (point, flow) in shortened.iter().zip(grid) {
            assert_eq!(point[0].to_bits(), flow.to_bits());
        }
        Ok(())
    }

    #[test]
    fn bridge_coefficients_follow_the_opening_order_within_a_structure() {
        let rows = [(1, 6), (0, 2), (1, 0), (0, 1)].map(|(owner, method)| {
            [
                ("Structure ID".into(), I64(owner)),
                ("Method".into(), I64(method)),
            ]
            .into_iter()
            .collect()
        });
        let methods = |owner| {
            structure_bridge_coefficients(&rows, owner)
                .into_iter()
                .map(|row| integer(row, "Method").unwrap())
                .collect::<Vec<_>>()
        };
        assert_eq!(methods(0), [2, 1]);
        assert_eq!(methods(1), [6, 0]);
        assert!(methods(2).is_empty());
    }

    #[test]
    fn initial_split_assigns_zero_to_dry_openings() {
        assert_eq!(
            split_by_area(&[0.0, 3.0, 1.0], 120.0).unwrap(),
            vec![0.0, 90.0, 30.0],
        );
        assert!(split_by_area(&[0.0, 0.0], 120.0).is_err());
        assert_eq!(split_by_area(&[0.0, 0.0], 0.0).unwrap(), vec![0.0, 0.0]);
    }

    #[test]
    fn trial_split_recomputes_the_residual_after_redistribution() {
        let cases = [
            ([50.0, 25.0, 25.0, 0.0], 0, false, [50.0, 25.0, 25.0, 0.0]),
            ([10.0, 25.0, 25.0, 0.0], 9, false, [87.0, 6.5, 6.5, 0.0]),
            ([10.0, 25.0, 25.0, 0.0], 9, true, [80.5, 9.75, 9.75, 0.0]),
            ([20.0, 50.0, 50.0, 0.0], 0, false, [90.0, 5.0, 5.0, 0.0]),
        ];
        for (flows, iteration, changed, expected) in cases {
            assert_eq!(
                rebalance_opening_discharge(&flows, 0, 100.0, iteration, [0.0, 100.0], changed)
                    .unwrap(),
                expected,
            );
        }
    }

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
    fn single_active_partition_uses_survey_ends_only_on_the_outside() -> Result<()> {
        let limits = |left, right| StagnationLimits { left, right };
        let mut crossings = decode(
            &[structure("Multiple Opening")],
            &[
                opening(0, 2, [10.0, 30.0, 12.0, 32.0]),
                opening(0, 3, [30.0, 60.0, 36.0, 66.0]),
                opening(0, 2, [60.0, 80.0, 64.0, 84.0]),
            ],
        )?;
        let crossing = &mut crossings[0];
        let extents = [limits(0.0, 100.0), limits(2.0, 120.0)];
        assert_eq!(
            crossing.single_active_limits(0, extents)?,
            [limits(0.0, 30.0), limits(2.0, 32.0)]
        );
        assert_eq!(
            crossing.single_active_limits(1, extents)?,
            [limits(30.0, 60.0), limits(36.0, 66.0)]
        );
        assert_eq!(
            crossing.single_active_limits(2, extents)?,
            [limits(60.0, 100.0), limits(64.0, 120.0)]
        );
        assert!(crossing.single_active_limits(3, extents).is_err());
        crossing.openings.truncate(1);
        assert_eq!(crossing.single_active_limits(0, extents)?, extents);
        Ok(())
    }

    #[test]
    fn fixed_partition_uses_independent_shared_stations_on_each_face() -> Result<()> {
        let mut crossing = decode(
            &[structure("Multiple Opening")],
            &[
                opening(0, 2, [10.0, 45.0, 12.0, 55.0]),
                opening(0, 2, [45.0, 80.0, 55.0, 85.0]),
            ],
        )?
        .remove(0);
        let section = Section {
            id: "approach".into(),
            reach: ["River".into(), "Reach".into()],
            rs: "1".into(),
            points: vec![[0.0, 0.0], [100.0, 0.0]],
            manning: vec![[0.0, 0.03]],
            banks: [0.0, 100.0],
            flow_slices: [1; 3],
            levees: [None; 2],
            grid: crate::ElevationGrid {
                start: 0.0,
                increment: 1.0,
                count: 10,
            },
            lengths: [100.0; 3],
            ineffective: Vec::new(),
            obstructions: Vec::new(),
            unsupported: Vec::new(),
            manning_irregular: None,
            pilot: None,
            inline_auxiliary: false,
            lid: None,
            walls_above_both_ends: false,
        };
        let approaches = [&section, &section];
        let partitions = crossing.fixed_partition_approaches(approaches)?;
        assert_eq!(partitions.len(), 2);
        for (face, interior) in [45.0, 55.0].into_iter().enumerate() {
            let [left, right] = [&partitions[0][face], &partitions[1][face]];
            assert_eq!(left.points, section.points);
            assert_eq!(right.points, section.points);
            assert_eq!(left.ineffective.len(), 1);
            assert_eq!(right.ineffective.len(), 1);
            assert_eq!(left.ineffective[0].left, interior);
            assert_eq!(right.ineffective[0].right, interior);
        }
        crossing.openings[1].downstream.left = 54.0;
        assert!(crossing.fixed_partition_approaches(approaches).is_err());
        crossing.openings[1].downstream.left = 56.0;
        assert!(crossing.fixed_partition_approaches(approaches).is_err());
        Ok(())
    }

    #[test]
    fn exterior_exclusions_clip_authored_ineffective_blocks_without_overlap() {
        let authored = [
            IneffectiveBlock {
                left: 5.0,
                right: 30.0,
                elevation: 8.0,
                permanent: false,
            },
            IneffectiveBlock {
                left: 60.0,
                right: 90.0,
                elevation: 9.0,
                permanent: true,
            },
        ];
        let extent = StagnationLimits {
            left: 0.0,
            right: 100.0,
        };
        let kept = StagnationLimits {
            left: 20.0,
            right: 80.0,
        };
        let blocks = opening_ineffective_limits(&authored, extent, kept);
        assert_eq!(
            blocks.iter().map(|b| [b.left, b.right]).collect::<Vec<_>>(),
            [[0.0, 20.0], [20.0, 30.0], [60.0, 80.0], [80.0, 100.0]]
        );
        assert!(blocks[0].permanent && blocks[0].elevation.is_nan());
        assert!(!blocks[1].permanent && blocks[1].elevation == 8.0);
        assert!(blocks[2].permanent && blocks[2].elevation == 9.0);
        assert!(blocks[3].permanent && blocks[3].elevation.is_nan());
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
    fn combined_range_reuses_upper_trials_for_the_lower_bracket() {
        use crate::culvert::{Boundary, DownstreamForce};

        let mut trials = Vec::new();
        let range = search_combined_range(
            220.0,
            Some(210.25),
            100.0,
            |_| Ok(0.0),
            |flow| {
                trials.push(flow);
                let headwater = 200.0 + flow / 1000.0;
                Ok(PointSolve {
                    flow,
                    headwater,
                    energy: headwater + 0.25,
                    boundary: Boundary {
                        stage: 199.0,
                        energy: 199.0,
                        velocity_head: 0.0,
                        force: DownstreamForce::UNKNOWN,
                    },
                })
            },
        )
        .unwrap();
        assert_eq!(range.maximum.flow, 20_000.0);
        let lower = range.low.unwrap();
        assert!((9900.0..9960.0).contains(&lower.flow), "{lower:?}");
        assert_eq!(trials[0], 2000.0);
        assert_eq!(&trials[trials.len() - 2..], &[10_600.0, lower.flow]);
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
