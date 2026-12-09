//! The culvert point solver without roadway overflow.
//!
//! The downstream boundary is the downstream cross section's critical stage
//! and energy (free flow), or the section evaluated at a prescribed tailwater
//! above critical. The barrel outlet uses that energy directly: no face
//! sections are evaluated. The upstream energy is converted to the stored
//! headwater, the upstream cross-section stage with that energy.

use anyhow::Result;

use super::{Boundary, Culvert, Group, balance};
use crate::bridge::SectionHydraulics;

/// the native routine tolerance used for the downstream boundary.
pub const CRITICAL_TOLERANCE: f32 = 0.01;

#[derive(Clone, Copy, Debug)]
pub struct PointSolve {
    pub flow: f32,
    pub boundary: Boundary,
    pub energy: f32,
    pub headwater: f32,
}

/// Return the receiving boundary and retain its critical point for the approach solve.
fn downstream_boundary_with_critical(
    downstream: &SectionHydraulics<'_>,
    flow: f32,
    tailwater: Option<f32>,
) -> Result<(Boundary, (f32, f32))> {
    let critical = super::approach::critical_stage_energy(downstream, flow, CRITICAL_TOLERANCE);
    let (stage, energy) = match tailwater {
        Some(tw) if tw > critical.0 => (tw, downstream.energy(tw, flow)?),
        _ => critical,
    };
    // The exit loss uses the section velocity head at the stage itself, not
    // the rounded difference `energy - stage`.
    Ok((
        Boundary::from_section(downstream, stage, energy, flow)?,
        critical,
    ))
}

/// Downstream boundary at critical stage or at a prescribed tailwater above critical.
pub fn downstream_boundary(
    downstream: &SectionHydraulics<'_>,
    flow: f32,
    tailwater: Option<f32>,
) -> Result<Boundary> {
    Ok(downstream_boundary_with_critical(downstream, flow, tailwater)?.0)
}

/// The stored headwater: the upstream stage whose energy equals `energy`
/// the held and released band searches of
/// [`super::approach`]. The second value lists the trial stages.
pub fn upstream_stage(
    upstream: &SectionHydraulics<'_>,
    energy: f32,
    flow: f32,
) -> Result<(f32, Vec<f32>)> {
    upstream_stage_with_receiving_critical(upstream, energy, flow, None)
}

/// The stored headwater for the non-weir-only energy-to-stage step of
/// [`solve_crossing`]: converts an accepted upstream energy to approach stage
/// using the downstream receiving section's critical point at `flow` (the
/// weir-only branch of `solve_crossing` returns earlier using an upstream
/// critical record instead).
pub fn crossing_headwater(
    downstream: &SectionHydraulics<'_>,
    upstream: &SectionHydraulics<'_>,
    energy: f32,
    flow: f32,
) -> Result<f32> {
    let receiving = super::approach::critical_stage_energy(downstream, flow, CRITICAL_TOLERANCE);
    Ok(upstream_stage_with_receiving_critical(upstream, energy, flow, Some(receiving))?.0)
}

fn upstream_stage_with_receiving_critical(
    upstream: &SectionHydraulics<'_>,
    energy: f32,
    flow: f32,
    receiving_critical: Option<(f32, f32)>,
) -> Result<(f32, Vec<f32>)> {
    let mut trace = super::approach::Trace::default();
    let stage = super::approach::Approach::new(upstream).stage_with_receiving_critical(
        energy,
        flow,
        receiving_critical,
        Some(&mut trace),
    )?;
    let trials = trace.bands.into_iter().flat_map(|b| b.1).collect();
    Ok((stage, trials))
}

/// One point solve, without roadway overflow.
pub fn solve_point(
    groups: &[Group],
    downstream: &SectionHydraulics<'_>,
    upstream: &SectionHydraulics<'_>,
    flow: f32,
    tailwater: Option<f32>,
) -> Result<PointSolve> {
    let (boundary, receiving_critical) =
        downstream_boundary_with_critical(downstream, flow, tailwater)?;
    let energy = balance(groups, flow, boundary)?.energy;
    let (headwater, _) =
        upstream_stage_with_receiving_critical(upstream, energy, flow, Some(receiving_critical))?;
    Ok(PointSolve {
        flow,
        boundary,
        energy,
        headwater,
    })
}

/// One point solve of a culvert crossing. When the undivided culvert energy
/// is above the weir minimum (roadway minimum + 0.01) the culvert/roadway
/// balance the native routine splits the flow; the returned energy is the
/// accepted culvert energy.
pub fn solve_crossing(
    culvert: &Culvert,
    downstream: &SectionHydraulics<'_>,
    upstream: &SectionHydraulics<'_>,
    flow: f32,
    tailwater: Option<f32>,
) -> Result<PointSolve> {
    let gated = std::env::var("C1_DEBUG_GROUP_Q")
        .ok()
        .and_then(|v| v.parse::<f32>().ok())
        == Some(flow);
    if gated {
        // Probe aid: the barrel checks of this point only.
        super::set_gated(true);
    }
    let (boundary, receiving_critical) =
        downstream_boundary_with_critical(downstream, flow, tailwater)?;
    let count_barrels = culvert
        .corrections
        .contains(&super::Correction::GroupSplitBarrelCount);
    if let Some(point) = weir_only_point(culvert, upstream, boundary, flow, None)? {
        return Ok(point);
    }
    let groups = &culvert.groups;
    let mut energy = super::balance_with(groups, flow, boundary, None, count_barrels)?.energy;
    // z_w, context word field A: the larger internal-section road minimum.
    if let (Some(road), Some(weir_minimum)) = (&culvert.roadway, culvert.weir_minimum()) {
        if energy > weir_minimum {
            let cap = road
                .spans
                .iter()
                .flat_map(|s| [s.crest_left, s.crest_right])
                .fold(f32::MIN, f32::max);
            let mut solve = |q: f32, forced: Option<super::Control>| {
                if groups.len() == 1 {
                    groups[0].culvert_solve(q, boundary, forced)
                } else {
                    let b = super::balance_with(groups, q, boundary, forced, count_barrels)?;
                    Ok(super::roadway::CulvertSolve {
                        energy: b.energy,
                        inlet: b.energy,
                        outlet: b.energy,
                        flow: q,
                    })
                }
            };
            let weir = |e: f32| road.flow(e, boundary.energy, boundary.stage).total;
            let mut inputs = super::roadway::Inputs {
                total: flow,
                downstream_energy: boundary.energy,
                weir_minimum,
                cap,
                // Word 12 of over the upstream internal section is
                // its weir minimum field B, the range's lower
                // target.
                profile_minimum: culvert.lower_target().unwrap_or(weir_minimum),
                undivided: energy,
                native_update: !culvert
                    .corrections
                    .contains(&super::Correction::RoadwayBracketUpdate),
                culvert: &mut solve,
                weir: &weir,
            };
            energy = if groups.len() == 1 {
                super::roadway::balance(&mut inputs)?.0.energy
            } else {
                super::roadway::balance_groups(&mut inputs)?.0.energy
            };
        }
    }
    let (headwater, trials) =
        upstream_stage_with_receiving_critical(upstream, energy, flow, Some(receiving_critical))?;
    if gated {
        super::set_gated(false);
        let hv = upstream.energy(energy, flow).map(|e| e - energy);
        eprintln!(
            "gated point q {flow} tw {tailwater:?} boundary {boundary:?} E {energy} ({:08x}) HW {headwater} ({:08x}) hv(E) {hv:?}",
            energy.to_bits(),
            headwater.to_bits()
        );
        for z in trials {
            let e = upstream.energy(z, flow).unwrap_or(f32::NAN);
            eprintln!(
                "  trial {z} ({:08x}) -> {e} ({:08x})",
                z.to_bits(),
                e.to_bits()
            );
        }
    }
    if std::env::var_os("C1_DEBUG_POINT").is_some() {
        eprintln!(
            "point q {flow} tw {tailwater:?} boundary {boundary:?} energy {energy} headwater {headwater}"
        );
    }
    Ok(PointSolve {
        flow,
        boundary,
        energy,
        headwater,
    })
}

/// The weir-only point solve, when the pre-pass
/// selects it: `None` when the barrels are solved as usual. The point
/// discharge is the last weir evaluation's, the energy the search's chosen
/// trial; the headwater is the approach stage at that energy.
pub fn weir_only_point(
    culvert: &Culvert,
    upstream: &SectionHydraulics<'_>,
    boundary: Boundary,
    flow: f32,
    trace: Option<&mut Vec<super::weir_only::WeirTrial>>,
) -> Result<Option<PointSolve>> {
    let (Some(road), Some(weir_minimum), Some([us, _])) =
        (&culvert.roadway, culvert.weir_minimum(), culvert.internal)
    else {
        return Ok(None);
    };
    let weir = |e: f32| road.flow(e, boundary.energy, boundary.stage).total;
    let Some(z614) = super::weir_only::invert_word(
        culvert
            .groups
            .iter()
            .map(|g| (g.run.inlet_invert, g.run.outlet_invert)),
    ) else {
        return Ok(None);
    };
    if !super::weir_only::triggered(weir_minimum, z614, boundary.energy, flow, weir)? {
        return Ok(None);
    }
    // the native routine on the approach section: the parabolic search seeded from the
    // process-wide last critical depth (412 of 413 traced 76690 probes; the
    // section's own 0.01-tolerance critical matches none).
    // the native routine on the approach section for the requested discharge, into the
    // point's critical record.
    let approach = super::approach::Approach::new(upstream);
    let record = approach.critical(flow, false);
    let result = super::weir_only::solve(flow, record.1, us.road_minimum, us.top, weir, trace)?;
    // the energy -> stage step receives the same critical
    // record, solved for the requested discharge, and reuses it at the last
    // weir discharge.
    let headwater = approach.stage_from_record(result.energy, result.flow, record)?;
    Ok(Some(PointSolve {
        flow: result.flow,
        boundary,
        energy: result.energy,
        headwater,
    }))
}

/// Aggregate wetted inlet area at the target inlet depth, summed over groups
/// (each single-barrel area times the barrel count), range search step 1.
pub fn inlet_area_sum(groups: &[Group], target: f32) -> f32 {
    // groups in order, only those with a positive depth;
    // count (binary32) times the single-barrel area clamped at full.
    let mut sum = 0.0f32;
    for g in groups {
        let depth = target - g.run.inlet_invert;
        if depth > 0.0 {
            let depth = depth.min(g.run.barrel.rise());
            sum += g.barrels as f32 * g.run.barrel.at(depth).area;
        }
    }
    sum
}

/// Lower range search on the barrel-only path: start
/// at the inlet area sum and multiply the preceding trial by 1.25^k (k =
/// 1, 2,...) until the upstream energy is within `tolerance` of `target`
/// (roadway minimum + 0.01). Returns the accepted discharge and its solve.
/// The first trial whose energy reaches the target is kept even when it is
/// more than `tolerance` above it (observed on six single-barrel 7.0.2
/// fixtures, where native Qlow is that trial bitwise; C1 status note).
pub fn lower_range(
    groups: &[Group],
    downstream: &SectionHydraulics<'_>,
    upstream: &SectionHydraulics<'_>,
    target: f32,
    tolerance: f32,
) -> Result<PointSolve> {
    let mut flow = inlet_area_sum(groups, target);
    let mut factor = 1.0f32;
    for _ in 0..10 {
        let solve = solve_point(groups, downstream, upstream, flow, None)?;
        if (solve.energy - target).abs() <= tolerance {
            return Ok(solve);
        }
        if solve.energy > target {
            return Ok(solve);
        }
        factor *= 1.25;
        flow *= factor;
    }
    anyhow::bail!("lower range search did not reach the roadway target")
}
