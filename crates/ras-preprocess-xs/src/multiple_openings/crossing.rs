//! Whole-crossing discharge evaluator for a multiple-opening structure.
//!
//! [`CrossingEvaluator::solve`] composes the pieces of the multiple-opening
//! point solve into one call, so the range search and the grid samplers
//! drive opening hydraulics instead of ad hoc closures:
//!
//! 1. **Receiving state.** The crossing's downstream approach is evaluated at
//!    critical stage for the total discharge, or at a prescribed tailwater
//!    above critical (the culvert point solver's boundary).
//! 2. **Wetting trials.** [`opening_wetting_stages`] selects one or two
//!    stages. At each stage the discharge is split by the wetted area of the
//!    openings' upstream faces (common inlet velocity for an all-culvert
//!    crossing).
//! 3. **Partition.** The approach sections are partitioned at the stagnation
//!    stations located for the current split (see [`super::stagnation`]): the
//!    upstream approach at the trial headwater, the downstream approach at the
//!    receiving stage.
//! 4. **Per-opening solve.** Every flowing opening is evaluated on its own
//!    approach strips. Its receiving state is the crossing's receiving stage
//!    projected onto the opening's downstream strip with the opening's own
//!    discharge. A culvert opening runs its barrels (and an optional local
//!    roadway); a bridge opening runs the bridge solver on its strips.
//! 5. **Energy balance.** [`balance_opening_flows_from_trials`] adjusts the
//!    split until the openings' upstream energies agree, and
//!    [`reconcile_opening_activation`] checks that the flowing set matches the
//!    openings' measured initiation energies.
//! 6. **Combined headwater.** The flow-weighted energy of the flowing openings
//!    ([`OpeningBalance::projection_energy`]) is converted to the stage of the
//!    whole upstream approach.
//! 7. **Stagnation feedback.** The stagnation stations are located again for
//!    the balanced split and the new headwater. Steps 3–6 repeat, seeded by
//!    the balanced split, until no station moves more than the partition
//!    tolerance or the partition iteration limit is reached.
//!
//! This is the experimental G7 composition. It is not wired into the
//! production table writer, and its results are not yet qualified against
//! the HEC-RAS 7.0.2 rating family.

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::GeometryHdf;

use super::balance::MIN_ACTIVE_FLOW;
use super::stagnation::{StagnationStations, section_extent};
use super::{
    CulvertOpeningRoadway, MultipleOpening, OpeningBalance, OpeningBalanceLimits, OpeningKind,
    STRUCTURES, approach_index, balance_opening_flows_from_trials, crossing_at,
    culvert_wetting_area, opening_wetting_stages, reconcile_opening_activation, sample_free_flow,
    sample_submerged_curve, search_combined_range, solve_culvert_opening, split_by_area,
    split_culvert_wetting_flows,
};
use crate::Section;
use crate::bridge::pressure::Roadway;
use crate::bridge::{BridgeGeometry, BridgeSolver, Friction, SectionHydraulics};
use crate::culvert::internal::InternalWords;
use crate::culvert::{
    Boundary, DownstreamForce, Group, PointSolve, Range, downstream_boundary, read_group,
    upstream_stage,
};
use crate::geometry::{integer, read_geometry, records};
use crate::hydraulic::sum_f32;

/// Hydraulics of one opening for the whole-crossing evaluator.
pub trait OpeningSolver {
    /// The opening type, which must match the authored opening record.
    fn kind(&self) -> OpeningKind;

    /// Lowest upstream energy at which the opening can carry flow: the
    /// upstream invert of the bridge face or culvert inlet.
    fn dry_energy(&self) -> f32;

    /// Wetted area of the opening's upstream face at a stage, used for the
    /// wetting split. Bridge faces are capped at the low chord and culvert
    /// barrels at their rise.
    fn wetted_area(&self, stage: f32) -> Result<f32>;

    /// Upstream energy for a positive discharge through this opening.
    ///
    /// `approaches` holds the opening's partitioned [upstream, downstream]
    /// approach strips. `receiving` is the crossing's receiving stage
    /// projected onto the opening's downstream strip with this discharge.
    fn upstream_energy(
        &mut self,
        discharge: f32,
        approaches: &[Section; 2],
        receiving: &Boundary,
    ) -> Result<f32>;
}

/// The roadway segment above one culvert opening, between its stagnation
/// stations.
#[derive(Clone, Debug)]
pub struct CulvertOpeningRoadwayInputs {
    pub profile: Roadway,
    pub upstream: InternalWords,
    pub downstream: InternalWords,
}

/// A culvert opening: one authored culvert group and, optionally, its local
/// roadway segment.
#[derive(Clone, Debug)]
pub struct CulvertOpening {
    pub group: Group,
    pub roadway: Option<CulvertOpeningRoadwayInputs>,
}

impl OpeningSolver for CulvertOpening {
    fn kind(&self) -> OpeningKind {
        OpeningKind::Culvert
    }

    fn dry_energy(&self) -> f32 {
        self.group.run.inlet_invert
    }

    fn wetted_area(&self, stage: f32) -> Result<f32> {
        ensure!(stage.is_finite(), "invalid culvert wetting stage");
        let run = &self.group.run;
        Ok(culvert_wetting_area(
            &run.barrel,
            stage - run.inlet_invert,
            self.group.barrels,
        ))
    }

    fn upstream_energy(
        &mut self,
        discharge: f32,
        _approaches: &[Section; 2],
        receiving: &Boundary,
    ) -> Result<f32> {
        let roadway = self.roadway.as_ref().map(|roadway| CulvertOpeningRoadway {
            profile: &roadway.profile,
            upstream: roadway.upstream,
            downstream: roadway.downstream,
            receiving: *receiving,
        });
        Ok(solve_culvert_opening(&self.group, discharge, *receiving, roadway)?.energy)
    }
}

/// A bridge opening. The authored bridge is rebuilt on the opening's
/// approach strips at each partition and solved with the receiving stage as
/// its tailwater.
#[derive(Clone)]
pub struct BridgeOpening {
    pub geometry: BridgeGeometry,
}

impl OpeningSolver for BridgeOpening {
    fn kind(&self) -> OpeningKind {
        OpeningKind::Bridge
    }

    fn dry_energy(&self) -> f32 {
        self.geometry.open_faces()[1].invert()
    }

    fn wetted_area(&self, stage: f32) -> Result<f32> {
        ensure!(stage.is_finite(), "invalid bridge wetting stage");
        // The opening area is geometric: the whole upstream face (with
        // piers) is one subsection, capped at the upstream low chord.
        let mut face = self.geometry.sections()[2].clone();
        let points = &face.points;
        face.banks = [points[0][0], points[points.len() - 1][0]];
        let row = crate::bridge::section_row(&face, stage.min(self.geometry.chords[1].0))?;
        Ok(sum_f32(row[4..7].iter().copied()))
    }

    fn upstream_energy(
        &mut self,
        discharge: f32,
        approaches: &[Section; 2],
        receiving: &Boundary,
    ) -> Result<f32> {
        let geometry = self
            .geometry
            .clone()
            .with_direct_opening_approaches(approaches.clone())?;
        let mut solver = BridgeSolver::new(&geometry, false)?;
        Ok(solver.call(discharge, Some(receiving.stage))?.energy)
    }
}

/// Iteration controls for the whole-crossing evaluator.
#[derive(Clone, Copy, Debug)]
pub struct CrossingSettings {
    /// Balance iteration limit, as in the structure's authored maximum.
    pub max_iterations: u32,
    /// Limit on the partition (stagnation feedback) passes.
    pub partition_iterations: usize,
    /// Largest stagnation-station change (ft) that ends the partition passes.
    pub station_tolerance: f32,
}

impl Default for CrossingSettings {
    fn default() -> Self {
        Self {
            max_iterations: 20,
            partition_iterations: 10,
            station_tolerance: 0.1,
        }
    }
}

/// One whole-crossing point solve.
#[derive(Clone, Debug)]
pub struct CrossingPoint {
    /// The crossing's discharge, receiving boundary, combined upstream energy
    /// and headwater on the whole upstream approach.
    pub point: PointSolve,
    /// Settled opening discharges in authored order.
    pub discharges: Vec<f32>,
    /// Upstream energy of each flowing opening; None for a dry opening.
    pub energies: Vec<Option<f32>>,
    /// The stagnation stations of the partition that produced this split.
    pub stagnation: StagnationStations,
    /// The opening energies met the balance tolerance.
    pub balance_converged: bool,
    /// The stagnation stations settled within the station tolerance.
    pub partition_converged: bool,
    /// Partition passes used.
    pub partition_passes: usize,
}

/// The authored inputs of one crossing for the evaluator.
pub struct AuthoredCrossing {
    pub crossing: MultipleOpening,
    /// [upstream, downstream] approach sections of the crossing.
    pub approaches: [Section; 2],
    pub openings: Vec<AuthoredOpening>,
}

/// One authored opening's hydraulic inputs. Both are boxed: a bridge
/// carries its four sections and face tables.
#[derive(Clone)]
pub enum AuthoredOpening {
    Culvert(Box<CulvertOpening>),
    Bridge(Box<BridgeOpening>),
}

impl AuthoredCrossing {
    /// An evaluator over these authored inputs. Each call clones the opening
    /// solvers so the authored inputs stay unchanged.
    pub fn evaluator(&self, settings: CrossingSettings) -> Result<CrossingEvaluator<'_>> {
        let openings = self
            .openings
            .iter()
            .map(|opening| -> Box<dyn OpeningSolver> {
                match opening.clone() {
                    AuthoredOpening::Culvert(culvert) => culvert,
                    AuthoredOpening::Bridge(bridge) => bridge,
                }
            })
            .collect();
        CrossingEvaluator::new(
            self.crossing.clone(),
            [&self.approaches[0], &self.approaches[1]],
            openings,
            settings,
        )
    }
}

/// Read the authored inputs of one crossing: its opening records, approach
/// sections, culvert groups and bridge candidates in authored order.
///
/// Culvert openings are read without a local roadway segment. Bridge
/// openings keep the crossing's authored roadway.
pub fn read_authored_crossing(
    hdf: &GeometryHdf,
    structure_index: usize,
    friction: Friction,
) -> Result<AuthoredCrossing> {
    let crossing = crossing_at(hdf, structure_index)?;
    let geometry = read_geometry(hdf)?;
    let file = hdf.file();
    let attributes = records(&file.dataset(&format!("{STRUCTURES}/Attributes"))?)?;
    let row = attributes
        .get(structure_index)
        .context("missing structure attributes")?;
    let upstream = geometry.sections[approach_index(&geometry, row, "US")?].clone();
    let downstream = geometry.sections[approach_index(&geometry, row, "DS")?].clone();

    let mut groups = Vec::new();
    if crossing
        .openings
        .iter()
        .any(|opening| opening.kind == OpeningKind::Culvert)
    {
        let dataset = file.dataset(&format!("{STRUCTURES}/Culvert Groups/Attributes"))?;
        for group in records(&dataset)? {
            if usize::try_from(integer(&group, "Structure ID")?)? == structure_index {
                groups.push(read_group(&group, &[])?.0);
            }
        }
    }
    let mut groups = groups.into_iter();
    let mut bridges = super::bridge_candidates_at(hdf, friction, structure_index)?.into_iter();

    let mut openings = Vec::with_capacity(crossing.openings.len());
    for (index, opening) in crossing.openings.iter().enumerate() {
        openings.push(match opening.kind {
            OpeningKind::Culvert => AuthoredOpening::Culvert(Box::new(CulvertOpening {
                group: groups.next().context("missing authored culvert group")?,
                roadway: None,
            })),
            OpeningKind::Bridge => {
                let (bridge_index, geometry) =
                    bridges.next().context("missing authored bridge opening")?;
                ensure!(bridge_index == index, "bridge opening order mismatch");
                AuthoredOpening::Bridge(Box::new(BridgeOpening { geometry }))
            }
            OpeningKind::Conveyance => {
                anyhow::bail!("{}: conveyance openings are not implemented", crossing.name)
            }
        });
    }
    ensure!(
        groups.next().is_none(),
        "{}: extra culvert groups",
        crossing.name
    );
    ensure!(
        bridges.next().is_none(),
        "{}: extra bridge openings",
        crossing.name
    );
    Ok(AuthoredCrossing {
        crossing,
        approaches: [upstream, downstream],
        openings,
    })
}

/// Evaluates a multiple-opening crossing at a total discharge.
pub struct CrossingEvaluator<'a> {
    crossing: MultipleOpening,
    approaches: [&'a Section; 2],
    upstream: SectionHydraulics<'a>,
    downstream: SectionHydraulics<'a>,
    openings: Vec<Box<dyn OpeningSolver + 'a>>,
    settings: CrossingSettings,
}

impl<'a> CrossingEvaluator<'a> {
    /// Build an evaluator. `approaches` holds the crossing's [upstream,
    /// downstream] approach sections; `openings` holds one solver per
    /// authored opening, in authored order.
    pub fn new(
        crossing: MultipleOpening,
        approaches: [&'a Section; 2],
        openings: Vec<Box<dyn OpeningSolver + 'a>>,
        settings: CrossingSettings,
    ) -> Result<Self> {
        ensure!(
            openings.len() == crossing.openings.len() && (1..=7).contains(&openings.len()),
            "{}: expected one solver per authored opening",
            crossing.name
        );
        for (index, (solver, opening)) in openings.iter().zip(&crossing.openings).enumerate() {
            ensure!(
                solver.kind() == opening.kind && solver.dry_energy().is_finite(),
                "{}: opening {} solver does not match its authored record",
                crossing.name,
                index + 1
            );
        }
        ensure!(
            settings.max_iterations > 0
                && settings.partition_iterations > 0
                && settings.station_tolerance.is_finite()
                && settings.station_tolerance >= 0.0,
            "invalid multiple-opening evaluator settings"
        );
        for (face, section) in [
            super::ApproachFace::Upstream,
            super::ApproachFace::Downstream,
        ]
        .into_iter()
        .zip(approaches)
        {
            let extent = section_extent(section)?;
            for range in crossing.stagnation_ranges(face)? {
                ensure!(
                    extent.left <= range.left && range.right <= extent.right,
                    "{}: {face:?} stagnation limits are outside {}",
                    crossing.name,
                    section.id
                );
            }
        }
        Ok(Self {
            upstream: SectionHydraulics::new(approaches[0])?,
            downstream: SectionHydraulics::new(approaches[1])?,
            crossing,
            approaches,
            openings,
            settings,
        })
    }

    pub fn crossing(&self) -> &MultipleOpening {
        &self.crossing
    }

    /// Combined wetted area of the openings' upstream faces at a stage.
    pub fn opening_area(&self, stage: f32) -> Result<f32> {
        let areas = self
            .openings
            .iter()
            .map(|opening| opening.wetted_area(stage))
            .collect::<Result<Vec<_>>>()?;
        Ok(sum_f32(areas))
    }

    /// The wetting split of the crossing discharge at one stage. If no
    /// opening is wet, the opening with the lowest invert takes the flow.
    fn wetting_split(&self, stage: f32, discharge: f32) -> Result<Vec<f32>> {
        let areas = self
            .openings
            .iter()
            .map(|opening| opening.wetted_area(stage))
            .collect::<Result<Vec<_>>>()?;
        let culverts_only = self
            .openings
            .iter()
            .all(|opening| opening.kind() == OpeningKind::Culvert);
        let split = if culverts_only {
            split_culvert_wetting_flows(&areas, discharge)
        } else {
            split_by_area(&areas, discharge)
        };
        if let Ok(split) = split {
            return Ok(split);
        }
        let lowest = (0..self.openings.len())
            .min_by(|&a, &b| {
                self.openings[a]
                    .dry_energy()
                    .total_cmp(&self.openings[b].dry_energy())
            })
            .expect("at least one opening");
        let mut flows = vec![0.0; self.openings.len()];
        flows[lowest] = discharge;
        Ok(flows)
    }

    /// Solve the crossing at a total discharge. Without a tailwater the
    /// receiving stage is critical (free flow); with one, the receiving
    /// stage is the tailwater when it is above critical.
    pub fn solve(&mut self, discharge: f32, tailwater: Option<f32>) -> Result<CrossingPoint> {
        ensure!(
            discharge.is_finite() && discharge > MIN_ACTIVE_FLOW,
            "invalid multiple-opening discharge"
        );
        ensure!(
            tailwater.is_none_or(f32::is_finite),
            "invalid multiple-opening tailwater"
        );
        let receiving = downstream_boundary(&self.downstream, discharge, tailwater)?;
        let floors: Vec<_> = self.openings.iter().map(|o| o.dry_energy()).collect();
        let limits: Vec<_> = floors
            .iter()
            .map(|&dry_energy| OpeningBalanceLimits { dry_energy })
            .collect();
        let wetting = opening_wetting_stages(receiving.stage, receiving.energy, &floors)?;
        let trials = wetting
            .iter()
            .map(|&stage| self.wetting_split(stage, discharge))
            .collect::<Result<Vec<_>>>()?;
        let seed = trials.last().expect("at least one wetting trial");

        let mut stations = self.crossing.locate_stagnation_stations(
            self.approaches,
            [wetting[0].max(receiving.stage), receiving.stage],
            seed,
        )?;
        let mut previous: Option<Vec<f32>> = None;
        let mut last = None;
        for pass in 1..=self.settings.partition_iterations {
            let partitions = self
                .crossing
                .partition_approaches_at(self.approaches, &stations)?;
            let balance = {
                let openings = &mut self.openings;
                let mut evaluate =
                    |flows: &[f32]| evaluate_openings(openings, &partitions, receiving, flows);
                let seeds: Vec<&[f32]> = match &previous {
                    Some(flows) => vec![flows.as_slice()],
                    None => trials.iter().map(Vec::as_slice).collect(),
                };
                let balance = balance_opening_flows_from_trials(
                    &limits,
                    discharge,
                    &seeds,
                    self.settings.max_iterations,
                    &mut evaluate,
                )?;
                let activation = reconcile_opening_activation(
                    &balance,
                    &limits,
                    discharge,
                    self.settings.max_iterations,
                    &mut evaluate,
                )?;
                activation.rebalanced.unwrap_or(balance)
            };
            let energy = balance.projection_energy()?;
            let (headwater, _) = upstream_stage(&self.upstream, energy, discharge)?;
            let next = self.crossing.locate_stagnation_stations(
                self.approaches,
                [headwater, receiving.stage],
                &balance.discharges,
            )?;
            let settled = next.largest_change(&stations) <= self.settings.station_tolerance;
            let point = point_from(
                discharge, receiving, energy, headwater, balance, stations, pass, settled,
            );
            if settled {
                return Ok(point);
            }
            previous = Some(point.discharges.clone());
            last = Some(point);
            stations = next;
        }
        Ok(last.expect("at least one partition pass"))
    }

    /// Search the free-flow discharge range with whole-crossing solves. The
    /// combined opening area at the headwater limit seeds the search.
    pub fn search_range(
        &mut self,
        hw_max: f32,
        lower_energy: Option<f32>,
        roadway_flow: impl FnMut(f32) -> Result<f32>,
    ) -> Result<Range> {
        let area = self.opening_area(hw_max)?;
        search_combined_range(hw_max, lower_energy, area, roadway_flow, |flow| {
            Ok(self.solve(flow, None)?.point)
        })
    }

    /// Sample the free-flow curve with whole-crossing solves.
    pub fn free_flow_curve(
        &mut self,
        requested: u32,
        lower: Option<f32>,
        maximum_flow: f32,
        zero_flow_headwater: f32,
        maximum_headwater: f32,
    ) -> Result<Vec<[f32; 2]>> {
        sample_free_flow(
            requested,
            lower,
            maximum_flow,
            zero_flow_headwater,
            maximum_headwater,
            |flow| Ok(self.solve(flow, None)?.point.headwater),
        )
    }

    /// Sample one submerged curve: every solve uses the uniform tailwater
    /// request and the stored zero-flow row uses the tailwater label.
    pub fn submerged_curve(
        &mut self,
        tailwater_request: f32,
        tailwater_label: f32,
        discharges: &[f32],
    ) -> Result<Vec<[f32; 2]>> {
        sample_submerged_curve(tailwater_label, discharges, |flow| {
            Ok(self.solve(flow, Some(tailwater_request))?.point.headwater)
        })
    }
}

#[allow(clippy::too_many_arguments)]
fn point_from(
    discharge: f32,
    receiving: Boundary,
    energy: f32,
    headwater: f32,
    balance: OpeningBalance,
    stagnation: StagnationStations,
    passes: usize,
    partition_converged: bool,
) -> CrossingPoint {
    CrossingPoint {
        point: PointSolve {
            flow: discharge,
            boundary: receiving,
            energy,
            headwater,
        },
        discharges: balance.discharges,
        energies: balance.energies,
        stagnation,
        balance_converged: balance.converged,
        partition_converged,
        partition_passes: passes,
    }
}

/// Evaluate every flowing opening on its partitioned approaches.
fn evaluate_openings(
    openings: &mut [Box<dyn OpeningSolver + '_>],
    partitions: &[[Section; 2]],
    receiving: Boundary,
    flows: &[f32],
) -> Result<Vec<Option<f32>>> {
    ensure!(
        flows.len() == openings.len() && partitions.len() == openings.len(),
        "opening trial length mismatch"
    );
    openings
        .iter_mut()
        .zip(partitions)
        .zip(flows)
        .map(|((opening, approaches), &flow)| {
            if flow <= MIN_ACTIVE_FLOW {
                return Ok(None);
            }
            let local = opening_receiving(&approaches[1], receiving, flow);
            let energy = opening.upstream_energy(flow, approaches, &local)?;
            ensure!(energy.is_finite(), "invalid opening upstream energy");
            Ok(Some(energy))
        })
        .collect()
}

/// Project the crossing's receiving stage onto one opening's downstream
/// strip with the opening's discharge. A strip that is dry at the receiving
/// stage (an outlet above the receiving water) keeps the stage with no
/// velocity head.
pub fn opening_receiving(strip: &Section, receiving: Boundary, discharge: f32) -> Boundary {
    let projected = SectionHydraulics::new(strip).and_then(|hydraulics| {
        let energy = hydraulics.energy(receiving.stage, discharge)?;
        ensure!(energy.is_finite(), "dry opening strip");
        Boundary::from_section(&hydraulics, receiving.stage, energy, discharge)
    });
    projected.unwrap_or(Boundary {
        stage: receiving.stage,
        energy: receiving.stage,
        velocity_head: 0.0,
        force: DownstreamForce::UNKNOWN,
    })
}

#[cfg(test)]
mod tests {
    use std::cell::RefCell;
    use std::rc::Rc;

    use super::super::tests::{
        flat_section, kentwood_crossing, kentwood_downstream, kentwood_upstream,
    };
    use super::super::{ApproachFace, Opening, StagnationLimits};
    use super::*;
    use crate::culvert::{Barrel, BarrelRun, FULL_FRICTION, Shape, coefficients};

    /// The strip an opening keeps: the section extent less the exterior
    /// exclusions added by the partition (NaN-elevation permanent blocks).
    fn kept(section: &Section) -> [f32; 2] {
        let extent = section_extent(section).unwrap();
        let mut bounds = [extent.left, extent.right];
        for block in &section.ineffective {
            if block.permanent && block.elevation.is_nan() {
                if block.left == extent.left {
                    bounds[0] = block.right;
                }
                if block.right == extent.right {
                    bounds[1] = block.left;
                }
            }
        }
        bounds
    }

    type Calls = Rc<RefCell<Vec<(usize, f32, [f32; 2], [f32; 2])>>>;

    /// An opening whose upstream energy rises with the unit discharge over
    /// its upstream strip, so the stagnation partition feeds the balance.
    struct Analytic {
        index: usize,
        kind: OpeningKind,
        invert: f32,
        coefficient: f32,
        calls: Calls,
    }

    impl OpeningSolver for Analytic {
        fn kind(&self) -> OpeningKind {
            self.kind
        }
        fn dry_energy(&self) -> f32 {
            self.invert
        }
        fn wetted_area(&self, stage: f32) -> Result<f32> {
            Ok(20.0 * (stage - self.invert).max(0.0))
        }
        fn upstream_energy(
            &mut self,
            discharge: f32,
            approaches: &[Section; 2],
            receiving: &Boundary,
        ) -> Result<f32> {
            let [up, down] = [kept(&approaches[0]), kept(&approaches[1])];
            self.calls
                .borrow_mut()
                .push((self.index, discharge, up, down));
            let width = up[1] - up[0];
            ensure!(width > 0.0, "empty opening strip");
            let unit = discharge / width;
            Ok((self.invert + self.coefficient * unit.powf(0.6)).max(receiving.energy))
        }
    }

    fn opening(kind: OpeningKind, s: [f32; 4]) -> Opening {
        Opening {
            kind,
            upstream: StagnationLimits {
                left: s[0],
                right: s[1],
            },
            downstream: StagnationLimits {
                left: s[2],
                right: s[3],
            },
        }
    }

    fn synthetic(openings: Vec<Opening>) -> MultipleOpening {
        MultipleOpening {
            structure_index: 0,
            name: "synthetic".into(),
            openings,
        }
    }

    fn analytic(
        crossing: &MultipleOpening,
        inverts: &[f32],
        coefficients: &[f32],
        calls: &Calls,
    ) -> Vec<Box<dyn OpeningSolver>> {
        crossing
            .openings
            .iter()
            .zip(inverts.iter().zip(coefficients))
            .enumerate()
            .map(
                |(index, (opening, (&invert, &coefficient)))| -> Box<dyn OpeningSolver> {
                    Box::new(Analytic {
                        index,
                        kind: opening.kind,
                        invert,
                        coefficient,
                        calls: calls.clone(),
                    })
                },
            )
            .collect()
    }

    fn assert_balanced(point: &CrossingPoint, discharge: f32) {
        let total: f32 = point.discharges.iter().sum();
        assert!((total - discharge).abs() <= 1.0e-3 * discharge, "{point:?}");
        let flowing: Vec<_> = point.energies.iter().flatten().copied().collect();
        let spread = flowing.iter().copied().fold(f32::NEG_INFINITY, f32::max)
            - flowing.iter().copied().fold(f32::INFINITY, f32::min);
        assert!(point.balance_converged && spread <= 0.05, "{point:?}");
    }

    #[test]
    fn overlapping_limits_feed_the_stagnation_point_back_into_the_balance() -> Result<()> {
        let crossing = synthetic(vec![
            opening(OpeningKind::Culvert, [0.0, 70.0, 0.0, 65.0]),
            opening(OpeningKind::Culvert, [30.0, 100.0, 35.0, 100.0]),
        ]);
        let upstream = flat_section(100.0, 0.0);
        let downstream = flat_section(100.0, -0.5);
        let calls = Calls::default();
        let solvers = analytic(&crossing, &[0.0, 0.0], &[0.5, 1.0], &calls);
        let mut evaluator = CrossingEvaluator::new(
            crossing.clone(),
            [&upstream, &downstream],
            solvers,
            CrossingSettings::default(),
        )?;
        let discharge = 400.0;
        let point = evaluator.solve(discharge, None)?;
        assert_balanced(&point, discharge);
        assert!(point.partition_converged, "{point:?}");
        // The cheaper (left) opening carries more of the flow and earns the
        // wider strip on both approaches.
        assert!(point.discharges[0] > point.discharges[1], "{point:?}");
        let [up, down] = [point.stagnation.upstream[0], point.stagnation.downstream[0]];
        assert!((50.0..=70.0).contains(&up), "{up}");
        assert!((50.0..=65.0).contains(&down), "{down}");

        // The settled stations satisfy the conveyance partition of the
        // balanced split at the headwater and the receiving stage.
        let located = crossing.locate_stagnation_stations(
            [&upstream, &downstream],
            [point.point.headwater, point.point.boundary.stage],
            &point.discharges,
        )?;
        assert!(
            located.largest_change(&point.stagnation) <= 0.1,
            "{located:?}"
        );

        // The last balance pass evaluated each opening on the strips of the
        // reported stations.
        let calls = calls.borrow();
        let last = calls.iter().rev().find(|call| call.0 == 0).unwrap();
        assert_eq!(last.2, [0.0, up]);
        assert_eq!(last.3, [0.0, down]);
        let last = calls.iter().rev().find(|call| call.0 == 1).unwrap();
        assert_eq!(last.2, [up, 100.0]);
        assert_eq!(last.3, [down, 100.0]);

        // The headwater is the whole upstream approach's stage at the
        // combined energy.
        let hydraulics = SectionHydraulics::new(&upstream)?;
        let (stage, _) = upstream_stage(&hydraulics, point.point.energy, discharge)?;
        assert_eq!(stage.to_bits(), point.point.headwater.to_bits());
        Ok(())
    }

    #[test]
    fn meeting_limits_solve_in_one_partition_pass() -> Result<()> {
        let crossing = synthetic(vec![
            opening(OpeningKind::Culvert, [0.0, 45.0, 0.0, 55.0]),
            opening(OpeningKind::Culvert, [45.0, 100.0, 55.0, 100.0]),
        ]);
        let section = flat_section(100.0, 0.0);
        let calls = Calls::default();
        let solvers = analytic(&crossing, &[0.0, 0.0], &[0.5, 0.5], &calls);
        let mut evaluator = CrossingEvaluator::new(
            crossing,
            [&section, &section],
            solvers,
            CrossingSettings::default(),
        )?;
        let point = evaluator.solve(250.0, None)?;
        assert_balanced(&point, 250.0);
        assert_eq!(point.partition_passes, 1);
        assert!(point.partition_converged);
        assert_eq!(point.stagnation.upstream, [45.0]);
        assert_eq!(point.stagnation.downstream, [55.0]);
        // Each opening is evaluated on its fixed strips.
        let calls = calls.borrow();
        let left = calls.iter().rev().find(|call| call.0 == 0).unwrap();
        let right = calls.iter().rev().find(|call| call.0 == 1).unwrap();
        assert_eq!([left.2, right.2], [[0.0, 45.0], [45.0, 100.0]]);
        assert_eq!([left.3, right.3], [[0.0, 55.0], [55.0, 100.0]]);
        Ok(())
    }

    #[test]
    fn a_high_opening_stays_dry_until_the_crossing_energy_reaches_it() -> Result<()> {
        let crossing = synthetic(vec![
            opening(OpeningKind::Culvert, [0.0, 60.0, 0.0, 60.0]),
            opening(OpeningKind::Culvert, [40.0, 100.0, 40.0, 100.0]),
        ]);
        let section = flat_section(100.0, 0.0);
        let calls = Calls::default();
        let solvers = analytic(&crossing, &[0.0, 3.0], &[0.3, 0.3], &calls);
        let mut evaluator = CrossingEvaluator::new(
            crossing,
            [&section, &section],
            solvers,
            CrossingSettings::default(),
        )?;
        let low = evaluator.solve(50.0, None)?;
        assert_eq!(low.discharges[1], 0.0, "{low:?}");
        assert_eq!(low.energies[1], None);
        assert!(low.point.energy < 3.0);
        // With all flow in the left opening its strip is as wide as allowed.
        assert_eq!(low.stagnation.upstream, [60.0]);

        let high = evaluator.solve(2000.0, None)?;
        assert_balanced(&high, 2000.0);
        assert!(high.discharges.iter().all(|&q| q > 0.0), "{high:?}");
        assert!(high.point.energy > 3.0 && high.point.headwater > low.point.headwater);
        Ok(())
    }

    #[test]
    fn the_evaluator_refuses_mismatched_solvers_and_unbounded_limits() -> Result<()> {
        let section = flat_section(100.0, 0.0);
        let calls = Calls::default();
        let crossing = synthetic(vec![
            opening(OpeningKind::Culvert, [0.0, 60.0, 0.0, 60.0]),
            opening(OpeningKind::Bridge, [40.0, 100.0, 40.0, 100.0]),
        ]);
        let build = |solvers| {
            CrossingEvaluator::new(
                crossing.clone(),
                [&section, &section],
                solvers,
                CrossingSettings::default(),
            )
        };
        let mut swapped = analytic(&crossing, &[0.0, 0.0], &[1.0, 1.0], &calls);
        swapped.swap(0, 1);
        assert!(build(swapped).is_err());
        assert!(build(analytic(&crossing, &[0.0], &[1.0], &calls)).is_err());

        let mut gap = crossing.clone();
        gap.openings[1].upstream.left = 61.0;
        let solvers = analytic(&gap, &[0.0, 0.0], &[1.0, 1.0], &calls);
        assert!(
            CrossingEvaluator::new(gap, [&section, &section], solvers, Default::default()).is_err()
        );
        let mut outside = crossing.clone();
        outside.openings[0].downstream.right = 120.0;
        outside.openings[1].downstream.left = 110.0;
        let solvers = analytic(&outside, &[0.0, 0.0], &[1.0, 1.0], &calls);
        assert!(
            CrossingEvaluator::new(outside, [&section, &section], solvers, Default::default())
                .is_err()
        );

        let mut evaluator = build(analytic(&crossing, &[0.0, 0.0], &[1.0, 1.0], &calls))?;
        assert!(evaluator.solve(0.0, None).is_err());
        assert!(evaluator.solve(f32::NAN, None).is_err());
        assert!(evaluator.solve(10.0, Some(f32::INFINITY)).is_err());
        Ok(())
    }

    #[test]
    fn receiving_state_projects_onto_the_opening_strip() -> Result<()> {
        let section = flat_section(100.0, 0.0);
        let crossing = synthetic(vec![
            opening(OpeningKind::Culvert, [0.0, 50.0, 0.0, 50.0]),
            opening(OpeningKind::Culvert, [50.0, 100.0, 50.0, 100.0]),
        ]);
        let strips = crossing.fixed_partition_approaches([&section, &section])?;
        let whole = SectionHydraulics::new(&section)?;
        let receiving = downstream_boundary(&whole, 300.0, Some(2.0))?;
        let local = opening_receiving(&strips[0][1], receiving, 150.0);
        assert_eq!(local.stage, receiving.stage);
        // Half the discharge through half the width: the same unit flow, so
        // nearly the same velocity head as the whole section.
        assert!(
            (local.velocity_head - receiving.velocity_head).abs() < 0.05 * receiving.velocity_head
        );
        assert!(local.force.value.is_finite());

        // A strip that is dry at the receiving stage keeps the stage.
        let mut raised = section.clone();
        raised.points = vec![[0.0, 5.0], [100.0, 5.0]];
        let dry = opening_receiving(&raised, receiving, 10.0);
        assert_eq!(dry.energy, receiving.stage);
        assert_eq!(dry.velocity_head, 0.0);
        assert!(dry.force.value.is_nan());
        Ok(())
    }

    fn box_culvert(invert: f32, span: f32) -> Result<CulvertOpening> {
        Ok(CulvertOpening {
            group: Group {
                run: BarrelRun {
                    barrel: Barrel::new(Shape::Box, 3.0, span)?,
                    inlet_invert: invert,
                    outlet_invert: invert - 0.1,
                    length: 40.0,
                    roughness: 0.013,
                    bottom_roughness: None,
                    entrance_loss: 0.5,
                    exit_loss: 1.0,
                    tolerance: 0.01,
                    full_friction: FULL_FRICTION,
                },
                barrels: 2,
                coefficients: coefficients(10, 2, &[])?.0,
                forced_control: None,
            },
            roadway: None,
        })
    }

    #[test]
    fn culvert_openings_balance_barrel_energies_through_the_crossing() -> Result<()> {
        // Two box-culvert openings with real barrel hydraulics; the right
        // inlet is 1 ft higher. Approaches are 100 ft flat sections.
        let crossing = synthetic(vec![
            opening(OpeningKind::Culvert, [0.0, 60.0, 0.0, 60.0]),
            opening(OpeningKind::Culvert, [40.0, 100.0, 40.0, 100.0]),
        ]);
        let authored = AuthoredCrossing {
            crossing,
            approaches: [flat_section(100.0, 150.0), flat_section(100.0, 149.5)],
            openings: vec![
                AuthoredOpening::Culvert(Box::new(box_culvert(150.1, 5.0)?)),
                AuthoredOpening::Culvert(Box::new(box_culvert(151.1, 5.0)?)),
            ],
        };
        let mut evaluator = authored.evaluator(CrossingSettings::default())?;
        let mut previous = f32::NEG_INFINITY;
        for discharge in [20.0, 100.0, 250.0, 400.0] {
            let point = evaluator.solve(discharge, None)?;
            assert_balanced(&point, discharge);
            for (q, energy) in point.discharges.iter().zip(&point.energies) {
                assert_eq!(*q > 0.01, energy.is_some(), "{point:?}");
            }
            assert!(point.point.headwater > previous, "{point:?}");
            previous = point.point.headwater;
            let station = point.stagnation.upstream[0];
            assert!((40.0..=60.0).contains(&station), "{point:?}");
        }

        // The free-flow sampler and range search run on the same solves.
        let curve = evaluator.free_flow_curve(8, None, 400.0, 150.0, 160.0)?;
        assert_eq!(curve.len(), 8);
        assert!(
            curve.windows(2).all(|pair| pair[1][1] >= pair[0][1]),
            "{curve:?}"
        );
        let area = evaluator.opening_area(156.0)?;
        assert_eq!(area, 2.0 * 3.0 * 5.0 + 2.0 * 3.0 * 5.0);
        let range = evaluator.search_range(156.0, None, |_| Ok(0.0))?;
        // The search accepts a stage within its tolerance or a bracket whose
        // discharges differ by at most 1%.
        assert!((range.maximum.headwater - 156.0).abs() < 0.25, "{range:?}");
        let above = evaluator.solve(1.02 * range.maximum.flow, None)?;
        assert!(above.point.headwater > range.maximum.headwater);
        let at_maximum = evaluator.solve(range.maximum.flow, None)?;
        assert_eq!(
            at_maximum.point.headwater.to_bits(),
            range.maximum.headwater.to_bits()
        );

        // A submerged solve uses the tailwater request and stores the label.
        let submerged = evaluator.submerged_curve(153.0, 153.5, &[50.0, 100.0])?;
        assert_eq!(submerged[0], [0.0, 153.5]);
        let free = evaluator.solve(100.0, None)?.point.headwater;
        assert!(submerged[2][1] >= free, "{submerged:?} {free}");
        Ok(())
    }

    #[test]
    fn kentwood_layout_solves_with_floating_stagnation_points() -> Result<()> {
        // Authored Kentwood openings and approaches with analytic opening
        // laws at representative inverts (culvert 211.7 ft from the authored
        // record; main bridge in the channel; relief bridge on the right
        // overbank).
        let crossing = kentwood_crossing();
        let [upstream, downstream] = [kentwood_upstream(), kentwood_downstream()];
        let calls = Calls::default();
        let solvers = analytic(&crossing, &[211.7, 202.7, 211.6], &[2.0, 1.0, 1.5], &calls);
        let mut evaluator = CrossingEvaluator::new(
            crossing.clone(),
            [&upstream, &downstream],
            solvers,
            CrossingSettings::default(),
        )?;
        let ranges = [
            crossing.stagnation_ranges(ApproachFace::Upstream)?,
            crossing.stagnation_ranges(ApproachFace::Downstream)?,
        ];
        for discharge in [1000.0, 8000.0, 20000.0] {
            let point = evaluator.solve(discharge, None)?;
            assert_balanced(&point, discharge);
            for (stations, ranges) in [&point.stagnation.upstream, &point.stagnation.downstream]
                .into_iter()
                .zip(&ranges)
            {
                for (station, range) in stations.iter().zip(ranges) {
                    assert!((range.left..=range.right).contains(station), "{point:?}");
                }
            }
            if discharge == 1000.0 {
                // Only the main channel bridge carries the low flow.
                assert_eq!(point.energies[0], None, "{point:?}");
                assert_eq!(point.energies[2], None, "{point:?}");
            } else {
                assert!(point.discharges[1] > point.discharges[0], "{point:?}");
            }
        }
        Ok(())
    }
}
