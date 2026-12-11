//! Experimental balance of discharge across the openings of one structure.

use anyhow::{Context, Result, ensure};

use crate::culvert::{
    FlowEnergyHistory, assign_reference_discharge, history_flow_balance, reference_discharge_bounds,
};

const ENERGY_SPREAD: f32 = 0.05;
const FAST_UPDATES: usize = 4;
const INACTIVE: f32 = 3.4e38;
pub(super) const MIN_ACTIVE_FLOW: f32 = 0.01;
const MAX_ACTIVE_FLOW: f32 = 3.0e38;

/// Inputs from the hydraulic evaluation of an opening for one rating point.
#[derive(Clone, Copy, Debug)]
pub struct OpeningBalanceLimits {
    /// The energy at which the opening first becomes eligible to carry flow.
    pub dry_energy: f32,
}

struct FastBounds {
    flows: Vec<[f32; 2]>,
    energy: [f32; 2],
}

impl FastBounds {
    fn new(floors: &[f32], total: f32) -> Self {
        Self {
            flows: vec![[0.0, total]; floors.len()],
            energy: [floors.iter().copied().fold(INACTIVE, f32::min), INACTIVE],
        }
    }

    fn history_start(&self, target: f32) -> f32 {
        let [lower, upper] = self.energy;
        if target < lower || target > upper {
            (lower + upper) / 2.0
        } else {
            target
        }
    }
}

/// The last accepted discharge split and the corresponding evaluated energies.
#[derive(Debug)]
pub struct OpeningBalance {
    pub discharges: Vec<f32>,
    pub energies: Vec<Option<f32>>,
    pub converged: bool,
}

impl OpeningBalance {
    /// Combined upstream energy used to seed the final sectional projection.
    /// Only flowing openings with discharge above the cutoff contribute to
    /// the energy. The accepted discharges themselves are preserved.
    pub fn projection_energy(&self) -> Result<f32> {
        ensure!(
            self.discharges.len() == self.energies.len(),
            "opening flows and energies differ in length"
        );
        let (mut flow, mut weighted) = (0.0f32, 0.0f32);
        for (&discharge, &energy) in self.discharges.iter().zip(&self.energies) {
            if let Some(energy) = energy
                && discharge > MIN_ACTIVE_FLOW
                && discharge < MAX_ACTIVE_FLOW
            {
                weighted += discharge * energy;
                flow += discharge;
            }
        }
        ensure!(flow > 0.0, "no flowing opening for sectional projection");
        let energy = weighted / flow;
        ensure!(energy.is_finite(), "invalid combined opening energy");
        Ok(energy)
    }
}

#[derive(Clone, Copy)]
struct EnergyStats {
    min: f32,
    max: f32,
    lowest: usize,
    highest: usize,
    reference: usize,
    active: usize,
    weighted_energy: f32,
    participating_discharge: f32,
}

fn statistics(flows: &[f32], energies: &[Option<f32>]) -> Option<EnergyStats> {
    let mut min = f32::INFINITY;
    let mut max = f32::NEG_INFINITY;
    let mut largest = f32::NEG_INFINITY;
    let (mut lowest, mut highest, mut reference) = (0, 0, 0);
    let (mut flow_sum, mut weighted) = (0.0f32, 0.0f32);
    let mut active = 0;
    for (index, (&flow, &energy)) in flows.iter().zip(energies).enumerate() {
        let Some(energy) = energy else { continue };
        active += 1;
        flow_sum += flow;
        weighted += flow * energy;
        if energy < min {
            min = energy;
            lowest = index;
        }
        if energy > max {
            max = energy;
            highest = index;
        }
        if flow > largest {
            largest = flow;
            reference = index;
        }
    }
    (flow_sum > 0.0).then_some(EnergyStats {
        min,
        max,
        lowest,
        highest,
        reference,
        active,
        weighted_energy: weighted,
        participating_discharge: flow_sum,
    })
}

/// Select up to two elevations for the trial opening areas. The supplied
/// floors belong to openings eligible to participate in the rating point.
pub fn opening_wetting_stages(
    downstream_stage: f32,
    downstream_energy: f32,
    floors: &[f32],
) -> Result<Vec<f32>> {
    ensure!(
        !floors.is_empty() && floors.iter().all(|z| z.is_finite()),
        "invalid multiple-opening wetting floors"
    );
    let receiving = (downstream_stage + downstream_energy) / 2.0;
    ensure!(receiving.is_finite(), "invalid downstream wetting stage");
    let lowest = floors.iter().copied().fold(f32::INFINITY, f32::min);
    let highest = floors.iter().copied().fold(f32::NEG_INFINITY, f32::max);
    let candidate = if receiving > lowest + 0.5 {
        receiving
    } else {
        lowest + 1.0
    };
    let mut stages = vec![candidate.max(highest + 1.0)];
    if highest > candidate + 2.0 {
        stages.push(candidate);
    }
    Ok(stages)
}

/// Balance an experimental rating point. The evaluator supplies the energies
/// in authored order and returns None for a dry opening. It owns section
/// partitioning, receiving-state projection, and any roadway calculation.
pub fn balance_opening_flows(
    limits: &[OpeningBalanceLimits],
    total: f32,
    initial: &[f32],
    max_iterations: u32,
    evaluate: impl FnMut(&[f32]) -> Result<Vec<Option<f32>>>,
) -> Result<OpeningBalance> {
    balance_opening_flows_from_trials(limits, total, &[initial], max_iterations, evaluate)
}

/// Evaluate the wetting trials in order before starting the discharge updates.
/// Earlier trials seed the flow–energy history used to activate dry openings.
/// The first balance pass uses the fixed-stagnation energy tolerance.
pub fn balance_opening_flows_from_trials(
    limits: &[OpeningBalanceLimits],
    total: f32,
    initial: &[&[f32]],
    max_iterations: u32,
    evaluate: impl FnMut(&[f32]) -> Result<Vec<Option<f32>>>,
) -> Result<OpeningBalance> {
    balance_trials(
        limits,
        total,
        initial,
        max_iterations,
        FAST_UPDATES,
        evaluate,
    )
}

fn balance_trials(
    limits: &[OpeningBalanceLimits],
    total: f32,
    initial: &[&[f32]],
    max_iterations: u32,
    fast_updates: usize,
    mut evaluate: impl FnMut(&[f32]) -> Result<Vec<Option<f32>>>,
) -> Result<OpeningBalance> {
    let (&current, earlier) = initial.split_last().context("no opening wetting trial")?;
    ensure!(
        (1..=7).contains(&limits.len())
            && initial.len() <= 2
            && max_iterations > 0
            && total.is_finite()
            && total > 0.0
            && initial.iter().all(|flows| {
                flows.len() == limits.len() && flows.iter().all(|flow| (0.0..=total).contains(flow))
            })
            && limits.iter().all(|opening| opening.dry_energy.is_finite()),
        "invalid multiple-opening balance inputs"
    );

    let floors: Vec<_> = limits.iter().map(|opening| opening.dry_energy).collect();
    let mut histories: Vec<_> = floors.iter().copied().map(FlowEnergyHistory::new).collect();
    let mut bounds = FastBounds::new(&floors, total);
    let mut discharges = current.to_vec();
    let mut best: Option<(f32, Vec<f32>)> = None;
    // The smallest spread seen, even while a dry opening still looks eligible
    // by its invert. A dry opening whose measured initiation energy is above
    // the balanced head never wakes up, so the loop would otherwise end empty.
    let mut fallback: Option<(f32, Vec<f32>)> = None;
    let mut history_pass = false;
    let mut evaluate_trial = |flows: &[f32]| {
        let energies = evaluate(flows)?;
        ensure!(
            energies.len() == limits.len()
                && energies
                    .iter()
                    .zip(flows)
                    .all(|(energy, &flow)| energy.is_none_or(|e| e.is_finite() && flow > 0.0)),
            "invalid multiple-opening trial energies"
        );
        Ok(energies)
    };
    for flows in earlier {
        let energies = evaluate_trial(flows)?;
        if let Some(stats) = statistics(flows, &energies) {
            remember_best(&mut best, flows, &energies, &floors, stats);
        }
        remember_trials(&mut histories, flows, &energies);
    }
    let ceiling = (max_iterations as f32 * 1.5) as usize;
    for iteration in 0..=ceiling {
        let energies = evaluate_trial(&discharges)?;
        let stats = statistics(&discharges, &energies).context("no flowing opening")?;
        let dry_is_eligible = has_eligible_dry_opening(&energies, &floors, stats.max);
        if !dry_is_eligible && meets_energy_spread(stats.max - stats.min, history_pass) {
            return Ok(OpeningBalance {
                discharges,
                energies,
                converged: true,
            });
        }
        remember_best(&mut best, &discharges, &energies, &floors, stats);
        let spread = stats.max - stats.min;
        if fallback
            .as_ref()
            .is_none_or(|(smallest, _)| spread < *smallest)
        {
            fallback = Some((spread, discharges.clone()));
        }
        if iteration == ceiling {
            let (_, discharges) = best
                .or(fallback)
                .context("no eligible multiple-opening allocation")?;
            let energies = evaluate_trial(&discharges)?;
            return Ok(OpeningBalance {
                discharges,
                energies,
                converged: false,
            });
        }

        remember_trials(&mut histories, &discharges, &energies);
        let mean = stats.weighted_energy / stats.participating_discharge;
        if iteration < fast_updates && !history_pass {
            let next = fast_update(
                &floors,
                total,
                &discharges,
                &energies,
                stats,
                &mut histories,
                &mut bounds,
                iteration,
                fast_updates - iteration,
            );
            if let Some(next) = next {
                discharges = next;
                continue;
            }
        }
        // The settled wetting trial is iteration one. The history pass starts
        // within the fast pass's energy bounds and keeps the sampled openings.
        let (_, trial) = history_flow_balance(
            &mut histories,
            &floors,
            &discharges,
            total,
            bounds.history_start(mean),
            iteration + 1,
        );
        history_pass = true;
        ensure!(
            trial.iter().all(|flow| (0.0..=total).contains(flow)),
            "history produced an invalid multiple-opening allocation"
        );
        discharges = trial;
    }
    unreachable!("the iteration ceiling returns a trial or an error")
}

fn meets_energy_spread(spread: f32, history_pass: bool) -> bool {
    if history_pass {
        spread < ENERGY_SPREAD
    } else {
        spread <= ENERGY_SPREAD
    }
}

fn has_eligible_dry_opening(energies: &[Option<f32>], floors: &[f32], highest: f32) -> bool {
    energies
        .iter()
        .zip(floors)
        .any(|(energy, &floor)| energy.is_none() && floor < highest)
}

fn remember_best(
    best: &mut Option<(f32, Vec<f32>)>,
    discharges: &[f32],
    energies: &[Option<f32>],
    floors: &[f32],
    stats: EnergyStats,
) {
    let spread = stats.max - stats.min;
    if !has_eligible_dry_opening(energies, floors, stats.max)
        && best.as_ref().is_none_or(|(smallest, _)| spread < *smallest)
    {
        *best = Some((spread, discharges.to_vec()));
    }
}

fn remember_trials(histories: &mut [FlowEnergyHistory], flows: &[f32], energies: &[Option<f32>]) {
    for ((history, &flow), &energy) in histories.iter_mut().zip(flows).zip(energies) {
        if let Some(energy) = energy {
            history.push(flow, energy);
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn fast_update(
    floors: &[f32],
    total: f32,
    flows: &[f32],
    energies: &[Option<f32>],
    stats: EnergyStats,
    histories: &mut [FlowEnergyHistory],
    bounds: &mut FastBounds,
    iteration: usize,
    remaining_updates: usize,
) -> Option<Vec<f32>> {
    let earliest_dry = floors
        .iter()
        .zip(energies)
        .zip(flows)
        .filter(|((_, e), q)| e.is_none() && **q < MIN_ACTIVE_FLOW)
        .map(|((&floor, _), _)| floor)
        .fold(INACTIVE, f32::min);
    let highest = stats.highest;
    bounds.flows[highest][1] = bounds.flows[highest][1].min(flows[highest]);
    bounds.energy[1] = bounds.energy[1].min(stats.max);
    let lowest = stats.lowest;
    if stats.min < earliest_dry {
        bounds.flows[lowest][0] = bounds.flows[lowest][0].max(flows[lowest]);
        bounds.energy[0] = bounds.energy[0].max(stats.min);
    }

    // The fast update uses the requested total. The history pass divides
    // by participating flow, which can differ when an evaluated opening dries.
    let mut target = stats.weighted_energy / total;
    // Allow one trial to establish the head at an opening whose history still
    // consists of its zero-flow point before the fast pass ends.
    if remaining_updates == 2 {
        for ((&floor, history), &flow) in floors.iter().zip(histories.iter()).zip(flows) {
            if flow < 1.0e38 && !history.has_flowing_sample() {
                target = target.max(floor + 1.0);
            }
        }
    }
    let eligible: Vec<_> = (0..floors.len()).filter(|&i| floors[i] < target).collect();
    let mut next = vec![0.0; flows.len()];
    if eligible.len() == 1 {
        next[eligible[0]] = total;
        return Some(next);
    }
    if !eligible.contains(&stats.reference) {
        return None;
    }
    // The final fast update can try the reference alone if it carried at
    // least half the flow and its upper bound still permits the full flow.
    if remaining_updates == 1
        && flows[stats.reference] >= total * 0.5
        && bounds.flows[stats.reference][1] == total
    {
        next[stats.reference] = total;
        return Some(next);
    }

    let mut other_flow = 0.0f32;
    for &i in eligible.iter().filter(|&&i| i != stats.reference) {
        // Previously flowing openings already have a measured head above
        // their dry floor. A newly enabled opening must use its history.
        let proposal = match energies[i] {
            Some(old) => (flows[i] * (target - floors[i])) / (old - floors[i]),
            None => histories[i].at(target).0,
        };
        next[i] = proposal.min(bounds.flows[i][1]).max(bounds.flows[i][0]);
        other_flow += next[i];
    }
    let reference_bounds = reference_discharge_bounds(
        flows[stats.reference],
        iteration + 1,
        bounds.flows[stats.reference],
        eligible.len() != stats.active,
    );
    assign_reference_discharge(
        &mut next,
        stats.reference,
        total,
        other_flow,
        reference_bounds,
    );
    next.iter()
        .all(|flow| (0.0..=total).contains(flow))
        .then_some(next)
}

/// Result of probing the flow-initiation energies of a frozen crossing.
///
/// When the active set needs to change and a new allocation converges,
/// `rebalanced` contains that allocation. Otherwise the caller can keep the
/// original balance, including its convergence status.
#[derive(Debug)]
pub struct OpeningActivation {
    /// Converged allocation with a different set of flowing openings.
    pub rebalanced: Option<OpeningBalance>,
    /// Effective initiation energies in authored opening order.
    pub initiation_energies: Vec<f32>,
    /// Energies evaluated at the first supported positive flow, when available.
    pub probe_energies: Vec<Option<f32>>,
}

/// Reconcile opening activation using a frozen-geometry hydraulic evaluator.
///
/// The evaluator must keep the receiving state and section partition fixed
/// across calls. It must return one energy per opening in authored order, with
/// `None` for a dry opening. A failed near-zero-flow probe retains the supplied
/// invert energy. A successful probe raises that lower bound as needed.
///
/// The routine preserves the original result when its flowing openings agree
/// with the measured activation thresholds. It only returns a new allocation
/// that changes the active set, conserves discharge, and balances energy.
pub fn reconcile_opening_activation(
    original: &OpeningBalance,
    limits: &[OpeningBalanceLimits],
    total: f32,
    max_iterations: u32,
    mut evaluate: impl FnMut(&[f32]) -> Result<Vec<Option<f32>>>,
) -> Result<OpeningActivation> {
    let count = limits.len();
    ensure!(
        (1..=7).contains(&count)
            && original.discharges.len() == count
            && original.energies.len() == count
            && total.is_finite()
            && total > MIN_ACTIVE_FLOW
            && max_iterations > 0
            && limits.iter().all(|limit| limit.dry_energy.is_finite())
            && original
                .discharges
                .iter()
                .all(|flow| (0.0..=total).contains(flow))
            && original
                .energies
                .iter()
                .flatten()
                .all(|energy| energy.is_finite()),
        "invalid opening activation inputs"
    );
    let probe_flow = MIN_ACTIVE_FLOW.next_up();
    let mut activation = OpeningActivation {
        rebalanced: None,
        initiation_energies: Vec::with_capacity(count),
        probe_energies: Vec::with_capacity(count),
    };
    for (opening, limit) in limits.iter().enumerate() {
        let mut flows = vec![0.0; count];
        flows[opening] = probe_flow;
        let donor = (0..count)
            .filter(|&index| index != opening)
            .max_by(|&a, &b| original.discharges[a].total_cmp(&original.discharges[b]));

        let mut probe = |flows: &[f32]| {
            evaluate(flows)
                .ok()
                .and_then(|energies| energies.get(opening).copied().flatten())
                .filter(|energy| energy.is_finite())
        };
        let paired = donor
            .filter(|_| total > 2.0 * probe_flow)
            .and_then(|index| {
                flows[index] = total - probe_flow;
                probe(&flows)
            });
        let energy = paired.or_else(|| {
            flows.fill(0.0);
            flows[opening] = probe_flow;
            probe(&flows)
        });
        activation.probe_energies.push(energy);
        activation
            .initiation_energies
            .push(energy.map_or(limit.dry_energy, |energy| energy.max(limit.dry_energy)));
    }

    let original_active: Vec<_> = original
        .discharges
        .iter()
        .map(|&flow| flow > MIN_ACTIVE_FLOW)
        .collect();
    let mut previous_active = original_active.clone();
    let mut previous_flows = original.discharges.clone();
    let mut head = original.projection_energy()?;
    let mut visited = Vec::new();

    loop {
        let active: Vec<_> = activation
            .initiation_energies
            .iter()
            .map(|&energy| head > energy)
            .collect();
        if active == previous_active
            || !active.iter().any(|&open| open)
            || visited.contains(&active)
        {
            break;
        }
        visited.push(active.clone());

        let mut initial: Vec<_> = previous_flows
            .iter()
            .zip(&active)
            .map(|(&flow, &open)| if open { flow.max(probe_flow) } else { 0.0 })
            .collect();
        let scale = total / initial.iter().copied().sum::<f32>();
        for (flow, &open) in initial.iter_mut().zip(&active) {
            if open {
                *flow = (scale * *flow).min(total).max(probe_flow);
            }
        }
        let reference = (0..count)
            .filter(|&index| active[index])
            .max_by(|&a, &b| initial[a].total_cmp(&initial[b]))
            .expect("nonempty active opening set");
        initial[reference] = total
            - initial
                .iter()
                .enumerate()
                .filter_map(|(index, &flow)| (index != reference).then_some(flow))
                .sum::<f32>();
        if initial[reference] <= MIN_ACTIVE_FLOW {
            break;
        }

        let pinned: Vec<_> = activation
            .initiation_energies
            .iter()
            .zip(&active)
            .map(|(&energy, &open)| OpeningBalanceLimits {
                dry_energy: if open { energy } else { INACTIVE },
            })
            .collect();
        let result = if active.iter().filter(|&&open| open).count() == 1 {
            evaluate(&initial).map(|energies| OpeningBalance {
                discharges: initial,
                energies,
                converged: true,
            })
        } else {
            balance_opening_flows_from_trials(
                &pinned,
                total,
                &[&initial],
                max_iterations,
                &mut evaluate,
            )
        };
        let Ok(result) = result else { break };
        if result.energies.len() != count
            || !result
                .discharges
                .iter()
                .zip(&result.energies)
                .all(|(&flow, &energy)| {
                    energy.is_some() == (flow > MIN_ACTIVE_FLOW)
                        && energy.is_none_or(f32::is_finite)
                })
        {
            break;
        }
        let Ok(candidate_head) = result.projection_energy() else {
            break;
        };
        let compatible = activation
            .initiation_energies
            .iter()
            .zip(&result.energies)
            .all(|(&energy, solved)| (candidate_head > energy) == solved.is_some());
        let candidate_active: Vec<_> = result.energies.iter().map(Option::is_some).collect();
        if result.converged && compatible && candidate_active != original_active {
            activation.rebalanced = Some(result);
            break;
        }
        head = candidate_head;
        previous_active = candidate_active;
        previous_flows = result.discharges;
    }
    Ok(activation)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_dry_opening_above_its_invert_ends_the_balance_unconverged() -> Result<()> {
        // The second invert lies below the first opening's energy, but the
        // opening never flows (its measured initiation energy is higher).
        // Without a converged trial the balance returns the closest one and
        // leaves the activation check to settle the flowing set.
        let limits = [
            OpeningBalanceLimits { dry_energy: 10.0 },
            OpeningBalanceLimits { dry_energy: 10.02 },
        ];
        let evaluate =
            |flows: &[f32]| Ok(vec![(flows[0] > MIN_ACTIVE_FLOW).then_some(10.05), None]);
        let balance = balance_opening_flows(&limits, 100.0, &[100.0, 0.0], 20, evaluate)?;
        assert!(!balance.converged);
        assert_eq!(balance.discharges, [100.0, 0.0]);
        assert_eq!(balance.energies, [Some(10.05), None]);
        Ok(())
    }

    #[test]
    fn initiation_energy_can_keep_an_opening_dry_above_its_invert() -> Result<()> {
        let limits = [OpeningBalanceLimits { dry_energy: 100.0 }; 2];
        let initial = OpeningBalance {
            discharges: vec![8.0, 2.0],
            energies: vec![Some(100.8), Some(102.1)],
            converged: false,
        };
        let evaluate = |flows: &[f32]| {
            Ok(flows
                .iter()
                .enumerate()
                .map(|(i, &flow)| {
                    (flow > MIN_ACTIVE_FLOW).then_some(if i == 0 {
                        100.0 + flow * 0.1
                    } else {
                        102.0 + flow * 0.05
                    })
                })
                .collect())
        };
        let activation = reconcile_opening_activation(&initial, &limits, 10.0, 20, evaluate)?;
        assert!(activation.initiation_energies[1] > 102.0);
        let solved = activation
            .rebalanced
            .context("expected dry opening removal")?;
        assert_eq!(solved.discharges, [10.0, 0.0]);
        assert_eq!(solved.energies, [Some(101.0), None]);
        assert!(solved.converged);
        let repeated = reconcile_opening_activation(&solved, &limits, 10.0, 20, evaluate)?;
        assert!(repeated.rebalanced.is_none());
        Ok(())
    }

    #[test]
    fn measured_initiation_energy_can_reactivate_an_opening() -> Result<()> {
        let limits = [OpeningBalanceLimits { dry_energy: 100.0 }; 2];
        let initial = OpeningBalance {
            discharges: vec![30.0, 0.0],
            energies: vec![Some(103.0), None],
            converged: false,
        };
        let activation = reconcile_opening_activation(&initial, &limits, 30.0, 20, |flows| {
            Ok(flows
                .iter()
                .enumerate()
                .map(|(i, &flow)| {
                    (flow > MIN_ACTIVE_FLOW).then_some(if i == 0 {
                        100.0 + flow * 0.1
                    } else {
                        102.0 + flow * 0.05
                    })
                })
                .collect())
        })?;
        let solved = activation
            .rebalanced
            .context("expected dry opening activation")?;
        assert!(solved.discharges.iter().all(|&flow| flow > MIN_ACTIVE_FLOW));
        assert_eq!(solved.discharges.iter().sum::<f32>(), 30.0);
        assert!((solved.energies[0].unwrap() - solved.energies[1].unwrap()).abs() < ENERGY_SPREAD);
        Ok(())
    }

    #[test]
    fn projection_energy_reduces_only_eligible_openings_in_authored_order() -> Result<()> {
        let balance = OpeningBalance {
            discharges: vec![400.0, 0.01, 0.01f32.next_up(), 60.0, MAX_ACTIVE_FLOW, 5.0],
            energies: vec![
                Some(155.125),
                Some(5000.0),
                Some(160.0),
                None,
                Some(20.0),
                Some(154.0),
            ],
            converged: true,
        };
        let near = balance.discharges[2];
        let expected =
            ((400.0f32 * 155.125 + near * 160.0) + 5.0 * 154.0) / ((400.0f32 + near) + 5.0);
        assert_eq!(balance.projection_energy()?.to_bits(), expected.to_bits());
        let no_eligible = OpeningBalance {
            discharges: vec![0.01, MAX_ACTIVE_FLOW, 1.0],
            energies: vec![Some(160.0), Some(155.0), None],
            converged: true,
        };
        assert!(no_eligible.projection_energy().is_err());
        Ok(())
    }

    #[test]
    fn opening_wetting_stages_seed_all_openings_then_the_lower_trial() -> Result<()> {
        assert_eq!(
            opening_wetting_stages(198.0, 200.0, &[200.0, 210.0])?,
            [211.0, 201.0]
        );
        assert_eq!(
            opening_wetting_stages(149.0, 151.0, &[151.5, 154.5])?,
            [155.5]
        );
        assert_eq!(
            opening_wetting_stages(210.0, 212.0, &[200.0, 210.0])?,
            [211.0]
        );
        Ok(())
    }

    #[test]
    fn evaluates_the_higher_wetting_allocation_before_the_lower_trial() -> Result<()> {
        let limits = [0.0, 10.0].map(|dry_energy| OpeningBalanceLimits { dry_energy });
        let mut tried = Vec::new();
        let result = balance_opening_flows_from_trials(
            &limits,
            5.0,
            &[&[3.0, 2.0], &[5.0, 0.0]],
            1,
            |flows| {
                tried.push(flows.to_vec());
                Ok(vec![Some(2.0), (flows[1] > 0.0).then_some(11.0)])
            },
        )?;
        assert_eq!(tried, [vec![3.0, 2.0], vec![5.0, 0.0]]);
        assert_eq!(result.discharges, [5.0, 0.0]);
        assert!(result.converged);
        Ok(())
    }

    #[test]
    fn dry_opening_below_the_highest_energy_requires_another_trial() -> Result<()> {
        let limits = [
            OpeningBalanceLimits { dry_energy: 0.0 },
            OpeningBalanceLimits { dry_energy: 5.0 },
        ];
        let mut trials = 0;
        let result = balance_opening_flows(&limits, 12.0, &[12.0, 0.0], 1, |q| {
            trials += 1;
            assert_eq!(q.iter().sum::<f32>(), 12.0);
            Ok(vec![Some(9.0), None])
        });
        // The dry opening's invert (5.0) lies below the flowing energy (9.0),
        // so the first trial is not accepted and another one is made. The
        // opening never wets, so the balance ends with the closest trial
        // (unconverged) instead of failing outright.
        assert!(trials >= 2);
        assert!(!result?.converged);
        Ok(())
    }

    #[test]
    fn accepts_the_energy_spread_limit_when_a_dry_opening_is_ineligible() -> Result<()> {
        let limits =
            [0.0, 0.0, ENERGY_SPREAD].map(|dry_energy| OpeningBalanceLimits { dry_energy });
        let mut trials = 0;
        let result = balance_opening_flows(&limits, 12.0, &[8.0, 4.0, 0.0], 1, |_| {
            trials += 1;
            Ok(vec![Some(0.0), Some(ENERGY_SPREAD), None])
        })?;
        assert_eq!(trials, 1);
        assert!(result.converged);
        Ok(())
    }

    #[test]
    fn wetting_trial_scales_each_flowing_opening_by_the_head_ratio() -> Result<()> {
        let limits = [0.0, 5.0].map(|dry_energy| OpeningBalanceLimits { dry_energy });
        let mut tried = Vec::new();
        let result = balance_opening_flows_from_trials(&limits, 12.0, &[&[8.0, 4.0]], 2, |q| {
            tried.push(q.to_vec());
            if tried.len() == 1 {
                Ok(vec![Some(8.0), Some(16.0)])
            } else {
                Ok(vec![Some(9.0), Some(9.0)])
            }
        })?;
        assert!(result.converged);
        assert_eq!(tried.len(), 2);
        let target = (8.0f32 * 8.0 + 4.0 * 16.0) / 12.0;
        let scaled = (4.0 * (target - 5.0)) / (16.0 - 5.0);
        assert_eq!(tried[1], [12.0 - scaled, scaled]);
        Ok(())
    }

    #[test]
    fn final_fast_update_tries_a_dominant_reference_if_its_bound_permits_it() {
        let floors = [0.0, 5.0];
        let flows = [12.0, 0.0];
        let energies = [Some(9.0), None];
        let stats = statistics(&flows, &energies).unwrap();
        let mut histories = floors.map(FlowEnergyHistory::new);
        histories[1].push(4.0, 16.0);
        let mut bounds = FastBounds::new(&floors, 12.0);

        let early = fast_update(
            &floors,
            12.0,
            &flows,
            &energies,
            stats,
            &mut histories,
            &mut bounds,
            0,
            4,
        );
        assert_eq!(early.as_deref(), Some([10.0, 2.0].as_slice()));

        let final_trial = fast_update(
            &floors,
            12.0,
            &flows,
            &energies,
            stats,
            &mut histories,
            &mut bounds,
            3,
            1,
        );
        assert_eq!(final_trial.as_deref(), Some(flows.as_slice()));

        let flows = [10.0, 2.0];
        let energies = [Some(9.0), Some(10.0)];
        let stats = statistics(&flows, &energies).unwrap();
        let mut bounds = FastBounds::new(&floors, 12.0);
        let final_trial = fast_update(
            &floors,
            12.0,
            &flows,
            &energies,
            stats,
            &mut histories,
            &mut bounds,
            3,
            1,
        );
        assert_eq!(final_trial.as_deref(), Some([12.0, 0.0].as_slice()));

        bounds.flows[stats.reference][1] = 11.0;
        let final_trial = fast_update(
            &floors,
            12.0,
            &flows,
            &energies,
            stats,
            &mut histories,
            &mut bounds,
            3,
            1,
        )
        .unwrap();
        let target = (10.0f32 * 9.0 + 2.0 * 10.0) / 12.0;
        let other = (2.0 * (target - 5.0)) / (10.0 - 5.0);
        assert_eq!(final_trial, [12.0 - other, other]);
    }

    #[test]
    fn history_starts_inside_the_fast_energy_bracket() {
        let mut bounds = FastBounds::new(&[10.0, 12.0], 5.0);
        bounds.energy = [14.0, 18.0];
        assert_eq!(bounds.history_start(13.0), 16.0);
        assert_eq!(bounds.history_start(19.0), 16.0);
        assert_eq!(bounds.history_start(17.0), 17.0);
    }

    #[test]
    fn history_updates_recenter_on_the_evaluated_opening_energies() -> Result<()> {
        let total = 30.0;
        let floors = [0.0, 4.0];
        let limits = floors.map(|dry_energy| OpeningBalanceLimits { dry_energy });
        let wet = [27.0, 3.0];
        let dry = [total, 0.0];
        let wet_energies = [Some(3.727), Some(4.6)];
        let dry_energies = [Some(4.03), None];
        let mut histories = floors.map(FlowEnergyHistory::new);
        remember_trials(&mut histories, &wet, &wet_energies);
        remember_trials(&mut histories, &dry, &dry_energies);
        let (prior_target, first) =
            history_flow_balance(&mut histories, &floors, &dry, total, 4.03, 1);
        let first_energies = [Some(1.0 + first[0] * 0.101), Some(4.0 + first[1] * 0.2)];
        remember_trials(&mut histories, &first, &first_energies);
        let first_stats = statistics(&first, &first_energies).unwrap();
        let mean = first_stats.weighted_energy / first_stats.participating_discharge;
        let (_, carried) = history_flow_balance(
            &mut histories.clone(),
            &floors,
            &first,
            total,
            prior_target,
            2,
        );
        let (_, expected) = history_flow_balance(&mut histories, &floors, &first, total, mean, 2);
        assert_ne!(expected, carried);

        let mut tried = Vec::new();
        let result = balance_trials(&limits, total, &[&wet, &dry], 4, 0, |q| {
            tried.push(q.to_vec());
            Ok(match tried.len() {
                1 => wet_energies.to_vec(),
                2 => dry_energies.to_vec(),
                3 => first_energies.to_vec(),
                _ => vec![Some(4.1), Some(4.1)],
            })
        })?;
        assert!(result.converged);
        assert_eq!(tried[2], first);
        assert_eq!(tried[3], expected);
        Ok(())
    }

    #[test]
    fn fast_and_history_passes_apply_different_spread_boundaries() {
        assert!(meets_energy_spread(ENERGY_SPREAD.next_down(), true));
        assert!(!meets_energy_spread(ENERGY_SPREAD, true));
        assert!(meets_energy_spread(ENERGY_SPREAD, false));
        assert!(!meets_energy_spread(ENERGY_SPREAD.next_up(), false));
    }

    #[test]
    fn fast_update_uses_requested_discharge_with_a_nonparticipating_opening() -> Result<()> {
        let limits = [0.0, 0.0, 500.0].map(|dry_energy| OpeningBalanceLimits { dry_energy });
        let mut tried = Vec::new();
        balance_opening_flows(&limits, 12.0, &[7.0, 4.0, 1.0], 1, |q| {
            tried.push(q.to_vec());
            if tried.len() == 1 {
                Ok(vec![Some(8.0), Some(16.0), None])
            } else {
                Ok(vec![Some(9.0), Some(9.0), None])
            }
        })?;
        let second = 4.0f32 * ((7.0 * 8.0 + 4.0 * 16.0) / 12.0) / 16.0;
        assert_eq!(tried[1], [12.0 - second, second, 0.0]);
        Ok(())
    }

    #[test]
    fn fast_update_balances_the_reference_residual_in_authored_order() -> Result<()> {
        let limit = OpeningBalanceLimits { dry_energy: 0.0 };
        let mut trials = 0;
        let result = balance_opening_flows(&[limit; 2], 12.0, &[8.0, 4.0], 1, |q| {
            trials += 1;
            if trials == 1 {
                return Ok(vec![Some(8.0), Some(16.0)]);
            }
            let second = 4.0 * ((8.0 * 8.0 + 16.0 * 4.0) / 12.0) / 16.0;
            assert_eq!(q, &[12.0 - second, second]);
            Ok(vec![Some(9.0), Some(9.03125)])
        })?;
        assert_eq!(trials, 2);
        assert!(result.converged);
        Ok(())
    }
}
