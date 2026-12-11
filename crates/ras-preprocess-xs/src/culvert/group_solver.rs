//! The native barrel-group solver: the initial split,
//! the fast update with statistics and flags, the
//! history-interpolation fallback and the best allocation of
//! Every quantity is binary32 and every sum runs in group order.

use std::cell::RefCell;
use std::collections::HashMap;

use anyhow::{Result, ensure};

use super::{Group, group_estimate, initial_split};
use crate::culvert::interpolate;

const SENTINEL: f32 = 3.4e38;
const LIMIT: f32 = 3.0e38;
/// Context field A: the group energy-spread tolerance.
const SPREAD: f32 = 0.03;
/// Context field B: the fallback ceiling.
const CEILING: usize = 20;
const HISTORY: usize = 20;
const NEAR: f32 = 0.01;

pub(crate) fn reference_discharge_bounds(
    flow: f32,
    iteration: usize,
    [lower, upper]: [f32; 2],
    active_count_changed: bool,
) -> [f32; 2] {
    let (mut up, mut down) = if iteration < 5 {
        (1.8 * flow, flow * 0.5)
    } else if iteration < 9 {
        (1.5 * flow, flow * 0.7)
    } else {
        (1.3 * flow, flow * 0.8)
    };
    if active_count_changed {
        up *= 1.5;
        down *= 0.7;
    }
    [down.max(lower), up.min(upper)]
}

/// Finish a split by assigning the residual discharge to the reference
/// opening. If it lies outside the trial bounds, adjust the other openings
/// in authored order before computing the residual again.
pub(crate) fn assign_reference_discharge(
    flows: &mut [f32],
    reference: usize,
    total: f32,
    other_total: f32,
    [down, up]: [f32; 2],
) {
    let rest = total - other_total;
    if rest >= down && rest <= up {
        flows[reference] = rest;
        return;
    }
    let bound = if rest > up { up } else { down };
    let mut others = 0.0f32;
    for (index, flow) in flows.iter_mut().enumerate() {
        if index == reference || *flow >= LIMIT {
            continue;
        }
        if other_total > 0.0 {
            *flow = ((*flow / other_total) * (bound - other_total)) + *flow;
        }
        others += *flow;
    }
    flows[reference] = total - others;
}

/// The old head and regime of each group. leaves them untouched for
/// a group that did not flow, so they carry over from the previous point
/// solve; this map keeps them per group slice.
#[derive(Clone, Copy, Debug, Default)]
struct Old {
    head: f32,
    submerged: bool,
}

thread_local! {
    static OLD: RefCell<HashMap<usize, Vec<Old>>> = RefCell::new(HashMap::new());
}

/// Forget the carried group state (start of a run).
pub fn reset_group_state() {
    OLD.with(|o| o.borrow_mut().clear());
}

/// A group's (q, E) history.
#[derive(Clone, Debug)]
pub(crate) struct FlowEnergyHistory {
    points: Vec<(f32, f32)>,
    /// One-based index of the latest insertion or bracket.
    last: usize,
}

impl FlowEnergyHistory {
    pub(crate) fn new(dry: f32) -> Self {
        Self {
            points: vec![(0.0, dry)],
            last: 1,
        }
    }

    pub(crate) fn has_flowing_sample(&self) -> bool {
        self.points.len() > 1
    }

    pub(crate) fn push(&mut self, q: f32, e: f32) {
        if self.points.len() >= HISTORY {
            return;
        }
        let n = self.points.len();
        let contradicting: Vec<usize> = (1..n)
            .filter(|&i| {
                let (qi, ei) = self.points[i];
                (q <= qi && ei <= e) || (qi <= q && e <= ei)
            })
            .collect();
        if let (Some(&first), Some(&last)) = (contradicting.first(), contradicting.last()) {
            if last == n - 1 {
                self.points.truncate(first);
            } else {
                self.points.drain(first..=last);
            }
        }
        let at = self.points.partition_point(|p| p.0 <= q);
        self.points.insert(at, (q, e));
        self.last = at + 1;
    }

    /// the discharge at energy `e`, with the upper and lower
    /// energies it reports.
    pub(crate) fn at(&mut self, e: f32) -> (f32, f32, f32) {
        let p = &self.points;
        let n = p.len();
        let energy = |i: usize| p[i - 1].1;
        let flow = |i: usize| p[i - 1].0;
        if n < 2 {
            return (0.0, SENTINEL, energy(1));
        }
        let start = self.last.max(2).min(n);
        let (mut q, upper, lower);
        let mut last = self.last;
        if (e - energy(start)).abs() <= NEAR {
            // Begin at the cached point so an unchanged bracket uses its successor.
            q = flow(start);
            let mut j = start;
            let mut low = energy(start - 1);
            if e < low + NEAR {
                loop {
                    low = energy(j - 1);
                    j -= 1;
                    if j == 1 || e > low + NEAR {
                        break;
                    }
                }
            }
            lower = low;
            upper = if j < n && e + NEAR <= energy(j + 1) {
                energy(j + 1)
            } else {
                SENTINEL
            };
        } else {
            // Walk onto exact ties. The outer points can only be the far end.
            let mut j = if start >= n { n - 1 } else { start };
            let up = energy(j) < e || j == 1;
            let next = |j: usize| if up { j + 1 } else { j - 1 };
            let inside = |k: usize| 1 < k && k < n;
            while inside(next(j)) {
                let k = next(j);
                if (up && e < energy(k)) || (!up && e > energy(k)) {
                    break;
                }
                j = k;
            }
            let k = next(j);
            let (lo, hi) = (j.min(k), j.max(k));
            let (near, far) = (j, k);
            q = interpolate(energy(near), flow(near), energy(far), flow(far), e);
            if lo == 1 {
                let q2 = flow(2);
                q *= q * q / (q2 * q2);
            }
            last = near;
            upper = if flow(hi) > q + NEAR {
                energy(hi)
            } else {
                SENTINEL
            };
            lower = if q < flow(lo) + NEAR && lo != 1 {
                energy(lo - 1)
            } else {
                energy(lo)
            };
        }
        // The smallest positive stored flow controls the return value even
        // when the target lies inside the interval above the dry anchor.
        let q2 = flow(2);
        if q < q2 {
            q = q2 / 2.0;
        }
        self.last = last;
        (q, upper, lower)
    }
}

/// The fixed inputs of one group solve.
pub struct GroupProblem<'a> {
    pub groups: &'a [Group],
    pub flow: f32,
    pub downstream_energy: f32,
    pub count_barrels: bool,
}

/// The returned energy (discharge-weighted mean of the last evaluated
/// allocation) and that allocation.
#[derive(Clone, Debug)]
pub struct GroupSolution {
    pub energy: f32,
    pub discharge: Vec<f32>,
    pub energies: Vec<f32>,
    /// Allocations in evaluation order (diagnostics).
    pub evaluated: Vec<Vec<f32>>,
}

struct Stats {
    max: f32,
    min: f32,
    hi: usize,
    lo: usize,
    mean: f32,
}

/// Weighted mean, extremes and their indices over the flowing groups.
fn stats(q: &[f32], e: &[f32]) -> Stats {
    let mut num = 0.0f32;
    let mut den = 0.0f32;
    let (mut max, mut min) = (f32::NEG_INFINITY, f32::INFINITY);
    let (mut hi, mut lo) = (usize::MAX, usize::MAX);
    for j in 0..q.len() {
        if e[j] >= LIMIT {
            continue;
        }
        num += e[j] * q[j];
        den += q[j];
        if e[j] > max {
            max = e[j];
            hi = j;
        }
        if e[j] < min {
            min = e[j];
            lo = j;
        }
    }
    Stats {
        max,
        min,
        hi,
        lo,
        mean: num / den,
    }
}

/// The native group solver for two or more groups. `evaluate` solves each
/// group at its discharge and returns its energy (3.4e38 for a group with
/// no flow).
pub fn solve_groups(
    problem: &GroupProblem<'_>,
    mut evaluate: impl FnMut(&[f32]) -> Result<Vec<f32>>,
) -> Result<GroupSolution> {
    let groups = problem.groups;
    let n = groups.len();
    let total = problem.flow;
    ensure!(n >= 2, "the group solver needs two or more groups");
    let key = groups.as_ptr() as usize;
    let mut old: Vec<Old> = OLD
        .with(|o| o.borrow().get(&key).cloned())
        // at a structure's first group solve the state arrays
        // hold the debug-heap fill 0xCDCDCDCD (-431,602,080 as binary32);
        // bit 0 is set, so the regime words read as submerged.
        .unwrap_or_else(|| {
            vec![
                Old {
                    head: f32::from_bits(0xCDCD_CDCD),
                    submerged: true,
                };
                n
            ]
        });
    let z_u: Vec<f32> = groups.iter().map(|g| g.run.inlet_invert).collect();
    // Record field C, the group's higher invert max(z_in, z_out): the split
    // elevation, the flow floor of the flags and fallback, and the balance
    // test all read it (68770 free row 1 starts at z_max + 1 = 163.35 with
    // native's 2.2635503 / 1.2736546; 54344 rows 1-2 replay native's group
    // iterations and energies). Heads and regimes stay on the inlet invert.
    let z_f: Vec<f32> = groups
        .iter()
        .map(|g| g.run.inlet_invert.max(g.run.outlet_invert))
        .collect();
    let rise: Vec<f32> = groups.iter().map(|g| g.run.barrel.rise()).collect();
    let mut upper = vec![total; n];
    let mut lower = vec![0.0f32; n];
    let mut history: Vec<FlowEnergyHistory> =
        z_f.iter().map(|&z| FlowEnergyHistory::new(z)).collect();
    let mut evaluated = Vec::new();
    let debug = std::env::var("C1_DEBUG_GROUP_Q")
        .ok()
        .and_then(|v| v.parse::<f32>().ok())
        .is_some_and(|v| v == total)
        || super::gated();
    if debug {
        eprintln!(
            "group solve Q {total} old {:?}",
            old.iter()
                .map(|o| (o.head, o.submerged))
                .collect::<Vec<_>>()
        );
    }
    let mut eval = |q: &[f32], evaluated: &mut Vec<Vec<f32>>| -> Result<Vec<f32>> {
        evaluated.push(q.to_vec());
        let e = evaluate(q)?;
        if debug {
            let s = stats(q, &e);
            eprintln!(
                "  q {:?} e {:?} spread {} mean {} bits q {:x?} e {:x?} mean {:x}",
                q,
                e,
                s.max - s.min,
                s.mean,
                q.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                e.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                s.mean.to_bits()
            );
        }
        Ok(e)
    };
    let mut best: (f32, Vec<f32>) = (SENTINEL, Vec::new());
    // statistics, balance and the best allocation.
    let record = |q: &[f32], e: &[f32], best: &mut (f32, Vec<f32>)| -> (Stats, bool) {
        let s = stats(q, e);
        // A dry group below the mean participating energy makes the split unbalanced.
        let balanced = !(0..n).any(|j| e[j] >= LIMIT && z_f[j] < s.mean);
        let spread = (s.max - s.min).abs();
        if balanced && spread < best.0 {
            *best = (spread, q.to_vec());
        }
        (s, balanced)
    };
    let push = |history: &mut [FlowEnergyHistory], q: &[f32], e: &[f32]| {
        for j in 0..n {
            if e[j] < LIMIT {
                history[j].push(q[j], e[j]);
            }
        }
    };

    // 1. Initial allocation: one or two trial elevations.
    let z_min = z_f.iter().copied().fold(f32::INFINITY, f32::min);
    let z_max = z_f.iter().copied().fold(f32::NEG_INFINITY, f32::max);
    let ed = problem.downstream_energy;
    let original = if z_f.iter().any(|&z| z + 0.5 < ed) {
        ed
    } else {
        (ed + 0.1).max(z_min + 1.0)
    };
    let mut trials = vec![original.max(z_max + 1.0)];
    if original < z_max - 2.0 {
        trials.push(original);
    }
    let mut q = Vec::new();
    let mut e = Vec::new();
    let mut max_energy = SENTINEL;
    for z in trials {
        q = initial_split(groups, total, z, problem.count_barrels);
        e = eval(&q, &mut evaluated)?;
        max_energy = record(&q, &e, &mut best).0.max;
        push(&mut history, &q, &e);
    }
    // 2. Push the current allocation again.
    push(&mut history, &q, &e);

    let finish = |q: Vec<f32>, e: Vec<f32>, old: Vec<Old>, evaluated: Vec<Vec<f32>>| {
        OLD.with(|o| o.borrow_mut().insert(key, old));
        let s = stats(&q, &e);
        Ok(GroupSolution {
            energy: s.mean,
            discharge: q,
            energies: e,
            evaluated,
        })
    };
    let mut converged = false;
    let mut k = 0usize;
    // 3. Fast stage.
    let z = loop {
        // Statistics.
        let s = stats(&q, &e);
        let z = s.mean;
        let reference =
            (0..n)
                .filter(|&j| e[j] < LIMIT)
                .fold(None, |r: Option<usize>, j| match r {
                    Some(r) if q[j] > q[r] => Some(j),
                    None => Some(j),
                    r => r,
                });
        let Some(reference) = reference else {
            return finish(q, e, old, evaluated);
        };
        let flowing = (0..n).filter(|&j| e[j] < LIMIT).count();
        let f = (0..n)
            .filter(|&j| e[j] >= LIMIT && q[j] < 0.01)
            .map(|j| z_f[j])
            .fold(SENTINEL, f32::min);
        for j in 0..n {
            if e[j] < LIMIT {
                old[j] = Old {
                    head: e[j] - z_u[j],
                    submerged: z_u[j] + rise[j] < e[j],
                };
            }
        }
        if s.max - s.min <= SPREAD {
            converged = true;
        }
        if (0..n).any(|j| e[j] >= LIMIT && z_f[j] < s.max) {
            converged = false;
        }
        if converged {
            return finish(q, e, old, evaluated);
        }
        if k >= 4 {
            break z;
        }
        // Flags and limits.
        let mut eligible = Vec::new();
        let mut new_submerged = vec![false; n];
        let mut new_head = vec![0.0f32; n];
        for j in 0..n {
            if q[j] >= LIMIT {
                continue;
            }
            if e[j] < LIMIT {
                if j == s.hi {
                    upper[j] = upper[j].min(q[j]);
                }
                if j == s.lo && e[j] < f {
                    lower[j] = lower[j].max(q[j]);
                }
            }
            if max_energy <= z_f[j] {
                q[j] = SENTINEL;
            } else if z <= z_f[j] {
                q[j] = 0.0;
            } else {
                eligible.push(j);
                new_head[j] = z - z_u[j];
                new_submerged[j] = !(z < z_u[j] + rise[j]);
            }
        }
        if eligible.len() == 1 {
            q[eligible[0]] = total;
        } else {
            // Update.
            let mut sum = 0.0f32;
            for &j in eligible.iter().filter(|&&j| j != reference) {
                let flowed = e[j] < LIMIT;
                let mut next = if old[j].submerged && new_submerged[j] {
                    (q[j] * new_head[j]) / old[j].head
                } else {
                    let (qe, ae) = group_estimate(&groups[j], z, new_submerged[j]);
                    if !flowed || old[j].submerged != new_submerged[j] {
                        qe
                    } else {
                        let a_old = groups[j].run.barrel.at(old[j].head).area;
                        let rho = ae / a_old;
                        let d = (rho - 1.0).abs();
                        if debug {
                            eprintln!(
                                "    area path j {j} z {z} h_old {} h_new {} qe {qe} ae {ae} a_old {a_old} rho {rho} rho*q {} (q*ae)/a {} q*(ae/a) {} ae*(q/a) {}",
                                old[j].head,
                                new_head[j],
                                rho * q[j],
                                (q[j] * ae) / a_old,
                                q[j] * (ae / a_old),
                                ae * (q[j] / a_old)
                            );
                        }
                        if d <= 0.25 {
                            rho * q[j]
                        } else if d <= 0.75 {
                            ((rho * q[j]) + qe) / 2.0
                        } else {
                            qe
                        }
                    }
                };
                next = next.min(upper[j]).max(lower[j]);
                q[j] = next;
                sum = next + sum;
            }
            let [down, up] = reference_discharge_bounds(
                q[reference],
                k,
                [lower[reference], upper[reference]],
                eligible.len() != flowing,
            );
            if debug {
                let rest = total - sum;
                eprintln!(
                    "    ref {reference} q {q:?} sum {sum} rest {rest} up {up} down {down} U {upper:?} L {lower:?}"
                );
            }
            assign_reference_discharge(&mut q, reference, total, sum, [down, up]);
        }
        e = eval(&q, &mut evaluated)?;
        max_energy = record(&q, &e, &mut best).0.max;
        push(&mut history, &q, &e);
        k += 1;
    };

    // 4. Fallback.
    let mut e0 = z;
    loop {
        let (dagger, next) = history_flow_balance(&mut history, &z_f, &q, total, e0, k);
        q = next;
        e = eval(&q, &mut evaluated)?;
        let (s, balanced) = record(&q, &e, &mut best);
        if s.max - s.min < SPREAD && balanced {
            return finish(q, e, old, evaluated);
        }
        if k >= CEILING {
            if !best.1.is_empty() {
                q = best.1.clone();
            }
            e = eval(&q, &mut evaluated)?;
            record(&q, &e, &mut best);
            return finish(q, e, old, evaluated);
        }
        push(&mut history, &q, &e);
        k += 1;
        e0 = dagger;
    }
}

/// the group discharges at energy `e` from the histories, their
/// sum, the smallest upper and largest lower energy, the largest group and
/// the count of interpolated groups.
struct GroupSum {
    flows: Vec<f32>,
    sum: f32,
    upper: f32,
    lower: f32,
    largest: usize,
    count: usize,
}

fn group_sum(history: &mut [FlowEnergyHistory], z_f: &[f32], q: &[f32], e: f32) -> GroupSum {
    let n = q.len();
    let mut flows = q.to_vec();
    let mut sum = 0.0f32;
    let mut upper = SENTINEL;
    let mut lower = f32::NEG_INFINITY;
    let mut largest = usize::MAX;
    let mut count = 0;
    for j in 0..n {
        if e <= z_f[j] || q[j] >= LIMIT {
            if q[j] < LIMIT {
                flows[j] = 0.0;
            }
            if z_f[j] > e {
                upper = upper.min(z_f[j]);
            }
            continue;
        }
        let before = history[j].last;
        let (r, u, l) = history[j].at(e);
        if std::env::var_os("C1_DEBUG_FALLBACK").is_some() {
            eprintln!(
                "      group {j} at {e}: last {before} points {:?} -> {r} ({:#x})",
                history[j].points,
                r.to_bits()
            );
        }
        flows[j] = r;
        sum += r;
        upper = upper.min(u);
        lower = lower.max(l);
        if largest == usize::MAX || r > flows[largest] {
            largest = j;
        }
        count += 1;
    }
    GroupSum {
        flows,
        sum,
        upper,
        lower,
        largest,
        count,
    }
}

pub(crate) fn history_flow_balance(
    history: &mut [FlowEnergyHistory],
    z_f: &[f32],
    q: &[f32],
    total: f32,
    e0: f32,
    k: usize,
) -> (f32, Vec<f32>) {
    let start = group_sum(history, z_f, q, e0);
    let rising = start.sum < total;
    let (mut ea, mut sa) = (e0, start.sum);
    let (mut upper, mut lower) = (start.upper, start.lower);
    let (mut eb, mut sb) = (e0, start.sum);
    for _ in 0..26 {
        let mut last = false;
        eb = if rising {
            if upper > LIMIT {
                last = true;
                ea + 10.0
            } else {
                upper
            }
        } else {
            lower
        };
        let next = group_sum(history, z_f, q, eb);
        sb = next.sum;
        if (rising && sb >= total) || (!rising && sb <= total) || last {
            break;
        }
        (ea, sa) = (eb, sb);
        upper = next.upper;
        lower = next.lower;
    }
    let dagger = interpolate(sa, ea, sb, eb, total);
    let at = group_sum(history, z_f, q, dagger);
    let mut out = at.flows;
    let g = at.largest;
    if k < 16 && g != usize::MAX {
        let c = total - ((total / at.count as f32) / out[g]) * (total - at.sum);
        // On c itself, a divide guard only.
        if c.abs() > 1.0e-4 {
            let ratio = total / c;
            for v in out.iter_mut().filter(|v| **v < LIMIT) {
                *v *= ratio;
            }
            let others = (0..out.len())
                .filter(|&j| j != g && out[j] < LIMIT)
                .fold(0.0f32, |acc, j| acc + out[j]);
            out[g] = total - others;
        } else {
            out[g] = total;
        }
    } else {
        let sum = out
            .iter()
            .filter(|v| **v < 1.0e38)
            .fold(0.0f32, |a, v| a + v);
        let ratio = total / sum;
        for v in out.iter_mut().filter(|v| **v < 1.0e38) {
            *v *= ratio;
        }
    }
    (dagger, out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dry_anchor_bracket_returns_half_the_first_positive_flow() {
        let mut history = FlowEnergyHistory::new(20.0);
        history.push(32.0, 24.0);

        assert_eq!(history.at(21.0).0, 16.0);
        assert_eq!(history.at(23.5).0, 16.0);
        assert_eq!(history.at(24.0).0, 32.0);
        assert_eq!(history.at(25.0).0, 62.5);
    }

    #[test]
    fn history_walk_keeps_an_exact_interior_point() {
        let mut history = FlowEnergyHistory {
            points: vec![
                (0.0, 0.0),
                (10.0, 1.0),
                (20.0, 2.0),
                (30.0, 3.0),
                (40.0, 4.0),
            ],
            last: 2,
        };
        assert_eq!(history.at(3.0), (30.0, 4.0, 2.0));
        assert_eq!(history.last, 4);
        assert_eq!(history.at(3.005), (30.0, 4.0, 2.0));
        assert_eq!(history.at(2.0), (20.0, SENTINEL, 1.0));
        assert_eq!(history.last, 3);
    }
}
