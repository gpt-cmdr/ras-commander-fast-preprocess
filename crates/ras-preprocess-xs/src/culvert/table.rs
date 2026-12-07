//! The whole culvert family of curves (structure HTAB `Info` and `Values`)
//! on the barrel-only path: range, free-flow curve, submerged curves and
//! packing. Any point solve whose upstream energy reaches the roadway weir
//! (minimum + 0.01) needs the culvert/roadway iteration the native routine, which is
//! not implemented; such a family is refused, never approximated.

use anyhow::{Context, Result, ensure};

use super::{
    Culvert, FreeFlowPoint, FreeFlowRow, PointSolve, Range, generate_free_flow, inlet_area_sum,
    pack, seed_grid_capped, solve_crossing, solve_curve, submerged_tailwaters,
};
use crate::bridge::SectionHydraulics;

// The upper search allows another 0.01 ft for the computed approach
// stage. Lower-range acceptance uses energy and its own 0.5 ft tolerance.
const UPPER_STAGE_TOLERANCE: f32 = 0.51;

/// The native family arrays and the counts behind them.
#[derive(Clone, Debug)]
pub struct Family {
    pub info: Vec<[i32; 2]>,
    pub values: Vec<[f32; 2]>,
    /// Free-flow rows with their tailwater.
    pub free: Vec<FreeFlowRow>,
    /// Point solves made (range, free flow and submerged).
    pub point_solves: usize,
    /// Solved submerged curves before packing (diagnostics).
    pub solved: Vec<Vec<[f32; 2]>>,
    /// Submerged-curve tailwaters (diagnostics).
    pub tailwaters: Vec<f32>,
}

impl Family {
    /// `Max number Submerged points`: the longest submerged curve.
    pub fn max_submerged_points(&self) -> i32 {
        self.info[1..].iter().map(|r| r[1]).max().unwrap_or(0)
    }
}

/// Generate the family of one culvert structure.
pub fn generate(
    culvert: &Culvert,
    downstream: &SectionHydraulics<'_>,
    upstream: &SectionHydraulics<'_>,
) -> Result<Family> {
    let request = &culvert.request;
    let hw_max = request.hw_max;
    ensure!(hw_max.is_finite(), "culvert HTAB HW Max is not set");
    // Range word 0x0e: the upstream internal section's road minimum.
    let weir = culvert.lower_target().unwrap_or(f32::INFINITY);
    let mut solves = 0usize;
    let debug = std::env::var_os("C1_DEBUG_RANGE").is_some();
    if debug {
        eprintln!("range: HW max {hw_max} lower target {weir}");
        if let Some(road) = culvert.roadway.as_ref() {
            let (mut lo, mut hi) = (weir - 50.0, hw_max + 50.0);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if road.flow(mid, f32::MIN, f32::MIN).total > 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            let crowns: Vec<(f32, f32)> = culvert
                .groups
                .iter()
                .map(|g| {
                    (
                        g.run.inlet_invert + g.run.barrel.rise(),
                        g.run.outlet_invert + g.run.barrel.rise(),
                    )
                })
                .collect();
            let bank_min = road
                .spans
                .iter()
                .filter(|s| s.left >= road.banks[0] && s.right <= road.banks[1])
                .flat_map(|s| [s.crest_left, s.crest_right])
                .fold(f32::INFINITY, f32::min);
            eprintln!(
                "range-candidates {}: deck_min {:?} crest_min {} weir_first {hi} bank_crest_min {bank_min} crowns {crowns:?} us_bed {} ds_bed {}",
                culvert.name,
                culvert.roadway_minimum,
                road.lowest_crest(),
                upstream.section().invert(),
                downstream.section().invert()
            );
        }
    }
    let mut solve = |flow: f32, tailwater: Option<f32>| {
        solves += 1;
        let p = solve_crossing(culvert, downstream, upstream, flow, tailwater);
        if debug && tailwater.is_none() {
            match &p {
                Ok(p) => eprintln!(
                    "range/free solve {solves}: Q {flow} E {} HW {} TW {}",
                    p.energy, p.headwater, p.boundary.stage
                ),
                Err(e) => eprintln!("range/free solve {solves}: Q {flow} failed {e:#}"),
            }
        }
        p
    };

    let range = find_rating_range(
        RatingRangeInputs {
            hw_max,
            lower_energy: Some(weir),
            authored_maximum: Some(request.max_flow)
                .filter(|q| q.is_finite() && *q > 0.0 && *q < 1.0e38),
            opening_area: inlet_area_sum(&culvert.groups, hw_max),
        },
        |stage| {
            let road = culvert
                .roadway
                .as_ref()
                .context("the upper range search without a roadway is not implemented")?;
            Ok(road.flow(stage, f32::MIN, f32::MIN).total)
        },
        |q| solve(q, None),
    )?;

    // The first free-flow point holds the table bases. At each end, raise
    // the section bed plus 0.01 ft to the lower of the lowest group invert
    // and the roadway minimum.
    let lowest =
        |f: fn(&super::Group) -> f32| culvert.groups.iter().map(f).fold(f32::INFINITY, f32::min);
    let road = culvert.roadway_minimum.unwrap_or(f32::INFINITY);
    let base = |bed: f32, invert: f32| (bed + 0.01).max(invert.min(road));
    let us_base = base(upstream.section().invert(), lowest(|g| g.run.inlet_invert));
    let ds_base = base(
        downstream.section().invert(),
        lowest(|g| g.run.outlet_invert),
    );
    let first = FreeFlowPoint {
        flow: 0.0,
        headwater: us_base,
        tailwater: ds_base,
    };
    // Compare the lowest higher invert to the controlling roadway crest.
    let selector = culvert.weir_minimum().unwrap_or(us_base.max(ds_base));
    let perched = lowest(|g| g.run.inlet_invert.max(g.run.outlet_invert)) > selector;
    let points = generate_free_flow(
        request.free_flow_points,
        first,
        range,
        hw_max,
        perched,
        |q| {
            let p = solve(q, None)?;
            Ok([p.headwater, p.boundary.stage])
        },
    )?;
    let free: Vec<FreeFlowRow> = points
        .iter()
        .map(|p| FreeFlowRow {
            flow: p.flow,
            headwater: p.headwater,
            tailwater: p.tailwater,
        })
        .collect();

    // Start at the midpoint from the raised downstream base to the second tailwater.
    let downstream_reference = lowest(|g| g.run.inlet_invert.max(g.run.outlet_invert))
        .min(culvert.weir_minimum().unwrap_or(f32::INFINITY));
    let anchor = ds_base.max(downstream_reference);
    let midpoint = (free[1].tailwater - anchor) * 0.5 + anchor;
    // Floor the midpoint at the raw upstream base before section adjustments.
    let upstream_floor = lowest(|g| g.run.inlet_invert).min(road);
    let lower = midpoint.max(upstream_floor);
    let tw_max = if request.tw_max.is_finite() && request.tw_max > 0.0 {
        request.tw_max
    } else {
        hw_max - 0.5
    };
    let tailwaters = submerged_tailwaters(lower, tw_max, request.curves, false)?;
    let mut solved = Vec::with_capacity(tailwaters.len());
    let mut cap = f32::INFINITY;
    let last_free_tailwater = free[free.len() - 1].tailwater;
    for &tw in &tailwaters {
        let seed = seed_grid_capped(tw, &free, request.curve_points, cap)?;
        let curve = solve_curve(tw, seed, &free, hw_max, request.curve_points, |q| {
            Ok(solve(q, Some(tw))?.headwater)
        })?;
        let [q_end, h_end] = curve[curve.len() - 1];
        if h_end >= hw_max {
            cap = q_end;
        } else if tw > last_free_tailwater {
            // Without a new cutoff beyond the free-flow tailwater range,
            // the next curve starts from the free-flow discharge limit.
            cap = f32::INFINITY;
        }
        solved.push(curve);
    }
    let stored: Vec<[f32; 2]> = free.iter().map(|r| [r.flow, r.headwater]).collect();
    let unpacked = solved.clone();
    let curves = pack(solved, &stored, hw_max, request.curve_points as usize + 200);

    let mut info = vec![[0, stored.len() as i32]];
    let mut values = stored;
    for curve in curves {
        info.push([values.len() as i32, curve.len() as i32]);
        values.extend(curve);
    }
    Ok(Family {
        info,
        values,
        free,
        point_solves: solves,
        solved: unpacked,
        tailwaters,
    })
}

pub(crate) struct RatingRangeInputs {
    pub hw_max: f32,
    pub lower_energy: Option<f32>,
    pub authored_maximum: Option<f32>,
    pub opening_area: f32,
}

/// Search for the maximum free-flow discharge and the lower energy transition.
/// The callback retains the hydraulic state from one discharge trial to the next.
pub(crate) fn find_rating_range(
    inputs: RatingRangeInputs,
    mut roadway_flow: impl FnMut(f32) -> Result<f32>,
    mut solve: impl FnMut(f32) -> Result<PointSolve>,
) -> Result<Range> {
    let RatingRangeInputs {
        hw_max,
        lower_energy,
        authored_maximum: authored,
        opening_area: area,
    } = inputs;
    let point = |p: &PointSolve| FreeFlowPoint {
        flow: p.flow,
        headwater: p.headwater,
        tailwater: p.boundary.stage,
    };
    let mut trials: Vec<PointSolve> = Vec::new();
    let maximum = if let Some(q_max) = authored {
        let top = solve(q_max)?;
        ensure!(
            top.headwater <= hw_max,
            "the authored maximum flow's headwater {} is above HW Max",
            top.headwater
        );
        trials.push(top);
        point(&top)
    } else {
        // Search for the discharge at the maximum headwater using the inlet area
        // and roadway discharge to seed the bracket.
        let first_seed = 20.0 * area + roadway_flow(hw_max + 7.0)?;
        let mut record = UpperRecord::new(hw_max);
        let mut trial =
            |q: f32, record: &mut UpperRecord, trials: &mut Vec<PointSolve>| -> Result<bool> {
                let t = solve(q)?;
                trials.push(t);
                Ok(record.add(t))
            };
        // Establish the upper bracket. Once accepted, it stays fixed through later probes.
        trial(first_seed, &mut record, &mut trials)?;
        // Step toward the target from the initial side of the bracket.
        let above_first = record.last_above;
        let mut q = first_seed;
        for k in 1..=10 {
            q = if above_first {
                if k == 1 {
                    area + 0.5 * (0.7 * roadway_flow(hw_max)?)
                } else {
                    q * if k <= 5 { 0.5 } else { 0.5 * 0.25 }
                }
            } else {
                q * if k <= 5 { 2.0 } else { 10.0 }
            };
            if trial(q, &mut record, &mut trials)? || record.last_above != above_first {
                break;
            }
        }
        trial(
            roadway_flow(hw_max + 1.0)? + 8.0 * area,
            &mut record,
            &mut trials,
        )?;
        let mut accepted = false;
        // The bisection loop: at most six trials; without acceptance it ends
        // when the lower flow reaches 80% of the upper flow after the third probe.
        for k in 1..=6 {
            accepted = trial(record.next_bisection(), &mut record, &mut trials)?;
            if accepted || (k > 3 && 0.8 * record.above.1 <= record.below.1) {
                break;
            }
        }
        if !accepted && record.bracketed() {
            // Probe fixed ratios of the bracket midpoint.
            let q_m = record.next_bisection();
            let above = !trial(q_m, &mut record, &mut trials)? && record.last_above;
            accepted = record.accepted();
            if !accepted && above {
                let mut q = 0.7 * q_m;
                accepted = trial(q, &mut record, &mut trials)?;
                if !accepted && record.last_above {
                    let mut factor = 0.8f32;
                    for _ in 0..7 {
                        q *= factor;
                        accepted = trial(q, &mut record, &mut trials)?;
                        if accepted || !record.last_above {
                            break;
                        }
                        factor *= 0.8;
                    }
                } else if !accepted {
                    accepted = trial(0.9 * q_m, &mut record, &mut trials)?;
                }
            } else if !accepted {
                let mut q = q_m;
                let mut factor = 1.1f32;
                for _ in 0..6 {
                    q *= factor;
                    accepted = trial(q, &mut record, &mut trials)?;
                    if accepted || record.last_above {
                        break;
                    }
                    factor *= 1.25;
                }
            }
            // the blended interpolation. Trials count from 1.
            let mut k = 1u32;
            while !accepted && k <= 20 && record.bracketed() {
                let q = record.blend(k);
                accepted = trial(q, &mut record, &mut trials)?;
                k += 1;
            }
        }
        ensure!(
            accepted,
            "the upper range search did not accept (best error {})",
            record.best_error
        );
        point(&record.best.expect("an accepted trial"))
    };
    // Lower search. The lower words of the range record are
    // updated by every range trial from its upstream energy, upper-search
    // trials included; the record starts accepted when HW Max <= target.
    let low = if let Some(lower) = lower_energy.filter(|&stage| stage < hw_max) {
        let mut record = LowerRecord::new(lower);
        for t in &trials {
            record.add(t);
        }
        // runs only when not accepted and not yet bracketed.
        if !record.accepted && !record.bracketed() {
            let mut add = |q: f32, record: &mut LowerRecord| -> Result<bool> {
                let t = solve(q)?;
                Ok(record.add(&t))
            };
            let first = if record.above.1 <= 9.999_999_68e37 {
                area
            } else {
                20.0 * area
            };
            let above = add(first, &mut record)?;
            if !record.accepted {
                if !above {
                    // The up-ladder: q *= f, f *= 1.25, at most 6 repeats.
                    let (mut q, mut f) = (first, 1.25f32);
                    for _ in 0..6 {
                        q *= f;
                        let above = add(q, &mut record)?;
                        f *= 1.25;
                        if above || record.accepted {
                            break;
                        }
                    }
                } else {
                    // The down-ladder: the factor-1 copy A, then q *= f,
                    // f *= 0.8 while above; 8A once if A was at or below.
                    let mut q = area;
                    let above = add(q, &mut record)?;
                    if !record.accepted {
                        if above {
                            let mut f = 0.8f32;
                            for _ in 0..7 {
                                q *= f;
                                let above = add(q, &mut record)?;
                                f *= 0.8;
                                if !above || record.accepted {
                                    break;
                                }
                            }
                        } else {
                            add(8.0 * area, &mut record)?;
                        }
                    }
                }
            }
        }
        // at most 20 blended trials; no bracket check.
        let mut k = 1u32;
        while !record.accepted && k <= 20 {
            let q = crate::bridge::blend_trial(
                k,
                (record.below.0, record.below.1),
                (record.above.0, record.above.1),
                record.target,
            );
            let t = solve(q)?;
            record.add(&t);
            k += 1;
        }
        // Qlow is word 0x11, the best-error trial, accepted or not.
        Some(point(
            &record.best.context("lower range search made no trial")?,
        ))
    } else {
        None
    };

    Ok(Range { maximum, low })
}

/// The lower words 0x0e-0x19 of the range record.
struct LowerRecord {
    target: f32,
    /// (energy, discharge): words 0x0f and 0x12, lowest energy above.
    above: (f32, f32),
    /// (energy, discharge): words 0x10 and 0x13, highest energy at or below.
    below: (f32, f32),
    best_error: f32,
    best: Option<PointSolve>,
    accepted: bool,
}

impl LowerRecord {
    fn new(target: f32) -> Self {
        Self {
            target,
            above: (3.4e38, 3.4e38),
            below: (-3.4e38, 0.0),
            best_error: 3.4e38,
            best: None,
            accepted: false,
        }
    }

    fn bracketed(&self) -> bool {
        self.above.1 < 1.0e38 && self.below.1 > 0.01
    }

    /// Update from one trial's upstream energy; returns whether it lies above.
    fn add(&mut self, t: &PointSolve) -> bool {
        let e = t.energy;
        let above = e > self.target;
        if self.accepted {
            return above;
        }
        let error = (e - self.target).abs();
        if error < self.best_error {
            self.best_error = error;
            self.best = Some(*t);
        }
        if above {
            if e < self.above.0 {
                self.above = (e, t.flow);
            }
        } else if e > self.below.0 {
            self.below = (e, t.flow);
        }
        if self.bracketed()
            && ((self.target - e).abs() <= 0.5 || (1.0 - self.above.1 / self.below.1).abs() <= 0.01)
        {
            self.accepted = true;
        }
        above
    }
}

/// The upper half of the range record.
struct UpperRecord {
    target: f32,
    /// (Headwater, discharge) of the closest trial above the target.
    above: (f32, f32),
    /// (Headwater, discharge) of the closest trial at or below the target.
    below: (f32, f32),
    best_error: f32,
    best: Option<PointSolve>,
    last_above: bool,
    accepted: bool,
}

impl UpperRecord {
    fn new(target: f32) -> Self {
        Self {
            target,
            above: (3.4e38, 3.4e38),
            below: (-3.4e38, 0.0),
            best_error: 3.4e38,
            best: None,
            last_above: false,
            accepted: false,
        }
    }

    /// Record the trial and freeze the bracket once the trial meets the tolerance.
    fn add(&mut self, t: PointSolve) -> bool {
        if self.accepted {
            return true;
        }
        let h = t.headwater;
        let error = (h - self.target).abs();
        if error < self.best_error {
            self.best_error = error;
            self.best = Some(t);
        }
        self.last_above = h > self.target;
        if self.last_above {
            if h < self.above.0 {
                self.above = (h, t.flow);
            }
        } else if h > self.below.0 {
            self.below = (h, t.flow);
        }
        self.accepted = self.bracketed()
            && (error <= UPPER_STAGE_TOLERANCE
                || (1.0 - self.above.1 / self.below.1).abs() <= 0.01);
        self.accepted
    }

    fn bracketed(&self) -> bool {
        self.above.1 < 1.0e38 && self.below.1 > 0.01
    }

    fn accepted(&self) -> bool {
        self.accepted
    }

    /// Bisect a closed bracket or expand the current lower flow fivefold.
    fn next_bisection(&self) -> f32 {
        if self.above.1 >= 1.0e38 {
            5.0 * self.below.1
        } else {
            (self.above.1 + self.below.1) * 0.5
        }
    }

    fn mean(&self) -> f32 {
        (self.above.1 + self.below.1) / 2.0
    }

    /// trial `k` (from 0): `(M w) + (I (1 - w))` with `M` the
    /// bracket mean and `I` the native interpolation at the target.
    fn blend(&self, k: u32) -> f32 {
        let i = super::interpolate(
            self.below.0,
            self.below.1,
            self.above.0,
            self.above.1,
            self.target,
        );
        let m = self.mean();
        let (w, rest) = match k {
            0 | 1 => (0.3f32, 0.7f32),
            2..=4 => (0.1, 0.9),
            5..=10 => (0.3, 0.7),
            _ => (0.5, 0.5),
        };
        (m * w) + (i * rest)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::culvert::{Boundary, DownstreamForce};

    fn trial(flow: f32, headwater: f32) -> PointSolve {
        PointSolve {
            flow,
            boundary: Boundary {
                stage: 0.0,
                energy: 0.0,
                velocity_head: 0.0,
                force: DownstreamForce {
                    value: 0.0,
                    exact: true,
                },
            },
            energy: headwater,
            headwater,
        }
    }

    #[test]
    fn upper_search_allows_one_stage_tolerance_at_the_range_limit() {
        let mut record = UpperRecord::new(20.0);
        assert!(!record.add(trial(28.274_338, 5.179_131_5)));
        assert!(!record.add(trial(851.216_06, 20.628_727)));
        assert!(!record.add(trial(439.745_2, 16.301_956)));
        let discharge = record.next_bisection();
        assert_eq!(discharge.to_bits(), 645.480_65_f32.to_bits());
        assert!(record.add(trial(discharge, 20.507_978)));
        assert_eq!(record.best.unwrap().flow.to_bits(), discharge.to_bits());
    }

    #[test]
    fn upper_search_accepts_current_trial_and_freezes_the_bracket() {
        let mut record = UpperRecord::new(100.0);
        assert!(!record.add(trial(70.0, 99.75)));
        assert_eq!(record.next_bisection(), 350.0);
        assert!(!record.add(trial(110.0, 103.0)));
        assert_eq!(record.next_bisection(), 90.0);
        assert!(record.add(trial(85.0, 100.125)));
        assert!(record.add(trial(80.0, 100.0)));
        assert_eq!(record.above, (100.125, 85.0));
        assert_eq!(record.below, (99.75, 70.0));
        assert_eq!(record.best.unwrap().flow, 85.0);
    }
}
