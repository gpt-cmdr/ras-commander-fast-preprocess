//! Experimental culvert range search. The structure-specific seeds are
//! supplied by the callers that evaluate approach and barrel properties.

use anyhow::{Result, ensure};

use super::FreeFlowPoint;
use crate::bridge::blend_trial;

#[derive(Clone, Copy, Debug)]
pub struct RangeTrial {
    pub point: FreeFlowPoint,
    /// Upstream face water surface used for the lower transition.
    pub face_stage: f32,
}

#[derive(Clone, Copy, Debug)]
pub struct RangeSpec {
    pub authored_maximum: Option<f32>,
    pub maximum_headwater: f32,
    pub lower_face_stage: Option<f32>,
    pub inlet_area: f32,
    pub approach_flow_at_max_plus_7: f32,
    pub approach_flow_at_max_plus_1: f32,
    pub approach_flow_at_max: f32,
    pub stage_tolerance: f32,
    pub ratio_tolerance: f32,
}

#[derive(Clone, Copy, Debug)]
pub struct Range {
    pub maximum: FreeFlowPoint,
    pub low: Option<FreeFlowPoint>,
}

struct Bracket {
    target: f32,
    below: Option<(f32, f32)>,
    above: Option<(f32, f32)>,
    best: Option<(f32, FreeFlowPoint)>,
}

impl Bracket {
    fn new(target: f32) -> Self {
        Self {
            target,
            below: None,
            above: None,
            best: None,
        }
    }

    fn observe(&mut self, stage: f32, point: FreeFlowPoint) {
        let error = (stage - self.target).abs();
        if self.best.is_none_or(|(old, _)| error < old) {
            self.best = Some((error, point));
        }
        if stage > self.target {
            if self.above.is_none_or(|(old, _)| stage < old) {
                self.above = Some((stage, point.flow));
            }
        } else if self.below.is_none_or(|(old, _)| stage > old) {
            self.below = Some((stage, point.flow));
        }
    }

    fn done(&self, spec: RangeSpec) -> bool {
        if let (Some((_, below)), Some((_, above)), Some((error, _))) =
            (self.below, self.above, self.best)
        {
            below > 0.01
                && (error <= spec.stage_tolerance
                    || (1.0 - above / below).abs() <= spec.ratio_tolerance)
        } else {
            false
        }
    }

    fn refine(
        &mut self,
        spec: RangeSpec,
        mut trial: impl FnMut(f32) -> Result<(f32, FreeFlowPoint)>,
    ) -> Result<()> {
        for k in 1..=20 {
            let (Some(below), Some(above)) = (self.below, self.above) else {
                break;
            };
            if self.done(spec) {
                break;
            }
            let (stage, point) = trial(blend_trial(k, below, above, self.target))?;
            self.observe(stage, point);
        }
        Ok(())
    }
}

fn solve_at(solve: &mut impl FnMut(f32) -> Result<RangeTrial>, flow: f32) -> Result<RangeTrial> {
    ensure!(
        flow.is_finite() && flow > 0.0,
        "invalid culvert range discharge"
    );
    let mut trial = solve(flow)?;
    ensure!(
        trial.face_stage.is_finite()
            && trial.point.headwater.is_finite()
            && trial.point.tailwater.is_finite(),
        "nonfinite culvert range trial"
    );
    trial.point.flow = flow;
    Ok(trial)
}

/// Locate the headwater maximum and lower face transition. Native's point
/// callback carries face stages and the culvert/roadway split across trials.
pub fn search_range(
    spec: RangeSpec,
    mut solve: impl FnMut(f32) -> Result<RangeTrial>,
) -> Result<Range> {
    ensure!(
        spec.maximum_headwater.is_finite()
            && spec.inlet_area.is_finite()
            && spec.inlet_area > 0.0
            && spec.stage_tolerance >= 0.0
            && spec.ratio_tolerance >= 0.0,
        "invalid culvert range settings"
    );
    let mut high = Bracket::new(spec.maximum_headwater);
    let mut capped = None;
    let mut upper_trial = |flow| {
        let trial = solve_at(&mut solve, flow)?;
        Ok((trial.point.headwater, trial.point))
    };
    if let Some(flow) = spec.authored_maximum {
        let (stage, point) = upper_trial(flow)?;
        high.observe(stage, point);
        if stage <= high.target {
            capped = Some(point);
        }
    }
    if capped.is_none() {
        let area = spec.inlet_area;
        let seed = 20.0 * area + spec.approach_flow_at_max_plus_7;
        let (stage, point) = upper_trial(seed)?;
        high.observe(stage, point);
        let above_seed = stage > high.target;
        let small = area + 0.5 * (0.7 * spec.approach_flow_at_max);
        let mut flow = seed;
        for k in 1..=10 {
            flow = if above_seed && k == 1 {
                small
            } else if above_seed {
                flow * if k <= 5 { 0.5 } else { 0.5 * 0.25 }
            } else {
                flow * if k <= 5 { 2.0 } else { 10.0 }
            };
            let (stage, point) = upper_trial(flow)?;
            high.observe(stage, point);
            if (stage > high.target) != above_seed || high.done(spec) {
                break;
            }
        }

        flow = spec.approach_flow_at_max_plus_1 + 8.0 * area;
        for k in 1..=6 {
            if high.done(spec) {
                break;
            }
            let (stage, point) = upper_trial(flow)?;
            high.observe(stage, point);
            flow = match (high.below, high.above) {
                (Some((_, below)), Some((_, above))) => {
                    if k >= 3 && below >= 0.8 * above {
                        break;
                    }
                    0.5 * (below + above)
                }
                (Some((_, below)), None) => 5.0 * below,
                (None, Some((_, above))) => above * 0.2,
                _ => break,
            };
        }
        if !high.done(spec) {
            let mut trial = seed;
            if above_seed {
                trial *= 0.7;
                let (stage, point) = upper_trial(trial)?;
                high.observe(stage, point);
                if stage <= high.target {
                    let (stage, point) = upper_trial(0.9 * seed)?;
                    high.observe(stage, point);
                } else {
                    let mut factor = 1.0;
                    for _ in 0..7 {
                        if high.done(spec) {
                            break;
                        }
                        factor *= 0.8;
                        trial *= factor;
                        let (stage, point) = upper_trial(trial)?;
                        high.observe(stage, point);
                        if stage <= high.target {
                            break;
                        }
                    }
                }
            } else {
                let mut factor = 1.1;
                for _ in 0..6 {
                    if high.done(spec) {
                        break;
                    }
                    trial *= factor;
                    let (stage, point) = upper_trial(trial)?;
                    high.observe(stage, point);
                    if stage > high.target {
                        break;
                    }
                    factor *= 1.25;
                }
            }
        }
        high.refine(spec, upper_trial)?;
    }
    let maximum = capped
        .or_else(|| high.best.map(|(_, point)| point))
        .filter(|_| capped.is_some() || (high.above.is_some() && high.below.is_some()));
    let Some(maximum) = maximum else {
        anyhow::bail!("culvert headwater range is unbracketed")
    };

    let low = if let Some(target) = spec
        .lower_face_stage
        .filter(|z| *z < spec.maximum_headwater)
    {
        let mut bracket = Bracket::new(target);
        let mut lower_trial = |flow| {
            let trial = solve_at(&mut solve, flow)?;
            Ok((trial.face_stage, trial.point))
        };
        let mut flow = spec.inlet_area * 20.0;
        let mut factor = 1.0;
        for k in 0..10 {
            let (stage, point) = lower_trial(flow)?;
            bracket.observe(stage, point);
            if bracket.above.is_some() && bracket.below.is_some() {
                break;
            }
            flow = match k {
                0 => spec.inlet_area,
                1 => 8.0 * spec.inlet_area,
                _ => {
                    factor *= if stage > target { 0.8 } else { 1.25 };
                    flow * factor
                }
            };
        }
        bracket.refine(spec, lower_trial)?;
        bracket
            .best
            .map(|(_, point)| point)
            .filter(|_| bracket.above.is_some() && bracket.below.is_some())
    } else {
        None
    };
    Ok(Range { maximum, low })
}
