//! Range search for the family-of-curves generator
//! Every trial solve passes through one classifier that updates
//! three independent bracketing blocks:
//!
//! 1. the flow at which the selected upstream stage reaches `HTAB HW Max`;
//! 2. the pressure-transition flow Qt, where the upstream energy (or the
//!    pressure-method energy when pressure flow was computed) reaches the
//!    bridge's high chord;
//! 3. the low-flow limit Qlow, where the lower envelope of the method
//!    results reaches the low chord.
//!
//! Trial flows are a fixed blend of a linear interpolation and the bracket
//! midpoint. The stage and flow-ratio tolerances (0.3 ft and 0.001) are
//! constants, not plan values.
//!
//! The finite `HTAB Max Flow` path is implemented. The NaN path (roadway weir
//! seeds) and the seed stage are not.

use anyhow::{Result, ensure};

const STAGE_TOLERANCE: f32 = 0.3;
const RATIO_TOLERANCE: f32 = 0.001;
const UNSET_ABOVE: f32 = 3.4e38;
const MAX_TRIALS: u32 = 20;

/// One trial solve as the classifier sees it.
#[derive(Clone, Copy, Debug)]
pub struct RangeTrial {
    pub flow: f32,
    /// Selected upstream water surface.
    pub stage: f32,
    /// Upstream energy of the selected method.
    pub energy: f32,
    /// Pressure-method energy, only when pressure flow ran and succeeded.
    pub pressure_energy: Option<f32>,
    /// Lower envelope of the method results, when defined.
    pub envelope: Option<f32>,
}

#[derive(Clone, Copy, Debug)]
pub struct Block {
    pub target: f32,
    /// The upper stage and discharge bounds.
    pub above: (f32, f32),
    /// The lower stage and discharge bounds.
    pub below: (f32, f32),
    /// Closest trial: |value - target| and its flow.
    pub best: (f32, f32),
    pub done: bool,
    /// The block finished without a bracket (no transition).
    pub absent: bool,
}

impl Block {
    fn new(target: f32) -> Self {
        Self {
            target,
            above: (UNSET_ABOVE, UNSET_ABOVE),
            below: (f32::MIN, 0.0),
            best: (f32::MAX, f32::NAN),
            done: false,
            absent: false,
        }
    }

    fn update(&mut self, value: f32, flow: f32, independent_extrema: bool) {
        let difference = (value - self.target).abs();
        if difference < self.best.0 {
            self.best = (difference, flow);
        }
        if value > self.target {
            if independent_extrema {
                self.above = (self.above.0.min(value), self.above.1.min(flow));
            } else if value < self.above.0 {
                self.above = (value, flow);
            }
        } else if independent_extrema {
            self.below = (self.below.0.max(value), self.below.1.max(flow));
        } else if value > self.below.0 {
            self.below = (value, flow);
        }
        if self.above.1 < 1e38 && self.below.1 > 0.01 {
            let close = (self.target - value).abs() <= STAGE_TOLERANCE;
            let ratio = (1.0 - self.above.1 / self.below.1).abs() <= RATIO_TOLERANCE;
            if close || ratio {
                self.done = true;
            }
        }
    }

    /// Next bracketed trial flow (`k` counts from 1).
    pub fn trial(&self, k: u32) -> f32 {
        blend_trial(k, self.below, self.above, self.target)
    }
}

/// Native trial flow: `mid x w2 + interp x w1`, with
/// `interp = ((Qa - Qb) x (Va - T)) / (Vb - Va) + Qa`. `below` is (Vb, Qb),
/// `above` is (Va, Qa).
pub fn blend_trial(k: u32, below: (f32, f32), above: (f32, f32), target: f32) -> f32 {
    let ((vb, qb), (va, qa)) = (below, above);
    let interp = if vb == va {
        (qb + qa) / 2.0
    } else {
        ((qa - qb) * (va - target)) / (vb - va) + qa
    };
    let mid = (qa + qb) / 2.0;
    let (w1, w2) = match k {
        1 => (0.7f32, 0.3f32),
        2..=4 => (0.9, 0.1),
        5..=10 => (0.7, 0.3),
        _ => (0.5, 0.5),
    };
    mid * w2 + interp * w1
}

/// The three-block range record.
#[derive(Clone, Debug)]
pub struct RangeRecord {
    pub maximum_flow: Option<f32>,
    pub headwater: Block,
    pub transition: Block,
    pub low_chord: Block,
    /// Energy of the block-1 result, for the "no transition" test.
    headwater_energy: f32,
    /// Stage of the block-1 result, for the Block-3 "absent" test.
    headwater_stage: f32,
    /// True when low-chord criteria uses EG (`!high_energy && eg_criteria > 0.5`).
    low_chord_uses_eg: bool,
}

impl RangeRecord {
    pub fn new(
        maximum_flow: Option<f32>,
        headwater_max: f32,
        high_chord: f32,
        low_chord: f32,
        low_chord_uses_eg: bool,
    ) -> Self {
        let mut transition = Block::new(high_chord);
        if high_chord >= headwater_max {
            transition.done = true;
            transition.absent = true;
        }
        let mut low_chord_block = Block::new(low_chord);
        if low_chord >= headwater_max {
            low_chord_block.done = true;
        }
        Self {
            maximum_flow,
            headwater: Block::new(headwater_max),
            transition,
            low_chord: low_chord_block,
            headwater_energy: f32::NAN,
            headwater_stage: f32::NAN,
            low_chord_uses_eg,
        }
    }

    /// Classifier, run after every trial solve.
    pub fn classify(&mut self, trial: RangeTrial) {
        self.classify_inner(trial, false);
    }

    /// Classifier forcing Block 3 updates during the low-chord refinement pass.
    pub fn classify_force_low(&mut self, trial: RangeTrial) {
        self.classify_inner(trial, true);
    }

    fn classify_inner(&mut self, trial: RangeTrial, force_low_chord: bool) {
        let block = &mut self.headwater;
        if !block.done {
            if let Some(qmax) = self.maximum_flow
                && trial.flow >= qmax
                && trial.stage <= block.target
            {
                block.done = true;
                block.best = ((trial.stage - block.target).abs(), trial.flow);
                self.headwater_energy = trial.energy;
                self.headwater_stage = trial.stage;
            } else {
                block.update(trial.stage, trial.flow, true);
                if block.done {
                    self.headwater_energy = trial.energy;
                    self.headwater_stage = trial.stage;
                }
            }
        }
        if !self.transition.done {
            if self.headwater.done && self.transition.target >= self.headwater_energy {
                self.transition.done = true;
                self.transition.absent = true;
            } else {
                let value = trial.pressure_energy.unwrap_or(trial.energy);
                self.transition.update(value, trial.flow, false);
            }
        }
        if !self.low_chord.done || force_low_chord {
            let cap = if self.low_chord_uses_eg {
                self.headwater_energy
            } else {
                self.headwater_stage
            };
            if !force_low_chord && self.headwater.done && self.low_chord.target >= cap {
                self.low_chord.done = true;
                self.low_chord.absent = true;
            } else {
                let value = self.low_chord_level(trial);
                self.low_chord.update(value, trial.flow, false);
            }
        }
    }

    /// Refine the low-chord bracket when the blend search has yet to converge.
    pub(super) fn refine_low_chord(
        &mut self,
        mut solve: impl FnMut(f32) -> Result<RangeTrial>,
    ) -> Result<()> {
        if self.low_chord.done
            || self.low_chord.absent
            || self.low_chord.above.1 >= 1e38
            || self.low_chord.below.1 <= 0.01
        {
            return Ok(());
        }
        let (mut high_streak, mut low_streak) = (0, 0);
        for _ in 0..5 {
            let (below, above) = (self.low_chord.below.1, self.low_chord.above.1);
            if (1.0 - below / above).abs() <= RATIO_TOLERANCE {
                break;
            }

            let (wb, wa) = match (high_streak, low_streak) {
                (2.., _) => (0.8, 0.2),
                (1, _) => (0.65, 0.35),
                (0, 1) => (0.35, 0.65),
                (0, 2..) => (0.2, 0.8),
                _ => (0.5, 0.5),
            };
            let trial = solve(below * wb + above * wa)?;
            let level = self.low_chord_level(trial);
            self.classify_force_low(trial);
            if level > self.low_chord.target {
                high_streak += 1;
                low_streak = 0;
            } else {
                low_streak += 1;
                high_streak = 0;
            }
        }
        Ok(())
    }

    fn low_chord_level(&self, trial: RangeTrial) -> f32 {
        trial.envelope.unwrap_or(if self.low_chord_uses_eg {
            trial.energy
        } else {
            trial.stage
        })
    }

    /// Refine the initial bracket for an automatically determined maximum
    /// discharge before using the stage interpolation search.
    pub(super) fn seed_headwater(
        &mut self,
        mut solve: impl FnMut(f32) -> Result<RangeTrial>,
    ) -> Result<()> {
        if self.headwater.done {
            return Ok(());
        }
        let below = self.headwater.below.1;
        let above = self.headwater.above.1;
        let seed = if above < 1e38 {
            (below + above) / 2.0
        } else {
            5.0 * below
        };
        let mut over_target = |record: &mut Self, flow| -> Result<bool> {
            let trial = solve(flow)?;
            record.classify(trial);
            Ok(trial.stage > record.headwater.target)
        };

        let seed_above = over_target(self, seed)?;
        let mut flow = seed;
        let (mut factor, factor_step, attempts) = if seed_above {
            if self.headwater.done {
                return Ok(());
            }
            flow = 0.7 * seed;
            if !over_target(self, flow)? {
                if !self.headwater.done {
                    over_target(self, 0.9 * seed)?;
                }
                return Ok(());
            }
            (0.8, 0.8, 7)
        } else {
            (1.1, 1.25, 6)
        };
        for _ in 0..attempts {
            if self.headwater.done {
                break;
            }
            flow *= factor;
            if over_target(self, flow)? != seed_above {
                break;
            }
            factor *= factor_step;
        }
        Ok(())
    }

    /// Qmax of the curves: the block-1 result.
    pub fn maximum(&self) -> f32 {
        self.headwater.best.1
    }

    /// Qt (block 2 best flow), or None when there is no transition.
    pub fn transition_flow(&self) -> Option<f32> {
        (!self.transition.absent && self.transition.best.1.is_finite())
            .then_some(self.transition.best.1)
    }

    /// Qlow (block 3 best flow).
    pub fn low_flow(&self) -> f32 {
        self.low_chord.best.1
    }
}

/// Finite `HTAB Max Flow` range search: Qmax, then Qmax/100 and Qmax/1000,
/// then the block-2 transition trials. `solve` returns one classified trial.
pub fn range_search(
    record: &mut RangeRecord,
    mut solve: impl FnMut(f32) -> Result<RangeTrial>,
) -> Result<()> {
    let qmax = record.maximum_flow.filter(|q| q.is_finite() && *q > 0.0);
    ensure!(
        qmax.is_some(),
        "the NaN HTAB Max Flow range search is not implemented"
    );
    let qmax = qmax.unwrap_or_default();
    record.classify(solve(qmax)?);
    let mut k = 0;
    while !record.headwater.done && k < MAX_TRIALS {
        k += 1;
        let q = record.headwater.trial(k);
        record.classify(solve(q)?);
    }
    let maximum = record.maximum();
    record.classify(solve(maximum / 100.0)?);
    record.classify(solve(maximum / 1000.0)?);
    ensure!(
        record.transition.done
            || (record.transition.above.1 < 1e38 && record.transition.below.1 > 0.0),
        "the transition seed stage is not implemented"
    );
    let mut k = 0;
    while !record.transition.done && k < MAX_TRIALS {
        k += 1;
        let q = record.transition.trial(k);
        record.classify(solve(q)?);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The first two Bridge Hydraulics transition trials
    /// answers: bracket (205.895065 at 500, 248.285995 at 50,000), then the
    /// upper side replaced by 226.503098 at the first trial flow.
    #[test]
    fn bridge_hydraulics_transition_trials() {
        let target = 216.939_987_f32;
        let first = blend_trial(1, (205.895_065, 500.0), (248.285_995, 50_000.0), target);
        assert_eq!(first, 16_953.03_f32);
        let second = blend_trial(2, (205.895_065, 500.0), (226.503_098, first), target);
        assert_eq!(second, 9_258.886_f32);
    }

    #[test]
    fn headwater_bracket_uses_independent_stage_and_flow_bounds() {
        let mut record = RangeRecord::new(None, 90.0, 85.0, 80.0, false);
        for (stage, flow) in [
            (88.0, 1_000.0),
            (87.0, 1_200.0),
            (92.0, 1_600.0),
            (93.0, 1_400.0),
        ] {
            record.classify(RangeTrial {
                flow,
                stage,
                energy: stage,
                pressure_energy: None,
                envelope: None,
            });
        }
        assert_eq!(record.headwater.below, (88.0, 1_200.0));
        assert_eq!(record.headwater.above, (92.0, 1_400.0));
        assert_eq!(record.maximum(), 1_000.0);
    }

    #[test]
    fn trial_below_prescribed_discharge_keeps_headwater_search_open() {
        let mut record = RangeRecord::new(Some(1_400.0), 90.0, 85.0, 80.0, false);
        record.classify(RangeTrial {
            flow: 1_400.0,
            stage: 94.0,
            energy: 94.0,
            pressure_energy: None,
            envelope: None,
        });
        record.classify(RangeTrial {
            flow: 1_000.0,
            stage: 86.0,
            energy: 86.0,
            pressure_energy: None,
            envelope: None,
        });
        assert!(!record.headwater.done);
        assert_eq!(record.headwater.below, (86.0, 1_000.0));
        assert_eq!(record.headwater.above, (94.0, 1_400.0));
    }

    #[test]
    fn automatic_headwater_seed_brackets_from_the_midpoint() -> Result<()> {
        let mut record = RangeRecord::new(None, 90.0, 82.0, 79.0, false);
        record.headwater.below = (89.0, 6_000.0);
        record.headwater.above = (92.0, 10_000.0);
        let mut calls = Vec::new();
        record.seed_headwater(|flow| {
            calls.push(flow);
            let stage = 90.125 + (flow - 7_200.0) / 1_000.0;
            Ok(RangeTrial {
                flow,
                stage,
                energy: stage,
                pressure_energy: None,
                envelope: None,
            })
        })?;
        assert_eq!(calls, [8_000.0, 5_600.0, 7_200.0]);
        assert_eq!(record.maximum(), 7_200.0);
        assert!(record.headwater.done);
        Ok(())
    }

    #[test]
    fn low_chord_absent_when_headwater_never_reaches_low_chord() {
        let mut record = RangeRecord::new(Some(1_000.0), 90.0, 85.0, 80.0, false);
        record.classify(RangeTrial {
            flow: 1_000.0,
            stage: 75.0,
            energy: 76.0,
            pressure_energy: None,
            envelope: Some(75.0),
        });
        assert!(record.headwater.done);
        assert!(record.transition.done && record.transition.absent);
        assert!(record.low_chord.done && record.low_chord.absent);
    }

    #[test]
    fn low_chord_refinement_uses_energy_and_checks_the_entry_flag() -> anyhow::Result<()> {
        let mut range = RangeRecord::new(None, 100.0, 90.0, 80.0, true);
        let trial = |flow, energy| RangeTrial {
            flow,
            stage: 70.0,
            energy,
            pressure_energy: None,
            envelope: None,
        };
        range.classify(trial(250.0, 79.0));
        range.classify(trial(750.0, 81.0));
        assert!(!range.low_chord.done);
        let mut calls = Vec::new();
        range.refine_low_chord(|flow| {
            calls.push(flow);
            Ok(trial(flow, 80.0 + (flow - 300.0) / 10_000.0))
        })?;
        assert_eq!(calls.len(), 5);
        assert_eq!(&calls[..2], &[500.0, 337.5]);
        assert!(range.low_chord.above.1 < 337.5);
        assert!(range.low_chord.below.1 > 250.0);
        assert!(range.low_chord.done);
        range.refine_low_chord(|_| panic!("refinement already converged"))?;
        Ok(())
    }

    #[test]
    fn classify_force_low_updates_completed_low_chord_block() {
        let mut record = RangeRecord::new(None, 90.0, 85.0, 80.0, true);
        record.classify(RangeTrial {
            flow: 500.0,
            stage: 79.8,
            energy: 79.9,
            pressure_energy: None,
            envelope: Some(79.9),
        });
        record.classify(RangeTrial {
            flow: 600.0,
            stage: 80.1,
            energy: 80.2,
            pressure_energy: None,
            envelope: Some(80.2),
        });
        assert!(record.low_chord.done);
        record.classify_force_low(RangeTrial {
            flow: 530.0,
            stage: 79.95,
            energy: 80.01,
            pressure_energy: None,
            envelope: Some(80.01),
        });
        assert_eq!(record.low_flow(), 530.0);
    }
}
