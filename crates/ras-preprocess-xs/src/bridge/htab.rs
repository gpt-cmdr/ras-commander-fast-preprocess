//! The bridge family-of-curves driver: the range search through the
//! the native routine call, then the free-flow curve
//! on the native grid.

use anyhow::{Result, ensure};

use super::generator::{
    cleanup_headwater, extension_flow, free_flow_grid, lower_tailwater, tailwaters,
};
use super::geometry::BridgeGeometry;
use super::range::{RangeRecord, RangeTrial};
use super::solver::{BridgeSolver, Call, MethodCode};
use super::submerged;

/// The range search result and every call it made.
#[derive(Clone, Debug)]
pub struct Range {
    pub maximum: f32,
    pub transition: Option<f32>,
    pub low: f32,
    pub calls: Vec<Call>,
    /// The initial transition carry.
    /// Taken as the low-chord block's lowest flow above the target, which
    /// equals that value there (so does the transition block's); which
    /// word it is has not been confirmed.
    pub carry: f32,
}

/// The free-flow curve: discharges and headwater, points 1..=N plus the
/// extension point when the curve ends below `HTAB HW Max`.
#[derive(Clone, Debug)]
pub struct FreeFlow {
    pub range: Range,
    pub flow: Vec<f32>,
    pub headwater: Vec<f32>,
    /// Tailwater (downstream stage) of each solved point.
    pub tailwater: Vec<f32>,
    pub calls: Vec<Call>,
}

fn standard_step_range_envelope(call: &Call, geometry: &BridgeGeometry) -> Option<f32> {
    let mut envelope = [
        Some(call.low.energy_stage),
        call.low.yarnell_stage.filter(|_| call.low.yarnell_valid),
        call.low.momentum_stage.filter(|_| call.low.momentum_valid),
    ]
    .into_iter()
    .flatten()
    .filter(|stage| stage.is_finite())
    .reduce(f32::min);
    // A water-surface transition with automatic method selection can use a
    // provisional Yarnell stage below the roadway as the upper bracket once
    // the low-flow solutions have crossed the low chord.
    if geometry.high_flow.eg_criteria == 0.0
        && geometry.methods.selected == 0
        && let Some(upper) = provisional_yarnell_envelope(
            envelope,
            call.low.yarnell_stage,
            geometry.low_chord_check,
            geometry.deck_low[1],
        )
    {
        envelope = Some(upper);
    }
    if !geometry.methods.high_energy
        && geometry.high_flow.eg_criteria > 0.5
        && call.low.method == MethodCode::StandardStep
        && call.energy_energy.is_finite()
    {
        envelope = Some(call.energy_energy);
    }
    envelope
}

fn provisional_yarnell_envelope(
    envelope: Option<f32>,
    yarnell_stage: Option<f32>,
    transition: f32,
    deck: f32,
) -> Option<f32> {
    let upper = envelope.filter(|stage| *stage > transition)?;
    let stage = yarnell_stage.filter(|stage| *stage < deck)?;
    Some(upper.max(stage))
}

fn trial(call: &Call, geometry: &BridgeGeometry) -> RangeTrial {
    let finite_level = |level: f32| (level.is_finite() && level < 1.0e38).then_some(level);
    let methods = geometry.methods;
    let combined_pressure = !methods.high_energy
        && methods.selected == 0
        && methods.momentum_cd.is_some()
        && methods.yarnell_k.is_some();
    let standard_step_only =
        !methods.wspro && methods.momentum_cd.is_none() && methods.yarnell_k.is_none();
    let envelope = if standard_step_only || combined_pressure {
        standard_step_range_envelope(call, geometry)
    } else if methods.high_energy {
        finite_level(call.headwater)
    } else if geometry.high_flow.eg_criteria > 0.5 {
        finite_level(call.envelope_eg).or_else(|| finite_level(call.energy))
    } else {
        finite_level(call.envelope_ws).or_else(|| finite_level(call.headwater))
    };
    RangeTrial {
        flow: call.flow,
        stage: call.headwater,
        // High-flow range trials retain the standard-step energy after
        // the WSPRO post-selection replaces the reported headwater.
        energy: if methods.high_energy && call.method == MethodCode::Wspro {
            call.energy_energy
        } else {
            call.energy
        },
        // Block 2 compares the pressure-method energy only when pressure flow
        // ran and succeeded.
        pressure_energy: call
            .pressure
            .as_ref()
            .filter(|p| !p.pressure_only_failed)
            .map(|p| p.pressure_energy),
        envelope,
    }
}

/// One submerged curve as solved (before the native routines and the
/// finalizer): Q = 0 at the tailwater, then the solved points.
#[derive(Clone, Debug)]
pub struct SubmergedCurve {
    pub tailwater: f32,
    pub flow: Vec<f32>,
    pub headwater: Vec<f32>,
    pub methods: Vec<u8>,
    /// The flow reported by the meeting test that stopped the last pass.
    pub meeting: Option<f32>,
    /// The first pass was refined (second pass run).
    pub refined: bool,
    pub calls: Vec<Call>,
    /// Calls made by the regime-transition pass (the last ones of
    /// `calls`): ten trials and at most one end-rule solve.
    pub transition_calls: usize,
    /// The transition pass took only branches exercised on the native
    /// fixtures (no stale-slot read, no early convergence).
    pub transition_verified: bool,
    /// Record +4 and field A: the first-pressure index p (one-based) that
    /// returned, when the transition ran with p > 1.
    pub transition_index: Option<usize>,
}

/// The running bracket of a curve,
/// updated after every the native routine call of the curve but the end-rule solve.
#[derive(Clone, Copy, Debug)]
struct Bracket {
    use_energy_grade: bool,
    q_h: f32,
    q_l: f32,
    s_h: f32,
    s_l: f32,
    rec_h: f32,
    rec_l: f32,
    m_h: u8,
    m_l: u8,
    /// b4: the last classified result was not pressure.
    non_pressure: bool,
    /// b8: |1 - Q_H / Q_L| within bridge field B.
    converged: bool,
}

/// 0x7f7fc99e, the native "unset" magnitude.
const UNSET: f32 = 3.4e38;
/// Bridge field B (the `.x01` 0.001), the bracket's flow-ratio tolerance.
const RATIO_TOLERANCE: f32 = 0.001;

impl Bracket {
    fn new(use_energy_grade: bool) -> Self {
        Self {
            use_energy_grade,
            q_h: UNSET,
            q_l: 0.0,
            s_h: UNSET,
            s_l: -UNSET,
            rec_h: UNSET,
            rec_l: UNSET,
            m_h: 0,
            m_l: 0,
            non_pressure: false,
            converged: false,
        }
    }

    /// Bracket the transition using the low-flow method's pressure criterion.
    /// The bracket records the selected headwater for table storage.
    fn update(&mut self, call: &Call) {
        self.converged = false;
        let mut v = compared_headwater(call, self.use_energy_grade);
        if v >= 1e38 || v.is_nan() {
            v = if self.use_energy_grade {
                call.energy
            } else {
                call.headwater
            };
        }
        let m = call.method as u8;
        if pressure_side(call.method) {
            self.non_pressure = false;
            if v < self.s_h {
                (self.s_h, self.q_h, self.rec_h, self.m_h) = (v, call.flow, call.headwater, m);
            }
        } else if !call
            .pressure
            .as_ref()
            .is_some_and(|p| !p.failed && !p.vetoed)
        {
            self.non_pressure = true;
            if v > self.s_l {
                (self.s_l, self.q_l, self.rec_l, self.m_l) = (v, call.flow, call.headwater, m);
            }
        }
        if self.q_h < 1e38
            && self.q_l > 0.01
            && (1.0 - self.q_h / self.q_l).abs() <= RATIO_TOLERANCE
        {
            self.converged = true;
        }
    }
}

/// A pressure-side method code (4 or 7).
fn pressure_side(method: MethodCode) -> bool {
    matches!(method, MethodCode::PressureWeir | MethodCode::Pressure)
}

/// The level used for comparison before the high-flow method takes over.
fn compared_headwater(call: &Call, use_energy_grade: bool) -> f32 {
    match call.low.method {
        MethodCode::StandardStep if use_energy_grade => {
            super::solver::pressure_criterion_level(call.low.energy_stage, call.energy_energy, 1.0)
        }
        MethodCode::StandardStep => call.low.energy_stage,
        _ => call.low.stage,
    }
}

/// The elevation used to bracket the pressure transition.
fn transition_target(
    low_upstream: f32,
    deck_low: [f32; 2],
    roadway_floor: f32,
    prescribed_maximum: bool,
) -> f32 {
    if !prescribed_maximum && roadway_floor < low_upstream {
        roadway_floor
    } else {
        deck_low[0].max(deck_low[1]) + 0.01
    }
}

/// Apply a shared release elevation when ineffective areas flank the opening.
/// Distinct release elevations need their own transition validation.
fn paired_ineffective_crest_target(
    crest: &[super::pressure::Span],
    blocks: &[crate::IneffectiveBlock],
) -> Option<f32> {
    let [first, second] = blocks else {
        return None;
    };
    let (left, right) = if first.left <= second.left {
        (first, second)
    } else {
        (second, first)
    };
    if left.left > crest.first()?.left
        || right.right < crest.last()?.right
        || left.permanent
        || right.permanent
        || left.right >= right.left
        || !left.elevation.is_finite()
        || left.elevation != right.elevation
    {
        return None;
    }
    let mut authored_min = f32::INFINITY;
    let mut effective_min = f32::INFINITY;
    for span in crest.iter().filter(|span| span.left < span.right) {
        let span_min = span.crest_left.min(span.crest_right);
        authored_min = authored_min.min(span_min);
        let effective = if span.right <= left.right || right.left <= span.left {
            span_min.max(left.elevation)
        } else {
            let at = |station| {
                let fraction = (station - span.left) / (span.right - span.left);
                span.crest_left + fraction * (span.crest_right - span.crest_left)
            };
            let active_min = at(span.left.max(left.right)).min(at(span.right.min(right.left)));
            span_min.max(left.elevation).min(active_min)
        };
        effective_min = effective_min.min(effective);
    }
    (effective_min.is_finite() && effective_min > authored_min).then_some(effective_min + 0.01)
}

fn next_range_probe(flow: f32, factor: f32, maximum: f32) -> Option<f32> {
    let next = (flow * factor).min(maximum);
    (next > flow).then_some(next)
}

fn range_weir_flow(
    upstream: &super::pressure::Roadway,
    downstream: &super::pressure::Roadway,
    energy: f32,
    stale_receiving: Option<f32>,
    receiving_stage: f32,
) -> f32 {
    let receiving_energy = stale_receiving.unwrap_or(0.0);
    let upstream_flow = upstream
        .flow(energy, receiving_energy, receiving_stage)
        .total;
    let downstream_flow = downstream
        .flow(energy, receiving_energy, receiving_stage)
        .total;
    upstream_flow.min(downstream_flow)
}

const MAX_TRIALS: u32 = 20;

impl BridgeSolver<'_> {
    /// One classified range trial.
    fn range_call(
        &mut self,
        record: &mut RangeRecord,
        calls: &mut Vec<Call>,
        q: f32,
    ) -> Result<()> {
        record.classify(self.evaluate_range_trial(calls, q)?);
        Ok(())
    }

    fn evaluate_range_trial(&mut self, calls: &mut Vec<Call>, q: f32) -> Result<RangeTrial> {
        let call = self.call(q, None)?;
        let result = trial(&call, self.geometry());
        calls.push(call);
        Ok(result)
    }

    /// The range search: block 1 (Qmax), the Qmax/100 and
    /// Qmax/1000 probes, then the block-2 transition trials.
    pub fn range(&mut self) -> Result<Range> {
        let g = self.geometry();
        let [_, (lc_us, _)] = g.chords;
        let authored_max = validate_authored_max_flow(g.high_flow.max_flow)?;
        let finite = authored_max.is_some();
        let max_flow = authored_max.unwrap_or(f32::NAN);
        let open_seed = g.is_sloped_deck_standard_step();
        let roadway_floor = g
            .high_flow
            .roadways
            .iter()
            .map(|r| r.lowest_crest())
            .reduce(f32::min)
            .unwrap_or(g.deck_low[1]);
        let default_target = if g.methods.high_energy {
            transition_target(lc_us, g.deck_low, roadway_floor, finite)
        } else {
            g.upstream_deck_floor()
        };
        let upstream = &g.faces_above[1];
        let target = if g.methods.high_energy {
            paired_ineffective_crest_target(&upstream.crest, &g.sections()[2].ineffective)
                .map_or(default_target, |target| target.max(default_target))
        } else {
            default_target
        };
        let mut record = RangeRecord::new(
            authored_max,
            g.hw_max,
            target,
            lc_us,
            !g.methods.high_energy && g.high_flow.eg_criteria > 0.5,
        );
        let mut calls = Vec::new();
        if finite {
            // The first prescribed-flow trial of a deck-only sloped bridge
            // uses the open profile for the provisional critical guard.
            // Keep the roof and roadway on the real record and in the tables.
            let copy_open = self.energy_mut().copy_open_channel;
            self.energy_mut().copy_open_channel = copy_open || open_seed;
            let first = self.range_call(&mut record, &mut calls, max_flow);
            self.energy_mut().copy_open_channel = copy_open;
            first?;
        }
        if !record.headwater.done {
            self.nan_start(&mut record, &mut calls)?;
        }
        record.seed_headwater(|q| self.evaluate_range_trial(&mut calls, q))?;
        let mut k = 0;
        while !record.headwater.done && k < MAX_TRIALS {
            k += 1;
            let q = record.headwater.trial(k);
            self.range_call(&mut record, &mut calls, q)?;
        }
        let maximum = require_positive_resolved_maximum(record.maximum())?;
        self.range_call(&mut record, &mut calls, maximum / 100.0)?;
        self.range_call(&mut record, &mut calls, maximum / 1000.0)?;
        // Seed Block 2 (transition) if still open.
        self.seed_block(&mut record, &mut calls, true)?;
        let mut k = 0;
        while !record.transition.done
            && record.transition.above.1 < 1e38
            && record.transition.below.1 > 0.0
            && k < MAX_TRIALS
        {
            k += 1;
            let q = record.transition.trial(k);
            self.range_call(&mut record, &mut calls, q)?;
        }
        // Seed Block 3 (low chord) if still open, then run at most 8 blend iterations.
        self.seed_block(&mut record, &mut calls, false)?;
        let mut k = 0;
        while !record.low_chord.done
            && record.low_chord.above.1 < 1e38
            && record.low_chord.below.1 > 0.0
            && k < 8
        {
            k += 1;
            let q = record.low_chord.trial(k);
            self.range_call(&mut record, &mut calls, q)?;
        }
        record.refine_low_chord(|q| self.evaluate_range_trial(&mut calls, q))?;
        Ok(Range {
            maximum,
            transition: record.transition_flow(),
            low: if record.low_chord.above.1 >= 1e38 {
                maximum
            } else {
                record.low_flow()
            },
            carry: record.low_chord.above.1,
            calls,
        })
    }

    /// Area-based bracket seeder for Block 2 (`is_transition = true`) and
    /// Block 3 (`is_transition = false`) when initial trials left the block open.
    fn seed_block(
        &mut self,
        record: &mut RangeRecord,
        calls: &mut Vec<Call>,
        is_transition: bool,
    ) -> Result<()> {
        let block = if is_transition {
            &record.transition
        } else {
            &record.low_chord
        };
        if block.done || block.absent || (block.above.1 < 1e38 && block.below.1 > 0.0) {
            return Ok(());
        }
        let g = self.geometry();
        let lc_us = g.chords[1].0;
        let (stage, m_hi, m_mid, m_lo) = if is_transition {
            (block.target.max(lc_us), 15.0f32, 10.0f32, 3.0f32)
        } else {
            (lc_us, 10.0f32, 5.0f32, 1.0f32)
        };
        let area = self.upstream_face_area_mode0(stage)?;
        if !(area > 0.0) {
            return Ok(());
        }
        let need_above = block.above.1 >= 1e38;
        let q1 = if need_above { m_hi * area } else { m_lo * area };
        let t1 = self.evaluate_range_trial(calls, q1)?;
        let val_of = |t: &RangeTrial| -> f32 {
            if is_transition {
                t.pressure_energy.unwrap_or(t.energy)
            } else {
                t.envelope.unwrap_or(t.stage)
            }
        };
        let target = if is_transition {
            record.transition.target
        } else {
            record.low_chord.target
        };
        let mut above = val_of(&t1) > target;
        record.classify(t1);
        let is_closed = |r: &RangeRecord| {
            let b = if is_transition {
                &r.transition
            } else {
                &r.low_chord
            };
            b.done || b.absent || (b.above.1 < 1e38 && b.below.1 > 0.0)
        };
        if is_closed(record) {
            return Ok(());
        }
        let mut q = if above {
            let q2 = m_lo * area;
            let t2 = self.evaluate_range_trial(calls, q2)?;
            above = val_of(&t2) > target;
            record.classify(t2);
            if is_closed(record) {
                return Ok(());
            }
            if !above {
                let t3 = self.evaluate_range_trial(calls, m_mid * area)?;
                record.classify(t3);
                return Ok(());
            }
            q2
        } else {
            q1
        };
        let (mut factor, factor_step, attempts) = if above {
            (0.8f32, 0.8f32, 7)
        } else {
            (1.25f32, 1.25f32, 6)
        };
        for _ in 0..attempts {
            if is_closed(record) {
                break;
            }
            q *= factor;
            let t = self.evaluate_range_trial(calls, q)?;
            let now_above = val_of(&t) > target;
            record.classify(t);
            if now_above != above {
                break;
            }
            factor *= factor_step;
        }
        Ok(())
    }

    /// Automatic discharge range start (`HTAB Max Flow` NaN or finite overshoot).
    /// The first discharge estimate uses the upstream opening at maximum headwater.
    fn nan_start(&mut self, record: &mut RangeRecord, calls: &mut Vec<Call>) -> Result<()> {
        let g = self.geometry();
        let t1 = g.hw_max;
        let max_q = record.maximum_flow.unwrap_or(3.0e38);
        // The roadway estimate below accounts for the flow above the deck.
        let x = self.upstream_face_area_mode0(t1)?;
        let road = g
            .authored_upstream_roadway
            .as_ref()
            .unwrap_or(&g.high_flow.roadways[0]);
        let deck_top = g.deck_low[1];
        let stale = self.stale_receiving;
        let downstream = &g.high_flow.roadways[1];
        let w = |energy| range_weir_flow(road, downstream, energy, stale, deck_top);
        let (w7, w1, w0) = (w(t1 + 7.0), w(t1 + 1.0), w(t1) * 0.7);
        let (a, b) = (8.0 * x, x);
        let first = (20.0 * x + w7).min(max_q);
        if env_flag!("B1_NAN_DEBUG") {
            eprintln!(
                "nan start: x {x} w7 {w7} w1 {w1} w0 {w0} first {first} stale {stale:?} deck {deck_top} hw {t1} x_hw {:?}",
                self.upstream_face_area(t1)
            );
            for sp in &road.spans {
                eprintln!("   span {sp:?}");
            }
        }
        self.range_call(record, calls, first)?;
        if record.headwater.done {
            return Ok(());
        }
        let above = |calls: &Vec<Call>| calls.last().is_some_and(|c| c.headwater > t1);
        if above(calls) {
            let mut q = (0.5 * w0 + b).min(max_q / 4.0);
            for k in 1..=10 {
                self.range_call(record, calls, q)?;
                if !above(calls) || record.headwater.done {
                    break;
                }
                q *= if k <= 4 { 0.25 } else { 0.25 * 0.1 };
            }
        } else {
            let mut q = first;
            for k in 1..=10 {
                let factor = if k <= 5 { 3.0 } else { 10.0 };
                let Some(next) = next_range_probe(q, factor, max_q) else {
                    break;
                };
                q = next;
                self.range_call(record, calls, q)?;
                if above(calls) || record.headwater.done {
                    break;
                }
            }
        }
        if record.headwater.done {
            return Ok(());
        }
        // Step 6: min(W1 + A, max_q / 2.0), adjusted to the bracket.
        let block = &record.headwater;
        let (below, upper) = (block.below.1, block.above.1);
        let mut q = (w1 + a).min(max_q / 2.0);
        if upper >= 1e38 {
            if q <= below {
                q = 3.0 * below;
            }
        } else if !(below < q && q < upper) {
            q = (below + upper) / 2.0;
        }
        self.range_call(record, calls, q)?;
        // Step 7: do-while midpoints (or 5x the flow below) until
        // headwater.done or above * 0.5 <= below (max 6 iterations).
        for _ in 0..6 {
            let block = &record.headwater;
            if block.done {
                break;
            }
            let q = if block.above.1 >= 1e38 {
                5.0 * block.below.1
            } else {
                (block.below.1 + block.above.1) / 2.0
            };
            self.range_call(record, calls, q)?;
            let block = &record.headwater;
            if block.done || block.above.1 * 0.5 <= block.below.1 {
                break;
            }
        }
        Ok(())
    }

    /// The free-flow curve from Rust's own range search.
    pub fn free_flow(&mut self, requested: u32) -> Result<FreeFlow> {
        let range = self.range()?;
        let g = self.geometry();
        let hw_max = g.hw_max;
        let flows = free_flow_grid(
            requested,
            range.low,
            range.transition.unwrap_or(f32::NAN),
            range.maximum,
        )?;
        let mut flow = vec![0.0f32];
        let mut headwater = vec![f32::NAN];
        let mut tailwater = vec![f32::NAN];
        let mut calls = Vec::new();
        for &q in &flows[1..] {
            let call = self.call(q, None)?;
            flow.push(q);
            headwater.push(call.headwater);
            tailwater.push(call.low.tailwater);
            let stop = call.headwater >= hw_max;
            calls.push(call);
            if stop {
                break;
            }
        }
        // Point 1 (Q = 0): the upstream section bed + 0.01 (four of four
        // native tables).
        headwater[0] = g.sections()[3].invert() + 0.01;
        // The zero-flow knot of the tailwater grid uses the downstream bed.
        tailwater[0] = g.sections()[0].invert() + 0.01;
        let last = *headwater.last().expect("solved points");
        if last < hw_max {
            flow.push(extension_flow(*flow.last().expect("flows")));
            headwater.push(hw_max);
        }
        cleanup_headwater(&mut headwater[1..]);
        Ok(FreeFlow {
            range,
            flow,
            headwater,
            tailwater,
            calls,
        })
    }

    /// The regime-transition routine after a curve's last pass
    /// phase 1 (I, then three blends of I' and
    /// M'), phase 2 (six streak trials), and the end rule, which stores
    /// only the final lo and hi points and may solve one extra point at
    /// Q[i] + G. Returns (calls made, verified, p).
    #[allow(clippy::too_many_arguments)]
    fn transition(
        &mut self,
        tailwater: f32,
        q: &mut Vec<f32>,
        h: &mut Vec<f32>,
        m: &mut Vec<u8>,
        bracket: &mut Bracket,
        carry: &mut f32,
        calls: &mut Vec<Call>,
    ) -> Result<(usize, bool, Option<usize>)> {
        let pressure = |c: u8| matches!(c, 4 | 7);
        let n = q.len();
        // One-based indices 2..=n.
        let Some(p) = (2..=n).find(|&i| pressure(m[i - 1])) else {
            return Ok((0, true, None));
        };
        if !(2..=n).any(|i| !pressure(m[i - 1])) || bracket.q_l >= bracket.q_h {
            return Ok((0, true, None));
        }
        let z = self.geometry().low_chord_check;
        let mut verified = true;
        let gap = bracket.q_h - bracket.q_l;
        let blend = |b: &Bracket| {
            let i = submerged::interpolate(b.s_l, b.s_h, z, b.q_l, b.q_h);
            let mid = (b.q_h + b.q_l) / 2.0;
            (i, mid)
        };
        let (mut t, _) = blend(bracket);
        if t >= bracket.q_h || t <= bracket.q_l {
            t = (bracket.q_h + bracket.q_l) / 2.0;
        }
        if bracket.q_l < *carry && *carry < bracket.q_h {
            t = *carry;
        }
        let before = calls.len();
        // Phase 1: up to four trials; ends early only on convergence.
        let mut ended_converged = false;
        for k in 1..=4 {
            let call = self.call(t, Some(tailwater))?;
            bracket.update(&call);
            calls.push(call);
            let (i2, mid) = blend(bracket);
            let (a, b) = match k {
                1 => (0.9f32, 0.1f32),
                2 => (0.8, 0.2),
                3 => (0.5, 0.5),
                _ => (0.3, 0.7),
            };
            t = mid * b + i2 * a;
            if t >= bracket.q_h || t <= bracket.q_l {
                t = mid;
            }
            if k >= 4 || bracket.converged {
                ended_converged = bracket.converged;
                break;
            }
        }
        // Phase 2: six streak trials; the stop test is the count only.
        if ended_converged {
            verified = false;
        } else {
            let (mut c_p, mut c_n) = (0i32, 0i32);
            for _ in 0..6 {
                let call = self.call(t, Some(tailwater))?;
                bracket.update(&call);
                calls.push(call);
                if bracket.non_pressure {
                    c_p = 0;
                    c_n += 1;
                } else {
                    c_p += 1;
                    c_n = 0;
                }
                let mut f = 0.5f32.powi(c_p.max(c_n));
                if c_n > 0 {
                    f = 1.0 - f;
                }
                t = (bracket.q_h - bracket.q_l) * f + bracket.q_l;
            }
        }
        // End rule, one-based indices.
        let i = p;
        if bracket.q_h < q[i - 1] {
            *carry = carry.min(bracket.q_h);
            if let Some(j) = (1..i).find(|&j| q[j - 1] >= bracket.q_h) {
                q[j - 1] = bracket.q_h;
                h[j - 1] = bracket.rec_h;
                m[j - 1] = bracket.m_h;
                if j + 1 < i {
                    // Delete j + 1..= i - 1; i is not updated.
                    q.drain(j..i - 1);
                    h.drain(j..i - 1);
                    m.drain(j..i - 1);
                }
            } else {
                q.insert(i - 1, bracket.q_h);
                h.insert(i - 1, bracket.rec_h);
                m.insert(i - 1, bracket.m_h);
            }
        }
        if i > q.len() {
            return Ok((calls.len() - before, false, Some(q.len())));
        }
        if bracket.q_l > q[i - 2] {
            // Shift i - 1..= n up: slot i gets Q_L and rec_L but keeps the
            // old code of slot i - 1, which becomes m_L.
            q.insert(i - 1, bracket.q_l);
            h.insert(i - 1, bracket.rec_l);
            m.insert(i - 1, m[i - 2]);
            m[i - 2] = bracket.m_l;
        }
        let mut i = i;
        if pressure(m[i - 1]) && q[i - 1] < q[i - 2] + 0.9 * gap {
            i -= 1;
        }
        let q_new = q[i - 1] + gap;
        let n = q.len();
        if i + 1 > n {
            // Q[i + 1] would be a stale slot of the native record.
            verified = false;
        } else if q[i - 1] + 0.9 * gap >= q[i] {
            let keep: Vec<usize> = (i.min(n)..=n).filter(|&k| q[k - 1] > q_new).collect();
            // M[i + 1] is not written: the new point keeps slot i + 1's code
            // (native defect B-1; the correction stores the call's own).
            let call = self.call(q_new, Some(tailwater))?;
            let code = if self.correct_transition_codes {
                call.method as u8
            } else {
                m[i]
            };
            let (mut nq, mut nh, mut nm) = (q[..i].to_vec(), h[..i].to_vec(), m[..i].to_vec());
            nq.push(q_new);
            nh.push(call.headwater);
            nm.push(code);
            for &k in &keep {
                nq.push(q[k - 1]);
                nh.push(h[k - 1]);
                nm.push(m[k - 1]);
            }
            calls.push(call);
            (*q, *h, *m) = (nq, nh, nm);
        }
        Ok((calls.len() - before, verified, Some(i)))
    }

    /// The grid runner over `q` from point 2: solves undefined
    /// slots and stops at a meeting, at the headwater cap, or at the end.
    /// Returns the terminating count and the meeting flow.
    #[allow(clippy::too_many_arguments)]
    fn run_grid(
        &mut self,
        q: &[f32],
        h: &mut [f32],
        methods: &mut [u8],
        tailwater: f32,
        free: &FreeFlow,
        calls: &mut Vec<Call>,
    ) -> Result<(usize, Option<f32>, bool)> {
        let cap = self.geometry().hw_max;
        for i in 1..q.len() {
            if h[i] >= 1e38 {
                let call = self.call(q[i], Some(tailwater))?;
                h[i] = call.headwater;
                methods[i] = call.method as u8;
                calls.push(call);
            }
            if let Some(x) = submerged::meeting(&q[..=i], &h[..=i], &free.flow, &free.headwater) {
                return Ok((i + 1, Some(x), true));
            }
            if h[i] >= cap {
                return Ok((i + 1, None, false));
            }
        }
        Ok((q.len(), None, false))
    }

    /// The stored submerged curves: the native routines and
    /// the finalizer. `capacity` is the curve
    /// record capacity.
    pub fn stored_curves(
        &self,
        free: &FreeFlow,
        curves: &[SubmergedCurve],
        capacity: usize,
    ) -> Vec<super::finalize::Curve> {
        use super::finalize::{
            Curve, extend_short_curves, finalize_with_methods, separate_pressure_curves,
        };
        let mut solved: Vec<Curve> = curves
            .iter()
            .map(|c| Curve::new(c.flow.clone(), c.headwater.clone()))
            .collect();
        let methods: Vec<Vec<u8>> = curves.iter().map(|c| c.methods.clone()).collect();
        separate_pressure_curves(&mut solved, &methods);
        extend_short_curves(&mut solved, capacity);
        let reference = Curve::new(free.flow.clone(), free.headwater.clone());
        let seed = free.flow[1] / 4.0;
        finalize_with_methods(
            &solved,
            &reference,
            self.geometry().hw_max,
            seed,
            capacity,
            &methods,
        )
    }

    /// The submerged curves:
    /// first pass, refinement and second pass for each tailwater, in
    /// native call order after the free-flow curve.
    pub fn submerged(
        &mut self,
        free: &FreeFlow,
        curves: u32,
        points: u32,
        tw_max: f32,
    ) -> Result<Vec<SubmergedCurve>> {
        let g = self.geometry();
        ensure!(
            free.flow.len() > 2 && free.tailwater.len() > 2,
            "free-flow curve too short"
        );
        let beds = g.sections().each_ref().map(|s| s.invert() + 0.01);
        let lower = lower_tailwater(free.tailwater[1], beds[0], [beds[1], beds[2], beds[3]]);
        // `HTAB TW Max` overrides the top tailwater (Beaver: 220, the fixture
        // tailwaters). Without it, the reference free-flow maximum stage
        // (`HTAB HW Max`, or the terminal free-flow headwater) less 0.5
        // (Section 22).
        let maximum = if tw_max.is_finite() {
            tw_max
        } else if g.hw_max.is_finite() {
            g.hw_max - 0.5
        } else {
            *free.headwater.last().expect("free flow") - 0.5
        };
        let seed = free.flow[1] / 4.0;
        let n = points as usize;
        ensure!(n >= 3, "too few submerged points requested");
        let mut out = Vec::with_capacity(curves as usize);
        let mut carry = free.range.carry;
        let mut headwater_flow_limit = f32::INFINITY;
        for tailwater in tailwaters(lower, maximum, curves) {
            let limit = submerged::flow_limit(&free.tailwater, &free.flow, tailwater)
                .min(headwater_flow_limit);
            let q = submerged::first_grid(n, seed, limit);
            let mut h = vec![submerged::UNDEFINED; q.len()];
            let mut m = vec![0u8; q.len()];
            h[0] = tailwater;
            let mut calls = Vec::new();
            let (count, mut meeting, stopped) =
                self.run_grid(&q, &mut h, &mut m, tailwater, free, &mut calls)?;
            let (mut q, mut h, mut m) = (
                q[..count].to_vec(),
                h[..count].to_vec(),
                m[..count].to_vec(),
            );
            let reached_headwater_limit = !stopped && h[count - 1] >= g.hw_max;
            if reached_headwater_limit {
                // The next tailwater grid stops at or below the discharge
                // that first reached the headwater limit on this grid.
                headwater_flow_limit = q[count - 1];
            }
            let mut refined = false;
            if (stopped || reached_headwater_limit)
                && let Some((rq, mut rh, mut rm)) = submerged::refine(&q, &h, &m, n, seed)
            {
                refined = true;
                let (count, x, _) =
                    self.run_grid(&rq, &mut rh, &mut rm, tailwater, free, &mut calls)?;
                meeting = x;
                q = rq[..count].to_vec();
                h = rh[..count].to_vec();
                m = rm[..count].to_vec();
            }
            let mut bracket = Bracket::new(self.geometry().high_flow.eg_criteria > 0.5);
            for call in &calls {
                bracket.update(call);
            }
            let (transition_calls, transition_verified, p) = self.transition(
                tailwater,
                &mut q,
                &mut h,
                &mut m,
                &mut bracket,
                &mut carry,
                &mut calls,
            )?;
            let transition_index = p.filter(|&p| p > 1);
            out.push(SubmergedCurve {
                tailwater,
                flow: q,
                headwater: h,
                methods: m,
                meeting,
                refined,
                calls,
                transition_calls,
                transition_verified,
                transition_index,
            });
        }
        self.align(&mut out)?;
        Ok(out)
    }

    /// the native routine: from the highest tailwater
    /// down, over curves whose transition ran, the carry is
    /// the previous such curve's Q[k - 1] (k = record +4). When it lies
    /// strictly inside (Q[k - 1], Q[k]) it is re-solved at this curve's
    /// tailwater and replaces slot k (pressure) or k - 1 (otherwise), with
    /// its method code. A curve without the flag breaks the chain; a
    /// pressure re-solve at k = 1, or a non-pressure one at k = 2, writes
    /// nothing and leaves the chain as it was. The re-solve starts from the
    /// solver state the last curve call left.
    fn align(&mut self, curves: &mut [SubmergedCurve]) -> Result<()> {
        let mut carry: Option<f32> = None;
        for i in (0..curves.len()).rev() {
            let Some(k) = curves[i].transition_index else {
                carry = None;
                continue;
            };
            let c = &curves[i];
            if let Some(x) = carry
                && k >= 2
                && k <= c.flow.len()
                && c.flow[k - 2] < x
                && x < c.flow[k - 1]
            {
                let tailwater = c.tailwater;
                let call = self.call(x, Some(tailwater))?;
                let pressure = pressure_side(call.method);
                let slot = if pressure { k } else { k - 1 };
                let skip = (pressure && k == 1) || (!pressure && k == 2);
                let (hw, code) = (call.headwater, call.method as u8);
                if let Some(last) = curves.last_mut() {
                    last.calls.push(call);
                }
                if skip {
                    continue;
                }
                let c = &mut curves[i];
                c.flow[slot - 1] = x;
                c.headwater[slot - 1] = hw;
                c.methods[slot - 1] = code;
            }
            let c = &curves[i];
            carry = (k >= 2).then(|| c.flow[k - 2]);
        }
        Ok(())
    }
}

/// Decode the authored `HTAB Max Flow` at the preprocessor range boundary:
/// non-finite or sentinel (`>= 1e38`) values route to the automatic seed,
/// while non-negative finite values (including decoded `+0.0`) enter the
/// initial prescribed-flow trial before the resolved-maximum probe gate.
fn validate_authored_max_flow(max_flow: f32) -> Result<Option<f32>> {
    if !max_flow.is_finite() || max_flow >= 1e38 {
        return Ok(None);
    }
    ensure!(
        max_flow >= 0.0,
        "bridge HTAB Max Flow must be non-negative when authored (got {max_flow})"
    );
    Ok(Some(max_flow))
}

/// Native probe gate: resolved block-1 maximum discharge must be positive
/// before issuing the `Qmax / 100` and `Qmax / 1000` probes.
fn require_positive_resolved_maximum(maximum: f32) -> Result<f32> {
    ensure!(
        maximum.is_finite() && maximum > 0.0,
        "bridge HTAB resolved maximum discharge must be positive before probes (got {maximum})"
    );
    Ok(maximum)
}

#[cfg(test)]
mod tests {
    use super::{Bracket, Call, MethodCode};
    use crate::bridge::solver::{Headwater, PressureSolution};

    fn sample_call(method: MethodCode, pressure: Option<PressureSolution>) -> Call {
        Call {
            flow: 250.0,
            method,
            headwater: 12.5,
            energy: 14.0,
            low: Headwater {
                stage: 10.5,
                method: MethodCode::StandardStep,
                tailwater: 3.0,
                energy_stage: 10.5,
                yarnell_stage: None,
                yarnell_valid: false,
                yarnell_energy: None,
                momentum_stage: None,
                momentum_valid: false,
                momentum_energy: None,
                controlled_momentum: false,
                pressure_trigger_ws: 10.5,
                pressure_trigger_eg: 11.25,
                momentum_error: None,
            },
            energy_stages: None,
            energy_energy: 11.25,
            envelope_ws: 10.5,
            envelope_eg: 11.25,
            pressure,
            failed: false,
        }
    }

    #[test]
    fn provisional_yarnell_bracket_uses_the_authored_pressure_transition() {
        let trial = |transition| {
            super::provisional_yarnell_envelope(Some(98.5), Some(99.0), transition, 105.0)
        };
        assert_eq!(trial(98.0), Some(99.0));
        assert_eq!(trial(98.5), None);
        assert_eq!(trial(100.0), None);
    }

    #[test]
    fn submerged_transition_uses_authored_standard_step_pressure_criterion() {
        let call = sample_call(MethodCode::Pressure, None);

        let mut by_stage = Bracket::new(false);
        by_stage.update(&call);
        assert_eq!(by_stage.s_h, 10.5);

        let mut by_energy_grade = Bracket::new(true);
        by_energy_grade.update(&call);
        assert_eq!(by_energy_grade.s_h, 11.25);
        assert_eq!(by_energy_grade.q_h, 250.0);
        assert_eq!(by_energy_grade.rec_h, 12.5);
    }

    #[test]
    fn submerged_bracket_keeps_lower_bound_when_pressure_succeeded() {
        let mut bracket = Bracket::new(true);
        let mut call = sample_call(MethodCode::StandardStep, None);
        bracket.update(&call);
        assert_eq!(bracket.q_l, 250.0);
        call.flow = 300.0;
        call.envelope_eg = 12.0;
        call.energy_energy = 12.0;
        call.pressure = Some(PressureSolution {
            method: MethodCode::PressureWeir,
            stage: 12.0,
            energy: 13.0,
            tailwater: 3.0,
            downstream_energy: 3.5,
            opening_area: 30.0,
            pressure_energy: 13.0,
            critical_stage: 9.0,
            critical_energy: 10.0,
            split: None,
            face: 0,
            vetoed: false,
            failed: false,
            pressure_only_failed: false,
        });
        bracket.update(&call);
        assert_eq!(bracket.q_l, 250.0);
        call.pressure.as_mut().unwrap().vetoed = true;
        bracket.update(&call);
        assert_eq!(bracket.q_l, 300.0);
    }

    #[test]
    fn submerged_bracket_eg_fallback_uses_call_energy() {
        let mut call = sample_call(MethodCode::Pressure, None);
        call.energy_energy = f32::NAN;
        let mut bracket = Bracket::new(true);
        bracket.update(&call);
        assert_eq!(bracket.s_h, 14.0);
    }
}

#[cfg(test)]
mod transition_target_tests {
    #[test]
    fn paired_ineffective_crest_keeps_the_active_crest_and_floors_inactive_areas() {
        use crate::IneffectiveBlock;

        let crest = [
            super::super::pressure::Span {
                left: 0.0,
                right: 20.0,
                crest_left: 104.0,
                crest_right: 106.0,
            },
            super::super::pressure::Span {
                left: 20.0,
                right: 30.0,
                crest_left: 106.0,
                crest_right: 107.0,
            },
            super::super::pressure::Span {
                left: 30.0,
                right: 40.0,
                crest_left: 107.0,
                crest_right: 103.0,
            },
        ];
        let mut blocks = [
            IneffectiveBlock {
                left: 0.0,
                right: 15.0,
                elevation: 105.0,
                permanent: false,
            },
            IneffectiveBlock {
                left: 35.0,
                right: 40.0,
                elevation: 105.0,
                permanent: false,
            },
        ];
        assert_eq!(
            super::paired_ineffective_crest_target(&crest, &blocks),
            Some(105.01)
        );
        blocks[1].elevation = 106.0;
        assert_eq!(
            super::paired_ineffective_crest_target(&crest, &blocks),
            None
        );
        blocks[1].elevation = 105.0;
        blocks[1].permanent = true;
        assert_eq!(
            super::paired_ineffective_crest_target(&crest, &blocks),
            None
        );
        blocks[1].permanent = false;
        blocks[0].left = 1.0;
        assert_eq!(
            super::paired_ineffective_crest_target(&crest, &blocks),
            None
        );
    }

    use super::*;

    #[test]
    fn automatic_range_with_a_low_roadway_brackets_the_crest() {
        let deck_low = [89.0, 88.0];
        let target = transition_target(74.0, deck_low, 73.0, false);
        assert_eq!(target, 73.0);
        assert_eq!(transition_target(74.0, deck_low, 73.0, true), 89.0 + 0.01);
        assert_eq!(transition_target(74.0, deck_low, 75.0, false), 89.0 + 0.01);
    }

    #[test]
    fn increasing_range_probes_try_the_authored_ceiling_only_once() {
        assert_eq!(next_range_probe(400.0, 3.0, 1_000.0), Some(1_000.0));
        assert_eq!(next_range_probe(1_000.0, 3.0, 1_000.0), None);
        assert_eq!(next_range_probe(200.0, 3.0, 1_000.0), Some(600.0));
    }

    #[test]
    fn range_roadway_probe_uses_the_face_with_less_flow() {
        use super::super::pressure::Roadway;

        let make_roadway = |crest| {
            let ground = [[0.0, 0.0], [10.0, 0.0]];
            let deck = [[0.0, crest], [10.0, crest]];
            Roadway::build(&ground, &[[0.0, 0.04]], &deck, [0.0, 10.0], 2.6)
        };
        let low = make_roadway(5.0);
        let high = make_roadway(7.0);
        let limited = high.flow(9.0, 3.0, 3.0).total;
        assert!(limited > 0.0 && limited < low.flow(9.0, 3.0, 3.0).total);
        assert_eq!(
            super::range_weir_flow(&low, &high, 9.0, Some(3.0), 3.0),
            limited
        );
        assert_eq!(
            super::range_weir_flow(&high, &low, 9.0, Some(3.0), 3.0),
            limited
        );
    }

    #[test]
    fn initial_range_probe_uses_zero_receiving_energy_and_the_deck_stage() {
        use super::super::pressure::Roadway;

        let ground = [[0.0, -12.0], [10.0, -12.0]];
        let deck = [[0.0, -7.0], [10.0, -7.0]];
        let road = Roadway::build(&ground, &[[0.0, 0.04]], &deck, [0.0, 10.0], 2.6);
        let receiving_stage = -5.0;
        let energy = -2.0;
        let expected = road.flow(energy, 0.0, receiving_stage).total;
        assert_eq!(
            super::range_weir_flow(&road, &road, energy, None, receiving_stage),
            expected
        );
        assert_ne!(expected, road.flow(energy, f32::MIN, f32::MIN).total);
    }

    #[test]
    fn authored_max_flow_routes_zero_to_trial_and_gates_resolved_maximum() {
        assert_eq!(validate_authored_max_flow(f32::NAN).unwrap(), None);
        assert_eq!(validate_authored_max_flow(3.0e38).unwrap(), None);
        assert_eq!(validate_authored_max_flow(1200.0).unwrap(), Some(1200.0));
        // Decoded authored +0.0 enters the initial trial rather than automatic seeding.
        assert_eq!(validate_authored_max_flow(0.0).unwrap(), Some(0.0));
        assert!(validate_authored_max_flow(-5.0).is_err());

        // Positive resolved-maximum gate stops zero/non-positive discharge before /100 probes.
        assert!(require_positive_resolved_maximum(0.0).is_err());
        assert!(require_positive_resolved_maximum(f32::NAN).is_err());
        assert_eq!(require_positive_resolved_maximum(1200.0).unwrap(), 1200.0);
    }
}
