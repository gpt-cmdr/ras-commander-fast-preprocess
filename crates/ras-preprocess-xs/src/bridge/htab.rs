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

fn trial(call: &Call, geometry: &BridgeGeometry) -> RangeTrial {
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
    // the low-flow solutions have crossed the low chord. This stage bounds
    // the search independently of which method supplies the final headwater.
    if geometry.high_flow.eg_criteria == 0.0
        && geometry.methods.selected == 0
        && let Some(upper) = envelope.filter(|stage| *stage > geometry.chords[1].0)
        && let Some(stage) = call
            .low
            .yarnell_stage
            .filter(|stage| *stage < geometry.deck_low[1])
    {
        envelope = Some(upper.max(stage));
    }
    // When Standard Step supplies the low-flow result and pressure flow is
    // enabled, its energy grade controls the low-chord bracket for an
    // energy-grade pressure criterion. When high flow is Standard Step
    // (`high_energy`), the water surface brackets the low chord.
    if !geometry.methods.high_energy
        && geometry.high_flow.eg_criteria > 0.5
        && call.low.method == MethodCode::StandardStep
        && call.energy_energy.is_finite()
    {
        envelope = Some(call.energy_energy);
    }
    RangeTrial {
        flow: call.flow,
        stage: call.headwater,
        energy: call.energy,
        // Block 2 compares the pressure-method energy when high
        // flow was computed.
        pressure_energy: call.pressure.as_ref().map(|p| p.pressure_energy),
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
            v = call.headwater;
        }
        let m = call.method as u8;
        if pressure_side(call.method) {
            self.non_pressure = false;
            if v < self.s_h {
                (self.s_h, self.q_h, self.rec_h, self.m_h) = (v, call.flow, call.headwater, m);
            }
        } else {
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
        let max_flow = g.high_flow.max_flow;
        let finite = max_flow.is_finite() && max_flow > 0.0;
        let open_seed = g.methods.high_energy
            && g.methods.energy
            && g.methods.yarnell_k.is_none()
            && g.methods.momentum_cd.is_none()
            && !g.methods.wspro
            && g.faces_above
                .iter()
                .all(|face| face.is_single_sloped_opening());
        let mut record = RangeRecord::new(
            finite.then_some(max_flow),
            g.hw_max,
            transition_target(lc_us, g.deck_low, g.upstream_deck_floor(), finite),
            lc_us,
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
        } else {
            self.nan_start(&mut record, &mut calls)?;
            record.seed_headwater(|q| self.evaluate_range_trial(&mut calls, q))?;
        }
        let mut k = 0;
        while !record.headwater.done && k < MAX_TRIALS {
            k += 1;
            let q = record.headwater.trial(k);
            self.range_call(&mut record, &mut calls, q)?;
        }
        let maximum = record.maximum();
        self.range_call(&mut record, &mut calls, maximum / 100.0)?;
        self.range_call(&mut record, &mut calls, maximum / 1000.0)?;
        ensure!(
            record.transition.done
                || (record.transition.above.1 < 1e38 && record.transition.below.1 > 0.0),
            "the transition seed stage is not implemented"
        );
        let mut k = 0;
        while !record.transition.done && k < MAX_TRIALS {
            k += 1;
            let q = record.transition.trial(k);
            self.range_call(&mut record, &mut calls, q)?;
        }
        // Block 3 (the low chord), when the earlier trials left it open
        // (beaver-momentum: native Qlow 13,610.825 is a block-3 trial).
        let mut k = 0;
        while !record.low_chord.done
            && record.low_chord.above.1 < 1e38
            && record.low_chord.below.1 > 0.0
            && k < MAX_TRIALS
        {
            k += 1;
            let q = record.low_chord.trial(k);
            self.range_call(&mut record, &mut calls, q)?;
        }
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

    /// `HTAB Max Flow` NaN. X is the upstream
    /// face's area at the low chord. The roadway terms W7, W1 and W0 use the
    /// free weir here; native's receiving state for them is not established.
    fn nan_start(&mut self, record: &mut RangeRecord, calls: &mut Vec<Call>) -> Result<()> {
        let g = self.geometry();
        let t1 = g.hw_max;
        let (lc_us, _) = g.chords[1];
        let x = self.upstream_face_area(lc_us)?;
        // The weir state is reloaded from run field G (the downstream energy
        // of the previous the native routine call, possibly another structure's) and
        // run field H, set to the upstream face's deck top; only the upstream
        // face is evaluated.
        let road = g
            .authored_upstream_roadway
            .as_ref()
            .unwrap_or(&g.high_flow.roadways[0]);
        let deck_top = g.deck_low[1];
        let stale = self.stale_receiving;
        let w = |e: f32| match stale {
            Some(r) => road.flow(e, r, deck_top).total,
            None => road.flow(e, f32::MIN, f32::MIN).total,
        };
        let (w7, w1, w0) = (w(t1 + 7.0), w(t1 + 1.0), w(t1) * 0.7);
        let (a, b) = (8.0 * x, x);
        let first = 20.0 * x + w7;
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
        let above = |calls: &Vec<Call>| calls.last().is_some_and(|c| c.headwater > t1);
        if above(calls) {
            let mut q = 0.5 * w0 + b;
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
                q *= if k <= 5 { 3.0 } else { 10.0 };
                self.range_call(record, calls, q)?;
                if above(calls) || record.headwater.done {
                    break;
                }
            }
        }
        if record.headwater.done {
            return Ok(());
        }
        // Step 6: W1 + A, adjusted to the bracket.
        let block = &record.headwater;
        let (below, upper) = (block.below.1, block.above.1);
        let mut q = w1 + a;
        if upper >= 1e38 {
            if q <= below {
                q = 3.0 * below;
            }
        } else if !(below < q && q < upper) {
            q = (below + upper) / 2.0;
        }
        self.range_call(record, calls, q)?;
        // Step 7: midpoints (or 5x the flow below) until above x 0.5 <= below.
        for _ in 0..6 {
            let block = &record.headwater;
            if block.done || block.above.1 * 0.5 <= block.below.1 {
                break;
            }
            let q = if block.above.1 >= 1e38 {
                5.0 * block.below.1
            } else {
                (block.below.1 + block.above.1) / 2.0
            };
            self.range_call(record, calls, q)?;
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

#[cfg(test)]
mod tests {
    use super::{Bracket, Call, MethodCode};
    use crate::bridge::solver::Headwater;

    #[test]
    fn submerged_transition_uses_authored_standard_step_pressure_criterion() {
        let call = Call {
            flow: 250.0,
            method: MethodCode::Pressure,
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
                momentum_error: None,
            },
            energy_stages: None,
            energy_energy: 11.25,
            pressure: None,
            failed: false,
        };

        let mut by_stage = Bracket::new(false);
        by_stage.update(&call);
        assert_eq!(by_stage.s_h, 10.5);

        let mut by_energy_grade = Bracket::new(true);
        by_energy_grade.update(&call);
        assert_eq!(by_energy_grade.s_h, 11.25);
        assert_eq!(by_energy_grade.q_h, 250.0);
        assert_eq!(by_energy_grade.rec_h, 12.5);
    }
}

#[cfg(test)]
mod transition_target_tests {
    use super::*;

    #[test]
    fn automatic_range_with_a_low_roadway_brackets_the_crest() {
        let deck_low = [89.0, 88.0];
        let target = transition_target(74.0, deck_low, 73.0, false);
        assert_eq!(target, 73.0);
        assert_eq!(transition_target(74.0, deck_low, 73.0, true), 89.0 + 0.01);
        assert_eq!(transition_target(74.0, deck_low, 75.0, false), 89.0 + 0.01);
    }
}
