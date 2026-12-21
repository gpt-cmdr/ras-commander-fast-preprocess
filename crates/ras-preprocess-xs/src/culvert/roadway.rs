//! The culvert/roadway balance the native routine: the driver
//! the balance, the bracket routine, the energy
//! search, the discharge search and the bracket update
//! All arithmetic is binary32 in the native order.

use anyhow::{Context, Result};

use super::Control;

const OPEN: f32 = 3.4e38;
/// Group-record energy and flow-ratio tolerances and the
/// iteration budget.
const TAU_E: f32 = 0.01;
const TAU_Q: f32 = 0.001;
const BUDGET: usize = 20;
/// Culvert context field A.
const SPREAD: f32 = 0.03;

/// One culvert solve at a culvert discharge under a control mode.
#[derive(Clone, Copy, Debug)]
pub struct CulvertSolve {
    /// The returned culvert upstream energy.
    pub energy: f32,
    /// Group-result word 2 (inlet) and word 3 (outlet energy).
    pub inlet: f32,
    pub outlet: f32,
    /// Group-result word 0 times the barrel count.
    pub flow: f32,
}

/// The fixed inputs of one balance.
pub struct Inputs<'a> {
    /// Total discharge.
    pub total: f32,
    /// Downstream energy.
    pub downstream_energy: f32,
    /// The weir minimum z_w.
    pub weir_minimum: f32,
    /// The top of the roadway profile.
    pub cap: f32,
    /// Word 12 of the weir-profile summary, read by the low-flow
    /// driver's lower bound: the upstream internal section's weir minimum
    /// field B, the ineffective-raised minimum + 0.01.
    pub profile_minimum: f32,
    /// Energy of the undivided solve (all of Q in the barrels).
    pub undivided: f32,
    /// Copy the swapped arguments of the B3 bracket update (native).
    pub native_update: bool,
    pub culvert: &'a mut dyn FnMut(f32, Option<Control>) -> Result<CulvertSolve>,
    pub weir: &'a dyn Fn(f32) -> f32,
}

/// The accepted split.
#[derive(Clone, Copy, Debug)]
pub struct Split {
    pub energy: f32,
    pub culvert_flow: f32,
    pub weir_flow: f32,
}

/// Per-pass diagnostics.
#[derive(Clone, Copy, Debug, Default)]
pub struct PassTrace {
    pub input: [f32; 4],
    pub bracket: [f32; 4],
    pub energy_start: Option<f32>,
    pub flow_start: Option<f32>,
    /// 2 energy search, 3 discharge search, 0 none.
    pub accepted: u8,
    pub weir_calls: usize,
    pub culvert_calls: usize,
    pub last_flow: f32,
    pub last_energy: f32,
}

#[derive(Clone, Copy, Debug)]
struct Bounds {
    e_hi: f32,
    e_lo: f32,
    q_hi: f32,
    q_lo: f32,
}

struct State<'a, 'b> {
    inputs: &'a mut Inputs<'b>,
    forced: Option<Control>,
    last: Option<CulvertSolve>,
    trace: PassTrace,
}

impl State<'_, '_> {
    fn solve(&mut self, q: f32) -> Result<f32> {
        let s = (self.inputs.culvert)(q, self.forced)?;
        if std::env::var_os("C1_DEBUG_SOLVES").is_some() {
            eprintln!(
                "    solve {:?} q {q} -> {} (in {} out {})",
                self.forced, s.energy, s.inlet, s.outlet
            );
        }
        self.trace.culvert_calls += 1;
        self.trace.last_flow = q;
        self.trace.last_energy = s.energy;
        self.last = Some(s);
        Ok(s.energy)
    }

    fn weir(&mut self, e: f32) -> f32 {
        self.trace.weir_calls += 1;
        (self.inputs.weir)(e)
    }
}

/// Bracket update. Returns 0 when the balance lies between the two
/// energies (E_w < E_c), otherwise -1.
fn update(
    e_c: f32,
    e_w: f32,
    q_c: f32,
    e_hi: &mut f32,
    e_lo: &mut f32,
    q_hi: &mut f32,
    q_lo: &mut f32,
) -> i32 {
    if e_w < e_c {
        *e_hi = e_hi.min(e_c);
        *e_lo = e_lo.max(e_w - 0.05);
        *q_hi = q_hi.min(q_c);
        0
    } else {
        *e_hi = e_hi.min(e_w + 0.05);
        *e_lo = e_lo.max(e_c);
        *q_lo = q_lo.max(q_c);
        -1
    }
}

#[derive(PartialEq)]
enum Bracketed {
    Ok,
    Failed,
}

/// Bracket routine.
fn bracket(st: &mut State, b: &mut Bounds) -> Result<Bracketed> {
    let q = st.inputs.total;
    let z_w = st.inputs.weir_minimum;
    b.q_lo = b.q_lo.max(0.0);
    b.q_hi = b.q_hi.min(q);
    // Floor the bracket at both the combined crest and raised profile minimum.
    let z0 = z_w.max(st.inputs.profile_minimum + 0.001);
    b.e_lo = b.e_lo.max(z0).max(st.inputs.downstream_energy);
    let mut e1 = ((b.e_hi + b.e_lo) * 0.5).min(st.inputs.cap);
    let mut e_w = e1;
    let mut q_w = st.weir(e_w);
    let mut weir_alone = false;
    let mut case_b = true;
    if q <= q_w {
        b.e_hi = b.e_hi.min(e_w);
        e1 = (b.e_hi - b.e_lo) * 0.3 + b.e_lo;
        e_w = e1.min(b.e_lo + 10.0);
        q_w = st.weir(e_w);
        if q <= q_w {
            b.e_hi = b.e_hi.min(e_w);
            e_w = b.e_hi;
            for _ in 0..5 {
                let ratio = crate::native_powf(q_w / q, 1.5);
                e_w = (1.0 - ratio) * (e_w - z_w) + e_w;
                if e_w <= b.e_lo || e_w > b.e_hi {
                    e_w = (b.e_hi - b.e_lo) / 2.0 + b.e_lo;
                }
                q_w = st.weir(e_w);
                if q_w <= q {
                    break;
                }
                b.e_hi = b.e_hi.min(e_w);
                e_w = b.e_hi;
            }
            if q <= q_w {
                // Case C: the weir alone carries Q.
                b.e_hi = b.e_hi.min(e_w);
                weir_alone = true;
                case_b = false;
            }
        }
    }
    if case_b {
        let q_c = q - q_w;
        let e_c = st.solve(q_c)?;
        let returned = update(
            e_c,
            e_w,
            q_c,
            &mut b.e_hi,
            &mut b.e_lo,
            &mut b.q_hi,
            &mut b.q_lo,
        );
        if returned == 0 {
            e_w = if b.e_hi <= (e1 - z0) * 1.2 + z0 {
                (b.e_hi + b.e_lo) / 2.0
            } else {
                (e1 - z0) * 1.2 + z0
            };
            q_w = st.weir(e_w);
            for _ in 0..20 {
                if !(q < q_w) {
                    break;
                }
                b.e_hi = b.e_hi.min(e_w);
                e_w = (e_w + b.e_lo) / 2.0;
                q_w = st.weir(e_w);
            }
            let q_c = q - q_w;
            let e_c = st.solve(q_c)?;
            update(
                e_c,
                e_w,
                q_c,
                &mut b.e_hi,
                &mut b.e_lo,
                &mut b.q_hi,
                &mut b.q_lo,
            );
        } else {
            e_w = (e_w - b.e_lo) * 0.67 + b.e_lo;
            q_w = st.weir(e_w);
            let q_c = q - q_w;
            let e_c = st.solve(q_c)?;
            if st.inputs.native_update {
                // Native passes the weir-discharge scratch where the energy
                // lower bound belongs: the lower bound is not
                // raised and the scratch absorbs the max.
                let mut scratch = q_w;
                update(
                    e_c,
                    e_w,
                    q_c,
                    &mut b.e_hi,
                    &mut scratch,
                    &mut b.q_hi,
                    &mut b.q_lo,
                );
            } else {
                update(
                    e_c,
                    e_w,
                    q_c,
                    &mut b.e_hi,
                    &mut b.e_lo,
                    &mut b.q_hi,
                    &mut b.q_lo,
                );
            }
        }
    }
    // Lower-discharge sweep.
    if b.q_lo == 0.0 {
        for k in 0..5 {
            let q_c = (b.q_hi - b.q_lo) * 0.5 + b.q_lo;
            let e_c = st.solve(q_c)?;
            if e_c <= z_w || e_c <= b.e_lo {
                b.q_lo = b.q_lo.max(q_c);
                // A below-trial from the third sweep trial on ends the sweep
                // (point 632: below, above, below).
                if k >= 2 {
                    break;
                }
            } else if e_c < b.e_hi {
                let w = st.weir(e_c);
                if q <= w {
                    b.e_hi = b.e_hi.min(e_c);
                } else {
                    let q_c = q - w;
                    let e2 = st.solve(q_c)?;
                    update(
                        e2,
                        e_c,
                        q_c,
                        &mut b.e_hi,
                        &mut b.e_lo,
                        &mut b.q_hi,
                        &mut b.q_lo,
                    );
                }
                break;
            } else {
                b.q_hi = b.q_hi.min(q_c);
            }
        }
    }
    // Fallback.
    if b.q_lo == 0.0 {
        let e_c = st.solve(0.01f32.min(q / 100.0))?;
        if st.weir(e_c) > q {
            return Ok(Bracketed::Failed);
        }
        let w = st.weir(b.e_lo);
        if q <= w {
            b.e_hi = b.e_hi.min(e_c);
        } else {
            let q_c = q - w;
            let e2 = st.solve(q_c)?;
            if e2 < b.e_lo {
                return Ok(Bracketed::Failed);
            }
            let e_lo = b.e_lo;
            update(
                e2,
                e_lo,
                q_c,
                &mut b.e_hi,
                &mut b.e_lo,
                &mut b.q_hi,
                &mut b.q_lo,
            );
        }
    }
    // High-flow check.
    if weir_alone || (0.7 * q < b.q_lo && 0.95 * q < b.q_hi) {
        let q_c = 0.96 * q;
        let e_c = st.solve(q_c)?;
        if e_c <= b.e_hi && st.weir(e_c) + q_c <= q {
            b.q_lo = 0.96 * q;
        }
    }
    Ok(Bracketed::Ok)
}

/// Energy search. Returns the trials used and whether
/// it accepted.
fn energy_search(st: &mut State, b: &mut Bounds, budget: usize) -> Result<(usize, bool)> {
    let q = st.inputs.total;
    let mut e = (b.e_hi + b.e_lo) / 2.0;
    st.trace.energy_start = Some(e);
    let mut q_w = st.weir(e);
    let (mut above, mut below) = (0u32, 0u32);
    let mut trials = 0;
    while b.e_hi - b.e_lo > TAU_E || q_w != 0.0 {
        if q_w < q - b.q_lo {
            let q_c = q - q_w;
            if q_c <= b.q_lo {
                b.e_lo = (e - 0.05).max(b.e_lo);
                e = (b.e_hi + b.e_lo) / 2.0;
            } else {
                let e_c = st.solve(q_c)?;
                if e_c > b.e_hi {
                    above += 1;
                    below = 0;
                } else if e_c < b.e_lo {
                    below += 1;
                    above = 0;
                }
                update(
                    e_c,
                    e,
                    q_c,
                    &mut b.e_hi,
                    &mut b.e_lo,
                    &mut b.q_hi,
                    &mut b.q_lo,
                );
                if (e_c - e).abs() <= TAU_E {
                    return Ok((trials + 1, true));
                }
                e = if below >= 2 {
                    b.e_lo * 0.7 + b.e_hi * 0.3
                } else if above >= 2 {
                    b.e_lo * 0.3 + b.e_hi * 0.7
                } else {
                    b.e_lo * 0.5 + b.e_hi * 0.5
                };
            }
        } else {
            // The weir would take more than Q - Q_lo. E + 0.05 is usually above
            // E_hi, so neither moves and native repeats the same evaluation
            // until the budget runs out.
            b.e_hi = (e + 0.05).min(b.e_hi);
            e = (b.e_hi + b.e_lo) / 2.0;
        }
        trials += 1;
        if trials >= budget {
            break;
        }
        q_w = st.weir(e);
    }
    Ok((trials, false))
}

/// Discharge search. Returns whether it accepted.
fn discharge_search(st: &mut State, bounds: &Bounds, budget: usize) -> Result<bool> {
    let q = st.inputs.total;
    let z_w = st.inputs.weir_minimum;
    let mut b = *bounds;
    let (mut upper_set, mut lower_set) = (false, false);
    let mut q_c = (b.q_hi + b.q_lo) / 2.0;
    st.trace.flow_start = Some(q_c);
    for trial in 0..budget {
        let e_c = st.solve(q_c)?;
        if e_c <= z_w || e_c + 5.0 * TAU_E <= b.e_lo {
            b.q_lo = q_c;
        } else if e_c - 5.0 * TAU_E < b.e_hi {
            let q_w = st.weir(e_c);
            let sum = q_c + q_w;
            let r = sum / q;
            let eps = (1.0 - r).abs();
            let accept = q_w < q
                && (eps <= TAU_Q
                    || ((b.e_lo <= TAU_E / 2.0 + e_c || upper_set)
                        && (e_c - TAU_E / 2.0 <= b.e_hi || lower_set)
                        && b.e_hi - b.e_lo <= TAU_E
                        && eps <= 20.0 * TAU_Q));
            if accept {
                let saved = (q_c, e_c);
                let q_c2 = q - q_w;
                if q_c2 >= q || q_c2 <= 0.0 {
                    // Point 660: the rebalance cancels the acceptance.
                    return Ok(false);
                }
                let e_c2 = st.solve(q_c2)?;
                let eps2 = (1.0 - (q_c2 + q_w) / q).abs();
                if eps < eps2 || !((e_c2 - e_c).abs() <= 0.05) {
                    st.solve(saved.0)?;
                    st.weir(saved.1);
                }
                return Ok(true);
            }
            if sum > q {
                b.q_hi = q_c;
                if e_c <= b.e_hi {
                    b.e_hi = e_c;
                    upper_set = true;
                }
            } else {
                b.q_lo = q_c;
                if e_c >= b.e_lo {
                    b.e_lo = e_c;
                    lower_set = true;
                }
            }
        } else {
            b.q_hi = q_c;
            if q_c < 0.01 {
                // Does not abort; stores downstream_energy as final energy
                // and terminates the discharge search cleanly (unaccepted).
                if let Some(last) = st.last.as_mut() {
                    last.energy = st.inputs.downstream_energy;
                }
                st.trace.last_energy = st.inputs.downstream_energy;
                return Ok(false);
            }
        }
        if trial + 1 == budget {
            break;
        }
        q_c = (b.q_hi + b.q_lo) / 2.0;
    }
    Ok(false)
}

/// Balance with given brackets and control. Returns whether the
/// pass accepted.
fn balance_pass(st: &mut State, mut b: Bounds) -> Result<bool> {
    st.trace = PassTrace {
        input: [b.e_hi, b.e_lo, b.q_hi, b.q_lo],
        ..PassTrace::default()
    };
    st.last = None;
    b.e_hi = b.e_hi.min(st.inputs.undivided);
    if bracket(st, &mut b)? == Bracketed::Failed {
        st.trace.bracket = [b.e_hi, b.e_lo, b.q_hi, b.q_lo];
        return Ok(false);
    }
    st.trace.bracket = [b.e_hi, b.e_lo, b.q_hi, b.q_lo];
    let q = st.inputs.total;
    let half = BUDGET / 2;
    let mut remaining = BUDGET - half;
    if b.q_lo / q <= 0.95 && 2.0 * SPREAD < b.e_hi - b.e_lo {
        let (_, accepted) = energy_search(st, &mut b, half)?;
        if accepted {
            st.trace.accepted = 2;
            return Ok(true);
        }
    } else {
        remaining = BUDGET;
    }
    let accepted = discharge_search(st, &b, remaining)?;
    if accepted {
        st.trace.accepted = 3;
    }
    Ok(accepted)
}

/// The low-culvert-flow driver, which the roadway driver
/// runs before anything else. It takes over when the weir alone,
/// at the energy the culvert needs for 1 % of the flow, already passes the
/// whole flow: it bisects the weir to W = Q, then fits the culvert discharge
/// whose energy matches with a x3 ladder and a bisection. The point keeps the
/// last culvert solve (no rebalance to Q - W). `None` when it does not take
/// over or gives up (100 trials), and the ordinary driver runs.
fn low_flow(st: &mut State) -> Result<Option<Split>> {
    let q = st.inputs.total;
    st.forced = None;
    // Selection (56.1): the culvert at 0.01 Q, the weir at its energy.
    let e1 = st.solve(0.01 * q)?;
    let w1 = st.weir(e1);
    let debug = std::env::var_os("C1_DEBUG_BALANCE").is_some();
    if debug {
        eprintln!(
            "  low-flow test: Q {q} E1 {e1} W1 {w1} (z_w {} m {} E_d {})",
            st.inputs.weir_minimum, st.inputs.profile_minimum, st.inputs.downstream_energy
        );
    }
    if w1 < q {
        return Ok(None);
    }

    // Step 1 (56.2): the weir energy for W = Q. All tolerances are the group
    // record's field C (0.01) and field D (0.001).
    let mut e_hi = e1;
    let mut e_lo = st
        .inputs
        .weir_minimum
        .max(st.inputs.profile_minimum + 0.001)
        .max(st.inputs.downstream_energy);
    if e_hi > e_lo + 4.0 {
        let mut step = 4.0f32;
        let mut e = e_lo + step;
        let mut found = false;
        for _ in 0..100 {
            if st.weir(e) > q {
                e_hi = e;
                found = true;
                break;
            }
            e_lo = e;
            step *= 2.0;
            e += step;
        }
        if !found {
            return Ok(None);
        }
    }
    let mut e_w = None;
    for _ in 0..100 {
        let e = (e_lo + e_hi) * 0.5;
        let w = st.weir(e);
        if w <= q {
            e_lo = e;
        } else {
            e_hi = e;
        }
        if (w - q).abs() <= TAU_Q * q || e_hi - e_lo <= TAU_E {
            e_w = Some(e);
            break;
        }
    }
    let Some(e_w) = e_w else {
        return Ok(None);
    };
    // Step 2: the culvert discharge whose energy matches E_w. The ladder
    // multiplies its step by 3; the bisection keeps the last trial.
    let step0 = 0.001 * q;
    let (mut q_lo, mut q_hi) = (0.0f32, 0.01 * q);
    let mut qc = step0;
    let mut step = step0;
    for _ in 0..100 {
        qc += step;
        let e_c = st.solve(qc)?;
        if debug {
            eprintln!("    ladder q {qc} E {e_c} (E_w {e_w})");
        }
        if e_c <= e_w {
            q_lo = qc;
            step *= 3.0;
        } else {
            q_hi = qc;
            break;
        }
    }
    for _ in 0..100 {
        let qc = (q_lo + q_hi) * 0.5;
        let e_c = st.solve(qc)?;
        if debug {
            eprintln!("    bisect q {qc} E {e_c} [{q_lo}, {q_hi}]");
        }
        let stop = (e_w - e_c).abs() <= 1.0e-4 || 0.95 * q_hi < q_lo;
        if e_c <= e_w {
            q_lo = qc;
        } else {
            q_hi = qc;
        }
        if stop {
            break;
        }
    }
    let last = st
        .last
        .context("the low-flow driver made no culvert solve")?;
    if std::env::var_os("C1_DEBUG_BALANCE").is_some() {
        eprintln!(
            "  low-flow driver: E_w {e_w} -> q {} E {}",
            st.trace.last_flow, last.energy
        );
    }
    Ok(Some(Split {
        energy: last.energy,
        culvert_flow: st.trace.last_flow,
        weir_flow: q - st.trace.last_flow,
    }))
}

/// Driver for one barrel group: the low-flow driver first
/// then forced inlet, forced outlet, unforced with the combined
/// brackets, and a forced retry when the unforced pass fails. Returns the
/// split and the per-pass traces.
pub fn balance(inputs: &mut Inputs<'_>) -> Result<(Split, Vec<PassTrace>)> {
    let q = inputs.total;
    let z_w = inputs.weir_minimum;
    let open = Bounds {
        e_hi: OPEN,
        e_lo: -OPEN,
        q_hi: q,
        q_lo: 0.0,
    };
    let mut traces = Vec::new();
    let mut st = State {
        inputs,
        forced: None,
        last: None,
        trace: PassTrace::default(),
    };
    if let Some(split) = low_flow(&mut st)? {
        return Ok((split, vec![st.trace]));
    }
    st.trace = PassTrace::default();
    st.last = None;
    st.forced = Some(Control::Inlet);
    let inlet_ok = balance_pass(&mut st, open)?;
    traces.push(st.trace);
    let inlet = st.last;
    st.forced = Some(Control::Outlet);
    let outlet_ok = balance_pass(&mut st, open)?;
    traces.push(st.trace);
    let outlet = st.last;
    let finish = |st: &State, ok: bool| -> Option<Split> {
        let last = st.last?;
        ok.then(|| Split {
            energy: last.energy,
            culvert_flow: st.trace.last_flow,
            weir_flow: q - st.trace.last_flow,
        })
    };
    if let (Some(i), Some(o)) = (inlet, outlet) {
        let bounds = Bounds {
            e_hi: ((i.inlet - z_w) * 1.05).max((o.outlet - z_w) * 1.05) + z_w,
            e_lo: ((i.inlet - z_w) * 0.95).min((o.outlet - z_w) * 0.95) + z_w,
            q_hi: (1.02 * i.flow).max(1.02 * o.flow),
            q_lo: (0.98 * i.flow).min(0.98 * o.flow),
        };
        st.forced = None;
        let ok = balance_pass(&mut st, bounds)?;
        traces.push(st.trace);
        if let Some(split) = finish(&st, ok) {
            return Ok((split, traces));
        }
    }
    // The retry forces the control with the higher energy
    // E_in is
    // pass 1's inlet word, E_out pass 2's outlet word.
    let (e_in, e_out) = (inlet.map(|i| i.inlet), outlet.map(|o| o.outlet));
    let retry = match (inlet_ok, outlet_ok, e_in, e_out) {
        (true, true, Some(i), Some(o)) => Some(if i <= o {
            Control::Outlet
        } else {
            Control::Inlet
        }),
        (true, true, _, _) => Some(Control::Outlet),
        (true, false, Some(i), Some(o)) => Some(if i >= o {
            Control::Inlet
        } else {
            Control::Outlet
        }),
        (true, false, _, _) => Some(Control::Inlet),
        (false, true, Some(i), Some(o)) if o < i => None,
        (false, true, _, _) => Some(Control::Outlet),
        _ => None,
    };
    if let Some(control) = retry {
        st.forced = Some(control);
        let ok = balance_pass(&mut st, open)?;
        traces.push(st.trace);
        if let Some(split) = finish(&st, ok) {
            return Ok((split, traces));
        }
    }
    // Every pass failed: the point keeps the last culvert solve's energy.
    let last = st
        .last
        .context("the culvert/roadway balance made no culvert solve")?;
    Ok((
        Split {
            energy: last.energy,
            culvert_flow: st.trace.last_flow,
            weir_flow: q - st.trace.last_flow,
        },
        traces,
    ))
}

/// Driver for more than one barrel group: the low-flow
/// driver first, then one unforced pass with open brackets. A
/// failed pass keeps its last culvert solve.
pub fn balance_groups(inputs: &mut Inputs<'_>) -> Result<(Split, Vec<PassTrace>)> {
    let q = inputs.total;
    let open = Bounds {
        e_hi: OPEN,
        e_lo: -OPEN,
        q_hi: q,
        q_lo: 0.0,
    };
    let mut st = State {
        inputs,
        forced: None,
        last: None,
        trace: PassTrace::default(),
    };
    if let Some(split) = low_flow(&mut st)? {
        return Ok((split, vec![st.trace]));
    }
    st.trace = PassTrace::default();
    st.last = None;
    balance_pass(&mut st, open)?;
    let last = st
        .last
        .context("the culvert/roadway balance made no culvert solve")?;
    Ok((
        Split {
            energy: last.energy,
            culvert_flow: st.trace.last_flow,
            weir_flow: q - st.trace.last_flow,
        },
        vec![st.trace],
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn discharge_search_below_0_01_returns_unaccepted_with_downstream_energy() {
        let mut solve = |q: f32, _: Option<Control>| -> Result<CulvertSolve> {
            Ok(CulvertSolve {
                energy: 150.0,
                inlet: 150.0,
                outlet: 150.0,
                flow: q,
            })
        };
        let weir = |_e: f32| 0.0;
        let mut inputs = Inputs {
            total: 1.0,
            downstream_energy: 102.25,
            weir_minimum: 100.0,
            cap: 120.0,
            profile_minimum: 100.0,
            undivided: 150.0,
            native_update: false,
            culvert: &mut solve,
            weir: &weir,
        };
        let mut st = State {
            inputs: &mut inputs,
            forced: None,
            last: None,
            trace: PassTrace::default(),
        };
        let bounds = Bounds {
            e_hi: 110.0,
            e_lo: 100.0,
            q_hi: 0.015,
            q_lo: 0.0,
        };
        let accepted = discharge_search(&mut st, &bounds, 5).unwrap();
        assert!(!accepted);
        assert_eq!(st.last.unwrap().energy, 102.25);
        assert_eq!(st.trace.last_energy, 102.25);
    }
}
