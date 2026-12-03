//! The weir-only point solve.
//!
//! The pre-pass sets state flag field A, and the point solve then
//! skips the barrels and solves the roadway weir alone, when all
//! of these hold:
//! 1. the roadway weir minimum z_w is strictly below the
//!    invert word field B;
//! 2. the tailwater energy is below field B;
//! 3. the point solve is a culvert solve, and state field C is clear;
//! 4. the weir at energy field B, with the tailwater for its submergence
//!    test, passes at least the requested discharge.
//!
//! field B is the minimum over groups of each group's higher invert
//! 76690 171.26, 26963 180.14, 16014 158.95.
//!
//! The search brackets the requested discharge between the
//! approach section's critical energy and the internal section's top, then
//! refines by secant on the 3/2-power weir law or bisection. The point
//! energy is the best-error trial; the point discharge is the flow of the
//! last weir evaluation.

use anyhow::{Result, bail, ensure};

const HUGE: f32 = 3.4e38;

/// The outcome of one weir-only point solve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WeirOnly {
    /// The chosen energy.
    pub energy: f32,
    /// The discharge of the last weir evaluation (point record word 0).
    pub flow: f32,
}

/// One weir evaluation of the search, for comparison with traces.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WeirTrial {
    pub energy: f32,
    pub flow: f32,
}

/// does the pre-pass make this solve weir-only? `z614` is
/// context word field B, the minimum over groups of each group's higher
/// invert. State field C is always clear in preprocessing.
pub fn triggered(
    weir_minimum: f32,
    z614: f32,
    tailwater_energy: f32,
    flow: f32,
    weir: impl Fn(f32) -> f32,
) -> Result<bool> {
    Ok(weir_minimum < z614 && tailwater_energy < z614 && flow <= weir(z614))
}

/// Context word field B: the minimum over groups of
/// max, each group's higher invert.
pub fn invert_word(inverts: impl IntoIterator<Item = (f32, f32)>) -> Option<f32> {
    inverts.into_iter().map(|(a, b)| a.max(b)).reduce(f32::min)
}

struct Record {
    e_hi: f32,
    e_lo: f32,
    target: f32,
    q_hi: f32,
    q_lo: f32,
    best: f32,
    chosen: Option<f32>,
    accepted: bool,
}

impl Record {
    /// returns whether the trial lies above the target.
    fn update(&mut self, energy: f32, flow: f32) -> bool {
        let error = (1.0 - flow / self.target).abs();
        if error <= 1.0e-4 {
            self.accepted = true;
            return flow > self.target;
        }
        if error < self.best {
            self.best = error;
            self.chosen = Some(energy);
        }
        let above = flow > self.target;
        if above {
            self.e_hi = self.e_hi.min(energy);
            self.q_hi = self.q_hi.min(flow);
        } else {
            self.e_lo = self.e_lo.max(energy);
            self.q_lo = self.q_lo.max(flow);
        }
        if self.e_hi - self.e_lo <= 0.01 {
            self.accepted = true;
        }
        above
    }
}

fn minimum_span(flow: f32) -> f32 {
    match flow {
        q if q > 100_000.0 => 50.0,
        q if q > 50_000.0 => 25.0,
        q if q > 10_000.0 => 10.0,
        q if q > 1_000.0 => 5.0,
        q if q > 100.0 => 3.0,
        q if q > 10.0 => 1.0,
        _ => 0.5,
    }
}

/// The weir-only search with and.
/// `critical_energy` is the approach section's critical energy at `flow`;
/// `road_minimum` and `top` are the upstream internal section's words
/// field D and field E. `weir(E)` evaluates the roadway with the tailwater.
pub fn solve(
    flow: f32,
    critical_energy: f32,
    road_minimum: f32,
    top: f32,
    mut weir: impl FnMut(f32) -> f32,
    mut trace: Option<&mut Vec<WeirTrial>>,
) -> Result<WeirOnly> {
    ensure!(
        flow.is_finite() && flow > 0.0,
        "invalid weir-only discharge"
    );
    let mut record = Record {
        e_hi: HUGE,
        e_lo: road_minimum,
        target: flow,
        q_hi: HUGE,
        q_lo: HUGE,
        best: HUGE,
        chosen: None,
        accepted: false,
    };
    let mut last = WeirTrial {
        energy: f32::NAN,
        flow: f32::NAN,
    };
    let mut evaluate = |e: f32, last: &mut WeirTrial| {
        let q = weir(e);
        *last = WeirTrial { energy: e, flow: q };
        if let Some(t) = trace.as_deref_mut() {
            t.push(*last);
        }
        q
    };

    // Bracketing.
    let mut refine = true;
    if record.e_lo < critical_energy {
        let q = evaluate(critical_energy, &mut last);
        if q > flow {
            bail!("weir-only probe above the target without a record update");
        }
        record.update(critical_energy, q);
        refine = !record.accepted;
    }
    if refine {
        let mut e1 = top;
        let span = minimum_span(flow);
        if e1 - record.e_lo < span {
            e1 = record.e_lo + span;
        }
        if !(record.e_hi <= e1 || record.q_hi <= 2.0 * flow) {
            let q = evaluate(e1, &mut last);
            let above = record.update(e1, q);
            if !record.accepted && !above {
                bail!("weir-only bracket expansion");
            }
            refine = !record.accepted;
        }
    }

    // Refinement.
    if refine {
        ensure!(
            record.e_hi < HUGE,
            "weir-only refinement without an upper bracket"
        );
        let mut e = (record.e_hi + record.e_lo) / 2.0;
        for _ in 0..31 {
            let q = evaluate(e, &mut last);
            record.update(e, q);
            if record.accepted {
                break;
            }
            let ratio = crate::native_powf(q / flow, 1.5);
            let mut next = ((1.0 - ratio) * (e - road_minimum)) + e;
            if next >= record.e_hi || next <= record.e_lo {
                next = (record.e_hi + record.e_lo) / 2.0;
            }
            e = next;
        }
        if !record.accepted {
            if let Some(chosen) = record.chosen {
                if last.energy != chosen {
                    evaluate(chosen, &mut last);
                }
            }
        }
    }
    let Some(energy) = record.chosen else {
        bail!("weir-only search accepted before choosing an energy");
    };
    Ok(WeirOnly {
        energy,
        flow: last.flow,
    })
}
