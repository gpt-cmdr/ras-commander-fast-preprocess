//! Approach-section stage from energy with ineffective areas
//! The stored culvert
//! headwater is the upstream stage whose energy equals the culvert energy.
//!
//! The section's ineffective crests split the stage axis into bands. Each
//! band whose regime can hold the target energy gets its own subcritical
//! search: below the lowest crest with the areas held, above the highest
//! crest with them released. A stage slot carries from one band to the
//! next, and the highest successful stage wins.
//!
//! The held critical search is HEC-RAS's parabolic method. Its
//! seed reads a process-wide "last critical depth"; this module keeps it in
//! a thread-local that [`reset_last_depth`] clears at the start of a family.

use std::cell::Cell;

use anyhow::{Result, ensure};

use crate::bridge::SectionHydraulics;

const SENTINEL: f32 = 3.4e38;
/// Energy tolerance of the band search and the parabolic acceptance.
const TOLERANCE: f32 = 0.01;
/// Evaluations of one parabolic search (control word 4).
const PARABOLIC_EVALUATIONS: usize = 40;
const BAND_TRIALS: usize = 100;

thread_local! {
    static LAST_DEPTH: Cell<f32> = const { Cell::new(f32::INFINITY) };
    static CACHE: std::cell::RefCell<std::collections::HashMap<String, Cached>> =
        std::cell::RefCell::new(std::collections::HashMap::new());
}

/// Clear the process-wide last critical depth of the parabolic search and
/// every section's reusable critical result.
pub fn reset_last_depth() {
    LAST_DEPTH.with(|d| d.set(f32::INFINITY));
    CACHE.with(|c| c.borrow_mut().clear());
}

/// Whether the native routine attempts the parabolic search on this section
/// only on an ordinary cross section whose ineffective flow
/// areas are all permanent, or that has none. On any
/// other section the search is not attempted and the native routine runs grid and
/// secant; the energy -> stage step still runs the parabolic search on its
/// held band copies. The culvert code calls the native routine only on the
/// two bounding cross sections (kind 1).
pub fn parabolic_attempted(section: &crate::Section) -> bool {
    section.ineffective.iter().all(|block| block.permanent)
}

/// the native routine on a section in its own state, with a fresh critical record:
/// the parabolic search seeded from the last critical depth when
/// [`parabolic_attempted`] holds for the section, kept when it converges with a velocity
/// head of at most 15; otherwise the grid and secant search. Returns the
/// critical stage and energy.
pub fn critical_stage_energy(section: &SectionHydraulics<'_>, flow: f32, tol: f32) -> (f32, f32) {
    if parabolic_attempted(section.section()) {
        let approach = Approach::new(section);
        let mut evaluated = Vec::new();
        let seed = last_depth();
        let found = approach.parabolic(flow, Mode::Natural, Mode::Natural, None, &mut evaluated);
        if std::env::var_os("C1_DEBUG_CRITICAL").is_some() {
            eprintln!(
                "critical_stage_energy {} q {flow} seed {seed} -> {found:?} ({} evals)",
                section.section().id,
                evaluated.len()
            );
        }
        if let Some((stage, energy)) = found {
            if energy - stage <= 15.0 {
                return (stage, energy);
            }
        }
    }
    // after a rejected parabolic search the grid scans 40
    // points per sub-grid, with its retries kept (bitwise on 33764's 199
    // traced section evaluations). The count formula stays on sections that never try
    // the parabola: 40 there loses every bitwise fixture.
    let c = section.culvert_critical_grid(flow, tol, parabolic_attempted(section.section()));
    (c.stage, c.energy)
}

/// Set the process-wide last critical depth (probes and replays).
pub fn set_last_depth(depth: f32) {
    LAST_DEPTH.with(|d| d.set(depth));
}

/// The process-wide last critical depth.
pub fn last_depth() -> f32 {
    LAST_DEPTH.with(Cell::get)
}

/// Ineffective-flow state of one evaluation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mode {
    /// The section's own state at the stage.
    Natural,
    /// Blocks with a crest at or above the value are held at any stage.
    Held(f32),
    /// Blocks with a crest at or below the value are released at any stage.
    Released(f32),
}

/// One recorded critical result of the section.
#[derive(Clone, Copy, Debug)]
struct Cached {
    stage: f32,
    flow: f32,
}

/// The approach search of one cross section.
pub struct Approach<'a, 's> {
    section: &'a SectionHydraulics<'s>,
    /// Non-permanent crests above the bed, ascending and distinct.
    crests: Vec<f32>,
    /// Bed.
    z_b: f32,
    /// Bed + 0.01 in binary32.
    z_lo: f32,
    /// Highest station elevation.
    z_top: f32,
    /// Lower of the two bank-station ground elevations.
    bank: f32,
}

/// A trace of one stage solve, for the replay tests.
#[derive(Clone, Debug, Default)]
pub struct Trace {
    /// Every parabolic evaluation, by search.
    pub parabolic: Vec<Vec<f32>>,
    /// Every band-search trial, by band.
    pub bands: Vec<(usize, Vec<f32>, bool, f32)>,
}

fn ground_at(points: &[[f32; 2]], station: f32) -> f32 {
    let i = points.partition_point(|p| p[0] < station);
    match (i.checked_sub(1).and_then(|j| points.get(j)), points.get(i)) {
        (_, Some(next)) if next[0] == station => next[1],
        (Some(&a), Some(&b)) => {
            crate::hydraulic::Point::from(a)
                .at_station(crate::hydraulic::Point::from(b), station)
                .elevation
        }
        (_, Some(next)) => next[1],
        (Some(previous), None) => previous[1],
        (None, None) => f32::NAN,
    }
}

impl<'a, 's> Approach<'a, 's> {
    pub fn new(section: &'a SectionHydraulics<'s>) -> Self {
        let s = section.section();
        let z_b = s.invert();
        let z_lo = z_b + 0.01;
        let z_top = s
            .points
            .iter()
            .map(|p| p[1])
            .fold(f32::NEG_INFINITY, f32::max);
        let bank = ground_at(&s.points, s.banks[0]).min(ground_at(&s.points, s.banks[1]));
        let mut crests: Vec<f32> = s
            .ineffective
            .iter()
            .filter(|b| {
                !b.permanent
                    && b.elevation.is_finite()
                    && b.elevation > z_lo
                    && b.elevation < 3.0e38
            })
            .map(|b| b.elevation)
            .collect();
        crests.sort_by(f32::total_cmp);
        crests.dedup();
        Self {
            section,
            crests,
            z_b,
            z_lo,
            z_top,
            bank,
        }
    }

    pub fn crests(&self) -> &[f32] {
        &self.crests
    }

    /// Section energy at `stage` in `mode`; 3.4e38 without flow area.
    pub fn energy(&self, stage: f32, mode: Mode, flow: f32) -> f32 {
        let state = match mode {
            Mode::Natural => stage,
            Mode::Held(c) => c,
            Mode::Released(c) => stage.max(c.next_up()),
        };
        match self.section.energy_state(stage, state, flow) {
            Ok(e) if e.is_finite() => e,
            _ => SENTINEL,
        }
    }

    /// the native velocity head at `stage` in the section's own state; 0 without flow area.
    pub fn velocity_head(&self, stage: f32, flow: f32) -> f32 {
        match self.section.velocity_head_state(stage, stage, flow) {
            Ok(h) if h.is_finite() => h,
            _ => 0.0,
        }
    }

    /// The parabolic critical search in `mode`, with an
    /// optional reusable critical stage. Returns the stage and its energy, or
    /// `None` without convergence.
    fn parabolic(
        &self,
        flow: f32,
        mode: Mode,
        check: Mode,
        cache: Option<Cached>,
        trace: &mut Vec<f32>,
    ) -> Option<(f32, f32)> {
        let z_lo = self.z_lo;
        let mut z_top = self.z_top;
        let eval = |z: f32, trace: &mut Vec<f32>| {
            trace.push(z);
            self.energy(z, mode, flow)
        };
        let floor = crate::bridge::minimum_depth_floor(flow);
        // the three-point reuse needs the cached discharge equal
        // to Q and the stage above z_lo + 0.1; NEAR(Q, 0.1 Q) alone goes
        // straight to the 0.9 x cached-depth seed.
        let usable = cache.filter(|c| (c.flow - flow).abs() <= 0.1 * flow);
        let mut s;
        if let Some(c) = usable {
            let sc = c.stage;
            let natural = |z: f32, trace: &mut Vec<f32>| {
                trace.push(z);
                self.energy(z, check, flow)
            };
            if c.flow == flow && sc > z_lo + 0.1 {
                let lower = natural(sc - 0.05, trace);
                let upper = natural(sc + 0.05, trace);
                let centre = natural(sc, trace);
                if centre < lower && centre < upper {
                    // The reused stage keeps the energy of the search's own mode.
                    return Some((
                        sc,
                        if mode == check {
                            centre
                        } else {
                            self.energy(sc, mode, flow)
                        },
                    ));
                }
            }
            let x = (2.0 * (sc.min(z_top) - self.z_b)).max(floor);
            let d = x / 2.0 - 0.05 * x;
            s = z_lo + d;
        } else {
            let h = (2.0 * (self.bank - self.z_b)).max(floor) / 2.0;
            let d = LAST_DEPTH.with(Cell::get).max(0.2 * h).min(0.9 * h);
            if z_top < z_lo + h {
                z_top += h;
            }
            s = z_lo + d;
        }
        if s <= z_lo + 1.0 || s >= z_top {
            s = (z_top + z_lo) / 2.0;
        }
        let mut evaluations = 0usize;
        let mut first = true;
        'triple: while evaluations < PARABOLIC_EVALUATIONS {
            let delta = (s - z_lo) * 0.05;
            // Only the first triple is pulled below the section top: a
            // restart from a vertex keeps its stage (Culvert Hydraulics
            // solves 752, 771,..., 866; "never" fits as well).
            let clamp = first;
            first = false;
            if clamp && s + (2.0 * delta + 0.01) > z_top {
                s = z_top - (2.0 * delta + 0.01);
            }
            let s1 = s;
            let e1 = eval(s1, trace);
            let delta = (s1 - z_lo) * 0.05;
            let s2 = s1 + delta;
            let e2 = eval(s2, trace);
            let s3 = s2 + delta;
            let e3 = eval(s3, trace);
            evaluations += 3;
            let a = e3 - e2;
            let c = e2 - e1;
            let lower = 0.5 * (s1 - z_lo) + z_lo;
            let upper = 1.5 * (s1 - z_lo) + z_lo;
            if a == 0.0 && c == 0.0 {
                return self.converged(s1, e1);
            }
            s = if a - c <= 0.0 {
                if c < 0.0 { upper } else { lower }
            } else {
                ((s1 + 0.5 * delta) - (delta * c) / (a - c)).clamp(lower, upper)
            };
            let mut e = eval(s, trace);
            evaluations += 1;
            let mut states = 0;
            loop {
                let near = (s - s1).abs() <= 2.0 * TOLERANCE;
                if near && e <= e1 + 0.01 {
                    return self.converged(s, e);
                }
                // Finish the current pull-back before checking the evaluation limit.
                if near || e > e1 {
                    s = 0.3 * s + 0.7 * s1;
                    e = eval(s, trace);
                    evaluations += 1;
                    states += 1;
                    if states < 15 {
                        continue;
                    }
                }
                continue 'triple;
            }
        }
        None
    }

    fn converged(&self, stage: f32, energy: f32) -> Option<(f32, f32)> {
        // field A is the section minimum (202.7 on Culvert
        // Hydraulics), not z_lo.
        LAST_DEPTH.with(|d| d.set(stage - self.z_b));
        Some((stage, energy))
    }

    /// The subcritical search in one band,. Returns
    /// whether it succeeded and the stage; the slot is updated.
    #[allow(clippy::too_many_arguments)]
    fn band(
        &self,
        target: f32,
        flow: f32,
        mode: Mode,
        slot: &mut f32,
        mut lower: f32,
        mut upper: f32,
        critical: (f32, f32),
        receiving_critical: Option<(f32, f32)>,
        trials: &mut Vec<f32>,
    ) -> (bool, f32) {
        let (yc, ec) = critical;
        if ec > target {
            *slot = yc;
            return (false, yc);
        }
        let e0 = if target > 130.0 {
            target - 100.0
        } else if target.abs() < 50.0 {
            -100.0
        } else {
            0.0
        };
        let r = |e: f32| (e - e0) / (target - e0) - 1.0;
        lower = lower.max(yc);
        let hv = self.velocity_head(target, flow);
        let mut s = *slot;
        if s >= target || s < yc {
            s = target - hv;
        }
        s = s.max(yc);
        let eval = |z: f32, trials: &mut Vec<f32>| {
            trials.push(z);
            self.energy(z, mode, flow)
        };
        let es = eval(s, trials);
        let (mut lo, mut hi, mut z);
        if es <= target {
            lower = lower.max(s);
            upper = upper.min(target);
            let eu = eval(upper, trials);
            z = super::interpolate(es, lower, eu, upper, target);
            lo = (lower, r(es));
            hi = (upper, r(eu));
        } else {
            // The receiving critical point can raise the lower bracket when
            // it lies across an ineffective-flow crest and below the trial
            // stage and target energy.
            let mut ec = ec;
            if let Some((stage, energy)) = receiving_critical
                && self.crests.iter().any(|&crest| yc < crest && crest < stage)
                && lower < stage
                && stage < s
                && energy < target
            {
                lower = stage;
                ec = energy;
            }
            upper = upper.min(s);
            z = super::interpolate(ec, lower, es, upper, target);
            lo = (lower, r(ec));
            hi = (upper, r(es));
        }
        let mut best = (f32::INFINITY, z);
        for _ in 0..BAND_TRIALS {
            let e = eval(z, trials);
            if (e - target).abs() < TOLERANCE {
                *slot = z;
                return (true, z);
            }
            let rz = r(e);
            if rz.abs() < best.0 {
                best = (rz.abs(), z);
            }
            if rz <= 0.0 {
                lo = (z, rz);
            } else {
                hi = (z, rz);
            }
            z = if rz.abs() > 0.5 {
                (hi.0 + lo.0) / 2.0
            } else {
                hi.0 - (hi.0 - lo.0) * (hi.1 / (hi.1 - lo.1))
            };
        }
        // a non-converged band returns its best-|r| trial.
        let z = best.1;
        *slot = z;
        (false, z)
    }

    /// The upstream stage whose energy is `target`.
    /// the native routine on the approach section in its own state: the parabolic
    /// search, seeded from the process-wide last critical depth
    /// (`reuse`: from the section's step-1 critical instead). Returns the
    /// critical stage and energy.
    pub fn critical(&self, flow: f32, reuse: bool) -> (f32, f32) {
        let critical = self.section.culvert_critical_grid(flow, TOLERANCE, false);
        let cache = reuse.then_some(Cached {
            stage: critical.stage,
            flow,
        });
        let mut evaluated = Vec::new();
        self.parabolic(flow, Mode::Natural, Mode::Natural, cache, &mut evaluated)
            .unwrap_or((critical.stage, critical.energy))
    }

    /// handed a solved critical record
    /// the native routine does not search. It re-evaluates the energy at the
    /// stored stage with this `flow` and keeps the stage. `critical` is the
    /// record's (stage, energy word 3) from the step-1 search at the
    /// requested discharge. Below word 3 the stage is returned at once;
    /// otherwise the band search runs with the re-evaluated critical point,
    /// which returns the stored stage when its energy is above the target.
    pub fn stage_from_record(&self, target: f32, flow: f32, critical: (f32, f32)) -> Result<f32> {
        ensure!(target.is_finite(), "invalid culvert upstream energy");
        ensure!(
            self.crests.is_empty()
                || self.crests.iter().all(|&c| {
                    let held = self.energy(c, Mode::Held(c), flow);
                    let released = self.energy(c, Mode::Released(c), flow);
                    !(released < target && target < held)
                }),
            "weir-only stage with a reused critical record inside a crest overlap"
        );
        let (yc, word3) = critical;
        if target <= self.z_lo || target < word3 {
            return Ok(yc);
        }
        let ec = self.energy(yc, Mode::Natural, flow);
        let hv = self.velocity_head(target, flow);
        let mut slot = target - hv;
        let mut trials = Vec::new();
        let (_, z) = self.band(
            target,
            flow,
            Mode::Natural,
            &mut slot,
            yc,
            SENTINEL,
            (yc, ec),
            None,
            &mut trials,
        );
        Ok(z)
    }

    pub fn stage(&self, target: f32, flow: f32, trace: Option<&mut Trace>) -> Result<f32> {
        self.stage_with_receiving_critical(target, flow, None, trace)
    }

    pub(super) fn stage_with_receiving_critical(
        &self,
        target: f32,
        flow: f32,
        receiving_critical: Option<(f32, f32)>,
        trace: Option<&mut Trace>,
    ) -> Result<f32> {
        ensure!(target.is_finite(), "invalid culvert upstream energy");
        if flow == 0.0 {
            return Ok(target);
        }
        let mut local = Trace::default();
        let trace = trace.unwrap_or(&mut local);
        let parabolic = parabolic_attempted(self.section.section());
        let critical = if parabolic {
            let (stage, energy) = critical_stage_energy(self.section, flow, TOLERANCE);
            crate::bridge::CriticalReplay { stage, energy }
        } else {
            self.section.culvert_critical_grid(flow, TOLERANCE, false)
        };
        let id = self.section.section().id.clone();
        // The reusable critical of the section. Within a point solve it is
        // the step-1 critical; the released search's result persists to the
        // next point solve, where the held search reads it when the step-1
        // critical lies above the crest (Culvert Hydraulics solves 633-638:
        // the discharge is within 10 % of the previous solve's).
        let persisted = CACHE.with(|c| c.borrow().get(&id).copied());
        let cache = Some(Cached {
            stage: critical.stage,
            flow,
        });
        ensure!(
            self.crests.len() <= 1,
            "approach sections with {} ineffective crests are not implemented",
            self.crests.len()
        );
        // The crest regime table. Native searches the held band
        // and the released band only when the target lies in their overlap,
        // E_rel(c) < E <= E_held(c). Otherwise one search runs
        // in the section's own state, with the critical result reused as is
        // (inferred: Culvert Hydraulics solves 1, 2 and 47).
        let overlap = self.crests.first().map(|&c| {
            let held = self.energy(c, Mode::Held(c), flow);
            let released = self.energy(c, Mode::Released(c), flow);
            (c, released < target && target < held)
        });
        let hv = self.velocity_head(target, flow);
        let mut slot = target - hv;
        let Some((c1, true)) = overlap else {
            // no search when E <= z_lo or E < the critical energy.
            if target <= self.z_lo || target < critical.energy {
                return Ok(critical.stage);
            }
            // the plain search is one call with the
            // step-1 critical result passed in. With the parabolic the native routine
            // that result is used as is; with the grid and
            // secant the native routine the parabolic search runs with it as the
            // reusable result (inferred, Culvert Hydraulics solves 1, 2, 47).
            let (yc, ec) = if parabolic {
                (critical.stage, critical.energy)
            } else {
                let mut evaluated = Vec::new();
                let found =
                    self.parabolic(flow, Mode::Natural, Mode::Natural, cache, &mut evaluated);
                trace.parabolic.push(evaluated);
                found.unwrap_or((critical.stage, critical.energy))
            };
            let mut trials = Vec::new();
            let (ok, z) = self.band(
                target,
                flow,
                Mode::Natural,
                &mut slot,
                yc,
                SENTINEL,
                (yc, ec),
                receiving_critical,
                &mut trials,
            );
            trace.bands.push((0, trials, ok, z));
            // A failed search returns its last stage.
            let _ = ok;
            return Ok(z);
        };
        // In the overlap the step-1 test reads the released critical energy.
        let released = Mode::Released(c1);
        if target <= self.z_b || target <= self.energy(critical.stage, released, flow) {
            return Ok(critical.stage);
        }
        let mut best: Option<f32> = None;
        // Band 0, held below the crest; the cached critical is reused only
        // from the held regime (solve 55 seeds from the bank clamp).
        let held_cache = if critical.stage <= c1 {
            cache
        } else {
            // At the same discharge, the critical search can accept a cached
            // stage directly. Keep that shortcut within the held band.
            persisted.filter(|c| c.flow != flow || c.stage <= c1)
        };
        let mut evaluated = Vec::new();
        let found = self.parabolic(
            flow,
            Mode::Held(c1),
            Mode::Natural,
            held_cache,
            &mut evaluated,
        );
        trace.parabolic.push(evaluated);
        let (yc, ec) = found.unwrap_or((critical.stage, critical.energy));
        let mut trials = Vec::new();
        let (ok, z) = self.band(
            target,
            flow,
            Mode::Held(c1),
            &mut slot,
            yc,
            c1,
            (yc, ec),
            None,
            &mut trials,
        );
        trace.bands.push((0, trials, ok, z));
        if ok {
            best = Some(z);
        }
        // Vertical bank faces can change the critical minimum when the
        // ineffective areas are released. Check reuse in the released section.
        let section = self.section.section();
        let vertical_banks = section.banks.iter().all(|&bank| {
            section
                .points
                .windows(2)
                .any(|p| p[0][0] == bank && p[1][0] == bank && p[0][1] != p[1][1])
        });
        let check = if vertical_banks {
            released
        } else {
            Mode::Natural
        };
        let mut evaluated = Vec::new();
        let found = self.parabolic(flow, released, check, cache, &mut evaluated);
        trace.parabolic.push(evaluated);
        if let Some((stage, _)) = found {
            CACHE.with(|c| c.borrow_mut().insert(id.clone(), Cached { stage, flow }));
        }
        let (yc, ec) = found.unwrap_or((critical.stage, critical.energy));
        let mut trials = Vec::new();
        let (ok, z) = self.band(
            target,
            flow,
            released,
            &mut slot,
            c1,
            SENTINEL,
            (yc, ec),
            None,
            &mut trials,
        );
        trace.bands.push((1, trials, ok, z));
        let last = z;
        if ok {
            best = Some(best.map_or(z, |b| b.max(z)));
        }
        Ok(best.unwrap_or(last))
    }
}
