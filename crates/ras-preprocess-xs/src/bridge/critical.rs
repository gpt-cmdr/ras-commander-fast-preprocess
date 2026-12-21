//! Native 7.0.2 critical water surface search (the native routine) for sections that do
//! not take the parabolic path. Reading
//! answers, question 1. The search scans specific energy on a grid split at
//! the ineffective-area elevations, refines each local minimum with a
//! bracketed secant on dz/dE, selects among the minima and retries with a
//! lower or higher grid top. Nothing is seeded from earlier solves.
//!
//! Every quantity is binary32 and every operation follows the documented
//! order.

use crate::{Section, hydraulic::PreparedSection};

/// Energy assigned to a grid point without flow area.
const DRY: f32 = 3.4e38;
const TWICE_GRAVITY: f32 = 64.348;
const MAX_KEPT: usize = 11;

type SelectedCritical = (f32, f32, bool, bool, Option<(f32, f32)>);

/// Static inputs of the search for one section.
#[derive(Clone, Debug, PartialEq)]
pub struct CriticalInputs {
    /// Section bed used by the search.
    pub bed: f32,
    /// Highest ground elevation.
    pub top: f32,
    /// Larger of the two bank-station ground elevations.
    pub bank: f32,
    /// Ineffective-area elevations, ascending, strictly above the bed.
    pub breaks: Vec<f32>,
    /// Multiple-block ineffective areas make a section non-simple.
    pub simple: bool,
    /// Bridge-face records (mode 3): one pass of fixed 40-point sub-grids
    /// without break segments.
    pub fixed: bool,
    /// 40-point sub-grids with the break segments and retries kept: the native routine
    /// after a rejected parabolic search.
    pub forty: bool,
    /// Face records: a candidate within 4 tol of this
    /// elevation is invalid.
    pub invalid_near: Option<f32>,
    /// field A: take the lowest-energy valid candidate.
    pub lowest_energy: bool,
    /// field B set on the record ("simple section"): the native routine takes its
    /// no-break branch from the first pass. 40 points on [zb, f0], or 40 on
    /// [zb, e8] and 40 on [e8, f0] when D is set; no break points; the high
    /// retry stays available.
    pub no_breaks: bool,
}

impl CriticalInputs {
    pub fn from_section(section: &Section) -> Self {
        let bed = section.invert() + 0.01;
        let top = section
            .points
            .iter()
            .map(|p| p[1])
            .fold(f32::NEG_INFINITY, f32::max);
        let bank = ground_at(&section.points, section.banks[0])
            .max(ground_at(&section.points, section.banks[1]));
        let mut breaks: Vec<f32> = section
            .ineffective
            .iter()
            .filter(|block| !block.permanent)
            .map(|block| block.elevation)
            .filter(|&z| z > bed && z < 3e38)
            .collect();
        breaks.sort_by(f32::total_cmp);
        breaks.dedup();
        let no_breaks = breaks.is_empty();
        Self {
            bed,
            top,
            bank,
            breaks,
            simple: true,
            fixed: false,
            forty: false,
            invalid_near: None,
            lowest_energy: false,
            no_breaks,
        }
    }
}

/// Section energy for the search.
pub trait CriticalEnergy {
    /// Specific energy at `stage`. `released` evaluates a break elevation with
    /// its ineffective area released.
    fn energy(&mut self, stage: f32, released: bool) -> f32;
    /// Energies at `stages` with every break moved by `shift` away from
    /// `center` (down for breaks at or below it, up otherwise).
    fn energies_with_moved_breaks(&mut self, center: f32, shift: f32, stages: [f32; 3])
    -> [f32; 3];
}

/// Energy from an evaluator row: stage plus alpha V^2 / 2g.
pub(crate) fn row_energy(row: &[f32; crate::VALUE_COLUMNS], stage: f32, flow: f32) -> f32 {
    let area: f32 = [row[1], row[2], row[3]].into_iter().sum();
    if !(area > 0.0) {
        return DRY;
    }
    let velocity = flow / area;
    stage + ((velocity * velocity) * row[20]) / TWICE_GRAVITY
}

/// `CriticalEnergy` over one prepared section and its authored geometry.
pub struct SectionEnergy<'s, 'p> {
    pub section: &'s Section,
    pub(crate) prepared: &'p PreparedSection<'s>,
    pub flow: f32,
}

impl CriticalEnergy for SectionEnergy<'_, '_> {
    fn energy(&mut self, stage: f32, released: bool) -> f32 {
        let state = if released { stage.next_up() } else { stage };
        row_energy(&self.prepared.at_state(stage, state), stage, self.flow)
    }

    fn energies_with_moved_breaks(
        &mut self,
        center: f32,
        shift: f32,
        stages: [f32; 3],
    ) -> [f32; 3] {
        moved_energies(self.section, self.flow, center, shift, stages)
    }
}

pub(crate) fn moved_energies(
    section: &Section,
    flow: f32,
    center: f32,
    shift: f32,
    stages: [f32; 3],
) -> [f32; 3] {
    let mut moved = section.clone();
    for block in moved.ineffective.iter_mut().filter(|b| !b.permanent) {
        if block.elevation <= center {
            block.elevation -= shift;
        } else {
            block.elevation += shift;
        }
    }
    match PreparedSection::new(&moved) {
        Ok(prepared) => stages.map(|z| row_energy(&prepared.at_unpacked(z), z, flow)),
        Err(_) => [DRY; 3],
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Critical {
    pub stage: f32,
    pub energy: f32,
    pub converged: bool,
    /// Alternate (lower-energy) local minimum when the lowest-stage minimum
    /// was selected ahead of a distinct minimum-energy candidate.
    pub alt_stage: Option<f32>,
    pub alt_energy: Option<f32>,
}

#[derive(Clone, Copy, Debug)]
struct Candidate {
    stage: f32,
    energy: f32,
    break_induced: bool,
}

struct Search<'e, E: CriticalEnergy> {
    inputs: &'e CriticalInputs,
    energy: &'e mut E,
    tol: f32,
}

/// Minimum depth of the first grid by discharge.
pub(crate) fn minimum_depth(flow: f32) -> f32 {
    match flow {
        q if q > 500_000.0 => 200.0,
        q if q > 100_000.0 => 50.0,
        q if q > 50_000.0 => 25.0,
        q if q > 10_000.0 => 10.0,
        q if q > 1_000.0 => 5.0,
        q if q > 100.0 => 3.0,
        q if q > 10.0 => 1.0,
        q if q > 1.0 => 0.3,
        _ => 0.1,
    }
}

fn count(value: f32, low: i32, high: i32) -> i32 {
    // Truncation toward zero, as an integer conversion.
    (value as i32).max(low).min(high)
}

struct Pass {
    grid: Vec<(f32, f32)>,
    kept: Vec<Candidate>,
}

impl<E: CriticalEnergy> Search<'_, E> {
    fn e(&mut self, z: f32) -> f32 {
        let e = self.energy.energy(z, false);
        if env_flag!("B1_CRIT_EVALS") {
            eprintln!(
                "critical_stage_energy eval {z} {:08x} {e} {:08x}",
                z.to_bits(),
                e.to_bits()
            );
        }
        e
    }

    /// Signed |dz/dE| between z and z'; positive where energy rises with z.
    fn slope(&mut self, z: f32, z2: f32) -> f32 {
        let e2 = self.e(z2);
        let e1 = self.e(z);
        if e2 == e1 {
            return 0.0;
        }
        let s = ((z2 - z) / (e2 - e1)).abs();
        if (z2 > z && e2 > e1) || (z2 < z && e2 < e1) {
            s
        } else {
            -s
        }
    }

    /// Ternary path on [lo, hi]; returns the final centre point.
    fn ternary(&mut self, mut lo: f32, mut hi: f32) -> (f32, f32) {
        let mut e_hi = self.e(hi);
        let mut e_lo = self.e(lo);
        let tol = self.tol;
        let mut result = (lo, e_lo);
        for _ in 0..15 {
            let mid = (lo + hi) / 2.0;
            let e_mid = self.e(mid);
            result = (mid, e_mid);
            let mut done = hi - lo <= 2.0 * tol;
            let q1 = (lo + mid) / 2.0;
            let q3 = (hi + mid) / 2.0;
            let e_q1 = self.e(q1);
            let e_q3 = self.e(q3);
            if e_lo == e_mid && e_mid == e_hi {
                done = true;
            } else if e_q1 <= e_lo {
                if e_mid <= e_q1 {
                    if e_q3 <= e_mid {
                        if e_hi < e_q3 {
                            (lo, e_lo) = (q3, e_q3);
                        } else if e_hi > e_q3 {
                            (lo, e_lo) = (mid, e_mid);
                        }
                    } else {
                        (lo, e_lo) = (q1, e_q1);
                        (hi, e_hi) = (q3, e_q3);
                    }
                } else {
                    (hi, e_hi) = (mid, e_mid);
                }
            } else {
                (hi, e_hi) = (q1, e_q1);
            }
            if done {
                break;
            }
        }
        result
    }

    /// Bracketed secant on dz/dE about the triple (L, M, H).
    fn refine(&mut self, l: f32, m: f32, h: f32) -> Candidate {
        let tol = self.tol;
        let bed = self.inputs.bed;
        let (stage, energy) = 'refined: {
            if (l - h).abs() < 2.0 * tol {
                let z = (l + h) * 0.5;
                break 'refined (z, self.e(z));
            }
            let s_l = self.slope(l, l + 0.01);
            let s_m = self.slope(m, m + 0.01);
            let s_h = self.slope(h, h + 0.01);
            let mut best = (m, self.e(m));
            let (mut lo, mut hi, mut other) = if s_m > 0.0 {
                (l, m, (l, s_l))
            } else if s_m < 0.0 {
                (m, h, (h, s_h))
            } else {
                break 'refined self.ternary(l, h);
            };
            let mut prev = (m, s_m);
            let mut z = if s_m == other.1 {
                (hi + lo) * 0.5
            } else {
                m - ((m - other.0) / (s_m - other.1)) * s_m
            };
            for pass in 0..3 {
                if pass > 0 {
                    z = (hi + lo) / 0.5;
                }
                for _ in 0..10 {
                    let clamp = |z: f32, lo: f32, hi: f32| {
                        let mut z = z;
                        if hi <= z {
                            z = (hi - lo) * 0.25 + lo;
                        }
                        if z <= lo {
                            z = (hi - lo) * 0.75 + lo;
                        }
                        z
                    };
                    z = clamp(z, lo, hi);
                    let mut direction = if prev.0 < z { 1.0f32 } else { -1.0 };
                    if (z - prev.0).abs() < tol * 0.95 {
                        z = direction * tol + prev.0;
                        z = clamp(z, lo, hi);
                        direction = if prev.0 < z { 1.0 } else { -1.0 };
                    }
                    let mut partner = direction * 0.01 + z;
                    if partner < bed + 0.01 {
                        partner = z + 0.01;
                    }
                    let s = self.slope(z, partner);
                    if s > 0.0 {
                        hi = z;
                    } else if s < 0.0 {
                        lo = z;
                    } else {
                        break 'refined self.ternary(lo, hi);
                    }
                    let e = self.e(z);
                    if e < best.1 {
                        best = (z, e);
                    }
                    if hi - lo <= tol {
                        break 'refined best;
                    }
                    other = prev;
                    prev = (z, s);
                    z = if s == other.1 {
                        (hi + lo) / 2.0
                    } else {
                        z - ((z - other.0) / (s - other.1)) * s
                    };
                }
            }
            best
        };
        let mut candidate = Candidate {
            stage,
            energy,
            break_induced: false,
        };
        let near = self
            .inputs
            .breaks
            .iter()
            .any(|b| (stage - b).abs() <= 4.0 * tol);
        if near {
            let shift = 1.0f32.max(10.0 * tol);
            let [e, up, down] = self.energy.energies_with_moved_breaks(
                stage,
                shift,
                [stage, stage + 3.0 * tol, stage - 3.0 * tol],
            );
            candidate.energy = e;
            candidate.break_induced = up < e || down < e;
        }
        candidate
    }

    /// Append the grid points of one segment.
    #[allow(clippy::too_many_arguments)]
    fn scan(&mut self, grid: &mut Vec<(f32, f32)>, start: f32, lo: f32, hi: f32, frame: &Frame) {
        let push = |search: &mut Self, s: f32, top: f32, n: i32, grid: &mut Vec<(f32, f32)>| {
            for j in 1..=n {
                let z = (top - s) * (j as f32 / n as f32) + s;
                let e = search.e(z);
                grid.push((z, e));
            }
        };
        if !frame.deep {
            let n = if frame.fixed || frame.forty {
                40
            } else {
                count(((hi - lo) * 80.0) / (frame.f0 - frame.f4), 15, 80)
            };
            push(self, start, hi, n, grid);
            return;
        }
        let (f4, e8, f0) = (frame.f4, frame.e8, frame.f0);
        if frame.split_at_e8 {
            push(self, start, e8, 40, grid);
            push(self, e8, hi, 40, grid);
            return;
        }
        let c = 1.2 * (e8 - f4) + f4;
        let first = lo < (e8 - f4) * 0.8 + f4 || hi <= c;
        let split = hi > c;
        if first {
            let top = if split { e8 } else { hi };
            let n = if frame.fixed || frame.forty {
                40
            } else {
                count(((top - lo) * 35.0) / (e8 - f4), 20, 35)
            };
            push(self, start, top, n, grid);
            if split {
                let n2 = if frame.fixed || frame.forty {
                    40
                } else {
                    count(((hi - e8) * 5.0) / (f0 - e8), 15, 30)
                };
                push(self, e8, hi, n2, grid);
            }
        } else {
            let n = if frame.fixed || frame.forty {
                40
            } else {
                count(((hi - lo) * 5.0) / (f0 - e8), 15, 30)
            };
            push(self, start, hi, n, grid);
        }
    }

    fn keep(&self, kept: &mut Vec<Candidate>, candidate: Candidate, first_segment: bool) {
        let tol = self.tol;
        let Some(last) = kept.last().copied() else {
            kept.push(candidate);
            return;
        };
        let accept = if first_segment {
            tol * 2.0 + last.stage < candidate.stage
        } else {
            last.stage < candidate.stage
                && (last.stage + tol * 2.0 < candidate.stage
                    || candidate.energy < last.energy - tol * 2.0)
        };
        if accept {
            kept.push(candidate);
        }
    }

    fn pass(&mut self, frame: &Frame) -> Pass {
        let bed = self.inputs.bed;
        let breaks: Vec<f32> = if frame.fixed {
            Vec::new()
        } else {
            self.inputs.breaks.clone()
        };
        let mut grid = Vec::new();
        let mut kept = Vec::new();
        // Segment boundaries.
        let mut bounds = vec![frame.f4];
        bounds.extend(breaks.iter().copied());
        bounds.push(frame.f0);
        for segment in 0..bounds.len() - 1 {
            let (lo, hi) = (bounds[segment], bounds[segment + 1]);
            let previous_last = grid.len();
            let start = if segment == 0 {
                lo
            } else {
                let e = self.energy.energy(lo, true);
                grid.push((lo + 0.01, e));
                lo + 0.01
            };
            self.scan(&mut grid, start, lo, hi, frame);
            if segment + 1 < bounds.len() - 1 {
                let e = self.energy.energy(hi, false);
                if let Some(last) = grid.last_mut() {
                    *last = (hi, e);
                }
            }
            if kept.len() >= MAX_KEPT {
                continue;
            }
            let n = grid.len();
            if segment == 0 {
                for i in 1..n {
                    // One-based i; grid[i - 1] is point i.
                    if kept.len() >= MAX_KEPT {
                        break;
                    }
                    let candidate = if i == 1 {
                        (grid[0].1 < grid[1].1)
                            .then(|| self.refine(bed + 0.01, grid[0].0, grid[1].0))
                    } else {
                        let (p, c, nx) = (grid[i - 2], grid[i - 1], grid[i]);
                        (c.1 < p.1 && c.1 <= nx.1).then(|| self.refine(p.0, c.0, nx.0))
                    };
                    if let Some(candidate) = candidate {
                        self.keep(&mut kept, candidate, true);
                    }
                }
            } else {
                // From the previous segment's last (break) point.
                for i in previous_last.max(1)..n {
                    if kept.len() >= MAX_KEPT {
                        break;
                    }
                    if i < 2 {
                        continue;
                    }
                    let (p, c, nx) = (grid[i - 2], grid[i - 1], grid[i]);
                    let local = (c.1 < p.1 && c.1 <= nx.1) || (c.1 <= p.1 && c.1 < nx.1);
                    if local {
                        let candidate = self.refine(p.0, c.0, nx.0);
                        self.keep(&mut kept, candidate, false);
                    }
                }
            }
        }
        Pass { grid, kept }
    }

    /// Selection among the kept candidates; (stage, energy, converged, near, alt).
    fn select(&self, pass: &Pass) -> SelectedCritical {
        let (stage, energy, converged, alt) = match pass.kept.len() {
            0 => {
                let mut best = pass.grid[0];
                for &point in &pass.grid[1..] {
                    if point.1 < best.1 {
                        best = point;
                    }
                }
                (best.0, best.1, false, None)
            }
            1 => (pass.kept[0].stage, pass.kept[0].energy, true, None),
            _ => {
                let floor = self.inputs.bed;
                let tol = self.tol;
                let chord = self.inputs.invalid_near;
                let valid: Vec<Candidate> = pass
                    .kept
                    .iter()
                    .copied()
                    .filter(|c| !c.break_induced && c.stage >= floor)
                    .filter(|c| {
                        chord.is_none_or(|b| {
                            !matches!(
                                (c.stage - b).abs().partial_cmp(&(4.0 * tol)),
                                Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal)
                            )
                        })
                    })
                    .collect();
                let pool = if valid.is_empty() { &pass.kept } else { &valid };
                let mut m = pool[0];
                for &c in &pool[1..] {
                    if c.energy < m.energy {
                        m = c;
                    }
                }
                let f = if valid.is_empty() {
                    pass.kept[0]
                } else {
                    let mut f = valid[0];
                    for &c in &valid[1..] {
                        if c.stage < f.stage {
                            f = c;
                        }
                    }
                    f
                };
                let differs = m.stage != f.stage || m.energy != f.energy;
                let chosen = if (self.inputs.lowest_energy && !valid.is_empty())
                    || (differs && 1.0 + m.energy < f.energy)
                {
                    m
                } else {
                    f
                };
                let alt = (differs && chosen.stage == f.stage && m.energy < f.energy)
                    .then_some((m.stage, m.energy));
                (chosen.stage, chosen.energy, true, alt)
            }
        };
        let near = !self.inputs.simple
            && self
                .inputs
                .breaks
                .iter()
                .any(|b| (stage - b).abs() <= 1.5 * self.tol);
        (stage, energy, converged, near, alt)
    }
}

#[derive(Clone, Copy, Debug)]
struct Frame {
    f4: f32,
    f0: f32,
    e8: f32,
    deep: bool,
    /// No-break mode with 40 points per sub-grid (low retry).
    fixed: bool,
    /// 40 points per sub-grid, breaks and retries kept.
    forty: bool,
    /// The simple-section no-break grid with D set: 40 points on [zb, e8]
    /// and 40 on [e8, f0].
    split_at_e8: bool,
}

fn frame_quantities(inputs: &CriticalInputs, x: f32) -> (f32, bool) {
    let mut w = (inputs.bank - inputs.bed) * 1.5;
    if !(w > 0.0) {
        w = x;
    }
    (inputs.bed + w, w < x)
}

/// Native routine on the non-parabolic path.
pub fn critical_water_surface<E: CriticalEnergy>(
    inputs: &CriticalInputs,
    energy: &mut E,
    flow: f32,
    tol: f32,
) -> Critical {
    critical_water_surface_with_retries(inputs, energy, flow, tol, false)
}

pub(super) fn critical_water_surface_with_retries<E: CriticalEnergy>(
    inputs: &CriticalInputs,
    energy: &mut E,
    flow: f32,
    tol: f32,
    culvert: bool,
) -> Critical {
    let mut search = Search {
        inputs,
        energy,
        tol,
    };
    let bed = inputs.bed;
    let f4 = bed;
    let mut f0 = inputs.top;
    let mut x = f0 - bed;
    let depth = minimum_depth(flow);
    if x < depth {
        x = depth;
    }
    if f0 - bed < x {
        f0 = bed + x;
    }
    let (e8, deep) = frame_quantities(inputs, x);
    if let Some(&last) = inputs.breaks.last()
        && f0 <= last + 0.1
    {
        f0 = last + 0.1;
    }
    let mut frame = Frame {
        f4,
        f0,
        e8,
        deep,
        forty: inputs.forty,
        fixed: inputs.fixed || inputs.no_breaks,
        split_at_e8: inputs.no_breaks && deep && e8 < f0,
    };
    let mut low_retried = false;
    let mut passes = 0;
    let mut retries = 0;
    let mut high_retried = false;
    type PassAnswer = (f32, f32, bool, Option<(f32, f32)>);
    let mut first: Option<PassAnswer> = None;
    let mut answer;
    loop {
        passes += 1;
        let pass = search.pass(&frame);
        let (z, e, converged, near, alt) = search.select(&pass);
        if env_flag!("B1_CRIT_DEBUG") {
            eprintln!(
                "critical_stage_energy pass {passes}: f4 {} f0 {} deep {} fixed {} grid {} kept {:?} -> {z} {e}",
                frame.f4,
                frame.f0,
                frame.deep,
                frame.fixed,
                pass.grid.len(),
                pass.kept
                    .iter()
                    .map(|c| (c.stage, c.energy, c.break_induced))
                    .collect::<Vec<_>>()
            );
        }
        let kept_any = !pass.kept.is_empty();
        answer = (z, e, converged, alt);
        if passes == 1 {
            first = kept_any.then_some(answer);
        } else if !kept_any && let Some(f) = first {
            answer = f;
        }
        let grid = &pass.grid;
        let n = grid.len();
        let (z1, e1) = grid[0];
        let (z2, e2) = grid[1.min(n - 1)];
        let (zn, en) = grid[n - 1];
        let en1 = grid[n.saturating_sub(2)].1;
        let mut retry = None;
        let low = ((near && e1 < e2) || e1 < e || z <= z1) && !high_retried;
        if low {
            let within_retry_limit = if culvert { retries <= 2 } else { passes <= 2 };
            if within_retry_limit && (z2 > bed + 0.5 || !z2.is_finite() || !bed.is_finite()) {
                retry = Some(true);
            } else if z <= z2 && !kept_any && first.is_none() {
                first = Some(answer);
            }
        }
        if retry.is_none() {
            let high = (en < en1 && near) || zn < e || zn <= z;
            if high && !inputs.fixed && !low_retried {
                retry = Some(false);
            }
        }
        let retry_limit = if culvert { 5 } else { 4 };
        match retry {
            None => break,
            Some(_) if retries >= retry_limit => {
                answer.2 = false;
                break;
            }
            Some(true) => {
                retries += 1;
                low_retried = true;
                let f0 = z2;
                let x = f0 - bed;
                let (e8, deep) = frame_quantities(inputs, x);
                frame = Frame {
                    f4: bed,
                    f0,
                    e8,
                    deep: deep && !culvert,
                    fixed: true,
                    forty: inputs.forty,
                    split_at_e8: false,
                };
            }
            Some(false) => {
                retries += 1;
                high_retried = true;
                frame.f0 = (frame.f0 - frame.f4) * 2.0 + frame.f0;
                frame.deep = false;
                frame.split_at_e8 = false;
            }
        }
    }
    let (mut stage, _, converged, alt) = answer;
    if stage == bed {
        stage = bed + 0.01;
    }
    let energy = search.e(stage);
    Critical {
        stage,
        energy,
        converged,
        alt_stage: alt.map(|a| a.0),
        alt_energy: alt.map(|a| a.1),
    }
}

pub(super) fn ground_at(profile: &[[f32; 2]], station: f32) -> f32 {
    use crate::hydraulic::Point;
    let i = profile.partition_point(|p| p[0] < station);
    match (
        i.checked_sub(1).and_then(|j| profile.get(j)),
        profile.get(i),
    ) {
        (_, Some(next)) if next[0] == station => next[1],
        (Some(&previous), Some(&next)) => {
            Point::from(previous)
                .at_station(Point::from(next), station)
                .elevation
        }
        (_, Some(next)) => next[1],
        (Some(previous), None) => previous[1],
        (None, None) => f32::NAN,
    }
}

/// Result of the steady parabolic critical search.
#[derive(Clone, Debug)]
pub struct Parabolic {
    /// Accepted stage, when the routine converged.
    pub stage: Option<f32>,
    /// Every evaluated stage, in order.
    pub evaluated: Vec<f32>,
}

/// The parabolic critical search of steady runs
/// from a start stage `z0`.
/// A triple at z0, z0 + dz and z0 + 2 dz with dz = (z0 - zb) x 0.05 gives the
/// vertex (z0 + dz x 0.5) - (dz x d1) / (d2 - d1), bounded to
/// [zb + 0.5 (z0 - zb), zb + 1.5 (z0 - zb)]. A non-convex triple steps to the
/// upper bound when the energy falls and to the lower bound otherwise. The
/// vertex is accepted when it is within 2 tol of z0 and its energy is at
/// most E(z0) + 0.01. Otherwise a vertex whose energy rose is blended
/// 0.3 / 0.7 toward z0, and the triple restarts from the vertex.
pub fn parabolic_critical<E: CriticalEnergy>(
    inputs: &CriticalInputs,
    energy: &mut E,
    start: f32,
    tol: f32,
    cap: u32,
) -> Parabolic {
    let zb = inputs.bed;
    let mut evaluated = Vec::new();
    let mut eval = |z: f32, evaluated: &mut Vec<f32>| {
        evaluated.push(z);
        energy.energy(z, false)
    };
    let mut z0 = start;
    for _ in 0..cap {
        let dz = (z0 - zb) * 0.05;
        let e0 = eval(z0, &mut evaluated);
        let z1 = z0 + dz;
        let e1 = eval(z1, &mut evaluated);
        let e2 = eval(z1 + dz, &mut evaluated);
        let d1 = e1 - e0;
        let d2 = e2 - e1;
        let lower = zb + 0.5 * (z0 - zb);
        let upper = zb + 1.5 * (z0 - zb);
        let mut z = if d2 - d1 > 0.0 {
            ((z0 + dz * 0.5) - (dz * d1) / (d2 - d1)).clamp(lower, upper)
        } else if d1 < 0.0 {
            upper
        } else {
            lower
        };
        let mut e = eval(z, &mut evaluated);
        if (z - z0).abs() <= 2.0 * tol && e <= e0 + 0.01 {
            return Parabolic {
                stage: Some(z),
                evaluated,
            };
        }
        let mut states = 0;
        while e > e0 && states < 14 {
            z = z * 0.3 + z0 * 0.7;
            e = eval(z, &mut evaluated);
            states += 1;
        }
        z0 = z;
    }
    Parabolic {
        stage: None,
        evaluated,
    }
}

/// Native parabolic critical search for an ordinary cross section whose
/// ineffective-flow areas are all permanent (or absent), seeded from the
/// running last critical depth (`last_depth`). Returns `Some(Critical)` when
/// converged with velocity head <= 15 ft; otherwise returns `None` so the
/// caller falls back to the grid-and-secant search.
pub(super) fn parabolic_approach_critical<E: CriticalEnergy>(
    section: &Section,
    energy: &mut E,
    flow: f32,
    tol: f32,
    last_depth: &mut f32,
    cache: Option<(f32, f32)>,
) -> Option<Critical> {
    let z_b = section.invert();
    let z_lo = z_b + 0.01;
    let mut z_top = section
        .points
        .iter()
        .map(|p| p[1])
        .fold(f32::NEG_INFINITY, f32::max);
    let bank = ground_at(&section.points, section.banks[0])
        .min(ground_at(&section.points, section.banks[1]));
    let floor = minimum_depth(flow);
    let usable = cache.filter(|&(_, cached_flow)| (cached_flow - flow).abs() <= 0.1 * flow);
    let mut s;
    if let Some((sc, cached_flow)) = usable {
        if cached_flow == flow && sc > z_lo + 0.1 {
            let lower = energy.energy(sc - 0.05, false);
            let upper = energy.energy(sc + 0.05, false);
            let centre = energy.energy(sc, false);
            if centre < lower && centre < upper {
                return (centre - sc <= 15.0).then_some(Critical {
                    stage: sc,
                    energy: centre,
                    converged: true,
                    alt_stage: None,
                    alt_energy: None,
                });
            }
        }
        let x = (2.0 * (sc.min(z_top) - z_b)).max(floor);
        let d = x / 2.0 - 0.05 * x;
        s = z_lo + d;
    } else {
        let h = (2.0 * (bank - z_b)).max(floor) / 2.0;
        let d = (*last_depth).max(0.2 * h).min(0.9 * h);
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
    'triple: while evaluations < 40 {
        let delta = (s - z_lo) * 0.05;
        let clamp = first;
        first = false;
        if clamp && s + (2.0 * delta + 0.01) > z_top {
            s = z_top - (2.0 * delta + 0.01);
        }
        let s1 = s;
        let e1 = energy.energy(s1, false);
        let delta = (s1 - z_lo) * 0.05;
        let s2 = s1 + delta;
        let e2 = energy.energy(s2, false);
        let s3 = s2 + delta;
        let e3 = energy.energy(s3, false);
        evaluations += 3;
        let a = e3 - e2;
        let c = e2 - e1;
        let lower = 0.5 * (s1 - z_lo) + z_lo;
        let upper = 1.5 * (s1 - z_lo) + z_lo;
        if a == 0.0 && c == 0.0 {
            *last_depth = s1 - z_b;
            return (e1 - s1 <= 15.0).then_some(Critical {
                stage: s1,
                energy: e1,
                converged: true,
                alt_stage: None,
                alt_energy: None,
            });
        }
        s = if a - c <= 0.0 {
            if c < 0.0 { upper } else { lower }
        } else {
            ((s1 + 0.5 * delta) - (delta * c) / (a - c)).clamp(lower, upper)
        };
        let mut e = energy.energy(s, false);
        evaluations += 1;
        let mut states = 0;
        loop {
            let near = (s - s1).abs() <= 2.0 * tol;
            if near && e <= e1 + 0.01 {
                *last_depth = s - z_b;
                return (e - s <= 15.0).then_some(Critical {
                    stage: s,
                    energy: e,
                    converged: true,
                    alt_stage: None,
                    alt_energy: None,
                });
            }
            if near || e > e1 {
                s = 0.3 * s + 0.7 * s1;
                e = energy.energy(s, false);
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
