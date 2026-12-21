//! Submerged curves of the culvert family: seeding, the
//! solve-and-refine schedule of/, and the packing driver
//!/.
//!
//! The solve schedule reproduces all 50 curves in order and bitwise:
//! - pass 1 visits the seeded grid from point 2; every later pass is a
//!   refinement that subdivides each solved interval into `f` parts;
//! - after each visited point the solved prefix (indices up to the current
//!   one) is compared with the free-flow table copied from point 2 onward,
//!   at its own nodes and at the free-flow nodes it spans; the pass stops at
//!   the first node within 0.05 above free flow (or at or below it), or at a
//!   headwater at or above HWMax;
//! - with `n` solved points in the counted prefix, `f = floor((N-1)/n)`; a
//!   refinement runs when `f >= 2`, at most three times;
//! - new points are `lo + (m * (1/f)) * (hi - lo)` and are skipped below
//!   `Q_ff(2) / 4`.

use anyhow::{Result, ensure};

/// Spacing tolerance of the packing.
const DELTA: f32 = 0.01;
/// The free-flow proximity of the solve stop and the free-flow cut.
const CLOSE: f32 = 0.05;
const SENTINEL: f32 = 3.4e38;
/// Refinement passes after the first solve.
const REFINEMENTS: usize = 3;

pub type Row = [f32; 2];

/// The native interpolator.
pub fn interpolate(x0: f32, y0: f32, x1: f32, y1: f32, x: f32) -> f32 {
    if x1 == x0 {
        return (y0 + y1) / 2.0;
    }
    ((y1 - y0) * (x1 - x)) / (x0 - x1) + y1
}

/// The segment form.
fn segment(a: Row, b: Row, x: f32) -> f32 {
    let dx = b[0] - a[0];
    if dx > 0.0 {
        (x - a[0]) * ((b[1] - a[1]) / dx) + a[1]
    } else {
        a[1].max(b[1])
    }
}

/// Segment intersection.
pub fn intersect(p1: Row, p2: Row, p3: Row, p4: Row) -> Row {
    intersect_segments(p1, p2, p3, p4, false)
}

fn intersect_segments(p1: Row, p2: Row, p3: Row, p4: Row, wide_second_dx: bool) -> Row {
    let [x1, y1] = p1;
    let dx1 = p2[0] - x1;
    let dy1 = p2[1] - y1;
    let (x3, y3) = (p3[0] - x1, p3[1] - y1);
    let (x4, y4) = (p4[0] - x1, p4[1] - y1);
    let a1 = -dy1;
    let b1 = dx1;
    let a2 = y3 - y4;
    let b2 = if wide_second_dx {
        f64::from(x4) - f64::from(x3)
    } else {
        f64::from(x4 - x3)
    };
    // C2, det and the quotients are evaluated in the 16-byte
    // extended type, then converted to binary32; only x' + x1 is binary32.
    // C2 and det here are exact (double-double); `qmax-circular` curve 29
    // needs the exact det.
    let c2 = two_sum(b2 * f64::from(y3), f64::from(a2) * f64::from(x3));
    let det = two_sum(f64::from(a1) * b2, -(f64::from(b1) * f64::from(a2)));
    let (x, y) = if det.0 == 0.0 && det.1 == 0.0 {
        let x = if dx1 == 0.0 {
            0.0
        } else if x3 == x4 {
            x3
        } else {
            SENTINEL
        };
        (x, SENTINEL)
    } else {
        (
            dd_quotient(-f64::from(b1), c2, det),
            dd_quotient(f64::from(a1), c2, det),
        )
    };
    [x + x1, y + y1]
}

/// Error-free sum: (s, e) with s + e = a + b exactly.
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

/// (k * n) / d in binary32 for double-double n and d, k a binary32 value:
/// about 100 significant bits before the single rounding to binary32.
fn dd_quotient(k: f64, n: (f64, f64), d: (f64, f64)) -> f32 {
    // m = k * n exactly as a double-double (k has 24 bits).
    let p = k * n.0;
    let pe = k.mul_add(n.0, -p);
    let (m0, m1) = two_sum(p, pe + k * n.1);
    let q1 = m0 / d.0;
    // r = m - q1 * d
    let t = q1 * d.0;
    let te = q1.mul_add(d.0, -t);
    let r = ((m0 - t) - te) + m1 - q1 * d.1;
    let q2 = r / d.0;
    (q1 + q2) as f32
}

fn running_max(rows: &mut [Row]) {
    let mut high = f32::NEG_INFINITY;
    for row in rows {
        if row[1] > high {
            high = row[1];
        } else {
            row[1] = high;
        }
    }
}

fn first_at_or_above(rows: &[Row], column: usize, target: f32) -> Option<usize> {
    rows.iter().position(|r| r[column] >= target)
}

/// Free-flow discharge at headwater `h` with the native interpolator
/// (`x0` the lower headwater): the flag-set thinning terminal (`qmax-box`
/// curve 3: 4.5056476 where the segment form gives one ulp more).
fn free_flow_discharge_native(free: &[Row], h: f32) -> f32 {
    let i = match first_at_or_above(free, 1, h) {
        Some(i) if free[i][1] == h => return free[i][0],
        Some(i) => i.max(1),
        None => free.len() - 1,
    };
    let [a, b] = free[i - 1];
    let [c, d] = free[i];
    interpolate(b, a, d, c, h)
}

/// Headwater of `curve` at discharge `q`; the sentinel above the table.
fn headwater_on(curve: &[Row], q: f32) -> f32 {
    match first_at_or_above(curve, 0, q) {
        None => SENTINEL,
        Some(i) if curve[i][0] == q => curve[i][1],
        Some(i) => {
            let i = i.max(1);
            segment(curve[i - 1], curve[i], q)
        }
    }
}

/// The free-flow rows the submerged solver uses: discharge, headwater and
/// tailwater, point 1 included.
#[derive(Clone, Copy, Debug)]
pub struct FreeFlowRow {
    pub flow: f32,
    pub headwater: f32,
    pub tailwater: f32,
}

/// The pass-1 discharge grid of one curve, `points` long.
pub fn seed_grid(tailwater: f32, free: &[FreeFlowRow], points: u32) -> Result<Vec<f32>> {
    seed_grid_capped(tailwater, free, points, f32::INFINITY)
}

/// [`seed_grid`] with the carried limit of the curves above the last
/// free-flow tailwater. Native lowers that limit to the discharge at which a
/// curve's solve stopped at HW Max, and every later such curve starts from
/// it (`qmax-beaver`, HW Max 215.5: curve 48 stops at 4,210.1, so curve 49
/// seeds with 4,210.1 / 19; curve 49 stops at its node 18, 3,988.5, which
/// is curve 50's limit).
pub fn seed_grid_capped(
    tailwater: f32,
    free: &[FreeFlowRow],
    points: u32,
    cap: f32,
) -> Result<Vec<f32>> {
    ensure!(
        free.len() >= 2 && points >= 3,
        "invalid culvert submerged seed"
    );
    let n = points as usize;
    let q_lo = free[1].flow / 4.0;
    let last = free.len() - 1;
    let within_free_flow = tailwater <= free[last].tailwater;
    let limit = if within_free_flow {
        let i = free
            .iter()
            .position(|r| r.tailwater >= tailwater)
            .unwrap_or(last)
            .clamp(1, last);
        let (a, b) = (free[i - 1], free[i]);
        interpolate(a.tailwater, a.flow, b.tailwater, b.flow, tailwater) * 1.5
    } else if cap.is_finite() {
        // The prior stage cutoff supplies the next grid even when the
        // cutoff discharge exceeds the end of the free-flow table.
        cap
    } else {
        free[last].flow
    };
    if std::env::var_os("C1_DEBUG_SEED").is_some() {
        let i = free
            .iter()
            .position(|r| r.tailwater >= tailwater)
            .unwrap_or(last)
            .clamp(1, last);
        eprintln!(
            "seed tw {tailwater} limit {limit} q_lo {q_lo} rows {:?} {:?}",
            free[i - 1],
            free[i]
        );
    }
    let mut grid = vec![0.0; n];
    let two_point_limit = if within_free_flow {
        1.1 * q_lo
    } else {
        q_lo + 0.1 * q_lo
    };
    if limit <= two_point_limit {
        return Ok(vec![0.0, limit]);
    }
    grid[n - 1] = limit;
    let span = (n - 1) as f32;
    if q_lo <= (1.0 / span) * limit {
        for (k, q) in grid.iter_mut().enumerate().take(n - 1).skip(1) {
            *q = (k as f32 / span) * limit;
        }
    } else {
        let span = (n - 2) as f32;
        for (k, q) in grid.iter_mut().enumerate().take(n - 1).skip(1) {
            *q = ((k - 1) as f32 / span) * (limit - q_lo) + q_lo;
        }
    }
    Ok(grid)
}

/// The proximity test on the solved prefix (anchor first).
fn reaches_free_flow(prefix: &[Row], free: &[Row]) -> bool {
    let first = prefix[0][0];
    let last = prefix[prefix.len() - 1][0];
    let (lo, hi) = (free[0][0], free[free.len() - 1][0]);
    let mut nodes: Vec<(f32, f32, f32)> = Vec::new();
    for &[q, h] in &prefix[1..] {
        if q >= lo && q <= hi {
            // The segment that ends at the first row at or above `q`.
            let i = first_at_or_above(free, 0, q)
                .expect("inside the table")
                .max(1);
            nodes.push((q, h, segment(free[i - 1], free[i], q)));
        }
    }
    for &[q, hf] in free {
        if first < q && q <= last {
            let i = first_at_or_above(prefix, 0, q).expect("inside the prefix");
            nodes.push((q, segment(prefix[i - 1], prefix[i], q), hf));
        }
    }
    nodes.sort_by(|a, b| a.0.total_cmp(&b.0));
    nodes.iter().any(|&(_, hc, hf)| hc <= hf + CLOSE)
}

/// Solve one submerged curve: pass 1 on the seeded grid, then up to three
/// refinements. Returns the counted prefix with the `(0, tailwater)` anchor.
/// The refinement factor reads the seed's own count; `_points` (the
/// requested count) is kept for callers.
pub fn solve_curve(
    tailwater: f32,
    seed: Vec<f32>,
    free: &[FreeFlowRow],
    hw_max: f32,
    _points: u32,
    mut solve: impl FnMut(f32) -> Result<f32>,
) -> Result<Vec<Row>> {
    let q_lo = free[1].flow / 4.0;
    // The free-flow pairs from point 2 onward.
    let compare: Vec<Row> = free[1..].iter().map(|r| [r.flow, r.headwater]).collect();
    let mut grid = seed;
    let mut values: Vec<Option<f32>> = vec![None; grid.len()];
    values[0] = Some(tailwater);
    // A two-point seed needs no refinement. A seed starting at q_lo has
    // one fewer interval to refine above q_lo.
    let from_q_lo = grid.len() > 2 && grid[1] == q_lo;
    let span = grid.len() - 1 - usize::from(from_q_lo);
    for pass in 0..=REFINEMENTS {
        let mut stop = grid.len() - 1;
        for k in 1..grid.len() {
            if values[k].is_none() {
                if pass > 0 && grid[k] < q_lo {
                    continue;
                }
                let h = solve(grid[k])?;
                ensure!(h.is_finite(), "non-finite submerged headwater");
                values[k] = Some(h);
                if h >= hw_max {
                    stop = k;
                    break;
                }
            }
            let prefix: Vec<Row> = (0..=k)
                .filter_map(|i| values[i].map(|h| [grid[i], h]))
                .collect();
            if reaches_free_flow(&prefix, &compare) {
                stop = k;
                break;
            }
        }
        let solved: Vec<Row> = (1..=stop)
            .filter_map(|i| values[i].map(|h| [grid[i], h]))
            .collect();
        let f = span / solved.len().saturating_sub(usize::from(from_q_lo)).max(1);
        if f < 2 || pass == REFINEMENTS {
            let mut curve = vec![[0.0, tailwater]];
            curve.extend(solved);
            return Ok(curve);
        }
        let divisions = solved.len() * f;
        let step = 1.0 / f as f32;
        let mut next_grid = vec![0.0f32];
        let mut next_values = vec![Some(tailwater)];
        for k in 1..=divisions {
            let a = k / f;
            if k % f == 0 {
                next_grid.push(solved[a - 1][0]);
                next_values.push(Some(solved[a - 1][1]));
            } else {
                let lo = if a == 0 { 0.0 } else { solved[a - 1][0] };
                let hi = solved[a][0];
                next_grid.push(lo + ((k - a * f) as f32 * step) * (hi - lo));
                next_values.push(None);
            }
        }
        grid = next_grid;
        values = next_values;
    }
    unreachable!("the last pass returns")
}

/// Thinning.
fn thin(mut c: Vec<Row>, flag: bool, hw_max: f32, free: &[Row]) -> Vec<Row> {
    let n = c.len();
    if n == 1 {
        return c;
    }
    let q_max = free[free.len() - 1][0];
    let end_above_both_limits = c[n - 1][0] > q_max && c[n - 1][1] > hw_max + DELTA;
    let last;
    if n == 2 {
        if c[0][1] + DELTA <= c[1][1] {
            return c;
        }
        c[1][1] = c[0][1] + DELTA;
        last = c[1];
    } else {
        running_max(&mut c);
        // The thinning walk always visits the second row, even after trimming.
        let second = c[1];
        if !flag {
            let [qn, hn] = c[n - 1];
            if hw_max > hn + DELTA {
                let q = interpolate(hn, qn, c[n - 2][1], c[n - 2][0], hw_max);
                c.push([q, hw_max]);
            } else if hw_max < hn - DELTA {
                // Study 75.1, correction 3: returns the LAST row at
                // or below HWMax (exact flag when equal).
                let Some(k) = c.iter().rposition(|r| r[1] <= hw_max) else {
                    return c;
                };
                let keep = if c[k][1] == hw_max || hw_max < c[k][1] + DELTA {
                    k + 1
                } else {
                    k + 2
                };
                c.truncate(keep);
            }
        }
        let n = c.len();
        last = c[n - 1];
        let h = |i: usize| c[i][1];
        let mut out = vec![c[0]];
        if n == 1 {
            out.push(if second[1] >= h(0) + DELTA {
                second
            } else {
                [second[0], h(0) + DELTA]
            });
        }
        let mut j = 1;
        while j < n {
            if h(j) >= h(j - 1) + DELTA {
                out.push(c[j]);
                j += 1;
                continue;
            }
            if last[1] <= h(j - 1) + DELTA || n <= j + 2 {
                out.push([c[j][0], h(j - 1) + DELTA]);
                break;
            }
            let flat = h(j + 1);
            // Study 75.1, correction 1: the search covers rows j + 1 to
            // n - 1 (one-based), not the last row.
            match (j + 1..n - 1).find(|&m| flat < h(m) - DELTA) {
                Some(m) => {
                    if flat < h(m) - 2.0 * DELTA {
                        out.push([c[m - 1][0], h(m - 1) + DELTA]);
                    }
                    out.push(c[m]);
                    j = m + 1;
                    if m + 2 >= n {
                        // One-based m >= n - 1.
                        out.push([c[m + 1][0], h(m) + DELTA]);
                    }
                }
                None => {
                    if flat < last[1] - 2.0 * DELTA {
                        out.push([c[n - 2][0], h(n - 2) + DELTA]);
                    }
                    out.push([last[0], (flat + DELTA).max(last[1])]);
                    // Correction 2: not found does not stop the walk. The
                    // index moves to n and the loop tests row n once more:
                    // keep it, or the flat-end output (Q_n, H_{n-1} + delta).
                    if h(n - 1) >= h(n - 2) + DELTA {
                        out.push(c[n - 1]);
                    } else {
                        out.push([c[n - 1][0], h(n - 2) + DELTA]);
                    }
                    break;
                }
            }
        }
        c = out;
    }
    let end = c.len() - 1;
    if !flag {
        if c[end][1] + 0.01 < last[1] && c[end][0] < last[0] {
            c.push(last);
        }
    } else {
        let hl = c[end][1];
        let ff_last = free[free.len() - 1];
        let mut q = if ff_last[1] <= hl {
            ff_last[0]
        } else {
            free_flow_discharge_native(free, hl)
        };
        if let Some(i) = first_at_or_above(free, 1, hl) {
            q = q.min(free[i][0]);
        }
        c[end][0] = q;
    }
    if c[c.len() - 1][0] > q_max {
        let mut i = first_at_or_above(&c, 0, q_max).expect("last row is above");
        if c[i][0] != q_max {
            // When the end exceeds both limits, extend the last in-range
            // segment to Qmax if its headwater still lies within the range.
            let extended_headwater = (end_above_both_limits && i >= 2 && c[i - 2][0] < c[i - 1][0])
                .then(|| interpolate(c[i - 1][0], c[i - 1][1], c[i - 2][0], c[i - 2][1], q_max))
                .filter(|&h| h <= hw_max);
            let headwater = if let Some(h) = extended_headwater {
                i -= 1;
                h
            } else {
                interpolate(c[i][0], c[i][1], c[i - 1][0], c[i - 1][1], q_max)
            };
            c[i] = [q_max, headwater];
        }
        c.truncate(i + 1);
    }
    if c[c.len() - 1][1] > hw_max && c.len() >= 3 {
        if let Some(k) = (2..c.len() - 1).rev().find(|&k| c[k][1] < hw_max) {
            let x = hw_max.max(c[k][1] + DELTA);
            let q = interpolate(c[k][1], c[k][0], c[k + 1][1], c[k + 1][0], x);
            // Native rewrites row k + 1 and keeps the rows after it
            // (`qmax-beaver` curve 48 keeps (4444, 215.51207) after the
            // HW Max row reads a truncation that never ran in
            // Culvert Hydraulics).
            c[k + 1] = [q, x];
        }
    }
    c
}

/// Ordering against the previous curve.
/// `q_min` floors pass A's intersection discharge: Q^ff_2 / 4, the seeding's
/// low discharge.
fn order(mut c: Vec<Row>, previous: &[Row], q_min: f32) -> Vec<Row> {
    let p_max = previous[previous.len() - 1][0];
    let mut i = 0;
    while i < c.len() {
        if c[i][0] > p_max {
            break;
        }
        let hp = headwater_on(previous, c[i][0]);
        if c[i][1] < hp + DELTA {
            if i > 0 {
                let mut k = previous
                    .iter()
                    .position(|r| r[0] > c[i - 1][0])
                    .unwrap_or(previous.len() - 1)
                    .max(1);
                while k < previous.len() {
                    let [x, y] = intersect(c[i - 1], c[i], previous[k - 1], previous[k]);
                    if c[i - 1][0] <= x && x <= c[i][0] {
                        let x = x.max(q_min);
                        if c[i - 1][0] + 0.1 < x && x < c[i][0] - 0.1 {
                            c.insert(i, [x - DELTA, DELTA + y]);
                            i += 1;
                        }
                        break;
                    }
                    k += 1;
                }
            }
            c[i][1] = hp + DELTA;
            running_max(&mut c);
        }
        i += 1;
    }
    let (mut i, mut k) = (0, 0);
    while i < c.len() && k < previous.len() {
        let (qc, qp) = (c[i][0], previous[k][0]);
        if qc <= qp {
            let hp = if qp == qc {
                previous[k][1]
            } else if k > 0 {
                segment(previous[k - 1], previous[k], qc)
            } else {
                previous[0][1]
            };
            if c[i][1] < hp + DELTA {
                c[i][1] = hp + DELTA;
            }
            i += 1;
            if qc == qp {
                k += 1;
            }
        } else {
            let hp = previous[k][1];
            let hc = if i > 0 {
                segment(c[i - 1], c[i], qp)
            } else {
                c[0][1]
            };
            if hc < hp + DELTA / 2.0 && c.len() < 500 {
                c.insert(i, [qp, hp + DELTA / 2.0]);
                i += 1;
            }
            k += 1;
        }
    }
    running_max(&mut c);
    c
}

/// Free-flow cut with discharge floor `floor`.
fn free_flow_cut(mut c: Vec<Row>, free: &[Row], floor: f32, hw_max: f32) -> Vec<Row> {
    let end = c[c.len() - 1];
    if end[1] < hw_max {
        c.push([end[0], end[1] + 0.01]);
    }
    let q_max = free[free.len() - 1][0];
    let (mut i, mut k) = (1, 1);
    while i < c.len() && k < free.len() {
        let (qc, qf) = (c[i][0], free[k][0]);
        let x = qc.min(qf);
        let curve_node = qc <= qf;
        let free_node = qf <= qc;
        let hc = if curve_node {
            c[i][1]
        } else {
            segment(c[i - 1], c[i], x)
        };
        let hf = if free_node {
            free[k][1]
        } else {
            segment(free[k - 1], free[k], x)
        };
        if hf < hc && hc <= hf + CLOSE && x >= floor {
            if free_node && k < free.len() - 1 {
                k += 1;
            }
            if !curve_node {
                c[i] = [x, hc];
            }
            c.truncate(i + 1);
            c.push([q_max + 1.0, hc]);
            let mut kk = k;
            let [xi, yi] = loop {
                let p = intersect(c[i], c[i + 1], free[kk - 1], free[kk]);
                if p[0] > free[kk][0] && kk < free.len() - 1 {
                    kk += 1;
                    continue;
                }
                break p;
            };
            c[i + 1] = [xi.min(q_max), yi.min(hw_max)];
            return c;
        }
        if hc <= hf {
            // At the crossing, retain the full difference between the translated
            // free-flow discharges. Rounding it first shifts the cut by an ULP.
            let p = intersect_segments(c[i - 1], c[i], free[k - 1], free[k], true);
            c.truncate(i + 1);
            c[i] = p;
            return c;
        }
        if curve_node {
            i += 1;
        }
        if free_node {
            k += 1;
        }
    }
    c
}

/// The packing driver: pre-pass then per curve in order of
/// increasing tailwater. `free` is the stored free-flow curve.
pub fn pack(solved: Vec<Vec<Row>>, free: &[Row], hw_max: f32, capacity: usize) -> Vec<Vec<Row>> {
    let mut curves = solved;
    for j in 1..curves.len() {
        let previous = curves[j - 1][curves[j - 1].len() - 1];
        let curve = &mut curves[j];
        if curve[curve.len() - 1][0] < previous[0] && curve.len() < capacity {
            curve.push(previous);
        }
        running_max(curve);
    }
    let ff_last = free[free.len() - 1];
    let mut previous: Vec<Row> = free.to_vec();
    let mut previous_flag = true;
    let mut packed = Vec::with_capacity(curves.len());
    let debug_curve = std::env::var("C1_DEBUG_PACK")
        .ok()
        .and_then(|v| v.parse::<usize>().ok());
    for (j, mut c) in curves.into_iter().enumerate() {
        let dbg = debug_curve == Some(j);
        if dbg {
            eprintln!("pack {j} input {c:?}");
        }
        let end = c[c.len() - 1];
        let flag = end[1] < hw_max && previous_flag;
        let p_last = previous[previous.len() - 1];
        if flag && end[0] < p_last[0] {
            if j == 0 {
                c.push([ff_last[0], end[1]]);
            } else {
                c.push(p_last);
                c.push([ff_last[0], p_last[1]]);
            }
        }
        c = thin(c, flag, hw_max, free);
        if dbg {
            eprintln!("pack {j} flag {flag} thinned {c:?}");
        }
        if c.len() > 1 && 0.7 * c[c.len() - 1][0] < c[1][0] {
            let [q5, h5] = c[1];
            let h1 = c[0][1];
            let inserted = [
                [q5 * 0.5, h1 * 0.5 + h5 * 0.5],
                [0.8 * q5, h1 * 0.2 + 0.8 * h5],
                [0.93 * q5, h1 * 0.07 + 0.93 * h5],
            ];
            c.splice(1..1, inserted);
        }
        let floor = if j == 0 {
            0.0
        } else {
            c = order(c, &previous, free[1][0] / 4.0);
            previous[previous.len() - 1][0]
        };
        if dbg {
            eprintln!("pack {j} ordered {c:?}");
        }
        c = free_flow_cut(c, free, floor, hw_max);
        if dbg {
            eprintln!("pack {j} cut {c:?}");
        }
        previous = c.clone();
        previous_flag = flag;
        let m = c.len().min(capacity);
        let mut rows: Vec<Row> = c[..m - 1].to_vec();
        rows.push(c[c.len() - 1]);
        for _ in 0..if m > 2 { 2 } else { 1 } {
            let n = rows.len();
            if n >= 2 && rows[n - 1][0] <= rows[n - 2][0] {
                if rows[n - 2][1] + 0.1 < hw_max {
                    rows[n - 1][0] = rows[n - 1][0] * 1.0e-5 + rows[n - 1][0];
                } else {
                    rows.pop();
                }
            }
        }
        running_max(&mut rows);
        let mut raised = false;
        for k in 1..rows.len() {
            if rows[k][1] < rows[k - 1][1] + 0.01 {
                rows[k][1] = rows[k - 1][1] + 0.01;
                raised = k + 1 == rows.len();
            }
        }
        if raised {
            let n = rows.len() - 1;
            let q = free_flow_discharge_native(free, rows[n][1]);
            if q > rows[n][0] {
                rows[n][0] = q;
            }
        }
        packed.push(rows);
    }
    packed
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seed_above_free_flow_tailwater_keeps_the_prior_cutoff_discharge() {
        let free = [
            FreeFlowRow {
                flow: 0.0,
                headwater: 0.0,
                tailwater: 0.0,
            },
            FreeFlowRow {
                flow: 100.0,
                headwater: 8.0,
                tailwater: 5.0,
            },
        ];
        assert_eq!(
            seed_grid_capped(6.0, &free, 4, 120.0).unwrap(),
            [0.0, 40.0, 80.0, 120.0]
        );
        assert_eq!(
            seed_grid_capped(6.0, &free, 4, f32::INFINITY).unwrap(),
            [0.0, (1.0 / 3.0) * 100.0, (2.0 / 3.0) * 100.0, 100.0]
        );
    }

    #[test]
    fn thinning_at_both_limits_extends_the_last_in_range_segment() {
        let free = [[0.0, 5.0], [10.0, 10.0]];
        let curve = vec![[0.0, 5.0], [4.0, 6.0], [8.0, 7.0], [12.0, 11.0]];
        assert_eq!(
            thin(curve, false, 10.0, &free),
            [[0.0, 5.0], [4.0, 6.0], [10.0, 7.5]]
        );

        let curve = vec![
            [0.0, 5.0],
            [4.0, 6.0],
            [8.0, 7.0],
            [10.0, 8.0],
            [12.0, 11.0],
        ];
        assert_eq!(
            thin(curve, false, 10.0, &free),
            [[0.0, 5.0], [4.0, 6.0], [8.0, 7.0], [10.0, 8.0]]
        );
    }

    #[test]
    fn thinning_keeps_the_second_point_after_trimming_to_one() {
        let curve = vec![[0.0, 100.0], [1.0, 100.005], [2.0, 101.0]];
        let free = [[0.0, 100.0], [10.0, 101.0]];
        assert_eq!(
            thin(curve, false, 100.0, &free),
            [[0.0, 100.0], [1.0, 100.0 + DELTA]],
        );
    }

    #[test]
    fn free_flow_cut_keeps_the_full_discharge_delta() {
        let curve = vec![[14.413_595, 26.196_562], [17.444_038, 26.226_175]];
        let free = [[14.787_786, 26.149_874], [35.490_69, 26.744_57]];
        let cut = free_flow_cut(curve, &free, 0.0, 27.0);
        assert_eq!(
            cut[1].map(f32::to_bits),
            [17.444_04_f32, 26.226_175].map(f32::to_bits),
        );
    }

    #[test]
    fn intersection_uses_the_exact_determinant() {
        // `qmax-circular` curve 29: the endpoint lies on the
        // free-flow segment; native's crossing is 96.626526.
        let b = f32::from_bits;
        let p = intersect(
            [90.368_423, 212.724_26],
            [b(0x42c1_40c8), b(0x4354_c015)],
            [b(0x42bb_3bea), b(0x4354_aff7)],
            [b(0x42c3_bea3), b(0x4354_c6c1)],
        );
        assert_eq!(p[0].to_bits(), 0x42c1_40c8);
    }
}

#[cfg(test)]
mod seed_limit_tests {
    use super::{FreeFlowRow, seed_grid_capped};

    #[test]
    fn seed_above_free_flow_tailwater_uses_the_additive_two_point_limit() {
        let free = [
            FreeFlowRow {
                flow: 0.0,
                headwater: 10.0,
                tailwater: 10.0,
            },
            FreeFlowRow {
                flow: 12.0,
                headwater: 13.0,
                tailwater: 12.0,
            },
        ];
        let threshold = 3.0f32 + 0.1 * 3.0;
        assert_eq!(
            seed_grid_capped(12.5, &free, 5, threshold).unwrap(),
            vec![0.0, threshold]
        );
        let next = f32::from_bits(threshold.to_bits() + 1);
        assert_eq!(seed_grid_capped(12.5, &free, 5, next).unwrap().len(), 5);
    }
}
