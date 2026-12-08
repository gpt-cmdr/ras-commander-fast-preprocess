//! The passes that turn the solved submerged curves into the stored ones
//! the native routine
//! then the finalizer per curve: the prelude,
//! K1, the low-flow fill, K2 and the store-back.
//!
//! Every step rounds to binary32. On `beaver-slope-2` the native routine changes
//! curves 31 to 37 only.

use super::quad::segment_crossing;
use super::solver::MethodCode;
use super::table::ip;

/// The undefined value of past the last knot.
const UNDEFINED: f32 = 3.4e38;
const TOL: f32 = 0.01;

/// One curve: flows and headwaters, point 1 first.
#[derive(Clone, Debug, PartialEq)]
pub struct Curve {
    pub q: Vec<f32>,
    pub h: Vec<f32>,
}

impl Curve {
    pub fn new(q: Vec<f32>, h: Vec<f32>) -> Self {
        assert_eq!(q.len(), h.len());
        Self { q, h }
    }

    fn len(&self) -> usize {
        self.q.len()
    }

    fn push(&mut self, q: f32, h: f32) {
        self.q.push(q);
        self.h.push(h);
    }

    fn insert(&mut self, at: usize, q: f32, h: f32) {
        self.q.insert(at, q);
        self.h.insert(at, h);
    }

    fn truncate(&mut self, n: usize) {
        self.q.truncate(n);
        self.h.truncate(n);
    }

    fn last(&self) -> (f32, f32) {
        (
            *self.q.last().expect("point"),
            *self.h.last().expect("point"),
        )
    }
}

/// Lower-bound search (zero-based): the first index with
/// `x[k] >= v`, or `x.len()`, and whether it is exact.
fn lower_bound(x: &[f32], v: f32) -> (usize, bool) {
    let k = x.iter().position(|&a| a >= v).unwrap_or(x.len());
    (k, k < x.len() && x[k] == v)
}

/// Upper search (one-based): the largest k with `x[k] <= v`
/// (0 if none), and whether it is exact.
fn upper_search(x: &[f32], v: f32) -> (usize, bool) {
    match x.iter().rposition(|&a| a <= v) {
        Some(i) => (i + 1, x[i] == v),
        None => (0, false),
    }
}

/// Curve lookup (X, Y, x).
pub fn lookup(x: &[f32], y: &[f32], v: f32) -> f32 {
    let (k, exact) = lower_bound(x, v);
    if exact {
        return y[k];
    }
    // One-based k + 1 clamped to [2, count].
    let k = k.clamp(1, x.len() - 1);
    ip(x[k - 1], y[k - 1], x[k], y[k], v)
}

/// Lookup with next knot: the value only.
fn lookup_next(x: &[f32], y: &[f32], v: f32) -> (f32, usize) {
    let (k, exact) = lower_bound(x, v);
    if exact {
        // One-based index k + 1, returned as k + 2.
        return (y[k], k + 2);
    }
    let k = k.max(1);
    if k >= x.len() {
        return (UNDEFINED, usize::MAX);
    }
    (ip(x[k - 1], y[k - 1], x[k], y[k], v), k + 1)
}

/// Segment value on rows (j - 1, j) (zero-based j) at `v`.
fn segment_value(c: &Curve, j: usize, v: f32) -> f32 {
    let dx = c.q[j] - c.q[j - 1];
    if dx > 0.0 {
        (v - c.q[j - 1]) * ((c.h[j] - c.h[j - 1]) / dx) + c.h[j - 1]
    } else {
        c.h[j - 1].max(c.h[j])
    }
}

/// the native routine: a dip that a later point closes is flattened to the
/// headwater before it; a dip open at the end takes a running maximum.
pub fn mono(h: &mut [f32]) {
    super::generator::cleanup_headwater(h);
}

/// Running non-decreasing pass: H_k = max(H_k, H_{k-1}).
fn monotone(h: &mut [f32]) {
    for k in 1..h.len() {
        if h[k] <= h[k - 1] {
            h[k] = h[k - 1];
        }
    }
}

/// the native routine with its kernel: from the highest
/// tailwater down, a point of curve c below the curve above (the "upper"
/// block, curve c + 1 as already processed) is pushed to at least 0.03 ft
/// under it wherever the upper curve's method codes at both bracketing
/// points are pressure (4 or 7). `methods` holds each curve's per-point
/// method codes.
pub fn separate_pressure_curves(curves: &mut [Curve], methods: &[Vec<u8>]) {
    let pressure = |m: u8| matches!(m, 4 | 7);
    for c in (0..curves.len().saturating_sub(1)).rev() {
        let (lower, upper) = curves.split_at_mut(c + 1);
        let (cur, up) = (&mut lower[c], &upper[0]);
        let codes = &methods[c + 1];
        let up_last = up.last().0;
        for j in 0..cur.len() {
            if cur.q[j] > up_last {
                break;
            }
            let (x, n) = (&up.q, up.len());
            let (k0, exact) = lower_bound(x, cur.q[j]);
            let (h_u, k) = lookup_next(&up.q, &up.h, cur.q[j]);
            if k == usize::MAX {
                continue;
            }
            // One-based k and k' = k + e - 1 with e the Fortran logical
            // (-1 when exact): the two neighbours of an exact knot, else
            // the bracketing segment.
            let kp = if exact { k0 } else { k - 1 };
            let _ = k0;
            if cur.h[j] > h_u - 0.03
                && kp > 0
                && k <= n
                && pressure(codes[kp - 1])
                && pressure(codes[k - 1])
            {
                cur.h[j] = h_u - 0.03;
            }
        }
    }
}

/// the native routine after the native routine: append the previous curve's end point to a
/// curve that ends at a smaller flow (when below capacity), then the native routine.
pub fn extend_short_curves(curves: &mut [Curve], capacity: usize) {
    for i in 0..curves.len() {
        if i >= 1 {
            let (pq, ph) = curves[i - 1].last();
            if curves[i].last().0 < pq && curves[i].len() < capacity {
                curves[i].push(pq, ph);
            }
        }
        mono(&mut curves[i].h);
    }
}

/// K1 (tol 0.01). `flag` is the curve flag (-1 as true); the
/// flag-0 branches are not exercised on Beaver.
fn k1(c: &mut Curve, reference: &Curve, flag: bool, hmax: f32, methods: &[u8]) {
    let n = c.len();
    if n == 1 {
        return;
    }
    let tail = |c: &mut Curve, end: (f32, f32)| {
        let m = c.len() - 1;
        let (rq, rh) = reference.last();
        if !flag {
            let (qe, he) = end;
            if c.h[m] + 0.01 < he && c.q[m] < qe {
                c.push(qe, he);
            }
        } else {
            if rh <= c.h[m] {
                c.q[m] = rq;
            } else {
                c.q[m] = lookup(&reference.h, &reference.q, c.h[m]);
            }
            let (k, _) = lower_bound(&reference.h, c.h[m]);
            if k < reference.len() && reference.q[k] < c.q[m] {
                c.q[m] = reference.q[k];
            }
        }
        // Flow cap (step 6) and headwater cap (step 7).
        if rq < c.q[m] {
            let (k, exact) = upper_search(&c.q, rq);
            if k >= 1 {
                if !exact && k >= 2 {
                    let i = k - 1;
                    let h = ip(c.q[i], c.h[i], c.q[i - 1], c.h[i - 1], rq);
                    c.q[i] = rq;
                    c.h[i] = h;
                }
                c.truncate(k);
            }
        }
        let m = c.len();
        if m > 2 && c.h[m - 1] > hmax {
            if let Some(s) = (2..m).rev().find(|&s| c.h[s] < hmax).filter(|&s| s + 1 < m) {
                let h = if hmax <= c.h[s] + TOL {
                    c.h[s] + TOL
                } else {
                    hmax
                };
                let q = ip(c.h[s], c.q[s], c.h[s + 1], c.q[s + 1], h);
                c.q[s + 1] = q;
                c.h[s + 1] = h;
                c.truncate(s + 2);
            }
        }
    };
    if n == 2 {
        if c.h[0] + TOL <= c.h[1] {
            return;
        }
        c.h[1] = c.h[0] + TOL;
        let end = c.last();
        tail(c, end);
        return;
    }
    monotone(&mut c.h);
    if !flag {
        let (qn, hn) = c.last();
        if hmax > hn + TOL {
            let n = c.len();
            let qx = ip(c.h[n - 1], c.q[n - 1], c.h[n - 2], c.q[n - 2], hmax);
            c.push(qx, hmax);
        } else if hmax < hn - TOL {
            let (k, exact) = upper_search(&c.h, hmax);
            if k == 0 {
                return;
            }
            let keep = if exact || hmax < c.h[k - 1] + TOL {
                k
            } else {
                k + 1
            };
            // Keep the first positive-discharge point when the
            // headwater limit coincides with the initial tailwater.
            c.truncate(keep.max(2).min(c.len()));
        }
        let _ = qn;
    }
    let (qe, he) = c.last();
    let n = c.len();
    // Thinning (step 4), one-based indices as in the prose.
    let big_n = n;
    let qq = |k: usize| c.q[k - 1];
    let hh = |k: usize| c.h[k - 1];
    let mut out = Curve::new(vec![qq(1)], vec![hh(1)]);
    let mut j = 2;
    while j <= big_n {
        let a = hh(j - 1);
        if a + TOL <= hh(j) {
            out.push(qq(j), hh(j));
            j += 1;
            continue;
        }
        if he <= a + TOL || big_n <= j + 1 {
            out.push(qq(j), a + TOL);
            break;
        }
        let cc = hh(j + 1);
        match (j + 1..big_n).find(|&k| cc < hh(k) - TOL) {
            Some(k) => {
                if cc < hh(k) - 2.0 * TOL {
                    let (previous_flow, previous_stage) = out.last();
                    let plateau_flow = qq(k - 1);
                    let plateau_stage = hh(k - 1);
                    // At the first switch from momentum to standard step,
                    // omit the raised plateau knot if the segment between
                    // the retained points already represents it within tolerance.
                    let resolved_transition = previous_flow == c.q[0]
                        && previous_flow < plateau_flow
                        && plateau_flow < qq(k)
                        && methods.get(k - 2) == Some(&(MethodCode::Momentum as u8))
                        && methods.get(k - 1) == Some(&(MethodCode::StandardStep as u8))
                        && (ip(previous_flow, previous_stage, qq(k), hh(k), plateau_flow)
                            - plateau_stage)
                            .abs()
                            <= TOL;
                    if !resolved_transition {
                        out.push(plateau_flow, plateau_stage + TOL);
                    }
                }
                out.push(qq(k), hh(k));
                j = k + 1;
                if j >= big_n {
                    out.push(qq(k + 1), hh(k) + TOL);
                    break;
                }
            }
            None => {
                let d = hh(big_n);
                if cc < d - 2.0 * TOL {
                    out.push(qq(big_n - 1), hh(big_n - 1) + TOL);
                }
                out.push(qq(big_n), (cc + TOL).max(d));
                // Round 7, P1.4: the loop goes on with j = N, so the pair
                // (N - 1, N) is tested again and point N is kept twice
                // (`beaver-slope-3` curve 45).
                j = big_n;
            }
        }
    }
    *c = out;
    tail(c, (qe, he));
}

/// The low-flow fill: three points between Q = 0 and point 2 when the
/// curve's last flow x 0.7 is below its second flow.
fn low_flow_fill(c: &mut Curve) {
    let n = c.len();
    if n < 2 || !(c.q[n - 1] * 0.7 < c.q[1]) {
        return;
    }
    let (h1, q5, h5) = (c.h[0], c.q[1], c.h[1]);
    c.insert(1, 0.93 * q5, h1 * 0.07 + 0.93 * h5);
    c.insert(1, 0.8 * q5, h1 * 0.2 + 0.8 * h5);
    c.insert(1, 0.5 * q5, h1 * 0.5 + h5 * 0.5);
}

/// The raise routine at zero-based `j`. Returns the new `j`.
fn raise(c: &mut Curve, prev: &Curve, j: usize, seed: f32) -> usize {
    let mut j = j;
    if j >= 1 {
        let (_, k) = lookup_next(&prev.q, &prev.h, c.q[j - 1]);
        // k is one-based; segments (k - 1, k), (k, k + 1),...
        if k > 1 && k != usize::MAX {
            let (a, b) = ([c.q[j - 1], c.h[j - 1]], [c.q[j], c.h[j]]);
            let mut found = None;
            let mut s = k - 1;
            while s < prev.len() {
                let [x, y] =
                    segment_crossing(a, b, [prev.q[s - 1], prev.h[s - 1]], [prev.q[s], prev.h[s]]);
                if a[0] <= x && x <= b[0] {
                    found = Some((x, y));
                    break;
                }
                s += 1;
            }
            if let Some((x, y)) = found {
                let x = x.max(seed);
                if c.q[j - 1] + 0.1 < x && x < c.q[j] - 0.1 {
                    c.insert(j, x - 0.01, 0.01 + y);
                    j += 1;
                }
            }
        }
    }
    let (hp, _) = lookup_next(&prev.q, &prev.h, c.q[j]);
    c.h[j] = hp + 0.01;
    monotone(&mut c.h);
    j
}

/// K2: separation from the previous curve and the step onto the
/// free-flow curve.
fn k2(c: &mut Curve, prev: &Curve, reference: &Curve, hmax: f32, seed: f32, first: bool) {
    let q_min = if first { 0.0 } else { prev.last().0 };
    if !first {
        // Phase A.
        let p_last = prev.last().0;
        let mut j = 0;
        while j < c.len() {
            if c.q[j] > p_last {
                break;
            }
            let (hp, _) = lookup_next(&prev.q, &prev.h, c.q[j]);
            if c.h[j] < hp + 0.01 {
                j = raise(c, prev, j, seed);
            }
            j += 1;
        }
        // Phase B.
        let (mut jc, mut jp) = (0usize, 0usize);
        loop {
            let (qc, qp) = (c.q[jc], prev.q[jp]);
            let (hc, hp, adv_c, adv_p) = if qc == qp {
                (c.h[jc], prev.h[jp], true, true)
            } else if qp < qc {
                (segment_value(c, jc, qp), prev.h[jp], false, true)
            } else {
                (c.h[jc], segment_value(prev, jp, qc), true, false)
            };
            if hp + 0.01 <= hc {
            } else if adv_c {
                c.h[jc] = hp + 0.01;
            } else if hc < 0.01 / 2.0 + hp && c.len() < 500 {
                c.insert(jc, qp, hp + 0.01 / 2.0);
                jc += 1;
            }
            if adv_c {
                if jc + 1 >= c.len() {
                    break;
                }
                jc += 1;
            }
            if adv_p {
                jp += 1;
                if jp >= prev.len() {
                    break;
                }
            }
        }
        monotone(&mut c.h);
    }
    // Phase C.
    let (qn, hn) = c.last();
    if hn < hmax {
        c.push(qn, hn + 0.01);
    }
    let r = reference;
    let (mut ic, mut i_f) = (1usize, 1usize);
    while ic < c.len() && i_f < r.len() {
        let (qc, qf) = (c.q[ic], r.q[i_f]);
        let (x, hc, hf, adv_c, adv_f) = if qc == qf {
            (qc, c.h[ic], r.h[i_f], true, true)
        } else if qf < qc {
            (qf, segment_value(c, ic, qf), r.h[i_f], false, true)
        } else {
            (qc, c.h[ic], segment_value(r, i_f, qc), true, false)
        };
        if hc <= hf {
            let p = segment_crossing(
                [c.q[ic - 1], c.h[ic - 1]],
                [c.q[ic], c.h[ic]],
                [r.q[i_f - 1], r.h[i_f - 1]],
                [r.q[i_f], r.h[i_f]],
            );
            c.truncate(ic + 1);
            c.q[ic] = p[0];
            c.h[ic] = p[1];
            return;
        }
        if hc <= hf + 0.05 && x >= q_min {
            if adv_f && i_f + 1 < r.len() {
                i_f += 1;
            }
            if adv_f && !adv_c {
                c.q[ic] = x;
                c.h[ic] = hc;
            }
            let (rq, _) = r.last();
            c.truncate(ic + 1);
            let h = c.h[ic];
            c.push(rq + 1.0, h);
            let (a, b) = ([c.q[ic], h], [rq + 1.0, h]);
            let mut p = segment_crossing(a, b, [r.q[i_f - 1], r.h[i_f - 1]], [r.q[i_f], r.h[i_f]]);
            while p[0] > r.q[i_f] && i_f + 1 < r.len() {
                i_f += 1;
                p = segment_crossing(a, b, [r.q[i_f - 1], r.h[i_f - 1]], [r.q[i_f], r.h[i_f]]);
            }
            c.q[ic + 1] = p[0].min(rq);
            c.h[ic + 1] = p[1].min(hmax);
            return;
        }
        if adv_c {
            ic += 1;
        }
        if adv_f {
            i_f += 1;
        }
    }
}

/// The finalizer over curves in ascending tailwater order (after
/// the native routine). `reference` is the free-flow curve; `capacity` the record
/// capacity. Returns the stored curves.
pub fn finalize(
    curves: &[Curve],
    reference: &Curve,
    hmax: f32,
    seed: f32,
    capacity: usize,
) -> Vec<Curve> {
    finalize_with_methods(curves, reference, hmax, seed, capacity, &[])
}

pub(super) fn finalize_with_methods(
    curves: &[Curve],
    reference: &Curve,
    hmax: f32,
    seed: f32,
    capacity: usize,
    methods: &[Vec<u8>],
) -> Vec<Curve> {
    let mut prev = reference.clone();
    let mut prev_flag = true;
    let mut out = Vec::with_capacity(curves.len());
    for (i, curve) in curves.iter().enumerate() {
        let mut c = curve.clone();
        let (qn, hn) = c.last();
        let flag = !(hmax <= hn || !prev_flag);
        if flag && qn < prev.last().0 {
            if i == 0 {
                c.push(reference.last().0, hn);
            } else {
                let (pq, ph) = prev.last();
                c.push(pq, ph);
                c.push(reference.last().0, ph);
            }
        }
        let debug = std::env::var("B1_FIN_DEBUG")
            .is_ok_and(|v| v.split(',').any(|x| x.parse::<usize>() == Ok(i + 1)));
        if debug {
            eprintln!("curve {} entry+prelude {:?}\n  prev {:?}", i + 1, c, prev);
        }
        k1(
            &mut c,
            reference,
            flag,
            hmax,
            methods.get(i).map_or(&[], Vec::as_slice),
        );
        if debug {
            eprintln!("  k1 {:?}", c);
        }
        low_flow_fill(&mut c);
        k2(&mut c, &prev, reference, hmax, seed, i == 0);
        if debug {
            eprintln!("  k2 {:?}", c);
        }
        let block = c.clone();
        // Store-back.
        let kn = c.len();
        let m = kn.min(capacity);
        if m < kn {
            let (lq, lh) = c.last();
            c.truncate(m);
            c.q[m - 1] = lq;
            c.h[m - 1] = lh;
        }
        for pass in 0..2 {
            let m = c.len();
            if pass == 1 && m <= 2 {
                break;
            }
            if m >= 2 && c.q[m - 1] <= c.q[m - 2] {
                if c.h[m - 2] + 0.1 < hmax {
                    c.q[m - 1] = c.q[m - 1] * 1e-5 + c.q[m - 1];
                } else {
                    c.truncate(m - 1);
                }
            }
        }
        mono(&mut c.h);
        let m = c.len();
        let h_old = c.h[m - 1];
        for k in 1..m {
            if c.h[k] < c.h[k - 1] + 0.01 {
                c.h[k] = c.h[k - 1] + 0.01;
            }
        }
        if h_old < c.h[m - 1] {
            let q = lookup(&reference.h, &reference.q, c.h[m - 1]);
            c.q[m - 1] = c.q[m - 1].max(q);
        }
        prev = block;
        prev_flag = flag;
        out.push(c);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::{Curve, k1, low_flow_fill};

    #[test]
    fn headwater_cap_retains_the_first_positive_discharge() {
        let mut curve = Curve::new(vec![0.0, 4.0, 100.0], vec![19.0, 19.000004, 19.2]);
        let free = Curve::new(vec![0.0, 100.0], vec![12.0, 20.0]);

        k1(&mut curve, &free, false, 19.0, &[]);
        assert_eq!(curve.q, [0.0, 4.0]);
        assert_eq!(curve.h, [19.0, 19.01]);

        low_flow_fill(&mut curve);
        assert_eq!(curve.len(), 5);
        assert_eq!(curve.q[1], 2.0);
        assert_eq!(curve.last(), (4.0, 19.01));
    }
}

#[cfg(test)]
mod transition_tests {
    use super::{Curve, MethodCode, k1};

    #[test]
    fn initial_momentum_transition_does_not_need_a_raised_knot_within_tolerance() {
        let curve = Curve::new(
            vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0],
            vec![10.0, 10.004, 10.016, 10.037, 10.066, 10.1],
        );
        let reference = Curve::new(
            vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0],
            vec![9.0, 9.1, 9.2, 9.3, 9.4, 9.5],
        );
        let momentum = MethodCode::Momentum as u8;
        let energy = MethodCode::StandardStep as u8;
        let mut mixed = curve.clone();
        k1(
            &mut mixed,
            &reference,
            true,
            20.0,
            &[0, momentum, momentum, energy, energy, energy],
        );
        assert_eq!(mixed.q, vec![0.0, 3.0, 4.0, 5.0]);
        assert_eq!(mixed.h, vec![10.0, 10.037, 10.066, 10.1]);

        let mut energy_only = curve;
        k1(
            &mut energy_only,
            &reference,
            true,
            20.0,
            &[0, energy, energy, energy, energy, energy],
        );
        assert_eq!(energy_only.q, vec![0.0, 2.0, 3.0, 4.0, 5.0]);
    }
}
