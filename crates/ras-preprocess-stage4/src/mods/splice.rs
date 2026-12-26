//! Stage 1 station-space splicing of a modification into a face profile
//!
//! Every profile value is binary32.

use ras_commander_fast_preprocess_core::dotnet::math_pow;
use ras_commander_fast_preprocess_core::face_profile::{SortAlgorithm, sort_by_station};
use ras_commander_fast_preprocess_core::profile::Point;

use super::fm::ElevationType;

/// A face profile as a.NET point list: the backing capacity sets the introsort depth.
#[derive(Debug, Clone, Default)]
pub struct FaceProfile {
    pub pts: Vec<Point>,
    pub cap: usize,
}

impl FaceProfile {
    pub fn new(pts: Vec<Point>, cap: usize) -> Self {
        let cap = cap.max(pts.len());
        Self { pts, cap }
    }

    fn grow(&mut self) {
        while self.cap < self.pts.len() {
            self.cap = if self.cap == 0 { 4 } else { self.cap * 2 };
        }
    }

    pub fn push(&mut self, p: Point) {
        self.pts.push(p);
        self.grow();
    }

    pub fn extend(&mut self, ps: &[Point]) {
        // AddRange: one EnsureCapacity(size + count).
        let min = self.pts.len() + ps.len();
        if !ps.is_empty() && self.cap < min {
            let mut n = if self.cap == 0 { 4 } else { self.cap * 2 };
            if n < min {
                n = min;
            }
            self.cap = n;
        }
        self.pts.extend_from_slice(ps);
    }

    pub fn sort(&mut self, algo: SortAlgorithm) {
        let cap = self.cap.max(self.pts.len());
        sort_by_station(&mut self.pts, cap, algo);
    }
}

/// the native routine: one unit of the sixth significant digit.
#[inline]
pub fn g6(x: f32) -> f32 {
    if x == 0.0 {
        return 1e-6;
    }
    let e = (x.abs() as f64).log10().floor() - 5.0;
    math_pow(10.0, e) as f32
}

/// the native routine: binary32 linear interpolation; clamped to the first / last value outside the
/// range. The first station above `x` bounds the interval.
#[inline]
pub fn query(p: &[Point], x: f32) -> f32 {
    for (i, s) in p.iter().enumerate() {
        if x < s.x {
            if i == 0 {
                return s.y;
            }
            let a = p[i - 1];
            let slope = (s.y - a.y) / (s.x - a.x);
            return a.y + slope * (x - a.x);
        }
    }
    p.last().map_or(-9999.0, |q| q.y)
}

/// the native routine.
fn inject_between(
    pf: &mut FaceProfile,
    s: f32,
    e: f32,
    remove: bool,
    algo: SortAlgorithm,
    legacy_66: bool,
) {
    let n = pf.pts.len();
    let length = if n > 0 {
        pf.pts[n - 1].x - pf.pts[0].x
    } else {
        0.0
    };
    let i_s = pf.pts.iter().position(|p| p.x >= s).unwrap_or(n);
    let mut i_e = pf.pts.iter().position(|p| p.x >= e).unwrap_or(n);
    let at_end = e == length;
    if at_end {
        i_e = n;
    }
    // 6.6 samples the terrain one thousandth of the profile span outside the
    // channel. 7.x samples at the crossing and moves only the station by G6.
    let (left, right) = if legacy_66 {
        let pad = length / 1000.0;
        (s - pad, e + pad)
    } else {
        (s - g6(s), e + g6(e))
    };
    let qs = (i_s > 0).then(|| query(&pf.pts, if legacy_66 { left } else { s }));
    let qe = (!at_end && i_e < n).then(|| query(&pf.pts, if legacy_66 { right } else { e }));
    if remove && i_e > i_s {
        pf.pts.drain(i_s..i_e);
    }
    if let Some(v) = qs {
        pf.push(Point::new(left, v));
    }
    if let Some(v) = qe {
        pf.push(Point::new(right, v));
    }
    pf.sort(algo);
}

/// Strictly on the winning side of segment `a`-`b` (binary64 cross product on the float points):
/// left for higher, right for lower.
#[inline]
fn wins(p: Point, a: Point, b: Point, higher: bool) -> bool {
    let c = side_of(p, a, b);
    if higher { c > 0.0 } else { c < 0.0 }
}

/// Cross product of `a`-`b` and `a`-`p` in binary64 on the float points (0: on the line).
#[inline]
fn side_of(p: Point, a: Point, b: Point) -> f64 {
    (b.x as f64 - a.x as f64) * (p.y as f64 - a.y as f64)
        - (b.y as f64 - a.y as f64) * (p.x as f64 - a.x as f64)
}

fn insert_sorted(out: &mut Vec<Point>, p: Point) {
    let mut k = out.len();
    while k > 0 && out[k - 1].x > p.x {
        k -= 1;
    }
    out.insert(k, p);
}

thread_local! {
    pub static TRACE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

fn trace() -> bool {
    TRACE.with(|t| t.get())
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum MergeState {
    /// Nothing decided yet (or the profiles coincided).
    Open,
    /// Profile 0 or 1 is on top.
    Top(usize),
    /// A crossing was just inserted; the profile now on top.
    Crossing(usize),
    /// The last candidate lay exactly on the other profile.
    Coincident,
}

/// `the native routine / the native routine: the upper (lower) envelope of two sorted
/// profiles in station space, with their crossings (`a` the terrain face profile, `b` the
/// sub-profile).
///
/// Points are taken in station order; a point inside the other profile's range is tested
/// against the other profile's current segment (strictly on the winning side to be kept).
/// Every crossing is the native routine ([`inject_point`]): the current terrain segment
/// against the current sub-profile segment.
/// - When the profile on top loses, or the profile below wins, the crossing is inserted in
///   station order (state "crossing").
/// - From the crossing state, a winning candidate whose previous point is not on the winning
///   side of the other profile's current segment re-injects the crossing; a losing candidate
///   re-injects it when its own segment intersects the other's current segment (1e-6), and
///   otherwise changes nothing.
/// - A repeated point needs no special case: its zero-length segment injects nothing and does
///   not intersect (Upper Guadalupe face 618300, Scott AFB face 26934).
pub fn merge_take_hl(a: &[Point], b: &[Point], higher: bool) -> Vec<Point> {
    merge_for_release(a, b, higher, false)
}

fn merge_for_release(a: &[Point], b: &[Point], higher: bool, legacy_66: bool) -> Vec<Point> {
    if b.len() < 2 {
        return a.to_vec();
    }
    if a.len() < 2 {
        return b.to_vec();
    }
    let prof = [a, b];
    let mut idx = [0usize, 0usize];
    let mut side: [Option<bool>; 2] = [None, None];
    let mut state = MergeState::Open;
    // In 6.6 a repeated station common to both profiles does not establish
    // a new winning segment. Wait until a distinct point wins again.
    let mut active = true;
    let mut last_crossing: Option<Point> = None;
    let mut last_on: Option<(Point, usize)> = None;
    let mut on_from: Option<usize> = None;
    let mut first_on: Option<Point> = None;
    let mut out: Vec<Point> = Vec::with_capacity(a.len() + b.len() + 4);
    loop {
        let (ia, ib) = (idx[0], idx[1]);
        if ia >= a.len() || ib >= b.len() {
            // A coincident run that ends with a profile adds its last point only when that
            // point's profile was on top before the run (transplanted Upper Guadalupe faces 1966
            // and 4730: yes; c0t face 3783: the terrain was on top, no).
            if let Some((o, ox)) = last_on.take()
                && active
                && on_from == Some(ox)
            {
                insert_sorted(&mut out, o);
            }
            if ia >= a.len() {
                out.extend_from_slice(&b[ib..]);
            } else {
                out.extend_from_slice(&a[ia..]);
            }
            break;
        }
        let (pa, pb) = (a[ia], b[ib]);
        if pa.x == pb.x {
            // A coincident run parts here (Scott AFB face 27061); first or last point as below.
            if state == MergeState::Coincident
                && let Some((o, ox)) = last_on.take()
            {
                let p_wins = pa.y != pb.y && !(if higher { pa.y > pb.y } else { pa.y < pb.y });
                let at = if ox == 0 && p_wins {
                    first_on.unwrap_or(o)
                } else {
                    o
                };
                if active {
                    insert_sorted(&mut out, at);
                }
            }
            // An equal-station point identical to the last one added is not added again: a
            // terrain station duplicated where a modification point falls twice keeps one copy
            // (transplanted Vermilion face 3382), with one modification point both (Scott AFB
            // face 4395).
            if pa.y == pb.y {
                if out.last() != Some(&pa) {
                    out.push(pa);
                }
                side = [None, None];
                state = MergeState::Open;
            } else {
                let a_wins = if higher { pa.y > pb.y } else { pa.y < pb.y };
                let w = if a_wins { 0 } else { 1 };
                // Native calls the merge action with the winning candidate as A.
                // - The envelope switched since the previous points (c0t face 5029): re-inject.
                // - From the crossing state, the winner re-injects first when its previous point is
                //   not on the winning side of the other profile's current segment (ELC face
                //   49594: the terrain end after a levee crossing re-injects against the last
                //   sub-profile segment, accepted by the 0.01 box next to the terrain vertex).
                let reinject = ia > 0
                    && ib > 0
                    && match state {
                        MergeState::Top(t) => t != w,
                        MergeState::Crossing(t) if t != w => true,
                        MergeState::Crossing(_) => {
                            let (prev, q0, q1) = if w == 0 {
                                (a[ia - 1], b[ib - 1], pb)
                            } else {
                                (b[ib - 1], a[ia - 1], pa)
                            };
                            !wins(prev, q0, q1, higher)
                        }
                        _ => false,
                    };
                if reinject && let Some(c) = inject_point(a[ia - 1], pa, b[ib - 1], pb) {
                    if trace() {
                        eprintln!("      inject {:?} at equal station {:?}", (c.x, c.y), pa.x);
                    }
                    last_crossing = Some(c);
                    insert_sorted(&mut out, c);
                }
                let p = if a_wins { pa } else { pb };
                if out.last() != Some(&p) {
                    out.push(p);
                }
                active =
                    !(legacy_66 && ia > 0 && ib > 0 && a[ia - 1].x == pa.x && b[ib - 1].x == pb.x);
                side = [Some(a_wins), Some(!a_wins)];
                state = MergeState::Top(if a_wins { 0 } else { 1 });
            }
            idx[0] += 1;
            idx[1] += 1;
            continue;
        }
        let x = if pa.x < pb.x { 0 } else { 1 };
        let y = 1 - x;
        let (xs, ys) = (prof[x], prof[y]);
        let (ix, iy) = (idx[x], idx[y]);
        let p = xs[ix];
        idx[x] += 1;
        if iy == 0 {
            // The other profile has not started.
            out.push(p);
            continue;
        }
        let (q0, q1) = (ys[iy - 1], ys[iy]);
        let w = wins(p, q0, q1, higher);
        // A candidate exactly on the other profile's segment (coincident profiles: a
        // profile-less channel takes the terrain's elevations at its ends): not added; the last
        // such point is added where the profiles part (transplanted Upper Guadalupe faces).
        if side_of(p, q0, q1) == 0.0 {
            // Before anything is decided it is added at once too (transplanted Upper Guadalupe
            // face 4523: the sub-profile starts on the terrain and the point appears twice).
            if state == MergeState::Open {
                out.push(p);
            }
            if state != MergeState::Coincident {
                on_from = match state {
                    MergeState::Top(t) | MergeState::Crossing(t) => Some(t),
                    _ => None,
                };
                first_on = Some(p);
            }
            last_on = Some((p, x));
            side[x] = Some(false);
            state = MergeState::Coincident;
            continue;
        }
        if state == MergeState::Coincident {
            // Where the run parts, its first point is added when its last point is a terrain
            // point and the modification profile takes over (Scott AFB faces 48636, 53842);
            // otherwise its last point (Upper Guadalupe 130927, transplants 1363, 1864, 1870).
            let now = if w { x } else { y };
            if let Some((o, ox)) = last_on.take() {
                let at = if legacy_66 || (ox == 0 && now == 1) {
                    first_on.unwrap_or(o)
                } else {
                    o
                };
                insert_sorted(&mut out, at);
            }
            if w {
                out.push(p);
                state = MergeState::Top(x);
            } else {
                state = MergeState::Top(y);
            }
            side[x] = Some(w);
            active |= w;
            continue;
        }
        let inject = |out: &mut Vec<Point>, last: &mut Option<Point>| {
            if ix == 0 {
                return;
            }
            let (t0, t1, s0, s1) = if x == 0 {
                (xs[ix - 1], p, q0, q1)
            } else {
                (q0, q1, xs[ix - 1], p)
            };
            let Some(c) = inject_point(t0, t1, s0, s1) else {
                return;
            };
            // A losing candidate only closes an existing winning segment
            // in 6.6. A preceding crossing alone cannot start one.
            if legacy_66 && !w && (!active || out.last() != Some(&xs[ix - 1])) {
                return;
            }
            *last = Some(c);
            if trace() {
                eprintln!("      inject {:?} from {x} at {:?}", (c.x, c.y), (p.x, p.y));
            }
            insert_sorted(out, c);
        };
        if trace() {
            eprintln!(
                "      cand {x} {:?} w={w} state={} side={:?}",
                (p.x, p.y),
                match state {
                    MergeState::Open => "open".to_string(),
                    MergeState::Top(t) => format!("top{t}"),
                    MergeState::Crossing(t) => format!("crossing{t}"),
                    MergeState::Coincident => "coincident".into(),
                },
                side
            );
        }
        match state {
            MergeState::Top(t) | MergeState::Crossing(t) if (t == x) != w => {
                // The profile on top changes (also right after a crossing: Scott AFB face 4313).
                inject(&mut out, &mut last_crossing);
                if w {
                    out.push(p);
                }
                state = MergeState::Crossing(if w { x } else { y });
            }
            MergeState::Crossing(t) => {
                if w {
                    if ix > 0 && !wins(xs[ix - 1], q0, q1, higher) {
                        inject(&mut out, &mut last_crossing);
                    }
                    out.push(p);
                    state = MergeState::Top(t);
                } else if ix > 0 && segments_intersect(xs[ix - 1], p, q0, q1) {
                    inject(&mut out, &mut last_crossing);
                }
            }
            _ => {
                if w {
                    out.push(p);
                    state = MergeState::Top(x);
                } else {
                    state = MergeState::Top(y);
                }
            }
        }
        side[x] = Some(w);
        active |= w;
    }
    out
}

/// the native routine (default epsilon 0.01) as used by the native routine:
/// terrain segment `t0-t1` first, sub-profile segment `s0-s1` second, in binary64 on the widened
/// points; the point is taken on the terrain segment's parameterisation. Kept when both parameters
/// lie exactly in [0, 1], or when the point lies strictly within 0.01 of one of the four end
/// points, in station and in elevation separately.
fn inject_point(t0: Point, t1: Point, s0: Point, s1: Point) -> Option<Point> {
    let (ax, ay) = (t0.x as f64, t0.y as f64);
    let (d1x, d1y) = (t1.x as f64 - ax, t1.y as f64 - ay);
    let (cx, cy) = (s0.x as f64, s0.y as f64);
    let (d2x, d2y) = (s1.x as f64 - cx, s1.y as f64 - cy);
    let den = d2y * d1x - d2x * d1y;
    if den == 0.0 {
        return None;
    }
    let (ey, ex) = (ay - cy, ax - cx);
    let u = (d2x * ey - d2y * ex) / den;
    let v = (d1x * ey - d1y * ex) / den;
    let (x, y) = (ax + u * d1x, ay + u * d1y);
    const EPS: f64 = 0.01;
    let near = |p: Point| (x - p.x as f64).abs() < EPS && (y - p.y as f64).abs() < EPS;
    let ok = ((0.0..=1.0).contains(&u) && (0.0..=1.0).contains(&v))
        || near(t0)
        || near(t1)
        || near(s0)
        || near(s1);
    ok.then(|| Point::new(x as f32, y as f32))
}

/// the native routine with an effective epsilon of 1e-6 on both parameters.
fn segments_intersect(p0: Point, p1: Point, q0: Point, q1: Point) -> bool {
    let (ax, ay) = (p0.x as f64, p0.y as f64);
    let (d1x, d1y) = (p1.x as f64 - ax, p1.y as f64 - ay);
    let (cx, cy) = (q0.x as f64, q0.y as f64);
    let (d2x, d2y) = (q1.x as f64 - cx, q1.y as f64 - cy);
    let den = d2y * d1x - d2x * d1y;
    if den == 0.0 {
        return false;
    }
    let (ey, ex) = (ay - cy, ax - cx);
    let u = (d2x * ey - d2y * ex) / den;
    let v = (d1x * ey - d1y * ex) / den;
    const E: f64 = 1e-6;
    (-E..=1.0 + E).contains(&u) && (-E..=1.0 + E).contains(&v)
}

/// the native routine.
pub fn merge_add(terrain: &[Point], sub: &[Point]) -> Option<Vec<Point>> {
    if terrain.len() < 2 || sub.is_empty() {
        return None;
    }
    let (s0, s1) = (sub[0].x, sub[sub.len() - 1].x);
    let mut out = Vec::with_capacity(terrain.len() + sub.len() + 2);
    let mut i = 0;
    while i < terrain.len() && terrain[i].x < s0 {
        out.push(terrain[i]);
        i += 1;
    }
    // A lead-in point 0.01 before the sub-profile, only when a terrain point precedes it (native
    // adds none when the interval starts at the first terrain station, l1t block 4). Its station
    // is s - 0.01 even when a terrain point lies closer (l1t face 3876), and its elevation is the
    // next terrain point's, not an interpolation (l1t blocks 15, 24).
    if !out.is_empty() {
        let lead = Point::new(s0 - 0.01, terrain[i.min(terrain.len() - 1)].y);
        insert_sorted(&mut out, lead);
    }
    let mut j = 0;
    while i < terrain.len() || j < sub.len() {
        let ti = terrain.get(i).filter(|p| p.x <= s1);
        let sj = sub.get(j);
        match (ti, sj) {
            (Some(t), Some(s)) if t.x == s.x => {
                out.push(Point::new(t.x, t.y + s.y));
                i += 1;
                j += 1;
            }
            (Some(t), Some(s)) if t.x < s.x => {
                out.push(Point::new(t.x, t.y + query(sub, t.x)));
                i += 1;
            }
            (_, Some(s)) => {
                out.push(Point::new(s.x, s.y + query(terrain, s.x)));
                j += 1;
            }
            (Some(t), None) => {
                out.push(Point::new(t.x, t.y + query(sub, t.x)));
                i += 1;
            }
            (None, None) => break,
        }
    }
    let after = s1 + 0.01;
    if terrain.get(i).is_some_and(|p| p.x > after) {
        out.push(Point::new(after, query(terrain, after)));
    }
    out.extend_from_slice(&terrain[i.min(terrain.len())..]);
    Some(out)
}

/// the native routine: splice the modification profile `sub` over `[s, e]`.
pub fn replace_subsection(
    pf: &mut FaceProfile,
    s: f32,
    e: f32,
    sub: &[Point],
    et: ElevationType,
    algo: SortAlgorithm,
) {
    replace_for_release(pf, s, e, sub, et, algo, false);
}

pub(super) fn replace_for_release(
    pf: &mut FaceProfile,
    s: f32,
    e: f32,
    sub: &[Point],
    et: ElevationType,
    algo: SortAlgorithm,
    legacy_66: bool,
) {
    let (s, e) = if s > e { (e, s) } else { (s, e) };
    if s == e || sub.is_empty() {
        return;
    }
    let mut p = vec![Point::new(s, query(sub, s))];
    for q in sub {
        if q.x > s && q.x < e {
            if (p[p.len() - 1].x - e).abs() > 0.01 {
                p.push(*q);
            } else {
                break;
            }
        }
    }
    p.push(Point::new(e, query(sub, e)));
    match et {
        ElevationType::SetValue => {
            if pf.pts.is_empty() {
                *pf = FaceProfile::new(p, 0);
                return;
            }
            inject_between(pf, s, e, true, algo, false);
            pf.extend(&p);
            pf.sort(algo);
        }
        ElevationType::SetIfHigher | ElevationType::SetIfLower => {
            inject_between(pf, s, e, false, algo, legacy_66);
            let merged =
                merge_for_release(&pf.pts, &p, et == ElevationType::SetIfHigher, legacy_66);
            let cap = pf.cap;
            *pf = FaceProfile::new(merged, 0);
            pf.cap = pf.cap.max(cap);
            pf.grow();
        }
        ElevationType::Add => {
            if let Some(m) = merge_add(&pf.pts, &p) {
                *pf = FaceProfile::new(m, 0);
                pf.grow();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn legacy_66_samples_on_the_far_side_of_both_banks() {
        let points = vec![Point::new(0.0, 0.0), Point::new(100.0, 100.0)];
        let mut modern = FaceProfile::new(points.clone(), 4);
        let mut legacy = FaceProfile::new(points, 4);
        inject_between(
            &mut legacy,
            20.0,
            60.0,
            false,
            SortAlgorithm::Introsort,
            true,
        );
        inject_between(
            &mut modern,
            20.0,
            60.0,
            false,
            SortAlgorithm::Introsort,
            false,
        );
        assert_eq!(legacy.pts[1], Point::new(19.9, 19.9));
        assert_eq!(legacy.pts[2], Point::new(60.1, 60.1));
        assert_eq!(modern.pts[1], Point::new(20.0 - g6(20.0), 20.0));
        assert_eq!(modern.pts[2], Point::new(60.0 + g6(60.0), 60.0));
    }

    #[test]
    fn legacy_66_repeated_shared_station_does_not_start_a_segment() {
        let p = Point::new;
        let terrain = [p(0.0, 5.0), p(2.0, 5.0), p(2.0, 5.0), p(10.0, 5.0)];
        let sub = [p(0.0, 3.0), p(2.0, 3.0), p(2.0, 3.0), p(8.0, 7.0)];
        let crossing = p(5.0, 5.0);
        assert!(merge_take_hl(&terrain, &sub, false).contains(&crossing));
        assert!(!merge_for_release(&terrain, &sub, false, true).contains(&crossing));
        let single = [terrain[0], terrain[1], terrain[3]];
        let channel = [sub[0], sub[1], sub[3]];
        assert!(merge_for_release(&single, &channel, false, true).contains(&crossing));
    }

    #[test]
    fn legacy_66_coincident_run_keeps_the_first_contact() {
        let p = Point::new;
        let terrain = [p(0.0, 5.0), p(4.0, 5.0), p(6.0, 4.0), p(10.0, 4.0)];
        let sub = [p(0.0, 3.0), p(2.0, 5.0), p(10.0, 5.0)];
        let merged = merge_for_release(&terrain, &sub, false, true);
        assert!(merged.contains(&sub[1]));
        assert!(!merged.contains(&terrain[1]));
        let modern = merge_take_hl(&terrain, &sub, false);
        assert!(modern.contains(&terrain[1]));
        assert!(!modern.contains(&sub[1]));
    }

    #[test]
    fn sixth_digit() {
        assert_eq!(g6(0.5), 1e-6);
        assert_eq!(g6(5.0), 1e-5);
        assert_eq!(g6(50.0), 1e-4);
        assert_eq!(g6(0.0), 1e-6);
    }

    #[test]
    fn add_lead_in_takes_the_next_terrain_value() {
        let terrain = vec![
            Point::new(0.0, 10.0),
            Point::new(4.0, 11.0),
            Point::new(10.0, 12.0),
        ];
        let sub = vec![Point::new(5.0, 2.0), Point::new(7.0, 2.0)];
        let m = merge_add(&terrain, &sub).unwrap();
        // Lead-in 0.01 before the sub-profile with the next terrain point's elevation.
        assert!(m.iter().any(|p| p.x == 5.0 - 0.01 && p.y == 12.0), "{m:?}");
        // No lead-in when the sub-profile starts at the first terrain station.
        let m0 = merge_add(&terrain, &[Point::new(0.0, 2.0), Point::new(2.0, 2.0)]).unwrap();
        assert!(m0.iter().all(|p| p.x >= 0.0), "{m0:?}");
    }

    #[test]
    fn equal_station_duplicates_collapse() {
        // A duplicated terrain station meeting a duplicated sub-profile station keeps one copy.
        let terrain = vec![
            Point::new(0.0, 5.0),
            Point::new(3.0, 5.0),
            Point::new(3.0, 5.0),
            Point::new(6.0, 5.0),
        ];
        let sub = vec![
            Point::new(0.0, 9.0),
            Point::new(3.0, 9.0),
            Point::new(3.0, 9.0),
            Point::new(6.0, 9.0),
        ];
        let m = merge_take_hl(&terrain, &sub, false);
        assert_eq!(m.iter().filter(|p| p.x == 3.0).count(), 1, "{m:?}");
    }

    #[test]
    fn lower_envelope_crosses() {
        let terrain = vec![Point::new(0.0, 10.0), Point::new(10.0, 10.0)];
        let sub = vec![
            Point::new(2.0, 12.0),
            Point::new(5.0, 8.0),
            Point::new(8.0, 12.0),
        ];
        let m = merge_take_hl(&terrain, &sub, false);
        assert!(m.iter().any(|p| p.x == 5.0 && p.y == 8.0));
        assert!(m.windows(2).all(|w| w[0].x <= w[1].x));
        assert_eq!(
            m.iter()
                .filter(|p| p.y == 10.0 && p.x > 0.0 && p.x < 10.0)
                .count(),
            2
        );
    }
}
