//! Submerged curves of the bridge family (bridge-methods specification
//! Sections 22 and 26): the seed grid, the
//! grid runner with the meeting test and the segment
//! crossing, and the refinement in the curve solver.
//!
//! The regime-transition routine and the native routine are in
//! `htab.rs`; the native routine and the finalizer in `finalize.rs`.

use super::quad::segment_crossing;
use super::table::ip;

/// The undefined headwater slot (native 3.4e38; the runner solves a slot at
/// or above 1e38).
pub const UNDEFINED: f32 = 3.4e38;

/// Native linear interpolation at `x` between (x1, y1) and (x2, y2).
pub fn interpolate(x1: f32, x2: f32, x: f32, y1: f32, y2: f32) -> f32 {
    ip(x1, y1, x2, y2, x)
}

/// Index (zero-based) of the upper knot of the bracket of `x` in the
/// ascending `knots`: the first knot at or above `x`,
/// floored at 1 and capped at the last knot.
fn upper_knot(knots: &[f32], x: f32) -> usize {
    let last = knots.len() - 1;
    knots
        .iter()
        .position(|&k| k >= x)
        .unwrap_or(last)
        .clamp(1, last)
}

/// The flow limit L of a curve: 1.5 x the free-flow discharge interpolated
/// at the curve's tailwater while the tailwater is bracketed. Beyond the
/// last solved tailwater, the terminal free-flow discharge is the limit,
/// including the free-flow extension point when present.
pub fn flow_limit(free_tailwater: &[f32], free_flow: &[f32], tailwater: f32) -> f32 {
    let j = upper_knot(free_tailwater, tailwater);
    if tailwater > free_tailwater[j] {
        return free_flow[free_flow.len() - 1];
    }
    let q = interpolate(
        free_tailwater[j - 1],
        free_tailwater[j],
        tailwater,
        free_flow[j - 1],
        free_flow[j],
    );
    1.5 * q
}

/// The first grid of a curve: `n` points from Q = 0 to the limit
/// `limit`, with seed `seed`.
pub fn first_grid(n: usize, seed: f32, limit: f32) -> Vec<f32> {
    if limit <= seed * 0.1 + seed {
        return vec![0.0, limit];
    }
    let mut q = Vec::with_capacity(n);
    q.push(0.0);
    let nm1 = (n - 1) as f32;
    if seed <= (1.0 / nm1) * limit {
        for k in 2..n {
            q.push(((k - 1) as f32 / nm1) * limit);
        }
    } else {
        let nm2 = (n - 2) as f32;
        for k in 2..n {
            q.push(((k - 2) as f32 / nm2) * (limit - seed) + seed);
        }
    }
    q.push(limit);
    q
}

/// The meeting test between the solved prefix of a submerged curve
/// and the free-flow curve. Returns the reported flow (a knot flow, or the
/// crossing of the two current segments) when they meet.
pub fn meeting(sub_q: &[f32], sub_h: &[f32], free_q: &[f32], free_h: &[f32]) -> Option<f32> {
    let (mut i, mut j) = (1usize, 1usize);
    while i < sub_q.len() && j < free_q.len() {
        let (x, hs, hf) = if sub_q[i] < free_q[j] {
            let hf = interpolate(free_q[j - 1], free_q[j], sub_q[i], free_h[j - 1], free_h[j]);
            (sub_q[i], sub_h[i], hf)
        } else if free_q[j] < sub_q[i] {
            let hs = interpolate(sub_q[i - 1], sub_q[i], free_q[j], sub_h[i - 1], sub_h[i]);
            (free_q[j], hs, free_h[j])
        } else {
            (sub_q[i], sub_h[i], free_h[j])
        };
        if hs <= hf + 0.05 {
            if hs < hf {
                let [q, _] = segment_crossing(
                    [sub_q[i - 1], sub_h[i - 1]],
                    [sub_q[i], sub_h[i]],
                    [free_q[j - 1], free_h[j - 1]],
                    [free_q[j], free_h[j]],
                );
                return Some(q);
            }
            return Some(x);
        }
        if sub_q[i] < free_q[j] {
            i += 1;
        } else if free_q[j] < sub_q[i] {
            j += 1;
        } else {
            i += 1;
            j += 1;
        }
    }
    None
}

/// Refinement of a curve after its first pass. `q` and `h` hold
/// the first-pass grid truncated to the solved count. Returns `None` when
/// the refinement does not run.
pub fn refine(
    q: &[f32],
    h: &[f32],
    methods: &[u8],
    requested: usize,
    seed: f32,
) -> Option<(Vec<f32>, Vec<f32>, Vec<u8>)> {
    let count = q.len();
    if requested < 3 || requested < 2 * count {
        return None;
    }
    // k0: the last grid index (zero-based) whose flow is at or below the seed.
    let k0 = q.iter().rposition(|&v| v <= seed)?;
    let intervals = count - 1 - k0;
    if intervals == 0 {
        return None;
    }
    let inserts = (requested - count) / intervals;
    let reciprocal = 1.0 / (inserts + 1) as f32;
    let (mut nq, mut nh, mut nm) = (
        q[..=k0].to_vec(),
        h[..=k0].to_vec(),
        methods[..=k0].to_vec(),
    );
    for k in k0..count - 1 {
        let (left, right) = (q[k], q[k + 1]);
        for j in 1..=inserts {
            nq.push((j as f32 * reciprocal) * (right - left) + left);
            nh.push(UNDEFINED);
            nm.push(0);
        }
        nq.push(right);
        nh.push(h[k + 1]);
        nm.push(methods[k + 1]);
    }
    Some((nq, nh, nm))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn submerged_grid_beyond_the_last_solved_tailwater() {
        let tw = [10.0, 12.0, 14.0];
        let q = [0.0, 40.0, 100.0, 101.0];
        assert_eq!(flow_limit(&tw, &q, 13.0), 105.0);
        assert_eq!(flow_limit(&tw, &q, 14.0), 150.0);
        assert_eq!(flow_limit(&tw, &q, 14.1), 101.0);
        assert_eq!(flow_limit(&tw, &q[..3], 14.1), 100.0);
    }

    #[test]
    fn beaver_slope2_curve_grids() {
        // free-flow tailwater knots and discharges.
        let tw = [202.709991f32, 203.589798, 204.013779];
        let q = [0.0f32, 86.7897415, 216.974350];
        let seed = q[1] / 4.0;
        assert_eq!(seed.to_bits(), 21.6974354f32.to_bits());
        let l1 = flow_limit(&tw, &q, 203.486908);
        assert_eq!(l1.to_bits(), 114.960022f32.to_bits());
        assert_eq!(
            flow_limit(&tw, &q, 203.823914).to_bits(),
            238.013519f32.to_bits()
        );
        let g = first_grid(20, seed, l1);
        let native = [
            0.0f32, 21.6974354, 26.8786907, 32.0599442, 37.2411995, 42.4224548, 47.603714,
            52.7849655, 57.966217, 63.1474762, 68.3287277, 73.5099869, 78.6912384, 83.8724976,
            89.0537491, 94.2350006, 99.4162521, 104.597511, 109.778763, 114.960022,
        ];
        assert_eq!(
            g.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            native.map(f32::to_bits)
        );
    }

    #[test]
    fn beaver_slope2_curve2_refinement() {
        let seed = 21.6974354f32;
        let g = first_grid(20, seed, 238.013519);
        let q = &g[..7];
        let h = [
            203.823914f32,
            203.879868,
            203.944626,
            204.019791,
            204.10054,
            204.183853,
            204.26712,
        ];
        let (nq, nh, _) = refine(q, &h, &[5; 7], 20, seed).expect("refined");
        let native = [
            0.0f32, 21.6974354, 25.703289, 29.7091427, 33.7149963, 37.7208481, 41.7267036,
            45.7325554, 49.7384071, 53.7442627, 57.7501144, 61.75597, 65.7618256, 69.7676773,
            73.7735291, 77.7793884, 81.7852402,
        ];
        assert_eq!(
            nq.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            native.map(f32::to_bits)
        );
        assert_eq!(nh[4], h[2]);
        assert_eq!(nh[3], UNDEFINED);
    }

    #[test]
    fn curve2_first_pass_crossing() {
        // Round 6: crossing of (69.7676773, 204.183853)-(81.7852402, 204.26712)
        // with the free-flow segment (0, 202.709991)-(86.7897415, 204.426636).
        let sub_q = [
            0.0f32, 21.6974354, 33.7149963, 45.7325554, 57.7501144, 69.7676773, 81.7852402,
        ];
        let sub_h = [
            203.823914f32,
            203.879868,
            203.944626,
            204.019791,
            204.10054,
            204.183853,
            204.26712,
        ];
        let free_q = [0.0f32, 86.7897415, 216.974350];
        let free_h = [202.709991f32, 204.426636, 204.991135];
        let x = meeting(&sub_q, &sub_h, &free_q, &free_h).expect("meets");
        assert_eq!(x.to_bits(), 77.0749664f32.to_bits());
        let [_, s] = segment_crossing(
            [69.7676773, 204.183853],
            [81.7852402, 204.26712],
            [0.0, 202.709991],
            [86.7897415, 204.426636],
        );
        assert_eq!(s.to_bits(), 204.234482f32.to_bits());
    }
}
