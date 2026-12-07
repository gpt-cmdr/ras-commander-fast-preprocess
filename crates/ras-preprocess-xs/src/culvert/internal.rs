//! The culvert's internal sections and their road-minimum words.
//!
//! Each internal section (upstream and downstream of the barrels) holds the
//! roadway top: the deck stations, plus the bounding cross section's ground
//! beyond the deck ends. Its ineffective-flow areas and bank stations are the
//! bounding section's. The section summary scan
//! splits the station range at the banks and takes, in
//! each subsection, the minimum over:
//! 1. the interpolated ground at both ends, raised to any containing
//!    ineffective area;
//! 2. every interior profile point, raised the same way;
//! 3. left overbank only: the first profile point beyond its end when that
//!    end is not a profile station, raised;
//! 4. the interpolated ground, not raised, at every ineffective-area start or
//!    end strictly inside the subsection.
//!
//! Word field A is the minimum over subsections, and field B is
//! that minimum + 0.01. Range word 0x0e (the lower range target) is the
//! upstream section's field B; context word field C, the roadway weir
//! minimum, is the larger of the two sections' field B.
//!
//! Levees would also raise points; no fixture section has them,
//! so a bounding section with levees is refused by the caller.

use crate::{IneffectiveBlock, Section};

/// The summary words of one internal section.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InternalWords {
    /// field D: the plain ground minimum of the profile.
    pub ground_minimum: f32,
    /// field A: the ineffective-raised minimum.
    pub raised_minimum: f32,
    /// field B: the raised minimum + 0.01.
    pub road_minimum: f32,
    /// field E: the top of the profile.
    pub top: f32,
}

/// The internal section's station-elevation profile: the upper envelope of
/// the deck and the bounding section's ground
/// Each emitted point is a point of the higher profile: ground
/// points where the ground is at or above the deck, deck points where the
/// deck is at or above the ground, and the crossings of the two, which pass
/// through the 8-character geometry text (`text8`). Beyond the deck ends the
/// profile is the ground; at a deck end above the ground both the deck end
/// and the ground at that station are emitted.
pub fn internal_profile(deck: &[[f32; 2]], bounding: &Section) -> Vec<[f32; 2]> {
    overlay_profile(deck, &bounding.points)
}

fn overlay_profile(deck: &[[f32; 2]], ground: &[[f32; 2]]) -> Vec<[f32; 2]> {
    use crate::bridge::geometry::text8;
    let (g0, g1) = (ground[0][0], ground[ground.len() - 1][0]);
    let (d0, d1) = (deck[0][0], deck[deck.len() - 1][0]);
    let mut stations: Vec<f32> = ground
        .iter()
        .map(|p| p[0])
        .chain(deck.iter().map(|p| p[0]))
        .filter(|x| g0 <= *x && *x <= g1)
        .collect();
    stations.sort_by(f32::total_cmp);
    stations.dedup();
    let on = |profile: &[[f32; 2]], x: f32| profile.iter().any(|p| p[0] == x);
    let mut out: Vec<[f32; 2]> = Vec::new();
    let push = |p: [f32; 2], out: &mut Vec<[f32; 2]>| {
        if out.last() != Some(&p) {
            out.push(p);
        }
    };
    let mut previous: Option<(f32, f32, f32)> = None; // (station, deck, outgoing ground)
    for &x in &stations {
        let start = ground.partition_point(|p| p[0] < x);
        let end = ground.partition_point(|p| p[0] <= x);
        let ground_points = &ground[start..end];
        if x < d0 || x > d1 {
            for &point in ground_points {
                push(point, &mut out);
            }
            previous = None;
            continue;
        }
        let (incoming, outgoing) = match ground_points.first().zip(ground_points.last()) {
            Some((first, last)) => (first[1], last[1]),
            None => {
                let g = interpolate_at(ground, x);
                (g, g)
            }
        };
        let d = interpolate_at(deck, x);
        if let Some((x0, dp, gp)) = previous {
            if (dp > gp && d < incoming) || (dp < gp && d > incoming) {
                push(crossing(ground, deck, x0), &mut out);
            }
        }
        if d > incoming {
            if x == d0 && x > g0 {
                push([x, text8(incoming)], &mut out);
            }
            if on(deck, x) {
                push([x, d], &mut out);
            } else if x == g0 || x == g1 {
                push([x, text8(d)], &mut out);
            }
        } else if d == incoming && ground_points.is_empty() && on(deck, x) {
            push([x, d], &mut out);
        }
        // A vertical ground segment can meet the deck on either side of
        // a wall at this station. Keep both intersections at the same x.
        let mut last_ground = incoming;
        for &point in ground_points {
            if (last_ground < d && point[1] > d) || (last_ground > d && point[1] < d) {
                push([x, if on(deck, x) { d } else { text8(d) }], &mut out);
            }
            if point[1] >= d {
                push(point, &mut out);
            }
            last_ground = point[1];
        }
        if x == d1 && x < g1 && d > outgoing {
            push([x, text8(outgoing)], &mut out);
        }
        previous = Some((x, d, outgoing));
    }
    out
}

/// The crossing of the ground and deck segments spanning `(x0, x1)`:
/// binary64 line intersection of the binary32 end points, rounded to
/// binary32 and passed through the 8-character text (133 of 133 West Fork
/// crossing stations).
fn crossing(ground: &[[f32; 2]], deck: &[[f32; 2]], x0: f32) -> [f32; 2] {
    use crate::bridge::geometry::text8;
    let segment = |p: &[[f32; 2]]| {
        let i = p.partition_point(|q| q[0] <= x0).clamp(1, p.len() - 1);
        let ([s0, z0], [s1, z1]) = (p[i - 1], p[i]);
        let (s0, z0, s1, z1) = (f64::from(s0), f64::from(z0), f64::from(s1), f64::from(z1));
        let m = (z1 - z0) / (s1 - s0);
        (m, z0 - m * s0)
    };
    let (mg, bg) = segment(ground);
    let (md, bd) = segment(deck);
    let x = (bd - bg) / (mg - md);
    let z = mg * x + bg;
    [text8(x as f32), text8(z as f32)]
}

fn interpolate_at(points: &[[f32; 2]], x: f32) -> f32 {
    ground(points, x)
}

fn raise(station: f32, elevation: f32, areas: &[IneffectiveBlock]) -> f32 {
    areas
        .iter()
        .filter(|a| a.left <= station && station <= a.right)
        .fold(elevation, |z, a| z.max(a.elevation))
}

/// Binary32 ground at `x`: `z_i + ((x - s_i)(z_{i+1} - z_i)) / (s_{i+1} - s_i)`.
fn ground(points: &[[f32; 2]], x: f32) -> f32 {
    if x <= points[0][0] {
        return points[0][1];
    }
    for w in points.windows(2) {
        let ([s0, z0], [s1, z1]) = (w[0], w[1]);
        if x == s1 {
            return z1;
        }
        if x < s1 {
            if s1 == s0 {
                return z1;
            }
            return z0 + ((x - s0) * (z1 - z0)) / (s1 - s0);
        }
    }
    points[points.len() - 1][1]
}

/// The section summary words
pub fn internal_words(
    points: &[[f32; 2]],
    areas: &[IneffectiveBlock],
    banks: [f32; 2],
) -> InternalWords {
    let first = points[0][0];
    let last = points[points.len() - 1][0];
    let left_bank = banks[0].clamp(first, last);
    let right_bank = banks[1].clamp(left_bank, last);
    let subsections = [
        (first, left_bank, true),
        (left_bank, right_bank, false),
        (right_bank, last, false),
    ];
    let mut raised = f32::INFINITY;
    for (a, b, left) in subsections {
        let mut m = raise(a, ground(points, a), areas).min(raise(b, ground(points, b), areas));
        for p in points.iter().filter(|p| a < p[0] && p[0] < b) {
            m = m.min(raise(p[0], p[1], areas));
        }
        if left && !points.iter().any(|p| p[0] == b) {
            if let Some(p) = points.iter().find(|p| p[0] > b) {
                m = m.min(raise(p[0], p[1], areas));
            }
        }
        for area in areas {
            for x in [area.left, area.right] {
                if a < x && x < b {
                    m = m.min(ground(points, x));
                }
            }
        }
        raised = raised.min(m);
    }
    InternalWords {
        ground_minimum: points.iter().map(|p| p[1]).fold(f32::INFINITY, f32::min),
        raised_minimum: raised,
        road_minimum: raised + 0.01,
        top: points
            .iter()
            .map(|p| p[1])
            .fold(f32::NEG_INFINITY, f32::max),
    }
}

/// Words of the internal section bounded by `bounding` with roadway `deck`,
/// and its profile.
pub fn section_words(deck: &[[f32; 2]], bounding: &Section) -> (InternalWords, Vec<[f32; 2]>) {
    let points = internal_profile(deck, bounding);
    (
        internal_words(&points, &bounding.ineffective, bounding.banks),
        points,
    )
}

#[cfg(test)]
mod tests {
    use super::overlay_profile;

    #[test]
    fn internal_profile_keeps_vertical_ground_above_the_deck() {
        let ground = [[0.0, 10.0], [4.0, 9.0], [4.0, 7.0], [10.0, 8.0]];
        let deck = [[0.0, 5.0], [10.0, 5.0]];
        assert_eq!(overlay_profile(&deck, &ground), ground);
    }

    #[test]
    fn internal_profile_clips_both_sides_of_a_vertical_ground_spike() {
        let ground = [[0.0, 0.0], [4.0, 0.0], [4.0, 10.0], [4.0, 0.0], [10.0, 0.0]];
        let deck = [[0.0, 5.0], [10.0, 5.0]];
        let profile = overlay_profile(&deck, &ground);
        assert_eq!(
            profile,
            [[0.0, 5.0], [4.0, 5.0], [4.0, 10.0], [4.0, 5.0], [10.0, 5.0]],
        );
        assert_eq!(super::ground(&profile, 2.0), 5.0);
        assert_eq!(super::ground(&profile, 7.0), 5.0);
    }

    #[test]
    fn internal_profile_keeps_deck_station_at_ground_elevation() {
        let ground = [[0.0, 5.0], [10.0, 5.0]];
        let deck = [[0.0, 5.0], [4.0, 5.0], [10.0, 4.0]];
        assert_eq!(
            overlay_profile(&deck, &ground),
            [[0.0, 5.0], [4.0, 5.0], [10.0, 5.0]],
        );
    }
}
