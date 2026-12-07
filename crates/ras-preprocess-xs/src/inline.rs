//! Inline structures: the auxiliary HTAB section and the split reach cells.
//!
//! Each inline structure (`Geometry/Structures/Attributes` type `Inline`)
//! adds one `XSEC Info` row after the cross sections, in node order. Its
//! table is an ordinary HTAB evaluation of a synthetic section that Ras.exe
//! writes into the `.x##`: the upper envelope of the upstream bounding
//! section's ground and the weir crest, through the 8-character text, with
//! the upstream section's Manning's n, banks, blocks and levees. The reach
//! cell (U, D) becomes (U, inline) and (inline, D), each with half of U's
//! reach lengths.

use crate::text::x_value;
use crate::{ElevationGrid, Section};

/// One inline structure's auxiliary section and its bounding sections.
#[derive(Clone, Debug)]
pub struct InlineSection {
    /// `River, Reach (RS)` of the structure.
    pub name: String,
    /// Index of the upstream bounding section U in `Geometry::sections`.
    pub upstream: usize,
    /// Index of the downstream bounding section D (`upstream + 1`).
    pub downstream: usize,
    /// The auxiliary section: the merged profile with U's tail, the inline
    /// HTAB request and half of U's reach lengths. Its `unsupported` list
    /// holds any reason the engine refuses it.
    pub section: Section,
}

/// A binary32 line through (u1, v1) and (u2, v2), evaluated at x as
/// v1 + ((v2 − v1) / (u2 − u1)) × (x − u1).
fn line(u1: f32, v1: f32, u2: f32, v2: f32, x: f32) -> f32 {
    v1 + ((v2 - v1) / (u2 - u1)) * (x - u1)
}

/// The values of a piecewise-linear profile at a station: every authored
/// value when the station is a vertex (a vertical face gives several, in
/// authored order), else the interpolated value, or nothing outside the
/// profile's range.
fn values_at(profile: &[[f32; 2]], x: f32) -> Vec<f32> {
    let n = profile.len();
    if n == 0 || x < profile[0][0] || x > profile[n - 1][0] {
        return Vec::new();
    }
    let at: Vec<f32> = profile.iter().filter(|p| p[0] == x).map(|p| p[1]).collect();
    if !at.is_empty() {
        return at;
    }
    let i = profile.partition_point(|p| p[0] < x);
    let [a, b] = [profile[i - 1], profile[i]];
    vec![line(a[0], a[1], b[0], b[1], x)]
}

/// The merged ground/weir profile of an inline structure, after
/// the `.x##` text round trip, or the reason it is not computed.
///
/// `ground` is the upstream section's station-elevation profile and `weir`
/// the structure's centerline crest profile, both binary32 as stored.
pub fn merged_inline_profile(
    ground: &[[f32; 2]],
    weir: &[[f32; 2]],
) -> Result<Vec<[f32; 2]>, &'static str> {
    let finite = |p: &[[f32; 2]]| p.iter().flatten().all(|v| v.is_finite());
    let ordered = |p: &[[f32; 2]]| p.windows(2).all(|w| w[0][0] <= w[1][0]);
    if ground.len() < 2 || weir.len() < 2 || !finite(ground) || !finite(weir) {
        return Err("inline structure: missing or non-finite ground or weir profile");
    }
    if !ordered(ground) || !ordered(weir) {
        return Err("inline structure: profile stations out of order");
    }
    let (x_first, x_last) = (ground[0][0], ground[ground.len() - 1][0]);
    let (w_first, w_last) = (weir[0][0], weir[weir.len() - 1][0]);
    let inside_ground = |x: f32| x_first <= x && x <= x_last;

    // Crossings of non-vertical ground and weir segments (1.2, step 3): the
    // weir segment's line is extended to the ground segment's end stations and
    // the whole ground segment is used.
    let mut crossings: Vec<[f32; 2]> = Vec::new();
    for g in ground.windows(2) {
        let ([x1, z1], [x2, z2]) = (g[0], g[1]);
        if x1 == x2 {
            continue;
        }
        for w in weir.windows(2) {
            let ([u1, v1], [u2, v2]) = (w[0], w[1]);
            if u1 == u2 || u2 < x1 || x2 < u1 {
                continue;
            }
            let d1 = z1 - line(u1, v1, u2, v2, x1);
            let d2 = z2 - line(u1, v1, u2, v2, x2);
            if !((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0)) {
                continue;
            }
            let t = d1 / (d1 - d2);
            let x = x1 + t * (x2 - x1);
            if x1 < x && x < x2 && u1 < x && x < u2 {
                crossings.push([x, z1 + t * (z2 - z1)]);
            }
        }
    }

    // Candidate stations: every ground station, every weir station inside the
    // ground's range and every crossing.
    let mut stations: Vec<f32> = ground
        .iter()
        .map(|p| p[0])
        .chain(weir.iter().map(|p| p[0]).filter(|&x| inside_ground(x)))
        .collect();
    stations.sort_by(f32::total_cmp);
    stations.dedup();
    if crossings
        .iter()
        .any(|c| stations.binary_search_by(|s| s.total_cmp(&c[0])).is_ok())
    {
        return Err("inline structure: a crossing falls on a profile station");
    }
    let mut events: Vec<(f32, bool)> = stations.iter().map(|&x| (x, false)).collect();
    events.extend(crossings.iter().map(|c| (c[0], true)));
    events.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut out: Vec<[f32; 2]> = Vec::new();
    let emit = |out: &mut Vec<[f32; 2]>, p: [f32; 2]| {
        if out.last() != Some(&p) {
            out.push(p);
        }
    };
    for (x, is_crossing) in events {
        if is_crossing {
            let c = crossings.iter().find(|c| c[0] == x).expect("crossing");
            emit(&mut out, *c);
            continue;
        }
        let g = values_at(ground, x);
        let w = values_at(weir, x);
        let g_vertex = ground.iter().any(|p| p[0] == x);
        let w_vertex = weir.iter().any(|p| p[0] == x);
        let g_max = g.iter().copied().fold(f32::NEG_INFINITY, f32::max);
        let g_min = g.iter().copied().fold(f32::INFINITY, f32::min);
        let w_max = w.iter().copied().fold(f32::NEG_INFINITY, f32::max);
        let w_min = w.iter().copied().fold(f32::INFINITY, f32::min);
        if g.len() > 1 && w.len() > 1 {
            let starts_inside = x == w_first && x_first < x;
            let ends_inside = x == w_last && x < x_last;
            if g == w && !starts_inside && !ends_inside {
                for &z in &g {
                    emit(&mut out, [x, z]);
                }
                continue;
            }
            return Err("inline structure: ground and weir faces at one station");
        }
        let ground_straddles = g.len() > 1 && !w.is_empty() && g_min < w_min && w_min < g_max;
        if ground_straddles
            && x_first < x_last
            && let [a, b] = g.as_slice()
            && ((x == x_first && x == w_first && *a > w_min)
                || (x == x_last && x == w_last && *b > w_min))
        {
            // At a shared profile end, replace the inner end of the ground
            // face with the crest. Keep the outside point and face order.
            emit(&mut out, [x, a.max(w_min)]);
            emit(&mut out, [x, b.max(w_min)]);
            continue;
        }
        if ground_straddles || (w.len() > 1 && w_min <= g_min && g_min < w_max) {
            return Err("inline structure: a vertical face straddles the other profile");
        }
        let end = x == x_first || x == x_last;
        // Ground part.
        if g_vertex {
            if w.is_empty() {
                for &z in &g {
                    emit(&mut out, [x, z]);
                }
            } else if end && w_min > g_max {
                // At a ground end station a higher weir gives the end point.
                emit(&mut out, [x, w[0]]);
            } else {
                for &z in g.iter().filter(|&&z| z >= w_min) {
                    emit(&mut out, [x, z]);
                }
            }
        }
        // Weir part, inside the ground's range. Where the weir starts or ends
        // strictly inside it above the ground, the ground point comes first
        // where it starts and last where it ends.
        if w_vertex && inside_ground(x) {
            let starts_inside = x == w_first && x_first < x;
            let ends_inside = x == w_last && x < x_last;
            if g.len() > 1 && (starts_inside || ends_inside) {
                return Err("inline structure: the weir starts or ends on a ground face");
            }
            let ground_here = g_max;
            let above: Vec<f32> = w.iter().copied().filter(|&v| v > ground_here).collect();
            if starts_inside && !above.is_empty() {
                emit(&mut out, [x, ground_here]);
            }
            for v in &above {
                emit(&mut out, [x, *v]);
            }
            if ends_inside && !above.is_empty() {
                emit(&mut out, [x, ground_here]);
            }
        }
    }
    if out.len() < 2 {
        return Err("inline structure: the merged profile has fewer than two points");
    }
    // Ras.exe writes each value as 8-character text (1.2, step 4).
    out.iter()
        .map(|p| {
            let q = [x_value(p[0]), x_value(p[1])];
            if crate::text::x_round_trip(p[0]).is_none()
                || crate::text::x_round_trip(p[1]).is_none()
            {
                Err("inline structure: a merged point has no 8-character text")
            } else {
                Ok(q)
            }
        })
        .collect()
}

/// The auxiliary section of an inline structure between `upstream` and
/// `downstream`.
pub(crate) fn auxiliary_section(
    name: String,
    upstream: &Section,
    weir: Result<&[[f32; 2]], &'static str>,
) -> Section {
    let mut section = upstream.clone();
    section.id = format!("{name} inline");
    section.inline_auxiliary = true;
    if upstream.lid.is_some() {
        section
            .unsupported
            .push("inline structure upstream section with a lid");
    }
    // Blank reach lengths are read as 0; each half takes 0.5 × U's lengths.
    section.lengths = upstream
        .lengths
        .map(|l| if l.is_nan() { 0.0 } else { l } * 0.5);
    match weir.and_then(|weir| merged_inline_profile(&upstream.points, weir)) {
        Ok(points) => {
            section.points = points;
            let minimum = section.profile_minimum();
            // The fixtures have E₀ as row 0; a merged minimum hidden by U's
            // levees is not established.
            if section.invert() != minimum {
                section
                    .unsupported
                    .push("inline structure: merged minimum outside the levees");
            }
            // S = (E₀ + 0.01) + 0.5, each addition in binary32 (1.3).
            section.grid = ElevationGrid {
                start: (minimum + 0.01) + 0.5,
                increment: 1.0,
                count: 100,
            };
        }
        Err(reason) => section.unsupported.push(reason),
    }
    section
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bits(p: &[[f32; 2]]) -> Vec<[u32; 2]> {
        p.iter().map(|q| q.map(f32::to_bits)).collect()
    }

    #[test]
    fn crossing_is_text_rounded() {
        // Overflow-like: a flat weir over a channel. t = 4.8600006 / 10 gives
        // x = 4.8600006, written `4.860001`.
        let ground = [[0.0, 130.0], [10.0, 120.0], [20.0, 120.0], [30.0, 130.0]];
        let weir = [[-5.0, 125.13999], [40.0, 125.13999]];
        let merged = merged_inline_profile(&ground, &weir).unwrap();
        // Two crossings, the two channel points dropped.
        assert_eq!(merged.len(), 4);
        assert_eq!(merged[0], [0.0, 130.0]);
        assert_eq!(merged[3], [30.0, 130.0]);
        assert!(merged.iter().flatten().all(|&v| x_value(v) == v));
    }

    #[test]
    fn weir_above_the_whole_section_takes_the_end_points() {
        // Orleans: ground walls 0 to −15 under a 20 ft crest; only the weir
        // points are emitted at the end stations.
        let ground = [[0.0, 0.0], [0.0, -15.0], [100.0, -15.0], [100.0, 0.0]];
        let weir = [[-10.0, 20.0], [110.0, 20.0]];
        let merged = merged_inline_profile(&ground, &weir).unwrap();
        assert_eq!(bits(&merged), bits(&[[0.0, 20.0], [100.0, 20.0]]));
    }

    #[test]
    fn crest_clips_vertical_ground_faces_at_shared_ends() {
        let ground = [[0.0, 30.0], [0.0, 10.0], [50.0, 10.0], [50.0, 32.0]];
        let weir = [[0.0, 25.0], [50.0, 27.0]];
        let merged = merged_inline_profile(&ground, &weir).unwrap();
        assert_eq!(
            bits(&merged),
            bits(&[[0.0, 30.0], [0.0, 25.0], [50.0, 27.0], [50.0, 32.0]])
        );

        assert_eq!(
            merged_inline_profile(&[[0.0, 30.0], [0.0, 10.0]], &weir),
            Err("inline structure: a vertical face straddles the other profile")
        );

        let interior = [[0.0, 30.0], [10.0, 30.0], [10.0, 10.0], [50.0, 10.0]];
        assert_eq!(
            merged_inline_profile(&interior, &weir),
            Err("inline structure: a vertical face straddles the other profile")
        );
    }

    #[test]
    fn weir_starting_inside_emits_ground_then_weir() {
        let ground = [[0.0, 10.0], [100.0, 0.0], [200.0, 10.0]];
        let weir = [[50.0, 8.0], [150.0, 8.0]];
        let merged = merged_inline_profile(&ground, &weir).unwrap();
        // Ground below the weir from 50 to 150: (50, 5) then (50, 8), and
        // (150, 8) then (150, 5).
        assert_eq!(
            merged,
            vec![
                [0.0, 10.0],
                [50.0, 5.0],
                [50.0, 8.0],
                [150.0, 8.0],
                [150.0, 5.0],
                [200.0, 10.0]
            ]
        );
    }

    #[test]
    fn weir_touching_ground_face_top_and_coincident_vertical_step() {
        // Weir reaches the top of an interior vertical ground rise at x=40, then
        // shares an identical vertical step with the ground at x=60 before the
        // ground rises above the weir at their shared right end x=70.
        let ground = [
            [0.0, 660.0],
            [10.0, 640.0],
            [40.0, 644.0],
            [40.0, 654.5],
            [60.0, 654.5],
            [60.0, 645.5],
            [70.0, 645.5],
            [70.0, 660.0],
        ];
        let weir = [[0.0, 654.5], [60.0, 654.5], [60.0, 645.5], [70.0, 645.5]];
        let merged = merged_inline_profile(&ground, &weir).unwrap();
        assert_eq!(
            bits(&merged),
            bits(&[
                [0.0, 660.0],
                [2.75, 654.5],
                [40.0, 654.5],
                [60.0, 654.5],
                [60.0, 645.5],
                [70.0, 645.5],
                [70.0, 660.0],
            ])
        );

        // Non-identical vertical faces at one station remain refused.
        let mismatched_weir = [[0.0, 654.5], [60.0, 654.5], [60.0, 646.0], [70.0, 646.0]];
        assert_eq!(
            merged_inline_profile(&ground, &mismatched_weir),
            Err("inline structure: ground and weir faces at one station")
        );

        // Coincident vertical faces at an interior weir end remain refused.
        let ending_weir = [[0.0, 654.5], [60.0, 654.5], [60.0, 645.5]];
        assert_eq!(
            merged_inline_profile(&ground, &ending_weir),
            Err("inline structure: ground and weir faces at one station")
        );
    }
}
