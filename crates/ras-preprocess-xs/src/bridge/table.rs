//! Per-bridge property tables of the 7.0.2 HTAB bridge solve
//! Inside the bridge standard step, native does not
//! integrate the section geometry. It interpolates per-subsection area,
//! conveyance and top width from tables built once per bridge at fixed row
//! elevations, then forms alpha, velocity head and energy from the
//! interpolated values. the native routine and the Yarnell velocity stay on exact
//! geometry.

use super::energy::HydraulicPoint;
use crate::{PreparedSection, Section};

/// Row-elevation inputs of one table.
#[derive(Clone, Debug)]
pub struct TableSpec {
    /// Table top: `HTAB HW Max` when the bridge HTAB is set.
    pub top: f32,
    /// Face records only: low chord and high chord.
    pub chords: Option<(f32, f32)>,
    /// Ground elevations at the bank stations, inserted as rows.
    pub banks: Vec<f32>,
    /// Insert top of ground + 1 and + 5, with this top of ground.
    pub top_ground: Option<f32>,
    /// Face records: the lid and weir-crest profiles above the low chord.
    pub face: Option<FaceAbove>,
}

/// A face record's profiles above the low chord
/// the native routine evaluates the ground (profile 0), the lid (profile 1) and
/// the weir crest (profile 2) and merges them per Manning's n slice: area
/// is ((0 + ground) - lid) + crest, the perimeter adds all three.
#[derive(Clone, Debug)]
pub struct FaceAbove {
    /// The face ground with the pier columns raised above any water level.
    pub tall: Section,
    /// Lid segments (the openings between piers) at the low chord.
    pub openings: Vec<(f32, f32)>,
    pub low: f32,
    pub high: f32,
    crest_start: f32,
    /// Weir crest: the deck merged with the approach ground.
    pub crest: Vec<super::pressure::Span>,
    /// The weir crest as a section record of the face (built once).
    pub crest_profile: Section,
    zone_banks: [f32; 2],
    bank_cuts: Vec<f32>,
    stage_ineffectives: bool,
    manning_slices: Vec<[f32; 2]>,
    roofed: Option<RoofProfile>,
    debris: Vec<FloatingDebris>,
    opening_controls: bool,
}

#[derive(Clone, Debug)]
struct RoofProfile {
    ground: Vec<[f32; 2]>,
    roof: Vec<[f32; 2]>,
    pier_caps: bool,
    explicit_lid_end_walls: bool,
    closed_pier_tops: Vec<(f32, f32)>,
}

impl RoofProfile {
    #[cfg(test)]
    fn measure(&self, water: f32, manning: &[[f32; 2]], result: &mut [[f32; 3]]) {
        self.measure_opening(water, manning, result, None, &[]);
    }

    fn measure_opening(
        &self,
        water: f32,
        manning: &[[f32; 2]],
        result: &mut [[f32; 3]],
        section: Option<&Section>,
        debris: &[FloatingDebris],
    ) {
        // Evaluate roof on the right side of station x (for span start `left`)
        // or left side of station x (for span end `right`), handling vertical
        // jumps in `self.roof` such as step-widening pier caps.
        let roof_right = |x: f32| -> f32 {
            let k = self.roof.partition_point(|p| p[0] <= x);
            if k == 0 {
                return self.roof[0][1];
            }
            if k >= self.roof.len() {
                return self.roof[self.roof.len() - 1][1];
            }
            let ([a, za], [b, zb]) = (self.roof[k - 1], self.roof[k]);
            if a == x { za } else { ip(a, za, b, zb, x) }
        };
        let roof_left = |x: f32| -> f32 {
            let k = self.roof.partition_point(|p| p[0] < x);
            if k == 0 {
                return self.roof[0][1];
            }
            if k >= self.roof.len() {
                return self.roof[self.roof.len() - 1][1];
            }
            let ([a, za], [b, zb]) = (self.roof[k - 1], self.roof[k]);
            if b == x { zb } else { ip(a, za, b, zb, x) }
        };
        let ground_at_x = |x: f32| -> f32 {
            let k = self
                .ground
                .partition_point(|p| p[0] <= x)
                .clamp(1, self.ground.len() - 1);
            let ([a, za], [b, zb]) = (self.ground[k - 1], self.ground[k]);
            if a == b {
                za.min(zb)
            } else {
                ip(a, za, b, zb, x)
            }
        };
        let levees = section.map_or([None; 2], |s| s.levees).map(|entry| {
            entry
                .filter(|l| {
                    let elevation = if l.elevation.is_finite() {
                        l.elevation
                    } else {
                        ground_at_x(l.station)
                    };
                    water <= elevation
                })
                .map(|l| l.station)
        });
        let [left_limit, right_limit] = levees;
        let blocks: Vec<_> = section
            .into_iter()
            .flat_map(|s| &s.ineffective)
            .filter(|b| b.permanent || water <= crate::hydraulic::crest(b))
            .collect();
        let open = |x| {
            left_limit.is_none_or(|left| x >= left)
                && right_limit.is_none_or(|right| x <= right)
                && !blocks.iter().any(|b| b.left < x && x < b.right)
        };
        let stage_debris: Vec<_> = debris.iter().map(|d| d.at(water)).collect();
        let debris_edges: Vec<_> = stage_debris
            .iter()
            .flat_map(|d| [d.left, d.right])
            .collect();
        let slice = |x| manning.partition_point(|n| n[0] <= x).saturating_sub(1);
        let mut cuts = Vec::new();
        for pair in self.ground.windows(2) {
            let [[x0, z0], [x1, z1]] = [pair[0], pair[1]];
            if x0 == x1 {
                let ceiling = water.min(roof_left(x0).max(roof_right(x0)));
                if open(x0) {
                    result[slice(x0)][1] += (z0.min(ceiling) - z1.min(ceiling)).abs();
                }
                continue;
            }
            cuts.clear();
            cuts.extend([x0, x1]);
            cuts.extend(debris_edges.iter().copied().filter(|&x| x0 < x && x < x1));
            cuts.extend(levees.into_iter().flatten().filter(|&x| x0 < x && x < x1));
            cuts.extend(
                blocks
                    .iter()
                    .flat_map(|b| [b.left, b.right])
                    .filter(|&x| x0 < x && x < x1),
            );
            cuts.extend(manning.iter().map(|p| p[0]).filter(|&x| x0 < x && x < x1));
            cuts.extend(
                self.closed_pier_tops
                    .iter()
                    .flat_map(|&(left, right)| [left, right])
                    .filter(|&x| x0 < x && x < x1),
            );
            let first = self.roof.partition_point(|p| p[0] <= x0);
            let last = self.roof.partition_point(|p| p[0] < x1);
            cuts.extend(self.roof[first..last].iter().map(|p| p[0]));
            for edge in
                self.roof[first.saturating_sub(1)..(last + 1).min(self.roof.len())].windows(2)
            {
                let [[x_a, z_a], [x_b, z_b]] = [edge[0], edge[1]];
                if z_a.min(z_b) < water && water < z_a.max(z_b) {
                    let at = ip(z_a, x_a, z_b, x_b, water);
                    if x0 < at && at < x1 {
                        cuts.push(at);
                    }
                }
            }
            cuts.sort_unstable_by(f32::total_cmp);
            cuts.dedup();
            for dx in cuts.windows(2) {
                let (left, right) = (dx[0], dx[1]);
                // Rounded elevations can leave a sliver between a pier top
                // and the lid even though the compiled opening closes there.
                if self
                    .closed_pier_tops
                    .iter()
                    .any(|&(start, end)| start <= left && right <= end)
                {
                    continue;
                }
                let g = [ip(x0, z0, x1, z1, left), ip(x0, z0, x1, z1, right)];
                let lid = [roof_right(left), roof_left(right)];
                let midpoint = (left + right) * 0.5;
                if !open(midpoint) {
                    continue;
                }
                let roof_mid = 0.5 * (lid[0] + lid[1]);
                let covered = roof_mid < water || lid == [water; 2];
                let s = slice(midpoint);
                let [area, perimeter, width] =
                    opening_panel(right - left, g, lid.map(|z| z.min(water)), covered);
                result[s][0] += area;
                result[s][1] += perimeter;
                result[s][2] += width;
                if !stage_debris.is_empty() {
                    let bands = debris_bands(&stage_debris, midpoint);
                    let reduction = debris_reduction(
                        right - left,
                        g,
                        lid.map(|z| z.min(water)),
                        covered,
                        &bands,
                    );
                    result[s][0] -= reduction[0];
                    result[s][1] += reduction[1];
                    result[s][2] -= reduction[2];
                }
            }
        }
        let mut sides = debris_edges;
        sides.sort_by(f32::total_cmp);
        sides.dedup();
        for x in sides {
            if x <= self.ground[0][0] || x >= self.ground[self.ground.len() - 1][0] || !open(x) {
                continue;
            }
            let bed = ground_at_x(x);
            let roof = roof_left(x).min(roof_right(x)).min(water);
            let left = debris_bands(&stage_debris, x.next_down());
            let right = debris_bands(&stage_debris, x.next_up());
            for (inside, outside, station) in [(&left, &right, x.next_down()), (&right, &left, x)] {
                for [lo, hi] in inside {
                    let lo = lo.max(bed);
                    let hi = hi.min(roof);
                    if lo < hi {
                        let shared = outside
                            .iter()
                            .map(|[a, b]| (hi.min(*b) - lo.max(*a)).max(0.0))
                            .sum::<f32>();
                        result[slice(station)][1] += (hi - lo - shared).max(0.0);
                    }
                }
            }
        }
        // Add wetted vertical segments of the lid/pier-cap profile bounded below by ground.
        for edge in self.roof.windows(2) {
            let [[x0, z0], [x1, z1]] = [edge[0], edge[1]];
            if x0 == x1 && z0 != z1 && open(x0) {
                let g = ground_at_x(x0);
                let lo = z0.min(z1).max(g);
                let hi = z0.max(z1).min(water);
                if hi > lo {
                    let slot = if x0 == self.ground[self.ground.len() - 1][0] {
                        x0.next_down()
                    } else {
                        x0
                    };
                    result[slice(slot)][1] += hi - lo;
                }
            }
        }

        let [left, right] = [self.ground[0], self.ground[self.ground.len() - 1]];
        if section.is_some_and(|s| !s.walls_above_both_ends) || water >= left[1].max(right[1]) {
            let last = self.roof.len() - 1;
            for ([x, z], end, inside) in [(left, 0, 1), (right, last, last - 1)] {
                // A lid edge that reaches the bed already contributed its
                // vertical wetted perimeter in the profile pass above.
                if !open(x)
                    || ((self.explicit_lid_end_walls
                        || section.is_some_and(|s| !s.walls_above_both_ends))
                        && self.roof[end] == [x, z]
                        && self.roof[inside][0] == x)
                {
                    continue;
                }
                let slot = if x == right[0] { x.next_down() } else { x };
                let r_end = if x == right[0] {
                    roof_left(x)
                } else {
                    roof_right(x)
                };
                result[slice(slot)][1] += (water.min(r_end) - z).max(0.0);
            }
        }
        for (station, right) in [(left_limit, false), (right_limit, true)] {
            if let Some(x) = station {
                let inward = if right { x.next_down() } else { x.next_up() };
                if open(inward) && left[0] < x && x < self.ground[self.ground.len() - 1][0] {
                    let roof = if right { roof_left(x) } else { roof_right(x) };
                    result[slice(inward)][1] += (water.min(roof) - ground_at_x(x)).max(0.0);
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct FloatingDebris {
    pub left: f32,
    pub right: f32,
    pub height: f32,
    pub top: f32,
}

#[derive(Clone, Copy)]
struct DebrisAtStage {
    left: f32,
    right: f32,
    bottom: f32,
    top: f32,
}

impl FloatingDebris {
    fn at(&self, stage: f32) -> DebrisAtStage {
        let top = self.top.min(stage);
        DebrisAtStage {
            left: self.left,
            right: self.right,
            bottom: top - self.height,
            top,
        }
    }
}

fn debris_bands(debris: &[DebrisAtStage], station: f32) -> Vec<[f32; 2]> {
    let mut bands: Vec<_> = debris
        .iter()
        .filter(|d| d.left <= station && station < d.right)
        .map(|d| [d.bottom, d.top])
        .collect();
    bands.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut union: Vec<[f32; 2]> = Vec::new();
    for [bottom, top] in bands {
        if let Some(last) = union.last_mut()
            && bottom <= last[1]
        {
            last[1] = last[1].max(top);
        } else {
            union.push([bottom, top]);
        }
    }
    union
}

fn debris_reduction(
    width: f32,
    ground: [f32; 2],
    ceiling: [f32; 2],
    covered: bool,
    bands: &[[f32; 2]],
) -> [f32; 3] {
    let mut reduction = [0.0; 3];
    for &[bottom, top] in bands {
        let mut cuts = vec![0.0, 1.0];
        for [a, b] in [ground, ceiling] {
            for z in [bottom, top] {
                if a.min(b) < z && z < a.max(b) {
                    cuts.push((z - a) / (b - a));
                }
            }
        }
        cuts.sort_by(f32::total_cmp);
        cuts.dedup();
        for w in cuts.windows(2) {
            let part = width * (w[1] - w[0]);
            let g = [w[0], w[1]].map(|t| ground[0] + (ground[1] - ground[0]) * t);
            let c = [w[0], w[1]].map(|t| ceiling[0] + (ceiling[1] - ceiling[0]) * t);
            let [area, _, _] =
                opening_panel(part, g.map(|z| z.max(bottom)), c.map(|z| z.min(top)), false);
            if area <= 0.0 {
                continue;
            }
            reduction[0] += area;
            let gm = (g[0] + g[1]) * 0.5;
            let cm = (c[0] + c[1]) * 0.5;
            let length = |profile: [f32; 2]| part.hypot(profile[1] - profile[0]);
            reduction[1] += if bottom > gm { part } else { -length(g) };
            if top < cm {
                reduction[1] += part;
            } else if covered {
                reduction[1] -= length(c);
            } else {
                reduction[2] += part;
            }
        }
    }
    reduction
}

/// Measure the wetted part of one span after splitting at the waterline, roof
/// and roughness changes. The ground and ceiling are both linear in the span.
fn opening_panel(width: f32, ground: [f32; 2], ceiling: [f32; 2], covered: bool) -> [f32; 3] {
    let [d0, d1] = [ceiling[0] - ground[0], ceiling[1] - ground[1]];
    if d0 <= 0.0 && d1 <= 0.0 {
        return [0.0; 3];
    }
    let mut fraction = 1.0;
    if d0 < 0.0 || d1 < 0.0 {
        fraction = d0.max(d1) / (d0 - d1).abs();
    }
    let wet_width = width * fraction;
    let area = ((d0.max(0.0) + d1.max(0.0)) * wet_width) * 0.5;
    let length = |rise: f32| {
        let wet_rise = rise * fraction;
        (wet_width * wet_width + wet_rise * wet_rise).sqrt()
    };
    let mut perimeter = length(ground[1] - ground[0]);
    if covered {
        perimeter += length(ceiling[1] - ceiling[0]);
    }
    [area, perimeter, if covered { 0.0 } else { wet_width }]
}

/// Wet trapezoid of one straight segment: area, perimeter and width.
fn wet_segment(x1: f32, z1: f32, x2: f32, z2: f32, water: f32) -> (f32, f32, f32) {
    let (a, b) = (water - z1, water - z2);
    let width = x2 - x1;
    if a <= 0.0 && b <= 0.0 {
        return (0.0, 0.0, 0.0);
    }
    if a >= 0.0 && b >= 0.0 {
        let dz = z2 - z1;
        return (
            (a + b) * width * 0.5,
            (width * width + dz * dz).sqrt(),
            width,
        );
    }
    let x = x1 + (water - z1) * (x2 - x1) / (z2 - z1);
    let (w, depth, dz) = if a > 0.0 {
        (x - x1, a, a)
    } else {
        (x2 - x, b, b)
    };
    ((depth + 0.0) * w * 0.5, (w * w + dz * dz).sqrt(), w)
}

fn sloped_three_profile_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        std::env::var_os("B1_SLOPED_THREE_PROFILE").is_some_and(|value| value == "1")
    })
}

impl FaceAbove {
    pub fn new(
        tall: Section,
        openings: Vec<(f32, f32)>,
        low: f32,
        high: f32,
        crest: Vec<super::pressure::Span>,
    ) -> Self {
        let zone_banks = tall.banks;
        Self::with_banks(tall, openings, low, high, crest, zone_banks)
    }

    pub(super) fn with_banks(
        tall: Section,
        openings: Vec<(f32, f32)>,
        low: f32,
        high: f32,
        crest: Vec<super::pressure::Span>,
        zone_banks: [f32; 2],
    ) -> Self {
        // Bank cuts split the face integration without adding authored roughness rows.
        let mut manning_slices = tall.manning.clone();
        let mut bank_cuts = Vec::new();
        for bank in zone_banks {
            let i = manning_slices.partition_point(|m| m[0] < bank);
            if i > 0 && !manning_slices.iter().any(|m| (m[0] - bank).abs() < 1e-6) {
                manning_slices.insert(i, [bank, manning_slices[i - 1][1]]);
                bank_cuts.push(bank);
            }
        }
        let crest_start = crest
            .iter()
            .map(|span| span.crest_left.min(span.crest_right))
            .reduce(f32::min)
            .unwrap_or(high)
            + 0.01;
        let crest_profile = Self::crest_section(&tall, &crest, zone_banks);
        Self {
            tall,
            openings,
            low,
            high,
            crest_start,
            crest,
            crest_profile,
            zone_banks,
            bank_cuts,
            stage_ineffectives: false,
            manning_slices,
            roofed: None,
            debris: Vec::new(),
            opening_controls: false,
        }
    }

    pub(super) fn with_roadway_levees(mut self, levees: [Option<crate::Levee>; 2]) -> Self {
        if let [first, .., last] = self.crest_profile.points.as_slice() {
            self.crest_profile.levees = levees.map(|entry| {
                entry.filter(|l| {
                    l.elevation.is_finite() && first[0] <= l.station && l.station <= last[0]
                })
            });
        }
        self
    }

    pub(super) fn with_stage_ineffectives(mut self, enabled: bool) -> Self {
        self.stage_ineffectives = enabled;
        self
    }

    pub(super) fn with_roof(
        mut self,
        ground: &Section,
        roof: Option<Vec<[f32; 2]>>,
        pier_caps: bool,
    ) -> Self {
        self.roofed = roof.filter(|r| r.len() >= 2).map(|roof| RoofProfile {
            ground: ground.points.clone(),
            roof,
            pier_caps,
            explicit_lid_end_walls: false,
            closed_pier_tops: Vec::new(),
        });
        self
    }

    pub(super) fn with_opening_controls(mut self, approach: &Section) -> Self {
        let [first, .., last] = self.tall.points.as_slice() else {
            return self;
        };
        self.opening_controls = self.tall.levees.iter().any(Option::is_some)
            || !approach.obstructions.is_empty()
            || approach.pilot.is_some()
            || self
                .tall
                .ineffective
                .iter()
                .any(|b| first[0] < b.right && b.left < last[0]);
        self
    }

    pub(super) fn with_debris(mut self, debris: Vec<FloatingDebris>) -> Self {
        self.debris = debris;
        self
    }

    pub(super) fn with_compiled_roof_edges(
        mut self,
        closed_pier_tops: Option<&[(f32, f32)]>,
    ) -> Self {
        if let (Some(roof), Some(closed_pier_tops)) = (&mut self.roofed, closed_pier_tops) {
            roof.explicit_lid_end_walls = true;
            roof.closed_pier_tops = closed_pier_tops.to_vec();
        }
        self
    }

    pub(super) fn has_pier_caps(&self) -> bool {
        self.roofed.as_ref().is_some_and(|roof| roof.pier_caps)
    }

    pub(super) fn is_roofed(&self) -> bool {
        self.roofed.is_some()
    }

    pub(super) fn has_compound_roof(&self) -> bool {
        self.roofed.as_ref().is_some_and(|roof| {
            let [first, .., last] = roof.roof.as_slice() else {
                return false;
            };
            roof.pier_caps || roof.roof.iter().any(|p| first[0] < p[0] && p[0] < last[0])
        })
    }

    pub(super) fn is_single_sloped_opening(&self) -> bool {
        self.openings.len() == 1 && self.roofed.as_ref().is_some_and(|roof| !roof.pier_caps)
    }

    fn lid_start(&self) -> f32 {
        self.lid_start_with_mode(sloped_three_profile_enabled())
    }

    fn lid_start_with_mode(&self, three_profile: bool) -> f32 {
        if !self.debris.is_empty() {
            return f32::NEG_INFINITY;
        }
        match &self.roofed {
            Some(s) if three_profile && !s.pier_caps => {
                s.roof.iter().map(|p| p[1]).fold(self.low, f32::min) + 0.01
            }
            Some(s) => s.roof.iter().map(|p| p[1]).fold(self.low, f32::min),
            None => self.low,
        }
    }

    /// The weir-crest profile as a section record of the face.
    fn crest_section(
        tall: &Section,
        spans: &[super::pressure::Span],
        zone_banks: [f32; 2],
    ) -> Section {
        let mut crest = tall.clone();
        crest.banks = zone_banks;
        crest.points.clear();
        for span in spans {
            if crest.points.last() != Some(&[span.left, span.crest_left]) {
                crest.points.push([span.left, span.crest_left]);
            }
            crest.points.push([span.right, span.crest_right]);
        }
        crest.walls_above_both_ends = false;
        crest.ineffective.clear();
        crest.obstructions.clear();
        crest.levees = [None, None];
        crest
    }

    /// The prepared ground and crest profiles of `row`.
    fn prepared(&self) -> anyhow::Result<(PreparedSection<'_>, PreparedSection<'_>)> {
        Ok((
            PreparedSection::with_cuts(&self.tall, &self.bank_cuts)?,
            PreparedSection::new(&self.crest_profile)?,
        ))
    }

    /// Per-subsection area and conveyance and the total top width at
    /// `water` >= the low chord. `ground_perimeter` is the ground profile's
    /// perimeter per slice at the low chord. `prepared` holds the tall
    /// ground and the crest profile (`FaceAbove::prepared`).
    fn row(
        &self,
        prepared: &(PreparedSection<'_>, PreparedSection<'_>),
        water: f32,
        ground_perimeter: &[f32],
        blocks_active: bool,
        include_roadway: bool,
        composite_channel: bool,
    ) -> ([f32; 3], [f32; 3], f32) {
        self.row_with_mode(
            prepared,
            water,
            ground_perimeter,
            blocks_active,
            include_roadway,
            composite_channel,
            sloped_three_profile_enabled(),
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn row_with_mode(
        &self,
        prepared: &(PreparedSection<'_>, PreparedSection<'_>),
        water: f32,
        ground_perimeter: &[f32],
        blocks_active: bool,
        include_roadway: bool,
        composite_channel: bool,
        sloped_three_profile: bool,
    ) -> ([f32; 3], [f32; 3], f32) {
        let manning = &self.manning_slices;
        let slices = manning.len();
        let slice_of = |m: f32| manning.partition_point(|n| n[0] <= m).saturating_sub(1);
        // Opt-in sloped-soffit three-profile path updates one shared slice
        // accumulator in native profile and element order (ground add, lid sub/add,
        // crest add) rather than summing each profile separately first.
        let use_shared_three_profile = matches!(&self.roofed, Some(roof) if !roof.pier_caps && sloped_three_profile && self.debris.is_empty());
        let mut g = vec![[0.0f32; 3]; slices];
        let mut l = vec![[0.0f32; 3]; slices];
        let mut c = vec![[0.0f32; 3]; slices];
        let mut shared_has_opening = vec![false; slices];
        if let Some(roof) = &self.roofed
            && !use_shared_three_profile
        {
            let controls = (self.opening_controls || !self.debris.is_empty()).then_some(&self.tall);
            roof.measure_opening(water, manning, &mut g, controls, &self.debris);
        } else if let Some(roof) = &self.roofed {
            // Profile 1 (Ground) + Profile 2 (Sloped Lid) accumulated directly
            // into shared slice accumulator `g` in element order.
            let [left_end, right_end] = [roof.ground[0], roof.ground[roof.ground.len() - 1]];
            let [roof_l, roof_r] = [roof.roof[0][1], roof.roof[roof.roof.len() - 1][1]];
            for edge in prepared.0.wet_edges(water) {
                let s = slice_of((edge.left + edge.right) * 0.5);
                if !edge.ineffective {
                    g[s][0] += edge.effective_area;
                    if edge.effective_area > 0.0 {
                        shared_has_opening[s] = true;
                    }
                }
                g[s][1] += edge.perimeter;
                g[s][2] += edge.right - edge.left;
            }
            // Cap the left abutment wall added unconditionally by `wet_edges(water)`
            // at `roof_l` when end walls are active, or remove it entirely when
            // `walls_above_both_ends` suppresses end walls below the higher abutment.
            let walls_active =
                !self.tall.walls_above_both_ends || water >= left_end[1].max(right_end[1]);
            let sl = slice_of(left_end[0]);
            let raw_left = (water - left_end[1]).max(0.0);
            let want_left = if walls_active {
                (water.min(roof_l) - left_end[1]).max(0.0)
            } else {
                0.0
            };
            if raw_left > want_left {
                g[sl][1] -= raw_left - want_left;
            }
            if walls_active {
                let sr = slice_of(right_end[0].next_down());
                g[sr][1] += (water.min(roof_r) - right_end[1]).max(0.0);
            }
            // Profile 2 (sloped lid): subtract area & width and add perimeter
            // directly into the shared slice accumulator in segment order.
            for seg in roof.roof.windows(2) {
                let [[x0, z0], [x1, z1]] = [seg[0], seg[1]];
                if x0 == x1 {
                    continue;
                }
                let mut left = x0;
                let breaks = manning
                    .iter()
                    .skip(1)
                    .map(|r| r[0])
                    .filter(|&x| x0 < x && x < x1);
                for right in breaks.chain(std::iter::once(x1)) {
                    let zl = ip(x0, z0, x1, z1, left);
                    let zr = ip(x0, z0, x1, z1, right);
                    let (area, perimeter, width) = wet_segment(left, zl, right, zr, water);
                    let slot = slice_of((left + right) * 0.5);
                    accumulate_lid_contribution(&mut g[slot], area, perimeter, width);
                    if area > 0.0 {
                        shared_has_opening[slot] = true;
                    }
                    left = right;
                }
            }
        } else {
            for (s, p) in ground_perimeter.iter().enumerate() {
                g[s][1] = *p;
            }
            // Profile 0: the ground, clipped to the opening, between pier columns.
            // Native sums it per wet run between the columns, as D1 does per
            // subsection (26 of 26 Junction 9.55 rows between the chords).
            let [left_bank, right_bank] = self.tall.banks;
            let [first, last] = [
                self.tall.points[0][0],
                self.tall.points[self.tall.points.len() - 1][0],
            ];
            if manning
                .iter()
                .skip(1)
                .any(|&[x, _]| first < x && x < last && x != left_bank && x != right_bank)
            {
                for edge in prepared.0.wet_edges(water) {
                    let s = slice_of((edge.left + edge.right) * 0.5);
                    if !edge.ineffective {
                        g[s][0] += edge.effective_area;
                    }
                    g[s][2] += edge.right - edge.left;
                }
            } else {
                // Keep native wet-run accumulation when a zone occupies one slice.
                let row = prepared.0.at_unpacked(water);
                for zone in 0..3 {
                    if row[1 + zone] > 0.0 || row[17 + zone] > 0.0 {
                        let station = match zone {
                            0 => first,
                            1 => self.tall.banks[0],
                            _ => self.tall.banks[1],
                        };
                        let s = slice_of(station);
                        g[s][0] += row[1 + zone];
                        g[s][2] += row[17 + zone];
                    }
                }
            }
            // Profile 1: the lid, wet from the low chord on.
            if water >= self.low {
                for &(a, b) in &self.openings {
                    let mut left = a;
                    let breaks = manning
                        .iter()
                        .skip(1)
                        .map(|row| row[0])
                        .filter(|&x| a < x && x < b);
                    for right in breaks.chain(std::iter::once(b)) {
                        let (area, perimeter, _) =
                            wet_segment(left, self.low, right, self.low, water);
                        let slot = slice_of((left + right) * 0.5);
                        l[slot][0] += area;
                        l[slot][1] += if water > self.low {
                            perimeter
                        } else {
                            right - left
                        };
                        l[slot][2] += right - left;
                        left = right;
                    }
                }
            }
        }
        // Profile 2: the weir crest, once water exceeds the lowest crest by 0.01 ft.
        // Its wet segments use the D1 integrator (waterline crossings and
        // the left terminal wall), plus the right terminal wall.
        // In overbank slices with no bridge opening, dry gaps between separate
        // wet runs flush conveyance just like a cross section (`hydraulic.rs`).
        let banks = self.zone_banks;
        let zone_of = |s: usize| {
            let left = manning[s][0];
            usize::from(left >= banks[0]) + usize::from(left >= banks[1])
        };
        let conveyance = |area: f32, perimeter: f32, s: usize| {
            if area > 0.0 && perimeter > 0.0 {
                let radius = area / perimeter;
                area * (crate::power::powf(radius, 2.0 / 3.0) * (1.48592 / manning[s][1]))
            } else {
                0.0
            }
        };
        let mut extra_area = [0.0f32; 3];
        let mut extra_k = [0.0f32; 3];
        let mut extra_width = 0.0f32;
        if include_roadway && water > self.crest_start && !env_flag!("B1_FACE_NO_CREST") {
            let blocks: Vec<(f32, f32)> = self
                .tall
                .ineffective
                .iter()
                .filter(|b| {
                    if self.stage_ineffectives {
                        b.permanent || water <= b.elevation || blocks_active
                    } else {
                        blocks_active && !b.permanent
                    }
                })
                .map(|b| (b.left, b.right))
                .collect();
            let slice_has_opening: Vec<bool> = (0..slices)
                .map(|s| {
                    if use_shared_three_profile {
                        shared_has_opening[s]
                    } else {
                        g[s][0] != 0.0 || l[s][0] != 0.0
                    }
                })
                .collect();
            let mut flush_overbank_slice = |s: usize, acc: &mut [[f32; 3]]| {
                let zone = zone_of(s);
                if zone != 1 && !slice_has_opening[s] && acc[s][0] > 0.0 {
                    extra_area[zone] += acc[s][0];
                    extra_width += acc[s][2];
                    extra_k[zone] += conveyance(acc[s][0], acc[s][1], s);
                    acc[s] = [0.0; 3];
                }
            };
            let crest_target: &mut [[f32; 3]] = if use_shared_three_profile {
                &mut g
            } else {
                &mut c
            };
            for edge in prepared.1.wet_edges(water) {
                let s = slice_of((edge.left + edge.right) * 0.5);
                if edge.gap_before {
                    flush_overbank_slice(s, crest_target);
                }
                let width = edge.right - edge.left;
                let blocked: f32 = blocks
                    .iter()
                    .map(|&(l, r)| (edge.right.min(r) - edge.left.max(l)).max(0.0))
                    .sum();
                let f = if width > 0.0 {
                    ((width - blocked) / width).max(0.0)
                } else {
                    1.0
                };
                accumulate_crest_contribution(
                    &mut crest_target[s],
                    edge.area * f,
                    edge.perimeter * f,
                    width * f,
                );
            }
            if let Some(last) = self.crest.last() {
                let right = self.crest_profile.levees[1]
                    .filter(|levee| water <= levee.elevation)
                    .map_or(last.right, |levee| levee.station.next_down());
                let wall = if self.crest_profile.levees[1].is_some() {
                    prepared.1.right_wall(water)
                } else {
                    (water - last.crest_right).max(0.0)
                };
                crest_target[slice_of(right).min(slices - 1)][1] += wall;
            }
        }
        let area: Vec<f32> = (0..slices)
            .map(|s| {
                if use_shared_three_profile {
                    g[s][0]
                } else {
                    (g[s][0] - l[s][0]) + c[s][0]
                }
            })
            .collect();
        let perimeter: Vec<f32> = (0..slices)
            .map(|s| {
                if use_shared_three_profile {
                    g[s][1]
                } else {
                    (g[s][1] + l[s][1]) + c[s][1]
                }
            })
            .collect();
        let width: Vec<f32> = (0..slices)
            .map(|s| {
                if use_shared_three_profile {
                    g[s][2]
                } else {
                    (g[s][2] - l[s][2]) + c[s][2]
                }
            })
            .collect();
        let mut zone_area = extra_area;
        let mut zone_k = extra_k;
        let mut total_width = extra_width;
        if composite_channel {
            let mut ch_intervals = Vec::new();
            for s in 0..slices {
                let zone = zone_of(s);
                zone_area[zone] += area[s];
                total_width += width[s];
                if zone == 1 {
                    ch_intervals.push((area[s], perimeter[s], manning[s][1]));
                } else {
                    zone_k[zone] += conveyance(area[s], perimeter[s], s);
                }
            }
            zone_k[1] = crate::hydraulic::composite_channel_conveyance(ch_intervals).0;
        } else {
            for s in 0..slices {
                let zone = zone_of(s);
                zone_area[zone] += area[s];
                total_width += width[s];
                zone_k[zone] += conveyance(area[s], perimeter[s], s);
            }
        }
        (zone_area, zone_k, total_width.max(0.0))
    }
}

#[inline]
fn accumulate_lid_contribution(slice: &mut [f32; 3], area: f32, perimeter: f32, width: f32) {
    slice[0] -= area;
    slice[1] += perimeter;
    slice[2] -= width;
}

#[inline]
fn accumulate_crest_contribution(slice: &mut [f32; 3], area: f32, perimeter: f32, width: f32) {
    slice[0] += area;
    slice[1] += perimeter;
    slice[2] += width;
}

/// Exact evaluation of a face record at and above its low chord (the
/// ground, lid and crest profiles of `FaceAbove`), as the native routine integrates
/// them outside the table path.
pub struct FaceExact<'a> {
    face: &'a FaceAbove,
    prepared: (PreparedSection<'a>, PreparedSection<'a>),
    ground_perimeter: Vec<f32>,
    last_slice: Option<usize>,
    end: f32,
    composite_channel: bool,
    /// Rows already evaluated, by stage bits (the evaluation is pure).
    memo: std::cell::RefCell<std::collections::HashMap<u64, ([f32; 3], [f32; 3], f32)>>,
}

impl<'a> FaceExact<'a> {
    pub fn build(section: &Section, face: &'a FaceAbove) -> anyhow::Result<Self> {
        let prepared = face.prepared()?;
        let manning = &face.manning_slices;
        let slice_of = |m: f32| manning.partition_point(|n| n[0] <= m).saturating_sub(1);
        let mut p = vec![0.0f32; manning.len()];
        let edges = prepared.0.wet_edges(face.low);
        let last = edges.last().map(|e| slice_of((e.left + e.right) * 0.5));
        for edge in &edges {
            p[slice_of((edge.left + edge.right) * 0.5)] += edge.perimeter;
        }
        if let Some(last) = last {
            p[last] += prepared.0.right_wall(face.low);
        }
        let composite_channel = crate::hydraulic::has_composite_channel(
            &section.points,
            section.banks,
            &section.manning,
        );
        Ok(Self {
            face,
            prepared,
            ground_perimeter: p,
            last_slice: last,
            end: section.points[section.points.len() - 1][1],
            composite_channel,
            memo: Default::default(),
        })
    }

    pub fn low(&self) -> f32 {
        self.face.lid_start()
    }

    /// Area through the opening when the section table can also carry roadway flow.
    pub(super) fn opening_area(&self, stage: f32) -> Option<f32> {
        if stage < self.low() || stage <= self.face.crest_start {
            return None;
        }
        let (area, _, _) = self.face.row(
            &self.prepared,
            stage,
            &self.ground_perimeter,
            false,
            false,
            self.composite_channel,
        );
        Some((area[1] + area[0]) + area[2])
    }

    /// Evaluate opening properties (ground + lid/pier caps, no roadway crest)
    /// for pier-area table construction.
    pub(super) fn row_without_roadway(&self, stage: f32) -> ([f32; 3], [f32; 3], f32) {
        self.face.row(
            &self.prepared,
            stage,
            &self.ground_perimeter,
            false,
            false,
            self.composite_channel,
        )
    }

    /// Per-subsection area and conveyance and the top width at `stage` >=
    /// the low chord.
    pub fn row(&self, stage: f32) -> ([f32; 3], [f32; 3], f32) {
        self.row_in(stage, false)
    }

    /// `row` on the native routine section copy (`blocks_active`): the ineffective
    /// blocks stay active over the crest.
    pub fn row_in(&self, stage: f32, blocks_active: bool) -> ([f32; 3], [f32; 3], f32) {
        let key = (u64::from(stage.to_bits()) << 1) | u64::from(blocks_active);
        if let Some(row) = self.memo.borrow().get(&key) {
            return *row;
        }
        let row = if self.face.roofed.is_none()
            && stage == self.face.low
            && let Some(last) = self.last_slice
        {
            let mut gp = self.ground_perimeter.clone();
            gp[last] += self.face.low - self.end;
            self.face.row(
                &self.prepared,
                stage,
                &gp,
                blocks_active,
                true,
                self.composite_channel,
            )
        } else {
            self.face.row(
                &self.prepared,
                stage,
                &self.ground_perimeter,
                blocks_active,
                true,
                self.composite_channel,
            )
        };
        self.memo.borrow_mut().insert(key, row);
        row
    }
}

/// One section's table: row elevations and the stored per-subsection values.
#[derive(Clone, Debug)]
pub struct PropertyTable {
    pub z: Vec<f32>,
    /// Area by subsection (left, channel, right).
    pub area: Vec<[f32; 3]>,
    /// Conveyance by subsection.
    pub conveyance: Vec<[f32; 3]>,
    /// Total top width.
    pub width: Vec<f32>,
}

const MAX_ROWS: usize = 100;
const FRACTIONS: [f32; 5] = [0.041666999, 0.166667, 0.333333, 0.5, 0.75];

/// `x + step` (typically ±0.01), falling back to `x ± 0.1` when `x + step == x`
/// at high elevation magnitudes.
fn plus(x: f32, step: f32) -> f32 {
    let y = x + step;
    if y == x { x + step.signum() * 0.1 } else { y }
}

/// Sorted insert that skips an exactly equal value.
fn insert(rows: &mut Vec<f32>, value: f32) {
    if !value.is_finite() || rows.len() >= MAX_ROWS {
        return;
    }
    let i = rows.partition_point(|&r| r < value);
    if rows.get(i) != Some(&value) {
        rows.insert(i, value);
    }
}

/// The ground profile includes an authored pilot invert. The lid's activation
/// and wetted geometry are determined by the lid profile alone.
pub(super) fn profile_invert(section: &Section) -> f32 {
    let bed = section.invert();
    section
        .pilot
        .filter(|p| p.width > 0.0 && p.mann > 0.0)
        .map_or(bed, |p| bed.min(p.invert))
}

/// Row elevations for a section record with bed + 0.01 = `r0`.
pub fn row_elevations(section: &Section, r0: f32, spec: &TableSpec) -> Vec<f32> {
    let top = spec.top;
    let mut rows = Vec::with_capacity(64);
    rows.push(r0);
    let grid: Vec<f32> = (2..=45)
        .map(|j| (j as f32 / 45.0) * (top - r0) + r0)
        .collect();
    let d = grid[0] - r0;
    rows.extend(FRACTIONS.map(|f| d * f + r0));
    rows.extend(grid);
    for &bank in &spec.banks {
        insert(&mut rows, bank);
    }
    // Collect enabled levee crest elevations and non-permanent ineffective
    // elevations strictly within (r0, top), inserting both z and z + 0.01.
    let mut breaks: Vec<f32> = section
        .ineffective
        .iter()
        .filter(|b| !b.permanent)
        .map(|b| b.elevation)
        .chain(
            section
                .levees
                .iter()
                .flatten()
                .map(|l| l.elevation)
                .filter(|z| z.is_finite() && *z > r0 && *z < top),
        )
        .collect();
    breaks.sort_by(f32::total_cmp);
    breaks.dedup();
    for b in breaks {
        insert(&mut rows, b);
        insert(&mut rows, plus(b, 0.01));
    }
    if let Some((low, high)) = spec.chords {
        insert(&mut rows, plus(low, -0.01));
        insert(&mut rows, low);
        insert(&mut rows, plus(low, 0.01));
        insert(&mut rows, high);
        insert(&mut rows, plus(high, 0.01));
    }
    if let Some(ground) = spec.top_ground {
        insert(&mut rows, ground + 1.0);
        insert(&mut rows, ground + 5.0);
    }
    rows
}

impl PropertyTable {
    pub fn build(section: &Section, r0: f32, spec: &TableSpec) -> anyhow::Result<Self> {
        let mut prepared = PreparedSection::new(section)?;
        if section.walls_above_both_ends
            && spec
                .face
                .as_ref()
                .is_some_and(FaceAbove::is_single_sloped_opening)
        {
            prepared = prepared.with_independent_right_wall();
        }
        let z = row_elevations(section, r0, spec);
        let mut area = Vec::with_capacity(z.len());
        let mut conveyance = Vec::with_capacity(z.len());
        let mut width = Vec::with_capacity(z.len());
        let keep = |v: f32| if v >= 1e38 { 0.0 } else { v };
        // Ground perimeter per Manning's n slice at the low chord.
        let mut last_slice = None;
        let ground_perimeter = spec
            .face
            .as_ref()
            .map(|face| -> anyhow::Result<_> {
                let prepared = PreparedSection::with_cuts(section, &face.bank_cuts)?;
                let manning = &face.manning_slices;
                let slice_of = |m: f32| manning.partition_point(|n| n[0] <= m).saturating_sub(1);
                let mut p = vec![0.0f32; manning.len()];
                let edges = prepared.wet_edges(face.low);
                let last = edges.last().map(|e| slice_of((e.left + e.right) * 0.5));
                last_slice = last;
                for edge in &edges {
                    p[slice_of((edge.left + edge.right) * 0.5)] += edge.perimeter;
                }
                if let Some(last) = last {
                    p[last] += prepared.right_wall(face.low);
                }
                Ok(p)
            })
            .transpose()?;
        let face_prepared = spec.face.as_ref().map(FaceAbove::prepared).transpose()?;
        for &stage in &z {
            if let (Some(face), Some(gp), Some(fp)) = (
                spec.face.as_ref(),
                ground_perimeter.as_ref(),
                face_prepared.as_ref(),
            ) && stage >= face.lid_start()
            {
                let mut gp = gp.clone();
                if face.roofed.is_none()
                    && stage == face.low
                    && let Some(last) = last_slice
                {
                    // Observed (Junction 9.55 CSVs): at exactly the low chord
                    // the right end wall is counted once more.
                    let end = section.points[section.points.len() - 1][1];
                    gp[last] += face.low - end;
                }
                let (a, k, w) =
                    face.row(fp, stage, &gp, false, true, prepared.is_composite_channel());
                area.push(a);
                conveyance.push(k);
                width.push(w);
                continue;
            }
            let row = prepared.at_unpacked(stage);
            area.push([row[1], row[2], row[3]].map(keep));
            conveyance.push([row[7], row[8], row[9]].map(keep));
            width.push(keep(row[16]));
        }
        // Face records (with chords): row 0 stores zeros (Junction 9.55,
        // CSVs).
        if spec.chords.is_some() {
            area[0] = [0.0; 3];
            conveyance[0] = [0.0; 3];
            width[0] = 0.0;
        }
        Ok(Self {
            z,
            area,
            conveyance,
            width,
        })
    }

    /// Per-subsection area and conveyance at `stage`, or `None` at or below
    /// row 0 (native then evaluates the geometry exactly).
    pub fn lookup(&self, stage: f32) -> Option<([f32; 3], [f32; 3], f32)> {
        if stage <= self.z[0] {
            return None;
        }
        let i = self.z.partition_point(|&r| r < stage);
        if i < self.z.len() && self.z[i] == stage {
            return Some((self.area[i], self.conveyance[i], self.width[i]));
        }
        // Bracketing rows; above the last row, extrapolate from the last two.
        let i = i.min(self.z.len() - 1);
        let (x1, x2) = (self.z[i - 1], self.z[i]);
        let a = std::array::from_fn(|k| ip(x1, self.area[i - 1][k], x2, self.area[i][k], stage));
        let c = std::array::from_fn(|k| {
            ip(
                x1,
                self.conveyance[i - 1][k],
                x2,
                self.conveyance[i][k],
                stage,
            )
        });
        let w = ip(x1, self.width[i - 1], x2, self.width[i], stage);
        Some((a, c, w))
    }

    /// Table-path hydraulic point, or `None` below row 0.
    pub(super) fn point(&self, stage: f32, flow: f32) -> Option<HydraulicPoint> {
        let (area, conveyance, width) = self.lookup(stage)?;
        HydraulicPoint::from_table(area, conveyance, width, stage, flow).ok()
    }

    /// Total area at `stage` (table path).
    pub fn total_area(&self, stage: f32) -> Option<f32> {
        let (a, _, _) = self.lookup(stage)?;
        Some((a[1] + a[0]) + a[2])
    }
}

/// Native interpolation "ip": ((y2 - y1) (x2 - x)) / (x1 - x2) + y2.
pub fn ip(x1: f32, y1: f32, x2: f32, y2: f32, x: f32) -> f32 {
    if x1 == x2 {
        return (y1 + y2) / 2.0;
    }
    ((y2 - y1) * (x2 - x)) / (x1 - x2) + y2
}

/// Pier area table of one face: 20 rows from the bed to the low
/// chord. Pier area is A(without piers) - A(with piers).
#[derive(Clone, Debug)]
pub struct PierTable {
    pub z: Vec<f32>,
    pub area: Vec<f32>,
}

impl PierTable {
    pub fn build(
        with: &Section,
        without: &Section,
        with_face: Option<&FaceAbove>,
        without_face: Option<&FaceAbove>,
        bed: f32,
        low_chord: f32,
    ) -> anyhow::Result<Self> {
        let with_p = PreparedSection::new(with)?;
        let without_p = PreparedSection::new(without)?;
        let with_exact = with_face.map(|f| FaceExact::build(with, f)).transpose()?;
        let without_exact = without_face
            .map(|f| FaceExact::build(without, f))
            .transpose()?;
        let r0 = bed;
        let mut z = vec![bed];
        let mut area = vec![0.0];
        let eval_opening_area =
            |prep: &PreparedSection<'_>, exact: Option<&FaceExact<'_>>, at: f32| -> f32 {
                // Ground + lid/pier caps without roadway crest once water reaches the lid.
                if let Some(fe) = exact
                    && at >= fe.low()
                {
                    let (a, _, _) = fe.row_without_roadway(at);
                    return (a[1] + a[0]) + a[2];
                }
                let row = prep.at_unpacked(at);
                (row[1] + row[2]) + row[3]
            };
        for j in 1..=19 {
            let stage = (j as f32 / 19.0) * (low_chord - r0) + r0;
            let at = stage.min(low_chord);
            let a = eval_opening_area(&without_p, without_exact.as_ref(), at)
                - eval_opening_area(&with_p, with_exact.as_ref(), at);
            z.push(stage);
            area.push(a);
        }
        Ok(Self { z, area })
    }

    pub fn area_at(&self, stage: f32) -> f32 {
        if stage <= self.z[0] {
            return 0.0;
        }
        let last = self.z.len() - 1;
        if stage >= self.z[last] {
            return self.area[last];
        }
        let i = self.z.partition_point(|&r| r < stage);
        if self.z[i] == stage {
            return self.area[i];
        }
        ip(
            self.z[i - 1],
            self.area[i - 1],
            self.z[i],
            self.area[i],
            stage,
        )
    }
}

#[cfg(test)]
mod sloped_tests {
    use super::*;

    #[test]
    fn sloped_opening_clips_active_ineffective_area_but_keeps_a_released_opening() {
        let mut section = opening_section();
        section.ineffective.push(crate::IneffectiveBlock {
            left: 1.0,
            right: 2.0,
            elevation: 6.0,
            permanent: false,
        });
        assert!(
            FaceAbove::new(section.clone(), vec![(0.0, 10.0)], 4.0, 8.0, vec![])
                .with_opening_controls(&section)
                .opening_controls
        );
        let roof = RoofProfile {
            ground: section.points.clone(),
            roof: vec![[0.0, 4.0], [10.0, 6.0]],
            pier_caps: false,
            explicit_lid_end_walls: false,
            closed_pier_tops: Vec::new(),
        };
        let mut row = [[0.0; 3]];
        roof.measure_opening(5.5, &section.manning, &mut row, Some(&section), &[]);
        assert!((row[0][0] - 45.075).abs() < 0.0001);
        row[0] = [0.0; 3];
        roof.measure_opening(6.5, &section.manning, &mut row, Some(&section), &[]);
        assert_eq!(row[0][0], 50.0);
    }

    #[test]
    fn sloped_opening_measures_only_the_wet_side_of_a_levee() {
        let mut section = opening_section();
        section.levees[0] = Some(crate::Levee {
            station: 3.0,
            elevation: 8.0,
        });
        let roof = RoofProfile {
            ground: section.points.clone(),
            roof: vec![[0.0, 4.0], [10.0, 6.0]],
            pier_caps: false,
            explicit_lid_end_walls: false,
            closed_pier_tops: Vec::new(),
        };
        let mut row = [[0.0; 3]];
        roof.measure_opening(8.0, &section.manning, &mut row, Some(&section), &[]);
        assert!((row[0][0] - 37.1).abs() < 0.0001);
        assert!(
            row_elevations(
                &section,
                0.01,
                &TableSpec {
                    top: 10.0,
                    banks: vec![],
                    chords: None,
                    top_ground: None,
                    face: None,
                }
            )
            .contains(&8.01)
        );
    }

    #[test]
    fn profile_two_wets_an_asymmetric_end_wall_below_the_other_contact() {
        let section = opening_section();
        let roof = RoofProfile {
            ground: vec![[0.0, 1.0], [10.0, 6.0]],
            roof: vec![[0.0, 8.0], [10.0, 9.0]],
            pier_caps: false,
            explicit_lid_end_walls: false,
            closed_pier_tops: Vec::new(),
        };
        let mut row = [[0.0; 3]];
        roof.measure_opening(3.0, &section.manning, &mut row, Some(&section), &[]);
        let wetted_ground = 20.0_f32.sqrt();
        assert!((row[0][1] - (wetted_ground + 2.0)).abs() < 0.0001);
    }

    #[test]
    fn floating_debris_reduces_the_open_area_without_counting_the_pier_twice() {
        let mut section = opening_section();
        section.points = vec![
            [0.0, 80.0],
            [3.0, 80.0],
            [3.0, 100.0],
            [7.0, 100.0],
            [7.0, 80.0],
            [10.0, 80.0],
        ];
        let roof = RoofProfile {
            ground: section.points.clone(),
            roof: vec![[0.0, 100.0], [10.0, 100.0]],
            pier_caps: false,
            explicit_lid_end_walls: false,
            closed_pier_tops: vec![(3.0, 7.0)],
        };
        let debris = [FloatingDebris {
            left: 0.0,
            right: 10.0,
            height: 3.0,
            top: 100.0,
        }];
        for stage in [95.0, 102.0] {
            let mut original = [[0.0; 3]];
            let mut reduced = [[0.0; 3]];
            roof.measure_opening(stage, &section.manning, &mut original, Some(&section), &[]);
            roof.measure_opening(
                stage,
                &section.manning,
                &mut reduced,
                Some(&section),
                &debris,
            );
            assert_eq!(original[0][0] - reduced[0][0], 18.0);
        }
    }

    #[test]
    fn pilot_changes_only_the_ground_invert() {
        let mut section = opening_section();
        section.pilot = Some(crate::Pilot {
            invert: -0.75,
            width: 1.0,
            mann: 0.04,
        });
        let face = FaceAbove::new(section.clone(), vec![(0.0, 10.0)], 4.0, 8.0, vec![]).with_roof(
            &section,
            Some(vec![[0.0, 4.0], [10.0, 6.0]]),
            false,
        );
        assert_eq!(profile_invert(&section), -0.75);
        assert_eq!(face.lid_start_with_mode(false), 4.0);
    }

    #[test]
    fn closure_boundaries_split_an_interior_roof_panel() {
        let roof = RoofProfile {
            ground: vec![[0.0, 0.0], [10.0, 0.0]],
            roof: vec![[0.0, 10.0], [10.0, 10.0]],
            pier_caps: false,
            explicit_lid_end_walls: false,
            closed_pier_tops: vec![(4.0, 6.0)],
        };
        let mut result = [[0.0; 3]];
        roof.measure(1.0, &[[0.0, 0.04]], &mut result);
        assert_eq!(result, [[8.0, 10.0, 8.0]]);
    }

    #[test]
    fn both_row_offsets_grow_when_a_hundredth_rounds_to_zero() {
        let chord = 524_288.0;
        assert_eq!(chord - 0.01, chord);
        assert_eq!(chord + 0.01, chord);
        assert_eq!(plus(chord, -0.01), chord - 0.1);
        assert_eq!(plus(chord, 0.01), chord + 0.1);
    }

    #[test]
    fn a_closed_pier_top_does_not_add_opening_perimeter() {
        let mut roof = RoofProfile {
            ground: vec![
                [0.0, 0.0],
                [2.0, 0.0],
                [2.0, 7.99995],
                [4.0, 6.99995],
                [4.0, 0.0],
                [6.0, 0.0],
            ],
            roof: vec![[0.0, 9.0], [6.0, 6.0]],
            pier_caps: false,
            explicit_lid_end_walls: false,
            closed_pier_tops: Vec::new(),
        };
        let manning = [[0.0, 0.04]];
        let mut open = [[0.0; 3]];
        roof.measure(10.0, &manning, &mut open);
        roof.closed_pier_tops.push((2.0, 4.0));
        let mut closed = [[0.0; 3]];
        roof.measure(10.0, &manning, &mut closed);
        assert!(open[0][0] > closed[0][0]);
        assert!((open[0][1] - closed[0][1] - 2.0 * 5.0_f32.sqrt()).abs() < 1.0e-5);
        assert_eq!(open[0][2], closed[0][2]);
    }

    #[test]
    fn sloped_lid_closures_count_each_wetted_end_wall_once() {
        let mut roof = super::RoofProfile {
            ground: vec![[0.0, 5.0], [10.0, 5.0]],
            roof: vec![[0.0, 5.0], [0.0, 8.0], [10.0, 7.0], [10.0, 5.0]],
            pier_caps: false,
            explicit_lid_end_walls: true,
            closed_pier_tops: Vec::new(),
        };
        let manning = [[0.0, 0.04]];
        let mut row = [[0.0; 3]];
        roof.measure(5.0, &manning, &mut row);
        assert_eq!(row[0], [0.0; 3]);

        roof.measure(6.0, &manning, &mut row);
        assert_eq!(row[0], [10.0, 12.0, 10.0]);

        row[0] = [0.0; 3];
        roof.measure(9.0, &manning, &mut row);
        assert_eq!(row[0], [25.0, 15.0 + 101.0f32.sqrt(), 0.0]);

        roof.roof = vec![[0.0, 8.0], [10.0, 7.0]];
        row[0] = [0.0; 3];
        roof.measure(6.0, &manning, &mut row);
        assert_eq!(row[0], [10.0, 12.0, 10.0]);
    }

    fn opening_section() -> Section {
        Section {
            id: "opening".into(),
            reach: ["River".into(), "Reach".into()],
            rs: "1".into(),
            points: vec![[0.0, 0.0], [10.0, 0.0]],
            banks: [0.0, 10.0],
            manning: vec![[0.0, 0.035]],
            flow_slices: [1; 3],
            levees: [None; 2],
            grid: crate::ElevationGrid {
                start: 0.0,
                increment: 1.0,
                count: 10,
            },
            lengths: [10.0; 3],
            ineffective: Vec::new(),
            obstructions: Vec::new(),
            unsupported: Vec::new(),
            manning_irregular: None,
            pilot: None,
            inline_auxiliary: false,
            lid: None,
            walls_above_both_ends: false,
        }
    }

    fn flat_roadway(right: f32) -> super::super::pressure::Span {
        super::super::pressure::Span {
            left: 0.0,
            right,
            crest_left: 8.0,
            crest_right: 8.0,
        }
    }

    #[test]
    fn face_accepts_twenty_authored_manning_rows_and_an_interior_bank_cut() -> anyhow::Result<()> {
        let mut section = opening_section();
        section.points[1][0] = 20.0;
        section.banks = [9.5, 20.0];
        section.manning = (0..20).map(|station| [station as f32, 0.035]).collect();
        let face = FaceAbove::new(
            section.clone(),
            vec![(0.0, 20.0)],
            4.0,
            8.0,
            vec![flat_roadway(20.0)],
        );
        assert_eq!(face.tall.manning.len(), 20);
        assert_eq!(face.crest_profile.manning.len(), 20);
        assert!(face.bank_cuts.contains(&9.5));
        let (area, _, width) = FaceExact::build(&section, &face)?.row(5.0);
        assert_eq!(area, [38.0, 42.0, 0.0]);
        assert_eq!(width, 0.0);
        Ok(())
    }

    #[test]
    fn flat_opening_ground_and_lid_use_same_manning_slices() -> anyhow::Result<()> {
        let mut section = opening_section();
        section.manning.push([5.0, 0.05]);
        let face = FaceAbove::new(
            section.clone(),
            vec![(0.0, 10.0)],
            4.0,
            8.0,
            vec![flat_roadway(10.0)],
        );
        let (area, conveyance, width) = FaceExact::build(&section, &face)?.row(5.0);
        assert_eq!(area, [0.0, 40.0, 0.0]);
        let k = |n: f32| 20.0 * (crate::power::powf(20.0 / 14.0, 2.0 / 3.0) * (1.48592 / n));
        assert_eq!(conveyance, [0.0, k(0.035) + k(0.05), 0.0]);
        assert_eq!(width, 0.0);
        Ok(())
    }

    #[test]
    fn flat_opening_uses_roughness_at_clipped_left_endpoint() -> anyhow::Result<()> {
        let mut section = opening_section();
        section.points[0][0] = 5.0;
        section.banks = [7.0, 10.0];
        section.manning = vec![[0.0, 0.035], [5.0, 0.05]];
        let face = FaceAbove::new(
            section.clone(),
            vec![(5.0, 10.0)],
            4.0,
            8.0,
            vec![flat_roadway(10.0)],
        );
        let (area, conveyance, width) = FaceExact::build(&section, &face)?.row(5.0);
        assert_eq!(area, [8.0, 12.0, 0.0]);
        assert!(conveyance[0] > 0.0);
        assert_eq!(width, 0.0);
        Ok(())
    }

    #[test]
    fn horizontal_roof_is_covered_at_equality_while_sloped_roof_keeps_free_surface() {
        let mut face = RoofProfile {
            ground: vec![[0.0, 0.0], [10.0, 0.0]],
            roof: vec![[0.0, 4.0], [10.0, 4.0]],
            pier_caps: false,
            explicit_lid_end_walls: false,
            closed_pier_tops: Vec::new(),
        };
        let mut full = [[0.0; 3]];
        face.measure(4.0, &[[0.0, 0.035]], &mut full);
        assert_eq!(full[0], [40.0, 28.0, 0.0]);
        face.roof[1][1] = 6.0;
        let mut partial = [[0.0; 3]];
        face.measure(5.0, &[[0.0, 0.035]], &mut partial);
        assert_eq!(partial[0][2], 5.0);
    }

    #[test]
    fn pressure_opening_excludes_area_above_a_roadway_below_the_low_chord() -> anyhow::Result<()> {
        let section = opening_section();
        let roadway = super::super::pressure::Span {
            left: 0.0,
            right: 10.0,
            crest_left: 2.0,
            crest_right: 2.0,
        };
        let face = FaceAbove::new(section.clone(), vec![(0.0, 10.0)], 4.0, 5.0, vec![roadway]);
        let properties = FaceExact::build(&section, &face)?;

        assert_eq!(properties.opening_area(4.0), Some(40.0));
        let (area, _, _) = properties.row(4.0);
        assert_eq!(area.into_iter().sum::<f32>(), 60.0);
        Ok(())
    }

    #[test]
    fn disconnected_roadway_overbank_runs_use_separate_hydraulic_radii() -> anyhow::Result<()> {
        use super::super::pressure::Span;

        let section = opening_section();
        let crest = vec![
            Span {
                left: -6.0,
                right: -4.0,
                crest_left: 0.0,
                crest_right: 6.0,
            },
            Span {
                left: -4.0,
                right: -3.0,
                crest_left: 6.0,
                crest_right: 6.0,
            },
            Span {
                left: -3.0,
                right: -2.0,
                crest_left: 6.0,
                crest_right: 2.0,
            },
            Span {
                left: -2.0,
                right: -1.0,
                crest_left: 2.0,
                crest_right: 6.0,
            },
            Span {
                left: -1.0,
                right: 10.0,
                crest_left: 6.0,
                crest_right: 6.0,
            },
        ];
        let mut tall = section.clone();
        tall.manning.insert(0, [-6.0, 0.035]);
        let face = FaceAbove::new(tall, vec![(0.0, 10.0)], 2.0, 6.0, crest);
        let rows = FaceExact::build(&section, &face)?;
        let (area, k, _) = rows.row(3.0);
        assert_eq!(area, [1.75, 20.0, 0.0]);
        let conveyance =
            |a: f32, p: f32| a * (crate::power::powf(a / p, 2.0 / 3.0) * (1.48592 / 0.035));
        let expected =
            conveyance(1.5, 3.0 + 10.0f32.sqrt()) + conveyance(0.25, 2.0 * 1.0625f32.sqrt());
        assert_eq!(k[0].to_bits(), expected.to_bits());
        Ok(())
    }

    #[test]
    fn sloped_face_rows_use_explicit_chords_and_no_extra_roof_knot() {
        let section = opening_section();
        let mut face = FaceAbove::new(section.clone(), vec![(0.0, 10.0)], 4.0, 8.0, vec![])
            .with_roof(&section, Some(vec![[0.0, 2.123], [10.0, 4.0]]), false);
        assert!(face.is_single_sloped_opening());
        face.openings.push((11.0, 12.0));
        assert!(!face.is_single_sloped_opening());
        let spec = TableSpec {
            top: 10.0,
            chords: Some((4.0, 6.01)),
            banks: vec![],
            top_ground: None,
            face: Some(face),
        };
        let rows = row_elevations(&section, 0.01, &spec);
        assert!(rows.contains(&4.0) && rows.contains(&6.01));
        assert!(!rows.contains(&2.123));
    }

    #[test]
    fn pier_cap_reduces_area_and_free_surface_only_above_the_stem() {
        let face = RoofProfile {
            ground: vec![
                [0.0, 0.0],
                [3.0, 0.0],
                [3.0, 2.0],
                [5.0, 2.0],
                [5.0, 0.0],
                [8.0, 0.0],
            ],
            roof: vec![
                [0.0, 4.0],
                [2.0, 4.0],
                [3.0, 2.0],
                [5.0, 2.0],
                [6.0, 4.0],
                [8.0, 4.0],
            ],
            pier_caps: true,
            explicit_lid_end_walls: false,
            closed_pier_tops: Vec::new(),
        };
        let mut below = [[0.0; 3]];
        face.measure(1.0, &[[0.0, 0.04]], &mut below);
        assert_eq!(below[0][0], 6.0);
        assert_eq!(below[0][2], 6.0);
        let mut through_cap = [[0.0; 3]];
        face.measure(3.0, &[[0.0, 0.04]], &mut through_cap);
        assert_eq!(through_cap[0][0], 17.5);
        assert_eq!(through_cap[0][2], 5.0);
    }

    #[test]
    fn sloped_soffit_clips_wet_area_and_free_surface() {
        let face = RoofProfile {
            ground: vec![[0.0, 0.0], [4.0, 0.0]],
            roof: vec![[0.0, 2.0], [4.0, 4.0]],
            pier_caps: false,
            explicit_lid_end_walls: false,
            closed_pier_tops: Vec::new(),
        };
        let mut row = [[0.0; 3]];
        face.measure(3.0, &[[0.0, 0.04]], &mut row);
        assert_eq!(row[0][0], 11.0);
        assert!((row[0][1] - (9.0 + 5.0f32.sqrt())).abs() < 2e-6);
        assert_eq!(row[0][2], 2.0);
    }

    #[test]
    fn sloped_soffit_three_profile_integration_and_lid_start_offset() -> anyhow::Result<()> {
        let mut section = opening_section();
        section.points = vec![[0.0, 0.0], [2.0, 0.0], [4.0, 0.0]];
        section.banks = [0.0, 4.0];
        section.manning = vec![[0.0, 0.04]];
        section.walls_above_both_ends = false;
        let face = FaceAbove::new(
            section.clone(),
            vec![(0.0, 4.0)],
            4.0,
            6.0,
            vec![flat_roadway(4.0)],
        )
        .with_roof(&section, Some(vec![[0.0, 2.0], [4.0, 4.0]]), false);
        assert_eq!(face.lid_start_with_mode(true), 2.0_f32 + 0.01_f32);
        let prepared = face.prepared()?;
        let (area, _k, width) =
            face.row_with_mode(&prepared, 3.0, &[0.0], false, false, false, true);
        // Ground A1 = 12.0, Lid A2 = 0.5 * 1.0 * 2.0 = 1.0 -> A = 11.0; width = 4 - 2 = 2.0.
        assert_eq!(area[1], 11.0);
        assert_eq!(width, 2.0);
        // Above both roof endpoints, abutment walls stay capped at roof endpoints (2 and 4).
        let (area_hi, k_hi, width_hi) =
            face.row_with_mode(&prepared, 5.0, &[0.0], false, false, false, true);
        assert_eq!(area_hi[1], 12.0);
        assert_eq!(width_hi, 0.0);
        let expected_wp = 4.0 + 2.0 + 4.0 + (16.0_f32 + 4.0_f32).sqrt();
        let expected_k =
            12.0 * (crate::power::powf(12.0 / expected_wp, 2.0 / 3.0) * (1.48592 / 0.04));
        assert_eq!(k_hi[1].to_bits(), expected_k.to_bits());
        Ok(())
    }

    #[test]
    fn face_above_uses_face_section_composite_flag() -> anyhow::Result<()> {
        let mut section = opening_section();
        section.points = vec![[0.0, 0.0], [5.0, 0.0], [10.0, 0.0]];
        section.banks = [0.0, 10.0];
        section.manning = vec![[0.0, 0.035], [5.0, 0.05]];
        let prepared = PreparedSection::new(&section)?;
        assert!(!prepared.is_composite_channel());

        // Tall profile carries a steep synthetic pier wall at the Manning break;
        // FaceExact must follow the face section's own composite-channel flag so
        // conveyance stays consistent.
        let mut tall = section.clone();
        tall.points = vec![
            [0.0, 0.0],
            [4.5, 0.0],
            [5.0, 1.0e6],
            [5.5, 0.0],
            [10.0, 0.0],
        ];
        assert!(crate::hydraulic::has_composite_channel(
            &tall.points,
            tall.banks,
            &tall.manning
        ));
        let face = FaceAbove::with_banks(
            tall,
            vec![(0.0, 10.0)],
            4.0,
            8.0,
            vec![flat_roadway(10.0)],
            [0.0, 10.0],
        );
        let exact = FaceExact::build(&section, &face)?;
        assert_eq!(exact.composite_channel, prepared.is_composite_channel());
        Ok(())
    }

    #[test]
    fn three_profile_shared_slice_accumulates_crest_terms_sequentially_in_f32() {
        let mut shared = [1024.0_f32, 0.0, 0.0];
        let half_ulp = 1.0_f32 / 16384.0_f32;
        accumulate_crest_contribution(&mut shared, half_ulp, 0.0, 0.0);
        accumulate_crest_contribution(&mut shared, half_ulp, 0.0, 0.0);
        // Sequential f32 addition rounds each 2^-14 tie-to-even back to 1024.0,
        // whereas summing crest terms first adds a full ULP (1024.0001220703125).
        assert_eq!(shared[0].to_bits(), 1024.0_f32.to_bits());
        assert_ne!(
            (1024.0_f32 + (half_ulp + half_ulp)).to_bits(),
            shared[0].to_bits()
        );
    }

    #[test]
    fn stepped_vertical_pier_cap_preserves_open_span_and_adds_sidewall_perimeter() {
        let face = RoofProfile {
            ground: vec![
                [0.0, 0.0],
                [4.5, 0.0],
                [4.5, 8.0],
                [5.5, 8.0],
                [5.5, 0.0],
                [10.0, 0.0],
            ],
            roof: vec![
                [0.0, 10.0],
                [4.0, 10.0],
                [4.0, 8.0],
                [6.0, 8.0],
                [6.0, 10.0],
                [10.0, 10.0],
            ],
            pier_caps: true,
            explicit_lid_end_walls: false,
            closed_pier_tops: Vec::new(),
        };
        let mut row = [[0.0; 3]];
        face.measure(9.0, &[[0.0, 0.04]], &mut row);
        // Open spans [0,4] and [6,10] at depth 9 => 72.0; under-cap shoulders [4,4.5] and [5.5,6] at depth 8 => 8.0.
        assert_eq!(row[0][0], 80.0);
        // Ground wetted (4.5 + 8 + 8 + 4.5 = 25) + cap underside (0.5 + 0.5 = 1)
        // + vertical cap sidewalls at x=4 and x=6 (1 + 1 = 2) + terminal walls (9 + 9 = 18) = 46.
        assert_eq!(row[0][1], 46.0);
        assert_eq!(row[0][2], 8.0);
    }

    #[test]
    fn pier_table_uses_the_compound_lid_without_adding_roadway_flow() -> anyhow::Result<()> {
        let open = opening_section();
        let mut with = open.clone();
        with.points = vec![
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 10.0],
            [6.0, 10.0],
            [6.0, 0.0],
            [10.0, 0.0],
        ];
        let lid = vec![[0.0, 10.0], [2.0, 4.0], [8.0, 4.0], [10.0, 10.0]];
        let span = vec![flat_roadway(10.0)];
        let with_face = FaceAbove::new(
            with.clone(),
            vec![(0.0, 4.0), (6.0, 10.0)],
            10.0,
            8.0,
            span.clone(),
        )
        .with_roof(&with, Some(lid.clone()), false);
        let open_face = FaceAbove::new(open.clone(), vec![(0.0, 10.0)], 10.0, 8.0, span).with_roof(
            &open,
            Some(lid),
            false,
        );
        assert!(with_face.has_compound_roof());
        let table = PierTable::build(&with, &open, Some(&with_face), Some(&open_face), 0.0, 10.0)?;
        assert_eq!(table.area_at(10.0), 8.0);
        Ok(())
    }

    #[test]
    fn pier_table_mode4_includes_widening_pier_cap_area() -> anyhow::Result<()> {
        let mut without = opening_section();
        without.id = "open".into();
        without.points = vec![[0.0, 12.0], [0.0, 0.0], [10.0, 0.0], [10.0, 12.0]];
        without.banks = [0.0, 10.0];
        without.manning = vec![[0.0, 0.04]];
        without.walls_above_both_ends = true;
        let mut with = without.clone();
        with.id = "with_pier".into();
        with.points = vec![
            [0.0, 12.0],
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 8.0],
            [6.0, 8.0],
            [6.0, 0.0],
            [10.0, 0.0],
            [10.0, 12.0],
        ];
        let deck_span = vec![crate::bridge::pressure::Span {
            left: 0.0,
            right: 10.0,
            crest_left: 12.0,
            crest_right: 12.0,
        }];
        let with_face = FaceAbove::new(
            with.clone(),
            vec![(0.0, 4.0), (6.0, 10.0)],
            10.0,
            12.0,
            deck_span.clone(),
        )
        .with_roof(
            &with,
            Some(vec![
                [0.0, 10.0],
                [3.0, 10.0],
                [4.0, 8.0],
                [6.0, 8.0],
                [7.0, 10.0],
                [10.0, 10.0],
            ]),
            true,
        );
        let without_face =
            FaceAbove::new(without.clone(), vec![(0.0, 10.0)], 10.0, 12.0, deck_span);
        let table = PierTable::build(
            &with,
            &without,
            Some(&with_face),
            Some(&without_face),
            0.0,
            10.0,
        )?;
        assert!(
            (table.area_at(9.0) - 18.5).abs() < 0.05,
            "got {}",
            table.area_at(9.0)
        );
        assert!(
            (table.area_at(10.0) - 22.0).abs() < 1e-4,
            "got {}",
            table.area_at(10.0)
        );
        Ok(())
    }

    #[test]
    fn stage_ineffectives_mask_exposed_overbank_crest_until_release() -> anyhow::Result<()> {
        let mut section = opening_section();
        section.id = "crest ineff".into();
        section.points = vec![[0.0, 580.0], [10.0, 560.0], [30.0, 560.0], [40.0, 580.0]];
        section.banks = [10.0, 30.0];
        section.manning = vec![[0.0, 0.04], [10.0, 0.03], [30.0, 0.04]];
        section.ineffective = vec![crate::IneffectiveBlock {
            left: 0.0,
            right: 10.0,
            elevation: 575.0,
            permanent: false,
        }];
        section.walls_above_both_ends = true;
        let crest = vec![
            super::super::pressure::Span {
                left: 0.0,
                right: 10.0,
                crest_left: 565.0,
                crest_right: 565.0,
            },
            super::super::pressure::Span {
                left: 10.0,
                right: 30.0,
                crest_left: 570.0,
                crest_right: 570.0,
            },
        ];
        let base = FaceAbove::with_banks(
            section.clone(),
            vec![(10.0, 30.0)],
            568.0,
            570.0,
            crest,
            [10.0, 30.0],
        );
        let staged = base.clone().with_stage_ineffectives(true);
        let base_rows = FaceExact::build(&section, &base)?;
        let staged_rows = FaceExact::build(&section, &staged)?;
        let (below_base, _, _) = base_rows.row(572.0);
        let (below_staged, _, _) = staged_rows.row(572.0);
        assert!(
            below_staged[0] < below_base[0],
            "stage ineffective should mask left overbank crest below 575 ft: staged={} base={}",
            below_staged[0],
            below_base[0]
        );
        let (above_base, _, _) = base_rows.row(576.0);
        let (above_staged, _, _) = staged_rows.row(576.0);
        assert_eq!(above_staged, above_base);
        Ok(())
    }
}
