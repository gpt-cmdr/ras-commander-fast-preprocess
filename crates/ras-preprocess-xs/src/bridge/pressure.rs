//! Pressure flow, roadway weir flow and their coupled split for the 7.0.2
//! bridge HTAB
//! Every quantity is binary32 and every
//! operation follows the documented order.

const TWICE_GRAVITY: f32 = 64.348;

/// Full-pressure orifice energy:
/// E = ((Q / (Cd A))^2 / 2g) + WS_d.
pub fn orifice_energy(flow: f32, cd: f32, area: f32, tailwater: f32) -> f32 {
    let p = cd * area;
    let x = flow / p;
    let s = x * x;
    s / TWICE_GRAVITY + tailwater
}

/// One stored roadway span: stations and crest elevations at each end.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Span {
    pub left: f32,
    pub right: f32,
    pub crest_left: f32,
    pub crest_right: f32,
}

/// Roadway weir crest shape.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum WeirShape {
    #[default]
    BroadCrested,
    Ogee {
        design_head: f32,
    },
}

/// The roadway of one face.
#[derive(Clone, Debug)]
pub struct Roadway {
    pub spans: Vec<Span>,
    /// Face bank stations for the subsection split.
    pub banks: [f32; 2],
    pub coefficient: f32,
    pub shape: WeirShape,
    /// Set for a culvert roadway: the weir integrates the section
    /// evaluator's intervals of this internal section.
    pub section: Option<WeirSection>,
}

/// A culvert's upstream internal section in the "weir mode" of the section
/// evaluator.
#[derive(Clone, Debug)]
pub struct WeirSection {
    /// The internal-section profile.
    pub points: Vec<[f32; 2]>,
    /// The bounding section's overbank Manning breakpoints: n-table stations
    /// strictly left of the left bank or strictly right of the right bank.
    pub manning_cuts: Vec<f32>,
    /// The bounding section's ineffective-flow blocks.
    pub blocks: Vec<crate::IneffectiveBlock>,
    /// Each permanent block's crest cuts above its crest.
    moved: Vec<Option<[f32; 2]>>,
    levees: [Option<crate::Levee>; 2],
    /// Weir-record word 9, the submergence exponent (3.0 on every traced
    /// culvert); applied when `1 < p < 1e38`.
    pub submergence_power: f32,
}

impl WeirSection {
    pub fn new(
        points: Vec<[f32; 2]>,
        manning: &[[f32; 2]],
        banks: [f32; 2],
        blocks: &[crate::IneffectiveBlock],
        submergence_power: f32,
    ) -> Self {
        let manning_cuts = manning
            .iter()
            .map(|m| m[0])
            .filter(|&x| x < banks[0] || x > banks[1])
            .collect();
        Self::with_cuts(points, manning_cuts, blocks, submergence_power)
    }

    fn with_cuts(
        points: Vec<[f32; 2]>,
        manning_cuts: Vec<f32>,
        blocks: &[crate::IneffectiveBlock],
        submergence_power: f32,
    ) -> Self {
        let moved = blocks
            .iter()
            .map(|b| {
                if b.permanent {
                    crate::hydraulic::crest_cuts(&points, b)
                } else {
                    None
                }
            })
            .collect();
        Self {
            points,
            manning_cuts,
            blocks: blocks.to_vec(),
            moved,
            levees: [None; 2],
            submergence_power,
        }
    }

    pub(super) fn with_levees(mut self, levees: [Option<crate::Levee>; 2]) -> Self {
        if let [first, .., last] = self.points.as_slice() {
            // An authored roadway crest is required to restrict roadway flow.
            // Station-only levees keep their ground-profile treatment.
            self.levees = levees.map(|entry| {
                entry.filter(|l| {
                    l.elevation.is_finite() && first[0] <= l.station && l.station <= last[0]
                })
            });
        }
        self
    }

    /// The weir's intervals at energy `e`: `(left, right,
    /// crest)`, with `crest` the over-crest floor of a permanent block.
    /// Inactive intervals are dropped.
    pub fn intervals(&self, e: f32) -> Vec<(f32, f32, Option<f32>)> {
        self.intervals_with_cutoff(e, None)
    }

    pub fn intervals_with_cutoff(
        &self,
        e: f32,
        released_upto: Option<f32>,
    ) -> Vec<(f32, f32, Option<f32>)> {
        let p = &self.points;
        let [left_limit, right_limit] = self
            .levees
            .map(|entry| entry.filter(|l| e <= l.elevation).map(|l| l.station));
        let mut cuts: Vec<f32> = self.manning_cuts.clone();
        for (block, moved) in self.blocks.iter().zip(&self.moved) {
            let forced_released =
                !block.permanent && released_upto.is_some_and(|c| block.elevation <= c);
            if block.elevation.is_nan() {
                if block.permanent {
                    cuts.extend([block.left, block.right]);
                }
            } else if !forced_released && e <= block.elevation {
                cuts.extend([block.left, block.right]);
            } else if let Some(stations) = moved {
                cuts.extend(stations);
            }
        }
        cuts.sort_by(f32::total_cmp);
        cuts.dedup();
        // with point 2 (`b`) as base.
        let clip = |a: [f32; 2], b: [f32; 2]| ((b[0] - a[0]) * (b[1] - e)) / (a[1] - b[1]) + b[0];
        let mut out = Vec::new();
        for i in 0..p.len().saturating_sub(1) {
            let (a, b) = (p[i], p[i + 1]);
            if !(b[0] > a[0]) || !(a[1] < e || b[1] < e) {
                continue;
            }
            let mut left = a[0];
            let mut right = b[0];
            if !(a[1] < e) {
                // Entering: point 2 is the right, wet end.
                left = if a[1] == e { a[0] } else { clip(a, b) };
            } else if !(b[1] < e) {
                right = if b[1] == e {
                    b[0]
                } else if p[i + 2..].iter().any(|q| q[1] < e) {
                    // Exiting with a later wet point: point 2 is the right, dry end.
                    clip(a, b)
                } else {
                    // The outermost exit: point 2 is the left, wet end.
                    clip(b, a)
                };
            }
            if let Some(limit) = left_limit {
                left = left.max(limit);
            }
            if let Some(limit) = right_limit {
                right = right.min(limit);
            }
            if right < left {
                continue;
            }
            let mut start = left;
            for &x in cuts.iter().filter(|&&x| left < x && x < right) {
                out.push((start, x));
                start = x;
            }
            out.push((start, right));
        }
        out.into_iter()
            .filter_map(|(l, r)| {
                let mid = (l + r) * 0.5;
                match crate::hydraulic::owning_block(&self.blocks, mid) {
                    Some(b) if !b.permanent && released_upto.is_some_and(|c| b.elevation <= c) => {
                        Some((l, r, None))
                    }
                    Some(b) if e <= crate::hydraulic::crest(b) => None,
                    Some(b) if b.permanent => Some((l, r, Some(b.elevation))),
                    _ => Some((l, r, None)),
                }
            })
            .collect()
    }
}

/// Roadway discharge at one energy.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct WeirFlow {
    pub total: f32,
    /// Left, channel and right.
    pub split: [f32; 3],
    /// Q-weighted submergence ratio (result word 12).
    pub submergence: f32,
}

/// Linear submergence-factor knots of the ordinary roadway branch.
const SUBMERGENCE: [(f32, f32); 10] = [
    (0.76, 1.0),
    (0.84, 0.985),
    (0.88, 0.96),
    (0.90, 0.93),
    (0.92, 0.88),
    (0.94, 0.82),
    (0.96, 0.72),
    (0.98, 0.575),
    (0.995, 0.35),
    (1.0, 0.0),
];

/// Native two-point interpolation.
fn ip(x1: f32, y1: f32, x2: f32, y2: f32, x: f32) -> f32 {
    if x1 == x2 {
        return (y1 + y2) / 2.0;
    }
    ((y2 - y1) * (x2 - x)) / (x1 - x2) + y2
}

const OGEE_SUB_X: [f32; 8] = [0.0, 0.052, 0.086, 0.23, 0.34, 0.495, 0.705, 0.85];
const OGEE_SUB_PCT: [f32; 8] = [100.0, 60.0, 40.0, 10.0, 6.0, 3.0, 1.0, 0.0];
const OGEE_HR_X: [f32; 8] = [0.0, 0.04, 0.16, 0.31, 0.61, 1.0, 1.35, 1.6];
const OGEE_HR_Y: [f32; 8] = [0.785, 0.80, 0.84, 0.88, 0.94, 1.0, 1.04, 1.07];

fn ogee_head_multiplier(head: f32, design_head: f32) -> f32 {
    if design_head < 0.01 {
        return 1.0;
    }
    let r = head / design_head;
    if r > 1.6 {
        return 1.07;
    }
    for i in 0..7 {
        if r <= OGEE_HR_X[i + 1] {
            return super::table::ip(
                OGEE_HR_X[i],
                OGEE_HR_Y[i],
                OGEE_HR_X[i + 1],
                OGEE_HR_Y[i + 1],
                r,
            );
        }
    }
    1.07
}

fn submergence_preamble(
    z: f32,
    head: f32,
    receiving_energy: f32,
    receiving_stage: f32,
) -> (f32, f32, f32) {
    let r_e = ((receiving_energy - z) / head).min(1.0);
    let mut r_s_raw = ((receiving_stage - z) / head).min(1.0);
    for threshold in [0.95f32, 0.97, 0.99] {
        if r_e > threshold {
            r_s_raw = ip(threshold, r_s_raw, 1.0, r_e, r_e);
        }
    }
    (r_e, r_s_raw, r_s_raw.clamp(0.0, 1.0))
}

/// Submergence factor, adjusted stage ratio, and Ogee head-ratio multiplier.
fn submergence_for_shape(
    shape: WeirShape,
    z: f32,
    head: f32,
    receiving_energy: f32,
    receiving_stage: f32,
) -> (f32, f32, f32) {
    let (r_e, r_s_raw, r_s) = submergence_preamble(z, head, receiving_energy, receiving_stage);
    match shape {
        WeirShape::BroadCrested => {
            let factor = if r_s < 0.76 {
                1.0
            } else if r_s >= 1.0 || (r_s - 1.0).abs() <= 0.0001 {
                0.0
            } else {
                let i = SUBMERGENCE
                    .windows(2)
                    .position(|w| r_s <= w[1].0)
                    .unwrap_or(SUBMERGENCE.len() - 2);
                let ((x0, f0), (x1, f1)) = (SUBMERGENCE[i], SUBMERGENCE[i + 1]);
                (f1 - f0) * ((r_s - x0) / (x1 - x0)) + f0
            };
            (factor, r_s, 1.0)
        }
        WeirShape::Ogee { design_head } => {
            let energy = z + head;
            let mut x = if r_e > 0.95 {
                1.0 - r_s_raw
            } else {
                (energy - receiving_stage) / head
            };
            x = x.max(0.0001);
            let xc = 0.85f32.min(x);
            let mut pct = 0.0f32;
            for i in 0..7 {
                if xc <= OGEE_SUB_X[i + 1] {
                    let t = (xc - OGEE_SUB_X[i]) / (OGEE_SUB_X[i + 1] - OGEE_SUB_X[i]);
                    pct = OGEE_SUB_PCT[i] - (OGEE_SUB_PCT[i] - OGEE_SUB_PCT[i + 1]) * t;
                    break;
                }
            }
            let s = (100.0 - pct) * 0.01;
            let o = ogee_head_multiplier(head, design_head);
            (s, r_s, o)
        }
    }
}

impl Roadway {
    pub fn with_shape(mut self, shape: WeirShape) -> Self {
        self.shape = shape;
        self
    }

    /// Spans from the face's ground and deck: breaks at the supplied stations,
    /// the deck stations, the ground ends and where the ground crosses the
    /// deck. Crest = max(deck, ground) at each end, preserving vertical steps.
    pub fn build(
        ground: &[[f32; 2]],
        breakpoints: &[[f32; 2]],
        deck: &[[f32; 2]],
        banks: [f32; 2],
        coefficient: f32,
    ) -> Self {
        let (first, last) = (ground[0][0], ground[ground.len() - 1][0]);
        let at_limit = |profile: &[[f32; 2]], x: f32, from_left: bool, clamp_ends: bool| -> f32 {
            if profile.is_empty() {
                return f32::NEG_INFINITY;
            }
            if !clamp_ends {
                let (lo, hi) = (profile[0][0], profile[profile.len() - 1][0]);
                if x < lo || x > hi || (x == lo && from_left) || (x == hi && !from_left) {
                    return f32::NEG_INFINITY;
                }
            }
            if from_left {
                let i = profile.partition_point(|p| p[0] < x);
                match (profile.get(i.wrapping_sub(1)), profile.get(i)) {
                    (_, Some(b)) if b[0] == x => b[1],
                    (Some(a), Some(b)) => {
                        super::geometry::text8(a[1] + (x - a[0]) * (b[1] - a[1]) / (b[0] - a[0]))
                    }
                    (_, Some(b)) => b[1],
                    (Some(a), None) => a[1],
                    (None, None) => f32::NAN,
                }
            } else {
                let i = profile.partition_point(|p| p[0] <= x);
                match (profile.get(i.wrapping_sub(1)), profile.get(i)) {
                    (Some(a), _) if a[0] == x => a[1],
                    (Some(a), Some(b)) => {
                        super::geometry::text8(a[1] + (x - a[0]) * (b[1] - a[1]) / (b[0] - a[0]))
                    }
                    (Some(a), None) => a[1],
                    (None, Some(b)) => b[1],
                    (None, None) => f32::NAN,
                }
            }
        };
        let at = |profile: &[[f32; 2]], x: f32| -> f32 { at_limit(profile, x, true, true) };
        let mut stations: Vec<f32> = breakpoints.iter().map(|p| p[0]).collect();
        stations.extend(deck.iter().map(|p| p[0]));
        stations.push(first);
        stations.push(last);
        // Ground points above the deck, and the crossings of the two.
        for (i, pair) in ground.windows(2).enumerate() {
            let ([x1, z1], [x2, z2]) = (pair[0], pair[1]);
            let d1 = at(deck, x1);
            // A deck crossing can occur at an existing ground vertex.
            // Keep that contact when an adjacent segment contributes ground
            // above the deck. A vertex along a flat crest adds no break.
            let crest_contact = z1 == d1
                && (z2 > at(deck, x2)
                    || i.checked_sub(1).is_some_and(|j| {
                        let [x, z] = ground[j];
                        z > at(deck, x)
                    }));
            if z1 > d1 || crest_contact {
                stations.push(x1);
            }
            if x2 <= x1 {
                continue;
            }
            // Each deck segment over this ground segment, as a straight line
            // (a deck vertex inside the ground segment must not bend it:
            // Bald Eagle 58780).
            for seg in deck.windows(2) {
                let ([a1, b1], [a2, b2]) = (seg[0], seg[1]);
                if a2 <= a1 || a2 < x1 || a1 > x2 {
                    continue;
                }
                let (e1, e2) = if b1 == b2 {
                    (b1, b1)
                } else {
                    let line = |x: f32| b1 + (x - a1) * (b2 - b1) / (a2 - a1);
                    (line(x1), line(x2))
                };
                if (z1 - e1) * (z2 - e2) >= 0.0 {
                    continue;
                }
                let x = if e1 == e2 {
                    // Deck level on this ground segment (flat deck segment).
                    let z = e1.min(z1.max(z2));
                    x1 + (z - z1) * (x2 - x1) / (z2 - z1)
                } else {
                    // Sloped deck: where the two lines meet.
                    x1 + (x2 - x1) * ((e1 - z1) / ((z2 - z1) - (e2 - e1)))
                };
                if x >= a1 && x <= a2 {
                    stations.push(super::geometry::text8(x));
                }
            }
        }
        stations.retain(|x| *x >= first && *x <= last);
        stations.sort_by(f32::total_cmp);
        stations.dedup();
        let crest_right_of =
            |x: f32| at_limit(deck, x, false, false).max(at_limit(ground, x, false, true));
        let crest_left_of =
            |x: f32| at_limit(deck, x, true, false).max(at_limit(ground, x, true, true));
        let spans = stations
            .windows(2)
            .map(|w| Span {
                left: w[0],
                right: w[1],
                crest_left: crest_right_of(w[0]),
                crest_right: crest_left_of(w[1]),
            })
            .collect();
        Self {
            spans,
            banks,
            coefficient,
            shape: WeirShape::BroadCrested,
            section: None,
        }
    }

    /// The automatic discharge range integrates the authored roadway panels.
    /// The lid retains station breaks where the deck profile collapses collinear points.
    pub(super) fn for_range(
        &self,
        ground: &[[f32; 2]],
        deck: &[[f32; 2]],
        lid: &[[f32; 2]],
    ) -> Option<Self> {
        let mut roadway = Self::build(ground, lid, deck, self.banks, self.coefficient);
        roadway.shape = self.shape;
        if roadway.spans == self.spans {
            return None;
        }
        if let Some(section) = &self.section {
            let mut points = Vec::new();
            for span in &roadway.spans {
                if points.last() != Some(&[span.left, span.crest_left]) {
                    points.push([span.left, span.crest_left]);
                }
                points.push([span.right, span.crest_right]);
            }
            roadway.section = Some(
                WeirSection::with_cuts(
                    points,
                    section.manning_cuts.clone(),
                    &section.blocks,
                    section.submergence_power,
                )
                .with_levees(section.levees),
            );
        }
        Some(roadway)
    }

    /// The roadway of a culvert: the weir core receives the upstream
    /// internal section and integrates the section
    /// evaluator's intervals at each energy. `spans` holds the
    /// profile's segments, for the crest range only.
    pub fn from_section(section: WeirSection, banks: [f32; 2], coefficient: f32) -> Self {
        let spans = section
            .points
            .windows(2)
            .filter(|w| w[1][0] > w[0][0])
            .map(|w| Span {
                left: w[0][0],
                right: w[1][0],
                crest_left: w[0][1],
                crest_right: w[1][1],
            })
            .collect();
        Self {
            spans,
            banks,
            coefficient,
            shape: WeirShape::BroadCrested,
            section: Some(section),
        }
    }

    /// The lowest deck elevation where the deck stands above the ground
    /// deck points and ground crossings.
    pub fn deck_low(ground: &[[f32; 2]], deck: &[[f32; 2]]) -> f32 {
        let at = |profile: &[[f32; 2]], x: f32| -> f32 {
            let i = profile.partition_point(|p| p[0] < x);
            match (profile.get(i.wrapping_sub(1)), profile.get(i)) {
                (_, Some(b)) if b[0] == x => b[1],
                (Some(a), Some(b)) => a[1] + (x - a[0]) * (b[1] - a[1]) / (b[0] - a[0]),
                (_, Some(b)) => b[1],
                (Some(a), None) => a[1],
                (None, None) => f32::NAN,
            }
        };
        let (first, last) = (ground[0][0], ground[ground.len() - 1][0]);
        let mut low = f32::INFINITY;
        for p in deck {
            if p[0] >= first && p[0] <= last && p[1] >= at(ground, p[0]) {
                low = low.min(p[1]);
            }
        }
        // Crossings of each ground segment with each deck segment, as two
        // straight lines (Bald Eagle 58780: ground (1765, 578.99) to (2065,
        // 592.62) against the deck (1650, 581.7) to (2000, 581.6) gives
        // 581.650391). The deck line is extended
        // over the ground segment; the crossing must lie on both segments.
        for pair in ground.windows(2) {
            let ([x1, z1], [x2, z2]) = (pair[0], pair[1]);
            if x2 <= x1 {
                continue;
            }
            for seg in deck.windows(2) {
                let ([a1, b1], [a2, b2]) = (seg[0], seg[1]);
                if a2 <= a1 || a2 < x1 || a1 > x2 {
                    continue;
                }
                let line = |x: f32| b1 + (x - a1) * (b2 - b1) / (a2 - a1);
                let (d1, d2) = (line(x1), line(x2));
                if (z1 - d1) * (z2 - d2) < 0.0 {
                    let t = (d1 - z1) / ((z2 - z1) - (d2 - d1));
                    let x = x1 + (x2 - x1) * t;
                    if x >= a1 && x <= a2 {
                        low = low.min(d1 + (d2 - d1) * t);
                    }
                }
            }
        }
        low
    }

    /// Lowest crest elevation.
    pub fn lowest_crest(&self) -> f32 {
        self.spans
            .iter()
            .flat_map(|s| [s.crest_left, s.crest_right])
            .fold(f32::INFINITY, f32::min)
    }

    /// Weir discharge at `energy`, with the receiving (downstream section)
    /// energy and stage.
    pub fn flow(&self, energy: f32, receiving_energy: f32, receiving_stage: f32) -> WeirFlow {
        self.flow_with_cutoff(energy, receiving_energy, receiving_stage, None)
    }

    /// Weir discharge at `energy` with non-permanent ineffective blocks at or
    /// below `released_upto` treated as released.
    pub fn flow_with_cutoff(
        &self,
        energy: f32,
        receiving_energy: f32,
        receiving_stage: f32,
        released_upto: Option<f32>,
    ) -> WeirFlow {
        if let Some(section) = &self.section {
            return self.section_flow(
                section,
                energy,
                receiving_energy,
                receiving_stage,
                released_upto,
            );
        }
        let mut split = [0.0f32; 3];
        let mut weighted = 0.0f32;
        for span in &self.spans {
            let (mut left, mut right) = (span.left, span.right);
            let (mut crest_left, mut crest_right) = (span.crest_left, span.crest_right);
            // The wetted span list at E: a span
            // whose crest rises through E is cut at the station where it
            // reaches E. The cut end's crest
            // is the profile lookup at the cut station (it can differ from
            // E by an ulp), and the length and subsection midpoint are the
            // wetted span's. Junction 9.55: W1 and W0 of the NaN start (89
            // and 88 ft) are bitwise this way (7,829.38965, 5,585.11768).
            let (lo, hi) = (
                span.crest_left.min(span.crest_right),
                span.crest_left.max(span.crest_right),
            );
            if lo < energy && energy < hi {
                let x = super::table::ip(
                    span.crest_left,
                    span.left,
                    span.crest_right,
                    span.right,
                    energy,
                );
                let crest_x =
                    super::table::ip(span.left, span.crest_left, span.right, span.crest_right, x);
                if span.crest_left < span.crest_right {
                    (right, crest_right) = (x, crest_x);
                } else {
                    (left, crest_left) = (x, crest_x);
                }
            }
            let length = right - left;
            let z = (crest_right + crest_left) / 2.0;
            let head = energy - z;
            if !(head > 0.0) {
                continue;
            }
            let (s, r_s, o) =
                submergence_for_shape(self.shape, z, head, receiving_energy, receiving_stage);
            let power = crate::native_powf(head, 1.5);
            let q = power * (((s * self.coefficient) * o) * length);
            let middle = (left + right) / 2.0;
            let zone = if middle < self.banks[0] {
                0
            } else if !(self.banks[1] < middle) {
                1
            } else {
                2
            };
            split[zone] += q;
            weighted += q * r_s;
        }
        let total = (split[1] + split[0]) + split[2];
        WeirFlow {
            total,
            split,
            submergence: if total > 0.001 { weighted / total } else { 0.0 },
        }
    }
}

impl Roadway {
    /// over the weir-mode intervals, with the
    /// native binary32 power for both powers.
    fn section_flow(
        &self,
        section: &WeirSection,
        energy: f32,
        receiving_energy: f32,
        receiving_stage: f32,
        released_upto: Option<f32>,
    ) -> WeirFlow {
        use crate::hydraulic::bed_at;
        let mut split = [0.0f32; 3];
        let mut weighted = 0.0f32;
        let p = section.submergence_power;
        for (left, right, crest) in section.intervals_with_cutoff(energy, released_upto) {
            let mut zl = bed_at(&section.points, left, true);
            let mut zr = bed_at(&section.points, right, false);
            if let Some(c) = crest {
                zl = zl.max(c);
                zr = zr.max(c);
            }
            let length = right - left;
            let z = (zr + zl) / 2.0;
            let head = energy - z;
            if !(head > 0.0) {
                continue;
            }
            let (mut s, r_s, o) =
                submergence_for_shape(self.shape, z, head, receiving_energy, receiving_stage);
            if 1.0 < p && p < 1e38 {
                s = crate::power::powf(s, p);
            }
            let q = crate::power::powf(head, 1.5) * (((s * self.coefficient) * o) * length);
            let middle = (left + right) / 2.0;
            let zone = if middle < self.banks[0] {
                0
            } else if !(self.banks[1] < middle) {
                1
            } else {
                2
            };
            split[zone] += q;
            weighted += q * r_s;
        }
        let total = (split[1] + split[0]) + split[2];
        WeirFlow {
            total,
            split,
            submergence: if total > 0.001 { weighted / total } else { 0.0 },
        }
    }
}

/// Per-call face selection: 2 upstream face only, 3 downstream
/// face only, 0 the lesser per call. `weir(face, E)` is the total at a face
/// (face 0 upstream, 1 downstream).
pub fn select_face(high_d4: f32, top: f32, mut weir: impl FnMut(usize, f32) -> f32) -> u8 {
    let (mut a, mut b) = (false, false);
    let range = (top - high_d4) + 1.0;
    for j in 0..=10 {
        let e = if j == 0 {
            high_d4 + 0.1
        } else {
            ((j as f32) / 10.0) * range + high_d4
        };
        let (q2, q3) = (weir(0, e), weir(1, e));
        let t = if j == 0 { 0.001 } else { q2.min(q3) * 0.001 };
        if !((q2 - q3).abs() <= t.abs()) {
            if q2 < q3 {
                a = true;
            }
            if q3 < q2 {
                b = true;
            }
        }
    }
    if b { (1 - u8::from(a)) * 3 } else { 2 }
}

/// Scheduler constants.
#[derive(Clone, Copy, Debug)]
pub struct SplitControl {
    pub tol: f32,
    pub flow_tol: f32,
    pub cap: u32,
}

/// One trial of the coupled split, for comparison with traces.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SplitTrial {
    /// Opening discharge, its energy and the weir Q (NaN when not computed).
    Opening { flow: f32, energy: f32, weir: f32 },
    /// Trial energy, the weir Q, and the opening energy at Q - weir (NaN
    /// when not computed).
    Energy {
        energy: f32,
        weir: f32,
        opening_energy: f32,
    },
}

#[derive(Clone, Debug)]
pub struct Split {
    pub converged: bool,
    /// Common energy.
    pub energy: f32,
    pub opening: f32,
    pub weir: WeirFlow,
    pub trials: Vec<SplitTrial>,
    /// Bounds after each trial: (QL, QU, EL, EU).
    pub bounds: Vec<[f32; 4]>,
}

fn keep_min(bound: f32, candidate: f32) -> f32 {
    if bound <= candidate { bound } else { candidate }
}

fn keep_max(bound: f32, candidate: f32) -> f32 {
    if bound >= candidate { bound } else { candidate }
}

fn near(a: f32, b: f32, t: f32) -> bool {
    (a - b).abs() <= t.abs()
}

struct State {
    ql: f32,
    qu: f32,
    el: f32,
    eu: f32,
    su: u32,
    sl: u32,
    eu_streak: u32,
    el_streak: u32,
    fu: bool,
    fl: bool,
}

/// Optional split bounds from an ineffective-flow break.
/// The flow bound is the total discharge less the roadway discharge.
#[derive(Clone, Copy, Debug, Default)]
pub struct SplitInit {
    pub ql: Option<f32>,
    pub qu: Option<f32>,
    pub el: Option<f32>,
    pub eu: Option<f32>,
}

impl SplitInit {
    /// Tighten a fresh split bracket at a single roadway break elevation.
    #[cfg(test)]
    pub(super) fn at_roadway_break(opening: f32, break_energy: f32, opening_energy: f32) -> Self {
        let mut init = Self::default();
        init.tighten_at_break(opening, break_energy, opening_energy);
        init
    }

    /// Cumulatively tighten the split bracket using the opening flow evaluated
    /// at the roadway discharge corresponding to a break elevation.
    pub(super) fn tighten_at_break(
        &mut self,
        opening: f32,
        break_energy: f32,
        opening_energy: f32,
    ) {
        if opening_energy <= break_energy {
            self.ql = Some(self.ql.map_or(opening, |v| v.max(opening)));
            self.el = Some(self.el.map_or(opening_energy, |v| v.max(opening_energy)));
            self.eu = Some(
                self.eu
                    .map_or(break_energy + 0.05, |v| v.min(break_energy + 0.05)),
            );
        } else {
            self.qu = Some(self.qu.map_or(opening, |v| v.min(opening)));
            self.el = Some(
                self.el
                    .map_or(break_energy - 0.05, |v| v.max(break_energy - 0.05)),
            );
            self.eu = Some(self.eu.map_or(opening_energy, |v| v.min(opening_energy)));
        }
    }
}

/// Opening-Q trial. Returns true when accepted.
#[allow(clippy::too_many_arguments)]
fn opening_trial(
    s: &mut State,
    split: &mut Split,
    qo: f32,
    flow: f32,
    tol: f32,
    half: f32,
    base_tol: f32,
    flow_tol: f32,
    face_high: f32,
    opening: &mut dyn FnMut(f32) -> f32,
    weir: &mut dyn FnMut(f32) -> WeirFlow,
) -> bool {
    let e_o = opening(qo);
    if e_o <= face_high || (5.0 * base_tol) + e_o <= s.el {
        s.ql = qo;
        s.su = 0;
        s.sl += 1;
        split.trials.push(SplitTrial::Opening {
            flow: qo,
            energy: e_o,
            weir: f32::NAN,
        });
        return false;
    }
    if !(e_o - base_tol * 5.0 < s.eu) {
        s.qu = qo;
        s.sl = 0;
        s.su += 1;
        split.trials.push(SplitTrial::Opening {
            flow: qo,
            energy: e_o,
            weir: f32::NAN,
        });
        return false;
    }
    let w = weir(e_o);
    split.trials.push(SplitTrial::Opening {
        flow: qo,
        energy: e_o,
        weir: w.total,
    });
    let total = qo + w.total;
    let residual = (1.0 - total / flow).abs();
    let accept = residual <= flow_tol
        || ((s.el <= half + e_o || s.fu)
            && s.eu - s.el <= tol
            && (e_o - half <= s.eu || s.fl)
            && residual <= 20.0 * flow_tol);
    if !accept {
        if total > flow {
            s.su += 1;
            s.qu = qo;
            s.sl = 0;
            if e_o <= s.eu {
                s.eu = e_o;
                s.fu = true;
            }
        } else {
            s.sl += 1;
            s.ql = qo;
            s.su = 0;
            if s.el <= e_o {
                s.el = e_o;
                s.fl = true;
            }
        }
        return false;
    }
    // Mass-balanced retry.
    let (mut energy, mut q_open, mut w_kept) = (e_o, qo, w);
    let retry = flow - w.total;
    if 0.0 < retry && retry < flow {
        let e2 = opening(retry);
        let w2 = weir(e2);
        let r2 = (1.0 - (retry + w2.total) / flow).abs();
        if r2 <= residual && near(e2, e_o, 0.05) {
            (energy, q_open, w_kept) = (e2, retry, w2);
        } else {
            let _ = opening(qo);
            w_kept = weir(e_o);
        }
    }
    split.converged = true;
    split.energy = energy;
    split.opening = q_open;
    split.weir = w_kept;
    true
}

/// The coupled pressure plus weir split: bracket
/// preparatory trials and the scheduler.
/// `opening(Q)` is the opening energy at an opening discharge and `weir(E)`
/// the roadway flow. `upper` is the stored pressure-only energy at the full
/// discharge, `lower` the lower energy bound, `face_high` section-array
/// field A and `warm` the saved split of the previous pressure solve.
#[allow(clippy::too_many_arguments)]
pub fn pressure_weir_split(
    flow: f32,
    upper: f32,
    lower: f32,
    face_high: f32,
    control: SplitControl,
    warm: Option<(f32, f32)>,
    init: SplitInit,
    mut opening: impl FnMut(f32) -> f32,
    mut weir: impl FnMut(f32) -> WeirFlow,
) -> Split {
    let mut split = Split {
        converged: false,
        energy: f32::NAN,
        opening: f32::NAN,
        weir: WeirFlow::default(),
        trials: Vec::new(),
        bounds: Vec::new(),
    };
    let mut s = State {
        ql: 0.0,
        qu: flow,
        el: lower,
        eu: upper,
        su: 0,
        sl: 0,
        eu_streak: 0,
        el_streak: 0,
        fu: false,
        fl: false,
    };
    if let Some(ql) = init.ql {
        s.ql = ql;
    }
    if let Some(qu) = init.qu {
        s.qu = qu;
    }
    if let Some(el) = init.el {
        s.el = keep_max(s.el, el);
    }
    if let Some(eu) = init.eu {
        s.eu = keep_min(s.eu, eu);
    }
    let base_tol = control.tol;
    let mut tol = base_tol;
    let mut half = tol / 2.0;

    // Preparatory trials.
    let saved = warm
        .filter(|(o, w)| near(o + w, flow, 0.5 * flow))
        .map(|(o, w)| ((o / (o + w)) * flow, o + w))
        .filter(|&(qo, _)| s.ql < qo && qo < s.qu);
    // The saved split can seed the first trial over a wider range than it
    // can limit the second trial.
    let limit_step = saved.is_some_and(|(_, total)| near(total, flow, 0.2 * flow));
    let mut qo = saved.map_or_else(|| (s.qu + s.ql) * 0.5, |(qo, _)| qo);
    for trial in 0..2 {
        let done = opening_trial(
            &mut s,
            &mut split,
            qo,
            flow,
            tol,
            half,
            base_tol,
            control.flow_tol,
            face_high,
            &mut opening,
            &mut weir,
        );
        split.bounds.push([s.ql, s.qu, s.el, s.eu]);
        if done {
            return split;
        }
        if trial == 0 {
            let mid = (s.qu + s.ql) / 2.0;
            // Limit the step only when the first trial established an energy bound.
            qo = if limit_step && s.fl {
                keep_min((s.qu - qo) * 0.1 + qo, mid)
            } else if limit_step && s.fu {
                keep_max(qo - (qo - s.ql) * 0.1, mid)
            } else {
                mid
            };
        }
    }

    // Scheduler.
    s.su = 0;
    s.sl = 0;
    s.eu_streak = 0;
    s.el_streak = 0;
    s.fu = false;
    s.fl = false;
    let mut k: u32 = 0;
    loop {
        k += 1;
        let kf = k as f32;
        if k - 1 < 4 || (kf / 2.0).fract() == 0.0 {
            let qo = if k == 1 || (kf / 4.0).fract() == 0.0 {
                (s.qu + s.ql) / 2.0
            } else {
                let (wu, wl) = match (s.su, s.sl) {
                    (1, _) => (0.35f32, 0.65f32),
                    (2, _) => (0.2, 0.8),
                    (u, _) if u >= 3 => (0.1, 0.9),
                    (_, 1) => (0.65, 0.35),
                    (_, 2) => (0.8, 0.2),
                    (_, l) if l >= 3 => (0.9, 0.1),
                    _ => (0.5, 0.5),
                };
                s.ql * wl + s.qu * wu
            };
            let done = opening_trial(
                &mut s,
                &mut split,
                qo,
                flow,
                tol,
                half,
                base_tol,
                control.flow_tol,
                face_high,
                &mut opening,
                &mut weir,
            );
            split.bounds.push([s.ql, s.qu, s.el, s.eu]);
            if done {
                return split;
            }
        } else {
            let (wl, wu) = match (s.eu_streak, s.el_streak) {
                (u, _) if u >= 2 => (0.8f32, 0.2f32),
                (1, _) => (0.65, 0.35),
                (0, 1) => (0.35, 0.65),
                (0, l) if l >= 2 => (0.2, 0.8),
                _ => (0.5, 0.5),
            };
            let e = s.el * wl + s.eu * wu;
            let w = weir(e);
            let r = flow - w.total;
            let exceeds_roadway_limit = w.total >= flow - s.ql;
            if exceeds_roadway_limit || r <= 0.0 || r <= s.ql {
                s.eu = keep_min(s.eu, e + 0.05);
                // The two discharge checks use different subtractions. Near
                // the bound they can classify the same trial differently.
                if exceeds_roadway_limit {
                    s.eu_streak += 1;
                    s.el_streak = 0;
                } else {
                    s.el_streak += 1;
                    s.eu_streak = 0;
                }
                split.trials.push(SplitTrial::Energy {
                    energy: e,
                    weir: w.total,
                    opening_energy: f32::NAN,
                });
            } else if r >= s.qu {
                s.el = keep_max(s.el, e - 0.05);
                s.eu_streak += 1;
                s.el_streak = 0;
                split.trials.push(SplitTrial::Energy {
                    energy: e,
                    weir: w.total,
                    opening_energy: f32::NAN,
                });
            } else {
                let e_o = opening(r);
                split.trials.push(SplitTrial::Energy {
                    energy: e,
                    weir: w.total,
                    opening_energy: e_o,
                });
                if (e_o - e).abs() <= tol {
                    split.bounds.push([s.ql, s.qu, s.el, s.eu]);
                    split.converged = true;
                    split.energy = e;
                    split.opening = r;
                    split.weir = w;
                    return split;
                }
                if e_o > s.eu {
                    s.eu_streak += 1;
                    s.el_streak = 0;
                }
                if e_o < s.el {
                    s.eu_streak = 0;
                    s.el_streak += 1;
                }
                if e < e_o {
                    s.eu = keep_min(s.eu, e_o);
                    s.el = keep_max(s.el, e - 0.05);
                    s.qu = keep_min(s.qu, r);
                } else {
                    s.eu = keep_min(s.eu, e + 0.05);
                    s.el = keep_max(s.el, e_o);
                    s.ql = keep_max(s.ql, r);
                }
            }
            split.bounds.push([s.ql, s.qu, s.el, s.eu]);
        }
        if k >= control.cap {
            // Post-cap fallback: up to 3 weighted opening trials, straddle check
            // around e_o +/- tol, and linear weir rescaling to match flow - qo.
            let (mut ql, mut qu) = (s.ql, s.qu);
            let (mut best_q, mut best_e, mut best_w) = (0.0f32, f32::NAN, WeirFlow::default());
            let mut last_over = false;
            for attempt in 0..3 {
                let (wl, wu) = match (attempt, last_over) {
                    (0, _) => (0.5f32, 0.5f32),
                    (1, true) => (0.7, 0.3),
                    (1, false) => (0.3, 0.7),
                    (_, true) => (0.8, 0.2),
                    (_, false) => (0.2, 0.8),
                };
                let qo = ql * wl + qu * wu;
                let e_o = opening(qo);
                let w = weir(e_o);
                split.trials.push(SplitTrial::Opening {
                    flow: qo,
                    energy: e_o,
                    weir: w.total,
                });
                let total = qo + w.total;
                best_q = qo;
                best_e = e_o;
                best_w = w;
                let w_lo = weir(e_o - tol).total;
                let w_hi = weir(e_o + tol).total;
                if (qo + w_lo <= flow && flow <= qo + w_hi)
                    || (1.0 - total / flow).abs() <= 20.0 * control.flow_tol
                {
                    break;
                }
                last_over = total > flow;
                if last_over {
                    qu = qo;
                } else {
                    ql = qo;
                }
            }
            if best_w.total > 0.0 {
                let scale = (flow - best_q).max(0.0) / best_w.total;
                best_w.total *= scale;
                for q in &mut best_w.split {
                    *q *= scale;
                }
            }
            split.converged = true;
            split.energy = best_e;
            split.opening = best_q;
            split.weir = best_w;
            return split;
        }
        if k + 5 >= control.cap {
            tol = 2.0 * base_tol;
        }
        if k + 2 >= control.cap {
            tol = 3.0 * base_tol;
        }
        half = tol / 2.0;
    }
}

/// The root finder, subcritical
/// regime: the stage whose energy is within 0.01 of `target`.
///
/// `entry` is the stage held by the shared result record at entry (the
/// first trial unless it is at or above the target or below critical;
/// `f32::INFINITY` when nothing ran before). `hv_target` is the velocity
/// head at the target used as a stage, `critical` the critical stage and
/// energy of the record in use, `preset` the wrapper's bracket and
/// `energy(z)` the section energy. Returns the stage, its energy and the
/// trials, or `None` when the critical energy is above the target or the
/// iteration fails.
pub fn energy_root(
    target: f32,
    entry: f32,
    hv_target: f32,
    critical: (f32, f32),
    preset: Option<(f32, f32)>,
    mut energy: impl FnMut(f32) -> f32,
) -> Option<(f32, f32, Vec<f32>)> {
    let (z_c, e_c) = critical;
    let d = if target > 130.0 {
        target - 100.0
    } else if target.abs() < 50.0 {
        -100.0
    } else {
        0.0
    };
    let residual = |e: f32| ((e - d) / (target - d)) - 1.0;
    let (mut lo, mut hi) = preset.unwrap_or((-3.4e38, 3.4e38));
    if e_c > target {
        return None;
    }
    lo = lo.max(z_c);
    let mut t0 = entry;
    if target <= t0 || t0 < z_c {
        t0 = target - hv_target;
    }
    t0 = t0.max(z_c);
    let e0 = energy(t0);
    let mut trials = vec![t0];
    // The start only sets one end of the bracket: never tests it
    // against the tolerance
    // `B1_ROOT_ACCEPT_START` restores the old early accept.
    if env_flag!("B1_ROOT_ACCEPT_START") && (e0 - target).abs() < 0.01 {
        return Some((t0, e0, trials));
    }
    let (e_lo, e_hi, mut r_lo, mut r_hi);
    if e0 <= target {
        lo = lo.max(t0);
        hi = hi.min(target);
        let e = energy(hi);
        (e_lo, e_hi) = (e0, e);
        (r_lo, r_hi) = (residual(e0), residual(e));
    } else {
        lo = lo.max(z_c);
        hi = hi.min(t0);
        (e_lo, e_hi) = (e_c, e0);
        (r_lo, r_hi) = (residual(e_c), residual(e0));
    }
    let mut x = ip(e_lo, lo, e_hi, hi, target);
    for _ in 0..100 {
        let e = energy(x);
        trials.push(x);
        if (e - target).abs() < 0.01 {
            return Some((x, e, trials));
        }
        let r = residual(e);
        if r <= 0.0 {
            lo = lo.max(x);
            r_lo = r;
        } else {
            hi = hi.min(x);
            r_hi = r;
        }
        x = if r.abs() > 0.5 {
            (hi + lo) / 2.0
        } else {
            hi - ((hi - lo) * (r_hi / (r_hi - r_lo)))
        };
    }
    None
}

/// Upstream stage from a common energy without break intervals.
pub fn stage_from_energy(
    target: f32,
    table_hv: f32,
    critical: (f32, f32),
    exact: impl FnMut(f32) -> f32,
) -> Option<(f32, f32, Vec<f32>)> {
    energy_root(target, f32::INFINITY, table_hv, critical, None, exact)
}

/// The culvert (C1) root finder: the pre-round-6 bridge iteration with an
/// explicit energy tolerance. With
/// `accept_first_above` false, the first trial is accepted only when its
/// energy is not above the target.
pub fn stage_from_energy_within(
    target: f32,
    table_hv: f32,
    critical: (f32, f32),
    tolerance: f32,
    accept_first_above: bool,
    mut exact: impl FnMut(f32) -> f32,
) -> Option<(f32, f32, Vec<f32>)> {
    let (z_crit, e_crit) = critical;
    let mut trials = Vec::new();
    let mut z1 = target - table_hv;
    if z1 < z_crit {
        z1 = z_crit;
    }
    let e1 = exact(z1);
    trials.push(z1);
    if (e1 - target).abs() < tolerance && (accept_first_above || e1 <= target) {
        return Some((z1, e1, trials));
    }
    let base = if target > 130.0 { target - 100.0 } else { 0.0 };
    let residual = |e: f32| ((e - base) / (target - base)) - 1.0;
    // Subcritical branch: the bracket [z_crit, z1] when E(z1) is above.
    let (mut lo, mut hi) = if e1 > target {
        ((z_crit, residual(e_crit)), (z1, residual(e1)))
    } else {
        return None;
    };
    let mut z = ip(e_crit, z_crit, e1, z1, target);
    for _ in 0..100 {
        let e = exact(z);
        trials.push(z);
        if (e - target).abs() < tolerance {
            return Some((z, e, trials));
        }
        let r = residual(e);
        if r > 0.0 {
            hi = (z, r);
        } else {
            lo = (z, r);
        }
        z = if r.abs() > 0.5 {
            (lo.0 + hi.0) / 2.0
        } else {
            hi.0 - ((hi.0 - lo.0) * (hi.1 / (hi.1 - lo.1)))
        };
    }
    None
}

#[cfg(test)]
mod tests {
    #[test]
    fn roadway_break_tightens_the_opening_and_energy_bounds() {
        let below = super::SplitInit::at_roadway_break(500.0, 15.0, 14.0);
        assert_eq!((below.ql, below.qu), (Some(500.0), None));
        assert_eq!((below.el, below.eu), (Some(14.0), Some(15.05)));

        let above = super::SplitInit::at_roadway_break(500.0, 15.0, 16.0);
        assert_eq!((above.ql, above.qu), (None, Some(500.0)));
        assert_eq!((above.el, above.eu), (Some(14.95), Some(16.0)));
    }

    use super::*;

    #[test]
    fn automatic_range_retains_authored_panels() {
        let ground = [[0.0, 10.0], [20.0, 6.0], [80.0, 6.0], [100.0, 10.0]];
        let deck = [[0.0, 8.0], [100.0, 8.0]];
        let lid = [[0.0, 5.0], [30.0, 5.0], [30.0, 7.0], [100.0, 7.0]];
        let roughness = [[0.0, 0.03], [30.0, 0.04], [50.0, 0.035]];
        let road = Roadway::build(&ground, &roughness, &deck, [30.0, 50.0], 2.6);
        let seed = road.for_range(&ground, &deck, &lid).unwrap();
        assert_eq!(
            seed.spans
                .iter()
                .map(|span| [span.left, span.right])
                .collect::<Vec<_>>(),
            [[0.0, 10.0], [10.0, 30.0], [30.0, 90.0], [90.0, 100.0]],
        );
        assert!(seed.for_range(&ground, &deck, &lid).is_none());
    }

    /// Beaver downstream face spans with the native crossing station.
    fn beaver() -> Roadway {
        let st = [
            0.0f32, 89.0, 450.0, 647.0, 824.0, 1309.0, 1813.89905, 1824.0,
        ];
        Roadway {
            spans: st
                .windows(2)
                .enumerate()
                .map(|(i, w)| Span {
                    left: w[0],
                    right: w[1],
                    crest_left: 216.93,
                    crest_right: if i == 6 { 217.1 } else { 216.93 },
                })
                .collect(),
            banks: [450.0, 647.0],
            coefficient: 2.6,
            shape: WeirShape::BroadCrested,
            section: None,
        }
    }

    const ED: f32 = 220.01123;
    const WD: f32 = 217.328003;

    /// The deck crossings, through `build`.
    #[test]
    fn roadway_text_round_trip() {
        use super::super::geometry::text8;
        for (computed, native) in [
            (1813.89929f32, 1813.89905f32),
            (4.96008301, 4.96008301),
            (1847.62, 1847.62),
            (114.355398, 114.3554),
            (379.937592, 379.937592),
            (114.2517, 114.251701),
            (380.041291, 380.04129),
        ] {
            assert_eq!(text8(computed).to_bits(), native.to_bits(), "{computed}");
        }
        let ground = [[1723.0f32, 215.4], [1824.0, 217.1]];
        let deck = [[1723.0f32, 216.93], [1824.0, 216.93]];
        let road = Roadway::build(&ground, &[], &deck, [0.0, 0.0], 2.6);
        assert_eq!(road.spans[0].right.to_bits(), 1813.89905f32.to_bits());
    }

    #[test]
    fn roadway_keeps_rising_and_falling_deck_end_steps() {
        let rising = Roadway::build(
            &[[0.0, 60.0], [1500.0, 69.87482], [2000.0, 70.0]],
            &[],
            &[[1500.0, 70.0], [2000.0, 75.0]],
            [0.0, 2000.0],
            2.6,
        );
        assert_eq!(rising.spans[0].right, 1500.0);
        assert_eq!(rising.spans[0].crest_right, 69.87482);
        assert_eq!(rising.spans[1].crest_left, 70.0);

        let falling = Roadway::build(
            &[[0.0, 80.0], [1200.0, 82.99425], [1400.0, 82.0]],
            &[],
            &[[0.0, 84.0], [1200.0, 84.0]],
            [0.0, 1400.0],
            2.6,
        );
        assert_eq!(falling.spans[0].right, 1200.0);
        assert_eq!(falling.spans[0].crest_right, 84.0);
        assert_eq!(falling.spans[1].crest_left, 82.99425);
    }

    #[test]
    fn levee_limits_the_wetted_roadway_through_its_crest() {
        let section = WeirSection::new(vec![[0.0, 1.0], [10.0, 1.0]], &[], [0.0, 10.0], &[], 1.0)
            .with_levees([
                Some(crate::Levee {
                    station: 3.0,
                    elevation: 5.0,
                }),
                None,
            ]);
        assert_eq!(section.intervals(5.0), [(3.0, 10.0, None)]);
        assert_eq!(section.intervals(5.0_f32.next_up()), [(0.0, 10.0, None)]);
    }

    #[test]
    fn ogee_roadway_applies_the_head_multiplier_to_discharge() {
        let ground = [[0.0, 0.0], [10.0, 0.0]];
        let deck = [[0.0, 100.0], [10.0, 100.0]];
        let road = Roadway::build(&ground, &[], &deck, [0.0, 10.0], 3.0);
        let ogee = road
            .clone()
            .with_shape(WeirShape::Ogee { design_head: 5.0 });
        let near_design = ogee.flow(105.0, 99.0, 99.0);
        assert_eq!(near_design, road.flow(105.0, 99.0, 99.0));
        let high = ogee.flow(108.0, 99.0, 99.0);
        assert!((high.total / road.flow(108.0, 99.0, 99.0).total - 1.07).abs() < 0.00001);
    }

    #[test]
    fn roadway_keeps_ground_contact_at_a_vertex() {
        let ground = [[0.0, 9.0], [1.0, 5.0], [2.0, 5.0], [4.0, 3.0]];
        let deck = [[0.0, 5.0], [4.0, 5.0]];
        let road = Roadway::build(&ground, &[], &deck, [0.0, 4.0], 2.6);
        assert_eq!(road.spans.len(), 2);
        assert_eq!(road.spans[0].right, 1.0);
        assert_eq!(road.spans[0].crest_right, 5.0);
        assert_eq!(road.spans[1].left, 1.0);
    }

    /// Bald Eagle 58780 upstream face: the deck
    /// (1650, 581.7)-(2000, 581.6) crosses the upstream section's ground
    /// segment (1765, 578.99)-(2065, 592.62) at 581.650391; the deck vertex
    /// at 2000 inside that ground segment must not bend the deck line.
    #[test]
    fn deck_low_sloped_deck_crossing() {
        let ground = [[1500.0f32, 585.0], [1765.0, 578.99], [2065.0, 592.62]];
        let deck = [[1650.0f32, 581.7], [2000.0, 581.6], [2100.0, 595.0]];
        assert_eq!(
            Roadway::deck_low(&ground, &deck).to_bits(),
            581.650391f32.to_bits()
        );
    }

    #[test]
    fn orifice_bitwise() {
        for (q, e) in [
            (50_000.0f32, 248.285995f32),
            (25_000.0, 225.067505),
            (12_500.0, 219.262878),
            (18_750.0, 221.681473),
            (14_687.5, 219.999344),
            (17_328.125, 221.046234),
            (16_007.8125, 220.50119),
            (16_866.0156, 220.850555),
            (16_471.8711, 220.687836),
            (16_239.8418, 220.593857),
            (16_298.8125, 220.617615),
        ] {
            assert_eq!(
                orifice_energy(q, 0.7, 1600.36157, WD).to_bits(),
                e.to_bits(),
                "Q {q}"
            );
        }
    }

    #[test]
    fn weir_bitwise() {
        let road = beaver();
        for (e, q) in [
            (221.681473f32, 49_110.8359f32),
            (220.62674, 33_701.1875),
            (225.067505, 110_077.367),
            (221.843567, 51_645.4766),
            (221.046234, 39_598.1875),
            (220.50119, 31_998.793),
            (220.773712, 35_731.0938),
            (220.850555, 36_808.0625),
            (220.614075, 33_528.1289),
            (220.593857, 33_252.4766),
            (220.617325, 33_572.5156),
            (219.999344, 0.0),
        ] {
            assert_eq!(road.flow(e, ED, WD).total.to_bits(), q.to_bits(), "E {e}");
        }
        let w = road.flow(221.681473, ED, WD);
        assert_eq!(
            w.split.map(f32::to_bits),
            [12_117.9531f32, 5_304.96973, 31_687.9121].map(f32::to_bits)
        );
    }

    #[test]
    fn sluice_update_weights_the_trial_depth_before_the_discharge_correction() {
        let stage = next_sluice_stage(20.0, 10.0, 0.653, 1.2);
        assert_eq!(stage.to_bits(), 0x41d7_1092);
    }

    #[test]
    fn automatic_sluice_coefficient_uses_the_stage_ratio() {
        let s = Sluice {
            coefficient_area: f32::NAN,
            reference: 70.0,
            opening_top: 80.0,
            bed: 68.0,
            low_chord: 80.0,
            critical: 76.0,
        };
        assert_eq!(inlet_discharge_coefficient(1.05), 0.27);
        assert_eq!(inlet_discharge_coefficient(1.078), 0.338);
        assert_eq!(inlet_discharge_coefficient(1.7), 0.5);
        let coefficient = inlet_discharge_coefficient(1.2);
        let area = 200.0;
        let stage = 82.0;
        let hv = 1.25;
        let fixed = Sluice {
            coefficient_area: area * coefficient,
            ..s
        };
        assert_eq!(
            inlet_flow(&s, stage, hv, Some(area)),
            sluice_flow(&fixed, stage, hv)
        );
    }

    #[test]
    fn range_roadway_preserves_blocks_with_extra_lid_panels() {
        let ground = [[0.0, 0.0], [10.0, 0.0]];
        let deck = [[0.0, 2.0], [10.0, 2.0]];
        let lid = [[0.0, 1.0], [6.0, 1.0], [10.0, 1.0]];
        let banks = [0.0, 10.0];
        let blocks = [crate::IneffectiveBlock {
            left: 0.0,
            right: 4.0,
            elevation: 4.0,
            permanent: false,
        }];
        let roadway = Roadway::from_section(
            WeirSection::new(deck.to_vec(), &[], banks, &blocks, 1.0),
            banks,
            1.0,
        );
        let range = roadway.for_range(&ground, &deck, &lid).unwrap();
        let section = range.section.as_ref().unwrap();
        assert_eq!(
            section.intervals(3.0),
            [(4.0, 6.0, None), (6.0, 10.0, None)]
        );
        assert_eq!(range.flow(3.0, 0.0, 0.0).total, 6.0);
    }

    #[test]
    fn first_warm_trial_stays_strictly_inside_initialized_flow_bracket() {
        for (warm, expected) in [
            (20.0, 50.0),
            (25.0, 50.0),
            (40.0, 40.0),
            (75.0, 50.0),
            (80.0, 50.0),
        ] {
            let split = pressure_weir_split(
                100.0,
                100.0,
                0.0,
                0.0,
                SplitControl {
                    tol: 0.01,
                    flow_tol: 0.001,
                    cap: 0,
                },
                Some((warm, 100.0 - warm)),
                SplitInit {
                    ql: Some(25.0),
                    qu: Some(75.0),
                    ..SplitInit::default()
                },
                |_| 50.0,
                |_| WeirFlow::default(),
            );
            let SplitTrial::Opening { flow, .. } = split.trials[0] else {
                panic!("expected first opening trial");
            };
            assert_eq!(flow, expected);
        }
    }

    #[test]
    fn scheduler_limits_the_second_trial_only_for_a_close_saved_split() {
        for (warm, energy, weir_flow, expected) in [
            ((40.0, 40.0), 50.0, 0.0, 55.0),
            ((25.0, 25.0), 50.0, 0.0, 75.0),
            ((40.0, 40.0), 0.0, 0.0, 75.0),
            ((40.0, 40.0), 50.0, 60.0, 45.0),
        ] {
            let split = pressure_weir_split(
                100.0,
                100.0,
                0.0,
                0.0,
                SplitControl {
                    tol: 0.01,
                    flow_tol: 0.001,
                    cap: 0,
                },
                Some(warm),
                SplitInit::default(),
                |_| energy,
                |_| WeirFlow {
                    total: weir_flow,
                    ..WeirFlow::default()
                },
            );
            let SplitTrial::Opening { flow, .. } = split.trials[1] else {
                panic!("expected two opening trials");
            };
            assert_eq!(flow, expected, "saved split {warm:?}, energy {energy}");
        }
    }

    /// The Qmax window of the range search: two preparatory trials and nine
    /// scheduler trials, converging on the ninth.
    #[test]
    fn scheduler_qmax_window() {
        let road = beaver();
        let split = pressure_weir_split(
            50_000.0,
            248.285995,
            ED + 0.01,
            216.93,
            SplitControl {
                tol: 0.01,
                flow_tol: 0.001,
                cap: 20,
            },
            None,
            SplitInit::default(),
            |q| orifice_energy(q, 0.7, 1600.36157, WD),
            |e| road.flow(e, ED, WD),
        );
        assert!(split.converged);
        assert_eq!(split.energy.to_bits(), 220.62674f32.to_bits());
        assert_eq!(split.opening.to_bits(), 16_298.8125f32.to_bits());
        assert_eq!(split.weir.total.to_bits(), 33_701.1875f32.to_bits());
        assert_eq!(split.trials.len(), 11);
        let bounds_after_7 = split.bounds[8];
        assert_eq!(bounds_after_7[2].to_bits(), 220.564072f32.to_bits());
        assert_eq!(bounds_after_7[3].to_bits(), 220.687836f32.to_bits());
    }
}

/// Sluice-gate inputs.
#[derive(Clone, Copy, Debug)]
pub struct Sluice {
    /// Coefficient times the first face's open area.
    pub coefficient_area: f32,
    /// Elevation reference run field B.
    pub reference: f32,
    /// First face's full-opening elevation run field C.
    pub opening_top: f32,
    /// Upstream section bed.
    pub bed: f32,
    /// Bridge field D (low chord).
    pub low_chord: f32,
    /// Upstream section's critical stage (critical record 1, word 0).
    pub critical: f32,
}

/// Discharge coefficient as a function of upstream depth divided by the
/// opening depth (the sluice-gate curve in the HEC-RAS Hydraulic Reference
/// Manual). HEC-RAS 7.0.2 clamps the coefficient outside the interpolation
/// interval.
fn inlet_discharge_coefficient(depth_ratio: f32) -> f32 {
    const CURVE: [(f32, f32); 13] = [
        (1.0, 0.1),
        (1.024, 0.2),
        (1.058, 0.3),
        (1.078, 0.338),
        (1.1, 0.37),
        (1.128, 0.4),
        (1.163, 0.425),
        (1.2, 0.443),
        (1.245, 0.46),
        (1.3, 0.474),
        (1.4, 0.485),
        (1.5, 0.494),
        (1.7, 0.5),
    ];
    if depth_ratio <= 1.05 {
        return 0.27;
    }
    if depth_ratio >= 1.7 {
        return 0.5;
    }
    if depth_ratio.is_nan() {
        return f32::NAN;
    }
    let i = CURVE.partition_point(|&(depth, _)| depth < depth_ratio);
    let (x1, y1) = CURVE[i - 1];
    let (x2, y2) = CURVE[i];
    super::table::ip(x1, y1, x2, y2, depth_ratio)
}

/// Sluice discharge at a trial stage: `hv` is the upstream
/// section's velocity head there at the total discharge.
pub fn sluice_flow(s: &Sluice, stage: f32, hv: f32) -> f32 {
    inlet_flow(s, stage, hv, None)
}

fn inlet_flow(s: &Sluice, stage: f32, hv: f32, automatic_area: Option<f32>) -> f32 {
    let d = stage - s.reference;
    let h = s.opening_top - s.reference;
    let radicand = ((d - h / 2.0) + hv) * TWICE_GRAVITY;
    if radicand <= 0.0 {
        return 0.01;
    }
    let coefficient_area = match automatic_area {
        Some(area) => area * inlet_discharge_coefficient(d / h),
        None => s.coefficient_area,
    };
    (f64::from(radicand).powf(0.5) as f32) * coefficient_area
}

/// Result of one B_PR_SL call.
#[derive(Clone, Copy, Debug)]
pub struct SluiceStage {
    /// The returned stage (floor + 0.01 on failure).
    pub stage: f32,
    /// The last evaluated trial stage (its the native routine result gives the energy).
    pub last: f32,
    /// Run field E: the iteration failed.
    pub failed: bool,
}

/// B_PR_SL: the upstream stage that
/// passes `flow` through the sluice. `start` is the native full-pressure
/// energy, `ineffective` the first-trial elevation (the upstream section's
/// highest ineffective elevation on the first call of a solve, its bed
/// afterwards; `None` without ineffective areas). `hv(z)` is the upstream
/// section's velocity head at the total discharge.
pub fn sluice_stage(
    s: &Sluice,
    flow: f32,
    start: f32,
    ineffective: Option<f32>,
    tol: f32,
    flow_tol: f32,
    cap: u32,
    hv: impl FnMut(f32) -> f32,
) -> SluiceStage {
    sluice_stage_with_area(s, flow, start, ineffective, tol, flow_tol, cap, None, hv)
}

// Weight the trial depth before applying the discharge correction.
fn next_sluice_stage(stage: f32, bed: f32, discharge_ratio: f32, weight: f32) -> f32 {
    let weighted_depth = (stage - bed) * weight;
    (1.0 - discharge_ratio * discharge_ratio) * weighted_depth + stage
}

#[allow(clippy::too_many_arguments)]
pub(super) fn sluice_stage_with_area(
    s: &Sluice,
    flow: f32,
    start: f32,
    ineffective: Option<f32>,
    tol: f32,
    flow_tol: f32,
    cap: u32,
    automatic_area: Option<f32>,
    mut hv: impl FnMut(f32) -> f32,
) -> SluiceStage {
    let mut discharge = |stage| inlet_flow(s, stage, hv(stage), automatic_area);
    let bed = s.bed;
    let floor = ((s.opening_top - bed) / 2.0 + bed)
        .max(s.low_chord)
        .max(bed + 0.01)
        .max(s.critical);
    let begin = floor.max(start);
    let (mut z, mut first_flag) = match ineffective {
        Some(e) => {
            let mut z1 = e + 0.01;
            if z1 == e {
                z1 = e + 0.1;
            }
            (z1.max(floor), true)
        }
        None => (begin, false),
    };
    let (mut lo, mut hi) = (s.critical, 3.4e38f32);
    let mut weight = 1.0f32;
    let (mut too_high, mut too_low, mut collided) = (false, false, false);
    let failed = |last: f32| SluiceStage {
        stage: floor + 0.01,
        last,
        failed: true,
    };
    let mut i = 0u32;
    loop {
        i += 1;
        z = z.max(lo);
        let q = discharge(z);
        let r = q / flow;
        if (1.0 - r).abs() <= flow_tol {
            return SluiceStage {
                stage: z,
                last: z,
                failed: false,
            };
        }
        if flow <= q {
            too_high = true;
            hi = z;
        } else {
            too_low = true;
            lo = lo.max(z);
        }
        let mut skip = None;
        if first_flag {
            first_flag = false;
            if too_high && begin < z {
                skip = Some(begin);
            } else if too_low && z < begin {
                skip = Some(begin);
            }
        }
        let mut next = match skip {
            Some(v) => v,
            None => {
                let v = next_sluice_stage(z, bed, r, weight);
                weight += 0.1;
                v
            }
        };
        if i > 50 || (next < floor + 0.01 && collided) {
            return failed(z);
        }
        if next <= floor {
            next = (s.low_chord + 0.01).max(bed + 0.01);
            collided = true;
        }
        if too_high && too_low {
            break;
        }
        z = next;
    }
    let mut k = 0u32;
    loop {
        k += 1;
        z = (lo + hi) / 2.0;
        let q = discharge(z);
        let r = q / flow;
        if (1.0 - r).abs() <= flow_tol || hi - lo <= tol {
            return SluiceStage {
                stage: z,
                last: z,
                failed: false,
            };
        }
        if flow <= q {
            hi = z;
        } else {
            lo = lo.max(z);
        }
        if k >= cap {
            return SluiceStage {
                stage: z,
                last: z,
                failed: true,
            };
        }
    }
}

#[cfg(test)]
mod split_tests {
    use super::{
        Roadway, SplitControl, SplitInit, WeirFlow, WeirSection, WeirShape, pressure_weir_split,
        submergence_for_shape,
    };

    #[test]
    fn split_init_tighten_merges_two_breaks_cumulatively() {
        let mut init = SplitInit::default();
        init.tighten_at_break(400.0, 15.0, 14.5);
        assert_eq!(init.ql, Some(400.0));
        assert_eq!(init.el, Some(14.5));
        assert_eq!(init.eu, Some(15.05));
        init.tighten_at_break(600.0, 16.0, 16.8);
        assert_eq!(init.ql, Some(400.0));
        assert_eq!(init.qu, Some(600.0));
        assert_eq!(init.el, Some(15.95));
        assert_eq!(init.eu, Some(15.05));
    }

    #[test]
    fn weir_section_cutoff_releases_non_permanent_blocks_at_or_below_cutoff() {
        let sec = WeirSection::new(
            vec![[0.0, 12.0], [10.0, 10.0], [20.0, 10.0], [30.0, 12.0]],
            &[[0.0, 0.04]],
            [5.0, 25.0],
            &[crate::IneffectiveBlock {
                left: 0.0,
                right: 10.0,
                elevation: 15.5,
                permanent: false,
            }],
            1.0,
        );
        let active = sec.intervals_with_cutoff(15.0, None);
        let released = sec.intervals_with_cutoff(15.0, Some(15.5));
        let active_len: f32 = active.iter().map(|(l, r, _)| r - l).sum();
        let released_len: f32 = released.iter().map(|(l, r, _)| r - l).sum();
        assert!(released_len > active_len);
    }

    #[test]
    fn rounded_opening_flow_sets_the_next_energy_trial_weights() {
        use super::SplitTrial;

        let split = pressure_weir_split(
            100.0,
            20.0,
            10.0,
            10.0,
            SplitControl {
                tol: 0.01,
                flow_tol: 0.001,
                cap: 7,
            },
            None,
            SplitInit {
                ql: Some(90.0),
                ..SplitInit::default()
            },
            |_| 100.0,
            |_| WeirFlow {
                total: 10.0_f32.next_down(),
                ..WeirFlow::default()
            },
        );
        let SplitTrial::Energy { energy, .. } = split.trials[8] else {
            panic!("expected the second energy trial");
        };
        let [_, _, lower, upper] = split.bounds[7];
        assert_eq!(energy, 0.35 * lower + 0.65 * upper);
    }

    #[test]
    fn post_cap_fallback_rescales_weir_flow_to_mass_balance() {
        let flow = 100.0_f32;
        let split = pressure_weir_split(
            flow,
            20.0,
            10.0,
            10.0,
            SplitControl {
                tol: 0.01,
                flow_tol: 0.0001,
                cap: 1,
            },
            None,
            SplitInit::default(),
            |q| 10.0 + 0.1 * q,
            |e| WeirFlow {
                total: (e - 10.0).max(0.0) * 5.0,
                split: [0.0, (e - 10.0).max(0.0) * 5.0, 0.0],
                submergence: 0.0,
            },
        );
        assert!(split.converged);
        assert!((split.opening + split.weir.total - flow).abs() < 1e-4);
    }

    #[test]
    fn roadway_build_preserves_vertical_deck_end_steps() {
        let ground = [[0.0, 60.0], [1500.0, 69.87482], [2000.0, 70.0]];
        let deck = [[1500.0, 70.0], [2000.0, 75.0]];
        let roadway = Roadway::build(&ground, &[[0.0, 0.04]], &deck, [0.0, 2000.0], 2.6);
        assert_eq!(roadway.spans.len(), 2);
        assert_eq!(roadway.spans[0].right, 1500.0);
        assert_eq!(roadway.spans[0].crest_right, 69.87482);
        assert_eq!(roadway.spans[1].left, 1500.0);
        assert_eq!(roadway.spans[1].crest_left, 70.0);
    }

    #[test]
    fn ogee_submergence_and_head_ratio_tables_match_knots() {
        let shape = WeirShape::Ogee { design_head: 5.0 };
        let (s_free, _, o_design) = submergence_for_shape(shape, 100.0, 5.0, 90.0, 90.0);
        assert_eq!(s_free, 1.0);
        assert_eq!(o_design, 1.0);
        let (_, _, o_hi) = submergence_for_shape(shape, 100.0, 10.0, 90.0, 90.0);
        assert_eq!(o_hi, 1.07);
        let (_, _, o_zero_dh) =
            submergence_for_shape(WeirShape::Ogee { design_head: 0.0 }, 100.0, 5.0, 90.0, 90.0);
        assert_eq!(o_zero_dh, 1.0);
        let (s_mid, _, _) = submergence_for_shape(shape, 100.0, 10.0, 107.7, 107.7);
        assert!((s_mid - 0.90).abs() < 1e-5);
    }
}
