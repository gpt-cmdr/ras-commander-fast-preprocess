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
    manning_slices: Vec<[f32; 2]>,
    roofed: Option<RoofProfile>,
}

#[derive(Clone, Debug)]
struct RoofProfile {
    ground: Vec<[f32; 2]>,
    roof: Vec<[f32; 2]>,
    pier_caps: bool,
}

impl RoofProfile {
    fn measure(&self, water: f32, manning: &[[f32; 2]], result: &mut [[f32; 3]]) {
        let roof = |x| {
            let k = self
                .roof
                .partition_point(|p| p[0] <= x)
                .clamp(1, self.roof.len() - 1);
            let ([a, za], [b, zb]) = (self.roof[k - 1], self.roof[k]);
            ip(a, za, b, zb, x)
        };
        let slice = |x| manning.partition_point(|n| n[0] <= x).saturating_sub(1);
        let mut cuts = Vec::new();
        for pair in self.ground.windows(2) {
            let [[x0, z0], [x1, z1]] = [pair[0], pair[1]];
            if x0 == x1 {
                let ceiling = water.min(roof(x0));
                result[slice(x0)][1] += (z0.min(ceiling) - z1.min(ceiling)).abs();
                continue;
            }
            cuts.clear();
            cuts.extend([x0, x1]);
            cuts.extend(manning.iter().map(|p| p[0]).filter(|&x| x0 < x && x < x1));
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
                let g = [ip(x0, z0, x1, z1, left), ip(x0, z0, x1, z1, right)];
                let lid = [roof(left), roof(right)];
                let midpoint = (left + right) * 0.5;
                let covered = roof(midpoint) < water || lid == [water; 2];
                let s = slice(midpoint);
                let [area, perimeter, width] =
                    opening_panel(right - left, g, lid.map(|z| z.min(water)), covered);
                result[s][0] += area;
                result[s][1] += perimeter;
                result[s][2] += width;
            }
        }

        let [left, right] = [self.ground[0], self.ground[self.ground.len() - 1]];
        if water >= left[1].max(right[1]) {
            for [x, z] in [left, right] {
                let slot = if x == right[0] { x.next_down() } else { x };
                result[slice(slot)][1] += (water.min(roof(x)) - z).max(0.0);
            }
        }
    }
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
            manning_slices,
            roofed: None,
        }
    }

    pub(super) fn with_sloped_soffit(
        mut self,
        ground: &Section,
        roof: Option<[[f32; 2]; 2]>,
    ) -> Self {
        self.roofed = roof.map(|roof| RoofProfile {
            ground: ground.points.clone(),
            roof: roof.to_vec(),
            pier_caps: false,
        });
        self
    }

    pub(super) fn with_pier_caps(mut self, ground: &Section, roof: Vec<[f32; 2]>) -> Self {
        if !roof.is_empty() {
            self.roofed = Some(RoofProfile {
                ground: ground.points.clone(),
                roof,
                pier_caps: true,
            });
        }
        self
    }

    pub(super) fn has_pier_caps(&self) -> bool {
        self.roofed.as_ref().is_some_and(|roof| roof.pier_caps)
    }

    pub(super) fn is_single_sloped_opening(&self) -> bool {
        self.openings.len() == 1 && self.roofed.as_ref().is_some_and(|roof| !roof.pier_caps)
    }

    fn lid_start(&self) -> f32 {
        self.roofed.as_ref().map_or(self.low, |s| {
            s.roof.iter().map(|p| p[1]).fold(self.low, f32::min)
        })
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
    ) -> ([f32; 3], [f32; 3], f32) {
        let manning = &self.manning_slices;
        let slices = manning.len();
        let slice_of = |m: f32| manning.partition_point(|n| n[0] <= m).saturating_sub(1);
        // Each profile accumulates per slice; the slices then combine as
        // (ground - lid) + crest (Junction 9.55 CSV rows 34 to 60).
        let mut g = vec![[0.0f32; 3]; slices];
        let mut l = vec![[0.0f32; 3]; slices];
        let mut c = vec![[0.0f32; 3]; slices];
        if let Some(roof) = &self.roofed {
            roof.measure(water, manning, &mut g);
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
            // The bridge copy keeps ineffective blocks active above the deck.
            let blocks: Vec<(f32, f32)> = if blocks_active {
                self.tall
                    .ineffective
                    .iter()
                    .filter(|b| !b.permanent)
                    .map(|b| (b.left, b.right))
                    .collect()
            } else {
                Vec::new()
            };
            let mut flush_overbank_slice = |s: usize, c: &mut [[f32; 3]]| {
                let zone = zone_of(s);
                if zone != 1 && g[s][0] == 0.0 && l[s][0] == 0.0 && c[s][0] > 0.0 {
                    extra_area[zone] += c[s][0];
                    extra_width += c[s][2];
                    extra_k[zone] += conveyance(c[s][0], c[s][1], s);
                    c[s] = [0.0; 3];
                }
            };
            for edge in prepared.1.wet_edges(water) {
                let s = slice_of((edge.left + edge.right) * 0.5);
                if edge.gap_before {
                    flush_overbank_slice(s, &mut c);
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
                c[s][0] += edge.area * f;
                c[s][1] += edge.perimeter * f;
                c[s][2] += width * f;
            }
            if let Some(last) = self.crest.last() {
                c[slice_of(last.right).min(slices - 1)][1] += (water - last.crest_right).max(0.0);
            }
        }
        let area: Vec<f32> = (0..slices).map(|s| (g[s][0] - l[s][0]) + c[s][0]).collect();
        let perimeter: Vec<f32> = (0..slices).map(|s| (g[s][1] + l[s][1]) + c[s][1]).collect();
        let width: Vec<f32> = (0..slices).map(|s| (g[s][2] - l[s][2]) + c[s][2]).collect();
        let mut zone_area = extra_area;
        let mut zone_k = extra_k;
        let mut total_width = extra_width;
        for s in 0..slices {
            let zone = zone_of(s);
            zone_area[zone] += area[s];
            total_width += width[s];
            zone_k[zone] += conveyance(area[s], perimeter[s], s);
        }
        (zone_area, zone_k, total_width.max(0.0))
    }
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
        Ok(Self {
            face,
            prepared,
            ground_perimeter: p,
            last_slice: last,
            end: section.points[section.points.len() - 1][1],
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
        let (area, _, _) =
            self.face
                .row(&self.prepared, stage, &self.ground_perimeter, false, false);
        Some((area[1] + area[0]) + area[2])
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
            self.face
                .row(&self.prepared, stage, &gp, blocks_active, true)
        } else {
            self.face.row(
                &self.prepared,
                stage,
                &self.ground_perimeter,
                blocks_active,
                true,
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

/// `x + 0.01`, or the next larger step when the addition does not change x.
fn plus(x: f32, step: f32) -> f32 {
    let y = x + step;
    if y == x { x.next_up() } else { y }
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
    let mut breaks: Vec<f32> = section
        .ineffective
        .iter()
        .filter(|b| !b.permanent)
        .map(|b| b.elevation)
        .collect();
    breaks.sort_by(f32::total_cmp);
    breaks.dedup();
    for b in breaks {
        insert(&mut rows, b);
        insert(&mut rows, plus(b, 0.01));
    }
    if let Some((low, high)) = spec.chords {
        insert(&mut rows, low - 0.01);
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
        if spec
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
                let (a, k, w) = face.row(fp, stage, &gp, false, true);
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
        bed: f32,
        low_chord: f32,
    ) -> anyhow::Result<Self> {
        let with_p = PreparedSection::new(with)?;
        let without_p = PreparedSection::new(without)?;
        let r0 = bed;
        let mut z = vec![bed];
        let mut area = vec![0.0];
        for j in 1..=19 {
            let stage = (j as f32 / 19.0) * (low_chord - r0) + r0;
            let at = stage.min(low_chord);
            let total = |row: [f32; crate::VALUE_COLUMNS]| (row[1] + row[2]) + row[3];
            let a = total(without_p.at_unpacked(at)) - total(with_p.at_unpacked(at));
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
            .with_sloped_soffit(&section, Some([[0.0, 2.123], [10.0, 4.0]]));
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
        };
        let mut row = [[0.0; 3]];
        face.measure(3.0, &[[0.0, 0.04]], &mut row);
        assert_eq!(row[0][0], 11.0);
        assert!((row[0][1] - (9.0 + 5.0f32.sqrt())).abs() < 2e-6);
        assert_eq!(row[0][2], 2.0);
    }
}
