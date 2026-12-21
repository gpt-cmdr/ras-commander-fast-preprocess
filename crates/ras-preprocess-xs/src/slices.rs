//! Flow-distribution hydraulic slices for HEC-RAS 7.0.2.
//!
//! Sub-edges are split at banks, Manning breakpoints, ineffective-flow
//! cuts and the interior slice boundaries. Each native interval is one piece;
//! a vertical face on an interval boundary belongs to the interval its
//! orientation selects. Consecutive pieces with one slice and one Manning
//! value form groups, except the last interval of the section, which is
//! always alone, and the slice outputs sum the groups. The discharge split
//! uses zone conveyance recomputed with the slice cuts present.

use anyhow::{Result, ensure};

use crate::Section;
use crate::flow::flow_distribution_stations;
use crate::hydraulic::{
    PreparedSection, WetEdge, composite_channel_conveyance, manning_conveyance,
};

/// Unit weight of water used by the US customary shear factor.
const WATER_UNIT_WEIGHT: f32 = 62.4;
const MIN_SLICE_VALUE: f32 = 0.001;
const MIN_MEAN_DEPTH: f32 = 0.0001;

/// One `Flow Distribution` row for one water surface.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SliceRow {
    /// Water surface, left wet station and right wet station.
    pub water_surface: [f32; 3],
    pub area: Vec<f32>,
    pub conveyance: Vec<f32>,
    pub top_width: Vec<f32>,
    pub wetted_perimeter: Vec<f32>,
    pub velocity_factor: Vec<f32>,
    pub shear_factor: Vec<f32>,
}

#[derive(Clone, Copy, Default)]
struct Piece {
    left: f32,
    right: f32,
    area: f32,
    // Gross area, or the crest-clamped area of an overtopped permanent block.
    effective_area: f32,
    perimeter: f32,
    slice: usize,
    roughness: usize,
    // Roughness interval by binary32 midpoint, as in the HTAB evaluator.
    split_roughness: usize,
    zone: usize,
    ineffective: bool,
    gap_before: bool,
}

#[derive(Clone, Copy, Default)]
struct Group {
    slice: usize,
    roughness: usize,
    zone: usize,
    area: f32,
    perimeter: f32,
    effective_area: f32,
    effective_perimeter: f32,
    conveyance: f32,
}

/// Evaluator for one cross section's flow-distribution rows.
pub struct SliceEvaluator<'a> {
    section: &'a Section,
    prepared: PreparedSection<'a>,
    boundaries: Vec<f32>,
}

impl<'a> SliceEvaluator<'a> {
    pub fn new(section: &'a Section) -> Result<Self> {
        ensure!(
            section.unsupported.is_empty(),
            "{}: {}",
            section.id,
            section.unsupported.join(", ")
        );
        // Levees, a single blocked obstruction and repeated or placeholder
        // Manning rows reuse the HTAB preparation: levee truncation below the
        // crest, the stamped obstruction profile and the sanitized Manning
        // table. `PreparedSection` validates them.
        let boundaries = flow_distribution_stations(section)?;
        // Station 0 is a slice-path cut whenever it lies strictly inside the
        // section: the 106 native sections that
        // start left of 0 (Canal 32, Manning's n Calibration 74) are bitwise
        // with it and 95 of them differ without it, by a few binary32 steps
        // in the slice holding 0. The probable source is the zero padding
        // of the native slice-station row. It splits a sub-edge only; the
        // slice boundaries and the HTAB are unchanged.
        let mut cuts = boundaries[1..boundaries.len() - 1].to_vec();
        if boundaries[0] < 0.0 && 0.0 < boundaries[boundaries.len() - 1] {
            cuts.push(0.0);
            cuts.sort_by(f32::total_cmp);
            cuts.dedup();
        }
        let prepared = PreparedSection::with_cuts(section, &cuts)?;
        Ok(Self {
            section,
            prepared,
            boundaries,
        })
    }

    /// Station boundaries, including the two outer stations.
    pub fn boundaries(&self) -> &[f32] {
        &self.boundaries
    }

    fn zone(&self, station: f64) -> usize {
        let [left, right] = self.section.banks.map(f64::from);
        if station < left {
            0
        } else if station <= right {
            1
        } else {
            2
        }
    }

    // Boundaries strictly below the exact midpoint of a sub-edge. A sub-edge
    // one binary32 step wide has no binary32 midpoint, so form it exactly.
    fn slice_of(&self, mid: f64) -> usize {
        let interior = &self.boundaries[1..self.boundaries.len() - 1];
        interior.partition_point(|b| f64::from(*b) < mid)
    }

    fn roughness_of(&self, mid: f64) -> usize {
        self.section.manning[1..].partition_point(|n| f64::from(n[0]) < mid)
    }

    fn n(&self, roughness: usize) -> f32 {
        self.section.manning[roughness][1]
    }

    fn pieces(&self, edges: &[WetEdge], water: f32) -> Vec<Piece> {
        let interior = &self.boundaries[1..self.boundaries.len() - 1];
        let mut pieces: Vec<Piece> = Vec::new();
        // A piece is one native interval. Its sub-edges share one slice and
        // roughness interval, except a vertical face on its boundary, which
        // the interval layer has already assigned by orientation (a rising
        // face to the interval on its left, a falling face to the one on its
        // right). The roughness comes from the first sub-edge that is not a
        // face.
        let mut roughness_from_face = false;
        for edge in edges {
            let slice = interior.partition_point(|b| *b <= edge.sub_left);
            match pieces.last_mut() {
                Some(piece) if !edge.new_interval => {
                    piece.right = edge.right;
                    piece.area += edge.area;
                    piece.effective_area += edge.effective_area;
                    piece.perimeter += edge.perimeter;
                    piece.perimeter += edge.trailing;
                    if roughness_from_face && !edge.face {
                        piece.roughness = edge.roughness;
                        piece.slice = slice;
                        roughness_from_face = false;
                    }
                }
                _ => {
                    roughness_from_face = edge.face;
                    pieces.push(Piece {
                        left: edge.left,
                        right: edge.right,
                        area: edge.area,
                        effective_area: edge.effective_area,
                        perimeter: edge.perimeter + edge.trailing,
                        slice,
                        roughness: edge.roughness,
                        ineffective: edge.ineffective,
                        gap_before: edge.gap_before,
                        ..Piece::default()
                    });
                }
            }
        }
        // The wall above the last authored point joins the last piece after it
        // has been accumulated.
        if let Some(last) = pieces.last_mut() {
            last.perimeter += self.prepared.right_wall(water);
        }
        // A completed piece reports to the slice, zone and conveyance-split
        // roughness interval of its binary32 midpoint. A piece one binary32
        // step wide beside a boundary therefore reports to the left side.
        for piece in &mut pieces {
            let mid = f64::from((piece.left + piece.right) * 0.5);
            if piece.left != piece.right {
                piece.slice = self.slice_of(mid);
            }
            // Pieces have positive width: a vertical face has already joined
            // a neighbouring interval by its orientation.
            piece.zone = self.zone(mid);
            piece.split_roughness = self.roughness_of(mid);
        }
        pieces
    }

    fn groups(&self, pieces: &[Piece]) -> Vec<Group> {
        let mut groups: Vec<Group> = Vec::new();
        for (index, piece) in pieces.iter().enumerate() {
            let last_piece = index + 1 == pieces.len();
            let n = self.n(piece.roughness);
            // Consecutive intervals with one slice and one n form a group; the
            // ineffective flag does not end it. The last interval of the
            // section is never grouped.
            let joins = !last_piece
                && groups.last().is_some_and(|group| {
                    group.slice == piece.slice && self.n(group.roughness) == n
                });
            if !joins {
                groups.push(Group {
                    slice: piece.slice,
                    roughness: piece.roughness,
                    zone: piece.zone,
                    ..Group::default()
                });
            }
            let group = groups.last_mut().expect("group pushed above");
            // Groups enter `Area` with their gross area. The last interval
            // enters with its effective area (the crest-clamped area when it
            // is over-crest), or its gross area when it is inactive.
            group.area += if last_piece && !piece.ineffective {
                piece.effective_area
            } else {
                piece.area
            };
            group.perimeter += piece.perimeter;
            if !piece.ineffective {
                group.effective_area += piece.effective_area;
                group.effective_perimeter += piece.perimeter;
            }
        }
        for group in &mut groups {
            group.conveyance = manning_conveyance(
                group.effective_area,
                group.effective_perimeter,
                self.n(group.roughness),
            );
        }
        groups
    }

    // Zone conveyance for the discharge split, recomputed with slice cuts.
    fn split_conveyance(&self, pieces: &[Piece]) -> [f32; 3] {
        let mut zone_k = [0.0f32; 3];
        // Overbanks: merge consecutive effective pieces with one zone and one
        // roughness interval and no dry gap. Inactive pieces add nothing and
        // do not end the run.
        let mut current: Option<(usize, usize, f32, f32)> = None;
        let mut flush = |current: &mut Option<(usize, usize, f32, f32)>| {
            if let Some((zone, roughness, area, perimeter)) = current.take() {
                zone_k[zone] += manning_conveyance(area, perimeter, self.n(roughness));
            }
        };
        for piece in pieces.iter().filter(|p| p.zone != 1) {
            if piece.gap_before {
                flush(&mut current);
            }
            if piece.ineffective {
                continue;
            }
            if current.is_some_and(|(zone, roughness, _, _)| {
                (zone, roughness) != (piece.zone, piece.roughness)
            }) {
                flush(&mut current);
            }
            let entry = current.get_or_insert((piece.zone, piece.roughness, 0.0, 0.0));
            entry.2 += piece.effective_area;
            entry.3 += piece.perimeter;
        }
        flush(&mut current);
        // Channel: effective piece area and perimeter by roughness interval,
        // in first-occurrence order. Summing pieces in station order, rather
        // than groups, matches native where dry gaps split a channel group.
        let mut intervals: Vec<(usize, f32, f32)> = Vec::new();
        let units = pieces
            .iter()
            .filter(|p| p.zone == 1 && !p.ineffective)
            .map(|p| (p.split_roughness, p.effective_area, p.perimeter));
        for (roughness, area, perimeter) in units {
            match intervals.iter_mut().find(|(r, _, _)| *r == roughness) {
                Some(entry) => {
                    entry.1 += area;
                    entry.2 += perimeter;
                }
                None => intervals.push((roughness, area, perimeter)),
            }
        }
        if self.prepared.is_composite_channel() {
            let (k, _) = composite_channel_conveyance(
                intervals
                    .into_iter()
                    .map(|(roughness, area, perimeter)| (area, perimeter, self.n(roughness))),
            );
            zone_k[1] = k;
        } else {
            for (roughness, area, perimeter) in intervals {
                zone_k[1] += manning_conveyance(area, perimeter, self.n(roughness));
            }
        }
        zone_k
    }

    /// Merge the lid into the ground pieces. The lid's wet
    /// elements, cut at its vertices, crossings and the slice stations, go to
    /// the slice of their midpoint and form contiguous wet runs there. Each
    /// run, in station order, reduces the area and extends the perimeter of
    /// the ground piece of its slice that reaches its midpoint; the top width
    /// stays the ground's.
    fn merge_lid(&self, water: f32, pieces: &mut [Piece]) {
        let Some(edges) = self.prepared.lid_edges(water) else {
            return;
        };
        let interior = &self.boundaries[1..self.boundaries.len() - 1];
        for (slice, mid, area, perimeter) in crate::lid::lid_runs(&edges, interior) {
            let target = pieces
                .iter()
                .position(|p| p.slice == slice && p.right >= mid)
                .or_else(|| pieces.iter().rposition(|p| p.slice == slice));
            match target {
                Some(k) => {
                    pieces[k].area -= area;
                    pieces[k].effective_area -= area;
                    pieces[k].perimeter += perimeter;
                }
                None => self
                    .prepared
                    .mark_unresolved("a lid run in a slice without wet ground"),
            }
        }
    }

    /// Evaluate the rows for a section's water surfaces, refusing the section
    /// when any row meets geometry whose native result is not established.
    pub fn rows(&self, waters: &[f32]) -> Result<Vec<SliceRow>> {
        let rows = waters.iter().map(|&water| self.row(water)).collect();
        if let Some(reason) = self.prepared.unresolved() {
            anyhow::bail!(
                "{}: {reason} requires native preprocessing",
                self.section.id
            );
        }
        Ok(rows)
    }

    /// Evaluate one flow-distribution row at a water surface. Prefer
    /// [`Self::rows`], which also reports unresolved geometry.
    pub fn row(&self, water: f32) -> SliceRow {
        let slices = self.boundaries.len() - 1;
        let edges = self.prepared.wet_edges(water);
        let mut pieces = self.pieces(&edges, water);
        self.merge_lid(water, &mut pieces);
        let groups = self.groups(&pieces);

        let mut row = SliceRow {
            water_surface: [water, 0.0, 0.0],
            area: vec![0.0; slices],
            conveyance: vec![0.0; slices],
            top_width: vec![0.0; slices],
            wetted_perimeter: vec![0.0; slices],
            velocity_factor: vec![0.0; slices],
            shear_factor: vec![0.0; slices],
        };
        // The wet limits exclude blocks, overtopped permanent blocks included.
        let effective: Vec<_> = edges
            .iter()
            .filter(|e| !e.ineffective && !e.over_crest)
            .collect();
        // The limits start at +1e38 and -1e38 and keep them when no wet
        // edge is effective (round-6 constructed Right Branch 7 at 68.7: the
        // only water lies over an overtopped permanent block).
        row.water_surface[1] = effective.iter().map(|e| e.left).fold(1e38, f32::min);
        row.water_surface[2] = effective.iter().map(|e| e.right).fold(-1e38, f32::max);

        let mut area = vec![0.0f32; slices];
        let mut effective_perimeter = vec![0.0f32; slices];
        let mut gross_perimeter = vec![0.0f32; slices];
        let mut conveyance = vec![0.0f32; slices];
        let mut width = vec![0.0f32; slices];
        for group in &groups {
            area[group.slice] += group.area;
            effective_perimeter[group.slice] += group.effective_perimeter;
            gross_perimeter[group.slice] += group.perimeter;
            conveyance[group.slice] += group.conveyance;
        }
        for piece in &pieces {
            width[piece.slice] = (width[piece.slice] + piece.right) - piece.left;
        }
        // A lidded section splits the discharge by the zone conveyances of
        // its HTAB-path evaluation with the slice cuts present, the lid
        // merged per HTAB interval (measured: round-6 Left Branch 96, whose
        // three zones carry the lid, differs by one step in its velocity and
        // shear factors with the slice-piece merge; Orleans is unchanged).
        let zone_k = if self.section.lid.is_some() {
            let htab = self.prepared.at(water);
            [htab[7], htab[8], htab[9]]
        } else {
            self.split_conveyance(&pieces)
        };
        if std::env::var("XS_DEBUG").is_ok() {
            eprintln!("zone_k {zone_k:?}");
            for p in &pieces {
                eprintln!(
                    "piece {} {} A {} P {} s{} r{} z{} i{} g{}",
                    p.left,
                    p.right,
                    p.area,
                    p.perimeter,
                    p.slice,
                    p.roughness,
                    p.zone,
                    p.ineffective,
                    p.gap_before
                );
            }
            for g in &groups {
                eprintln!(
                    "group s{} r{} z{} A {} P {} K {}",
                    g.slice,
                    g.roughness,
                    g.zone,
                    g.effective_area,
                    g.effective_perimeter,
                    g.conveyance
                );
            }
        }
        let total_k = (zone_k[0] + zone_k[1]) + zone_k[2];
        let mut slice_zone_k = [0.0f32; 3];
        for group in &groups {
            slice_zone_k[group.zone] += group.conveyance;
        }

        for i in 0..slices {
            let a = area[i];
            if a <= MIN_SLICE_VALUE {
                continue;
            }
            let p = if effective_perimeter[i] == 0.0 {
                gross_perimeter[i]
            } else {
                effective_perimeter[i]
            };
            let k = conveyance[i];
            row.area[i] = a;
            row.conveyance[i] = k;
            row.wetted_perimeter[i] = p;
            let depth = a / width[i];
            if width[i] > MIN_SLICE_VALUE && depth > MIN_MEAN_DEPTH {
                row.top_width[i] = a / depth;
            }
            let mid = (f64::from(self.boundaries[i]) + f64::from(self.boundaries[i + 1])) * 0.5;
            let zone = self.zone(mid);
            let q_zone = if total_k > 0.0 {
                zone_k[zone] / total_k
            } else {
                0.0
            };
            let q = slice_discharge_fraction(k, slice_zone_k[zone], q_zone);
            row.velocity_factor[i] = q / a;
            if p > 0.0 && k * k > 0.0 {
                row.shear_factor[i] = (((q * q) * WATER_UNIT_WEIGHT) * (a / p)) / (k * k);
            }
        }
        row
    }
}

// The grouped conveyance of the zone apportions discharge among its slices.
// Apply the flow cutoff to the sum of the slice conveyances before dividing.
fn slice_discharge_fraction(k: f32, slice_zone_k: f32, q_zone: f32) -> f32 {
    if slice_zone_k > MIN_SLICE_VALUE {
        (k / slice_zone_k) * q_zone
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ElevationGrid, IneffectiveBlock};

    #[test]
    fn discharge_cutoff_uses_the_sum_of_the_slice_conveyances() {
        let cutoff = MIN_SLICE_VALUE;
        assert_eq!(
            slice_discharge_fraction(cutoff.next_down(), cutoff.next_down(), 0.5),
            0.0
        );
        assert_eq!(slice_discharge_fraction(cutoff, cutoff, 0.5), 0.0);
        assert_eq!(
            slice_discharge_fraction(cutoff.next_up(), cutoff.next_up(), 0.5),
            0.5
        );
    }

    fn evaluator_section() -> Section {
        Section {
            id: "constructed".into(),
            reach: ["River".into(), "Reach".into()],
            points: vec![[0.0, 100.0], [10.0, 90.0], [90.0, 90.0], [100.0, 100.0]],
            manning: vec![[0.0, 0.05]],
            banks: [10.0, 90.0],
            flow_slices: [1, 1, 1],
            levees: [None, None],
            grid: ElevationGrid {
                start: 0.0,
                increment: 1.0,
                count: 10,
            },
            lengths: [100.0; 3],
            walls_above_both_ends: false,
            ineffective: Vec::new(),
            obstructions: Vec::new(),
            unsupported: Vec::new(),
            manning_irregular: None,
            pilot: None,
            rs: String::new(),
            inline_auxiliary: false,
            lid: None,
        }
    }

    fn piece(area: f32, effective_area: f32, ineffective: bool) -> Piece {
        Piece {
            left: 20.0,
            right: 30.0,
            area,
            effective_area,
            perimeter: 4.0,
            ineffective,
            ..Piece::default()
        }
    }

    // Study section 3: the last interval is never grouped. Its `Area` is its
    // effective area when it is not inactive, otherwise its gross area.
    #[test]
    fn last_interval_is_its_own_group() {
        let section = evaluator_section();
        let evaluator = SliceEvaluator::new(&section).unwrap();
        let over_crest = piece(2.0, 1.5, false);
        let inactive = piece(3.0, 3.0, true);

        // An over-crest interval followed by an inactive last interval: the
        // over-crest interval enters with its gross area.
        let groups = evaluator.groups(&[over_crest, inactive]);
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].area, 2.0);
        assert_eq!(groups[1].area, 3.0);
        assert_eq!(groups[1].effective_perimeter, 0.0);
        assert_eq!(groups[1].conveyance, 0.0);

        // An over-crest last interval enters with its clamped area and its own
        // conveyance, even beside a group with the same slice and n.
        let groups = evaluator.groups(&[inactive, over_crest]);
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].area, 3.0);
        assert_eq!(groups[1].area, 1.5);
        assert_eq!(groups[1].conveyance, manning_conveyance(1.5, 4.0, 0.05));

        // Earlier intervals with one slice and n group, whatever their flags.
        let active = piece(2.0, 2.0, false);
        let groups = evaluator.groups(&[active, inactive, active, active]);
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].area, 7.0);
        assert_eq!(groups[0].effective_area, 4.0);
    }

    // Round 4 section 7 (Right Branch 10): an over-crest permanent block
    // abutting an inactive nonpermanent block at the right end. The last
    // slice stores the inactive interval's gross area, no conveyance and its
    // gross perimeter; the over-crest slice conveys.
    #[test]
    fn inactive_last_interval_stores_its_gross_area() {
        let mut section = evaluator_section();
        section.points = vec![[110.0, 90.0], [150.0, 70.0], [230.0, 72.0], [285.0, 80.6]];
        section.banks = [150.0, 230.0];
        section.ineffective = vec![
            IneffectiveBlock {
                left: 230.0,
                right: 260.0,
                elevation: 80.0,
                permanent: true,
            },
            IneffectiveBlock {
                left: 260.0,
                right: 285.0,
                elevation: 95.0,
                permanent: false,
            },
        ];
        let evaluator = SliceEvaluator::new(&section).unwrap();
        let water = 80.7f32;
        let row = evaluator.row(water);
        let last = row.area.len() - 1;
        let boundaries = evaluator.boundaries();
        assert_eq!(boundaries[boundaries.len() - 2], 260.0);
        let gross: f32 = evaluator
            .prepared
            .wet_edges(water)
            .iter()
            .filter(|edge| edge.left >= 260.0)
            .fold(0.0, |total, edge| total + edge.area);
        assert!(gross > 0.0);
        assert_eq!(row.area[last].to_bits(), gross.to_bits());
        assert_eq!(row.conveyance[last], 0.0);
        assert!(row.wetted_perimeter[last] > 0.0);
        assert!(row.conveyance[last - 1] > 0.0);
    }

    #[test]
    fn earlier_intervals_group_whatever_their_flags() {
        let section = evaluator_section();
        let evaluator = SliceEvaluator::new(&section).unwrap();
        let inactive = piece(3.0, 3.0, true);
        let active = piece(2.0, 2.0, false);
        let groups = evaluator.groups(&[active, inactive, active, active]);
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].area, 7.0);
        assert_eq!(groups[0].effective_area, 4.0);
    }

    #[test]
    fn composite_channel_split_conveyance_matches_undivided_channel() {
        let mut section = evaluator_section();
        section.points = vec![
            [0.0, 30.0],
            [100.0, 20.0],
            [120.0, 0.0],
            [180.0, 10.0],
            [200.0, 20.0],
            [300.0, 30.0],
        ];
        section.banks = [100.0, 200.0];
        section.manning = vec![[0.0, 0.075], [100.0, 0.065], [180.0, 0.065], [200.0, 0.075]];
        section.flow_slices = [1, 2, 1];
        let evaluator = SliceEvaluator::new(&section).unwrap();
        let water = 18.0f32;
        let edges = evaluator.prepared.wet_edges(water);
        let pieces = evaluator.pieces(&edges, water);
        let split_k = evaluator.split_conveyance(&pieces);
        let htab_row = crate::evaluate_section(&section, water).unwrap();
        assert_eq!(split_k[1].to_bits(), htab_row[8].to_bits());
    }
}
