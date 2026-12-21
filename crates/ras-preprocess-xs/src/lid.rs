//! Lidded (closed-conduit) cross sections.
//!
//! Ras.exe writes a lidded section to the `.x##` as three pieces: the ground
//! clipped to the lid low chord, the low chord, and the high chord. The
//! engine replaces the section's points with the clipped ground when it
//! reads the geometry ([`clip_ground`]). It evaluates the low chord as a
//! second piece, as if it were ground, with the ordinary evaluator, the
//! section's banks, Manning table and cuts, and no terminal walls
//! ([`Lid::attach`]). It merges that piece into the ground's intervals (HTAB
//! and reach cells, [`lid_intervals`]) or slice pieces (flow distribution,
//! [`lid_runs`]) and applies the Preissmann-slot grid and post-processing
//! ([`lid_table`]).
//!
//! Only **closed** lids are computed: the low chord spans the ground's whole
//! station range and the clipped ground touches the soffit nowhere strictly
//! inside the section. Partial lids (piece 3 then carries ground outside the
//! lid) and soffits touching interior ground are refused ([`closed_lid`]).
//! The high chord lies above every evaluated row on every fixture; a row that
//! reaches it is refused.

use anyhow::{Context, Result};

use crate::hydraulic::{PreparedSection, WetEdge, sum_f32};
use crate::{Section, VALUE_COLUMNS};

/// Unit weight of water (lb/ft³) in the Preissmann width.
const UNIT_WEIGHT: f32 = 62.4;
/// The divisor of the Preissmann width.
const SLOT_DIVISOR: f32 = 42_000_000.0;

/// The lid of a lidded cross section.
#[derive(Clone, Debug)]
pub struct Lid {
    /// The low chord (soffit), piece 2.
    pub low: Vec<[f32; 2]>,
    /// The high chord (deck top), piece 3.
    pub high: Vec<[f32; 2]>,
    /// `Deck Preissman Slot`: the slot grid and post-processing apply.
    pub slot: bool,
    /// Piece 2 as a section: the low chord as its ground, with the lidded
    /// section's banks and Manning table. Set by [`Lid::attach`].
    pub piece: Option<Box<Section>>,
}

impl Lid {
    /// Attach the lid to `section`, building piece 2 from its banks and
    /// Manning table.
    pub fn attach(mut self, section: &mut Section) {
        let (first, last) = (self.low[0][0], self.low[self.low.len() - 1][0]);
        let mut piece = section.clone();
        piece.id = format!("{} lid", section.id);
        piece.points = self.low.clone();
        piece.banks = section.banks.map(|b| b.clamp(first, last));
        piece.lid = None;
        self.piece = Some(Box::new(piece));
        section.lid = Some(self);
    }

    /// The lowest low-chord elevation.
    pub fn minimum(&self) -> f32 {
        self.low.iter().map(|p| p[1]).fold(f32::INFINITY, f32::min)
    }

    /// The highest low-chord elevation (the lid top of the slot grid).
    pub fn top(&self) -> f32 {
        self.low
            .iter()
            .map(|p| p[1])
            .fold(f32::NEG_INFINITY, f32::max)
    }

    /// The lowest high-chord elevation, or +inf without a high chord.
    pub fn deck(&self) -> f32 {
        self.high.iter().map(|p| p[1]).fold(f32::INFINITY, f32::min)
    }

    /// The water surface from which the lid piece is evaluated:
    /// binary32(lid minimum + 0.01).
    pub fn activation(&self) -> f32 {
        self.minimum() + 0.01
    }
}

/// Elevation of a polyline at `station` on the pair that brackets it, with
/// the left authored point first; `None` outside its range.
fn polyline_at(points: &[[f32; 2]], station: f32) -> Option<f32> {
    let first = points.first()?;
    let last = points.last()?;
    if station < first[0] || station > last[0] {
        return None;
    }
    let i = points.partition_point(|p| p[0] < station);
    let [xb, zb] = points[i];
    if xb == station {
        return Some(zb);
    }
    let [xa, za] = points[i - 1];
    Some(za + ((station - xa) * (zb - za)) / (xb - xa))
}

/// Why a lid is not a closed lid the engine computes, if it is not.
pub(crate) fn closed_lid(ground: &[[f32; 2]], lid: &Lid) -> Option<&'static str> {
    if lid.low.len() < 2
        || lid.low.iter().flatten().any(|v| !v.is_finite())
        || lid.low.windows(2).any(|p| p[0][0] > p[1][0])
    {
        return Some("lid with an invalid low chord requires native preprocessing");
    }
    let (first, last) = (ground[0][0], ground[ground.len() - 1][0]);
    if lid.low[0][0] > first || lid.low[lid.low.len() - 1][0] < last {
        return Some(
            "partial lid (the low chord does not span the section) requires native preprocessing",
        );
    }
    // Strictly inside the section, the ground must stay below the soffit at
    // every ground and low-chord vertex; both are piecewise linear.
    let ground_below = ground
        .iter()
        .filter(|p| first < p[0] && p[0] < last)
        .all(|p| polyline_at(&lid.low, p[0]).is_some_and(|z| p[1] < z));
    let soffit_above = lid
        .low
        .iter()
        .filter(|p| first < p[0] && p[0] < last)
        .all(|p| polyline_at(ground, p[0]).is_some_and(|z| z < p[1]));
    if !(ground_below && soffit_above) {
        return Some("lid touching the ground inside the section requires native preprocessing");
    }
    None
}

/// Piece 1: the ground with each point above the low chord lowered to it.
pub(crate) fn clip_ground(ground: &[[f32; 2]], lid: &Lid) -> Vec<[f32; 2]> {
    ground
        .iter()
        .map(|&[x, z]| {
            let soffit = polyline_at(&lid.low, x).unwrap_or(f32::INFINITY);
            [x, crate::text::x_value(z.min(soffit))]
        })
        .collect()
}

/// The lid's HTAB intervals: its wet edges summed between the
/// computational cuts (banks and Manning breakpoints), each as (midpoint of
/// its wet extent, area, perimeter) with its exact top width. A cut interval
/// holding two wet runs of the lid is one interval (Orleans 5000 at
/// W −0.9399996: 120.72 − (0.010800151 + 0.010800151) = 120.6984).
pub(crate) fn lid_intervals(edges: &[WetEdge], cuts: &[f32]) -> Vec<([f32; 3], f64)> {
    let mut out: Vec<(usize, [f32; 3], f64, f32, f32)> = Vec::new();
    for edge in edges {
        let index = cuts.partition_point(|c| *c <= edge.left);
        let width = f64::from(edge.right) - f64::from(edge.left);
        match out.last_mut() {
            Some((i, sums, total, _, right)) if *i == index => {
                sums[1] += edge.area;
                sums[2] += edge.perimeter;
                *total += width;
                *right = edge.right;
            }
            _ => out.push((
                index,
                [0.0, edge.area, edge.perimeter],
                width,
                edge.left,
                edge.right,
            )),
        }
    }
    out.into_iter()
        .map(|(_, mut sums, width, left, right)| {
            sums[0] = (left + right) * 0.5;
            (sums, width)
        })
        .collect()
}

/// The lid's slice runs: its wet edges (cut at the slice stations), each
/// assigned to the slice holding its midpoint and grouped into contiguous
/// wet runs within a slice, as (slice, midpoint of the run, area, perimeter)
/// in station order.
pub(crate) fn lid_runs(edges: &[WetEdge], interior: &[f32]) -> Vec<(usize, f32, f32, f32)> {
    let mut runs: Vec<(usize, f32, f32, f32, f32)> = Vec::new();
    for edge in edges {
        let mid = f64::from(edge.left) + f64::from(edge.right);
        let slice = interior.partition_point(|b| f64::from(*b) * 2.0 < mid);
        match runs.last_mut() {
            Some((s, _, area, perimeter, right)) if *s == slice && *right == edge.left => {
                *area += edge.area;
                *perimeter += edge.perimeter;
                *right = edge.right;
            }
            _ => runs.push((slice, edge.left, edge.area, edge.perimeter, edge.right)),
        }
    }
    runs.into_iter()
        .map(|(slice, left, area, perimeter, right)| (slice, (left + right) * 0.5, area, perimeter))
        .collect()
}

/// The HTAB of a lidded section.
#[derive(Clone, Debug)]
pub(crate) struct LidTable {
    /// Row 0 and the rows kept (1 + m).
    pub rows: Vec<[f32; VALUE_COLUMNS]>,
    /// Every evaluated water surface (the flow-distribution rows).
    pub waters: Vec<f32>,
    /// `Priessman Elevation` and `Priessman Width` with the slot.
    pub slot: Option<[f32; 2]>,
}

/// The HTAB of a lidded section.
///
/// With the slot flag, rows are evaluated from the start S at S, S + I, …
/// (repeated binary32 additions) until the first row at or above
/// T_lid = binary32(I × 2.0) + lid top. Rows whose total conveyance exceeds
/// the last row's take the last row's zone conveyances; the table keeps the
/// rows up to the first m reaching the maximum total area; `Priessman
/// Elevation` = min(binary32(binary32(m − 1) × I) + S, T_lid) and `Priessman
/// Width` = binary32(binary32(A_m × 62.4) / 4.2e7). Without the flag the
/// authored grid is used and nothing is post-processed.
pub(crate) fn lid_table(section: &Section) -> Result<LidTable> {
    let lid = section.lid.as_ref().context("no lid")?;
    let prepared = PreparedSection::new(section)?;
    let elevations = section.elevations()?;
    let start = section.grid_start();
    let increment = section.grid.increment;
    let top = (increment * 2.0) + lid.top();
    let waters: Vec<f32> = if lid.slot {
        let mut waters = Vec::new();
        let mut z = start;
        loop {
            waters.push(z);
            if z >= top {
                break;
            }
            let next = z + increment;
            anyhow::ensure!(next > z, "lid grid does not advance at {z}");
            z = next;
        }
        waters
    } else {
        elevations[1..].to_vec()
    };
    let mut first = [0.0; VALUE_COLUMNS];
    first[0] = elevations[0];
    first[20] = 1.0;
    first[22] = 1.0;
    let mut rows = vec![first];
    for (index, &z) in waters.iter().enumerate() {
        let mut row = prepared.at(z);
        row[0] = z;
        if index == 0 {
            row[20] = 1.0;
            row[22] = 1.0;
        }
        rows.push(row);
    }
    if let Some(reason) = prepared.unresolved() {
        anyhow::bail!("{}: {reason} requires native preprocessing", section.id);
    }
    let mut slot = None;
    if lid.slot {
        let total = |row: &[f32; VALUE_COLUMNS], first: usize| {
            sum_f32(row[first..first + 3].iter().copied())
        };
        let last = *rows.last().expect("an evaluated row");
        let k_last = total(&last, 7);
        for row in rows.iter_mut().skip(1) {
            if total(row, 7) > k_last {
                row[7..10].copy_from_slice(&last[7..10]);
            }
        }
        let a_max = rows[1..]
            .iter()
            .map(|row| total(row, 1))
            .fold(f32::NEG_INFINITY, f32::max);
        let m = rows[1..]
            .iter()
            .position(|row| total(row, 1) >= a_max)
            .expect("a row reaches the maximum")
            + 1;
        rows.truncate(m + 1);
        let elevation = ((m - 1) as f32 * increment + start).min(top);
        let width = (total(&rows[m], 1) * UNIT_WEIGHT) / SLOT_DIVISOR;
        slot = Some([elevation, width]);
    }
    Ok(LidTable { rows, waters, slot })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ElevationGrid, evaluate_section};

    /// Orleans Audubon 5000: a 12-ft box, soffit −1 at the walls rising to 0
    /// at the centre, the Preissmann slot on.
    fn orleans_5000() -> Section {
        let lid = Lid {
            low: vec![[0.0, -1.0], [6.0, 0.0], [12.0, -1.0]],
            high: vec![[0.0, 20.0], [12.0, 20.0]],
            slot: true,
            piece: None,
        };
        let ground = [[0.0, 0.0], [0.0, -11.0], [12.0, -11.0], [12.0, 0.0]];
        assert_eq!(closed_lid(&ground, &lid), None);
        let mut section = Section {
            id: "Audubon 5000".into(),
            reach: ["Audubon".into(), "1".into()],
            rs: "5000".into(),
            points: clip_ground(&ground, &lid),
            manning: vec![[0.0, 0.02], [12.0, 0.03]],
            banks: [0.0, 12.0],
            flow_slices: [5, 5, 5],
            levees: [None, None],
            grid: ElevationGrid {
                start: -11.0,
                increment: 1.0,
                count: 50,
            },
            lengths: [200.0; 3],
            ineffective: Vec::new(),
            obstructions: Vec::new(),
            unsupported: Vec::new(),
            manning_irregular: None,
            pilot: None,
            inline_auxiliary: false,
            lid: None,
            walls_above_both_ends: false,
        };
        lid.attach(&mut section);
        section
    }

    // Round 6, 1.1: piece 1 is the ground lowered to the soffit.
    #[test]
    fn ground_is_clipped_to_the_soffit() {
        let section = orleans_5000();
        assert_eq!(
            section.points,
            vec![[0.0, -1.0], [0.0, -11.0], [12.0, -11.0], [12.0, -1.0]]
        );
    }

    // Round 6, 1.2: at W −0.9399996 the two lid edges are one interval,
    // subtracted together; the lid adds its perimeter and removes its top
    // width; the ground has no walls above its clipped end points.
    #[test]
    fn lid_interval_merges_into_the_ground_interval() {
        let section = orleans_5000();
        let row = evaluate_section(&section, -0.9399996).unwrap();
        assert_eq!(row[2].to_bits(), 120.6984f32.to_bits());
        assert_eq!(row[11].to_bits(), 32.729935f32.to_bits());
        assert_eq!(row[16].to_bits(), 11.279995f32.to_bits());
    }

    // Round 6, 1.3 and 1.4: the start −10.94 (`ZMN` + 0.05), rows to the
    // first at or above 2 + 0 = 2, `ELV` 2.0600004, 13 rows kept, and the
    // slot width 126 × 62.4 / 4.2e7.
    #[test]
    fn slot_grid_and_post_processing() {
        let section = orleans_5000();
        let table = lid_table(&section).unwrap();
        assert_eq!(table.waters[0].to_bits(), (-10.94f32).to_bits());
        assert_eq!(
            table.waters.last().unwrap().to_bits(),
            2.0600004f32.to_bits()
        );
        assert_eq!(table.waters.len(), 14);
        assert_eq!(table.rows.len(), 13);
        let [elevation, width] = table.slot.unwrap();
        assert_eq!(width.to_bits(), 0.00018720001f32.to_bits());
        assert!(elevation <= 2.0600004);
    }
}

#[cfg(test)]
mod census_tests {
    use super::*;

    #[test]
    fn interior_soffit_clearance_is_strict_but_endpoint_contact_is_allowed() {
        let ground = [[0., 10.], [20., 6.], [50., 2.], [80., 6.], [100., 10.]];
        let lid = |z| Lid {
            low: vec![[0., 10.], [50., z], [100., 10.]],
            high: vec![[0., 11.], [100., 11.]],
            slot: false,
            piece: None,
        };
        assert!(closed_lid(&ground, &lid(2.)).is_some());
        assert!(closed_lid(&ground, &lid(2.0_f32.next_down())).is_some());
        assert_eq!(closed_lid(&ground, &lid(2.0_f32.next_up())), None);
        let mut partial = lid(3.);
        partial.low[0][0] = 1.;
        assert!(closed_lid(&ground, &partial).is_some());
    }
}
