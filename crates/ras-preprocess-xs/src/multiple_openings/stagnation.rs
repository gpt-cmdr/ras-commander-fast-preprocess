//! Stagnation-point partition of the approach sections of a multiple-opening
//! crossing.
//!
//! # Hydraulic partitioning
//!
//! Each opening conveys its share of the crossing discharge through the strip
//! of an approach section between two stagnation points. The outside openings
//! extend to the surveyed ends of the section. Each approach section (upstream
//! and downstream) is partitioned on its own, with its own authored limits.
//!
//! The authored station limits of two adjacent openings bound the stagnation
//! point between them:
//!
//! * Limits that **meet** (the right limit of opening *i* equals the left limit
//!   of opening *i + 1*) fix the stagnation point at that station. This is the
//!   layout handled by [`MultipleOpening::fixed_partition_approaches`].
//! * Limits that **overlap** (the right limit of opening *i* is beyond the left
//!   limit of opening *i + 1*) let the stagnation point float inside the
//!   overlap `[left of i + 1, right of i]`. The Kentwood `MULTOPEN.g02`
//!   crossing uses overlaps on both approaches.
//! * A **gap** between the limits leaves ground that belongs to no opening and
//!   is refused, as is an overlap that reaches past a whole opening (each
//!   opening must keep its own strip).
//!
//! # Stagnation-point search
//!
//! Inside an overlap the stagnation point is placed by the one-dimensional
//! assumption that discharge is distributed laterally in proportion to
//! conveyance. At a trial water surface, the conveyance of the approach from
//! its left end to the stagnation station is the same fraction of the whole
//! section's conveyance as the discharge of the openings to its left is of the
//! crossing discharge:
//!
//! ```text
//! K(x_left, s_i) / K(section) = (Q_0 + ... + Q_i) / Q
//! ```
//!
//! The strip conveyance uses the section's own ground, roughness, banks and
//! ineffective areas; ground outside the strip is excluded with permanent
//! ineffective blocks that add no wall (the same masking as the opening
//! approaches). Strip conveyance is continuous in the station, so a bisection
//! on the residual `K(x_left, s) - F_i K(section)` finds the point. A residual
//! that does not change sign leaves the point at the limit nearer the target:
//! the left limit when the strip at the left limit already carries the
//! target, otherwise the right limit. This is the usual result below an
//! authored ineffective area that covers the overlap, which carries no
//! conveyance until it is overtopped.
//!
//! The search is an engineering implementation of the documented concept.
//! Its stations and tolerances are not yet qualified against the HEC-RAS
//! 7.0.2 rating family bits.

use anyhow::{Context, Result, ensure};

use super::{MultipleOpening, StagnationLimits, opening_ineffective_limits};
use crate::Section;
use crate::hydraulic::sum_f32;

/// Bisection stops once the stagnation bracket is no wider than this (ft).
pub const STAGNATION_STATION_TOLERANCE: f32 = 0.01;
const MAX_BISECTIONS: usize = 64;

/// One of the two approach sections of a crossing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ApproachFace {
    Upstream,
    Downstream,
}

/// Interior stagnation stations on both approaches, one per pair of adjacent
/// openings, in authored order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct StagnationStations {
    pub upstream: Vec<f32>,
    pub downstream: Vec<f32>,
}

impl StagnationStations {
    /// Largest station change on either approach between two partitions.
    pub fn largest_change(&self, other: &Self) -> f32 {
        self.upstream
            .iter()
            .zip(&other.upstream)
            .chain(self.downstream.iter().zip(&other.downstream))
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f32::max)
    }
}

impl MultipleOpening {
    fn face_limits(&self, face: ApproachFace) -> impl Iterator<Item = StagnationLimits> + '_ {
        self.openings.iter().map(move |opening| match face {
            ApproachFace::Upstream => opening.upstream,
            ApproachFace::Downstream => opening.downstream,
        })
    }

    /// The station range of each interior stagnation point on one approach.
    ///
    /// A zero-width range is a fixed stagnation point (the limits meet). A
    /// positive-width range is the overlap of two adjacent openings' limits.
    /// Gaps between the limits and overlaps that would leave an opening
    /// without its own strip are refused.
    pub fn stagnation_ranges(&self, face: ApproachFace) -> Result<Vec<StagnationLimits>> {
        ensure!(!self.openings.is_empty(), "{}: no openings", self.name);
        let limits: Vec<_> = self.face_limits(face).collect();
        let ranges: Vec<_> = limits
            .windows(2)
            .map(|pair| StagnationLimits {
                left: pair[1].left,
                right: pair[0].right,
            })
            .collect();
        for (index, range) in ranges.iter().enumerate() {
            ensure!(
                range.left <= range.right,
                "{}: {face:?} limits of openings {} and {} leave a gap from {} to {}",
                self.name,
                index + 1,
                index + 2,
                range.right,
                range.left,
            );
        }
        for (index, pair) in ranges.windows(2).enumerate() {
            ensure!(
                pair[0].right <= pair[1].left,
                "{}: {face:?} limits of opening {} are covered by its neighbours",
                self.name,
                index + 2,
            );
        }
        Ok(ranges)
    }

    /// Locate the interior stagnation stations on one approach section for a
    /// trial opening split.
    ///
    /// `stage` is the trial water surface on that approach and `discharges`
    /// holds the opening discharges in authored order. A fixed stagnation
    /// point keeps its authored station. A floating point is placed where the
    /// strip conveyance from the section's left end matches the cumulative
    /// discharge fraction (see the module documentation). If the section
    /// carries no conveyance at the stage, a floating point stays at the
    /// middle of its range.
    pub fn locate_stagnation_points(
        &self,
        face: ApproachFace,
        section: &Section,
        stage: f32,
        discharges: &[f32],
    ) -> Result<Vec<f32>> {
        ensure!(
            discharges.len() == self.openings.len()
                && discharges.iter().all(|q| q.is_finite() && *q >= 0.0),
            "{}: invalid opening discharges for the stagnation search",
            self.name
        );
        ensure!(stage.is_finite(), "invalid stagnation-search stage");
        let total = sum_f32(discharges.iter().copied());
        ensure!(total > 0.0, "{}: no discharge to partition", self.name);
        let extent = section_extent(section)?;
        let ranges = self.stagnation_ranges(face)?;
        for range in &ranges {
            ensure!(
                extent.left <= range.left && range.right <= extent.right,
                "{}: {face:?} stagnation limits {}..{} are outside {}",
                self.name,
                range.left,
                range.right,
                section.id,
            );
        }
        if ranges.iter().all(|range| range.left == range.right) {
            return Ok(ranges.iter().map(|range| range.left).collect());
        }

        let whole = strip_conveyance(section, extent, extent.right, stage)?;
        let mut cumulative = 0.0f32;
        let mut stations = Vec::with_capacity(ranges.len());
        for (range, &flow) in ranges.iter().zip(discharges) {
            cumulative += flow;
            let station = if range.left == range.right {
                range.left
            } else if whole <= 0.0 {
                0.5 * (range.left + range.right)
            } else {
                let target = (cumulative / total).min(1.0) * whole;
                let residual = |station| {
                    Ok::<_, anyhow::Error>(
                        strip_conveyance(section, extent, station, stage)? - target,
                    )
                };
                bisect_stagnation(*range, residual)?
            };
            stations.push(station);
        }
        Ok(stations)
    }

    /// Locate the stagnation stations on both approaches. The upstream search
    /// uses the trial headwater and the downstream search the receiving stage.
    pub fn locate_stagnation_stations(
        &self,
        approaches: [&Section; 2],
        stages: [f32; 2],
        discharges: &[f32],
    ) -> Result<StagnationStations> {
        Ok(StagnationStations {
            upstream: self.locate_stagnation_points(
                ApproachFace::Upstream,
                approaches[0],
                stages[0],
                discharges,
            )?,
            downstream: self.locate_stagnation_points(
                ApproachFace::Downstream,
                approaches[1],
                stages[1],
                discharges,
            )?,
        })
    }

    /// Prepare the upstream and downstream approaches of every opening for a
    /// set of interior stagnation stations. Each opening keeps the strip
    /// between its two stagnation points; the outside openings extend to the
    /// surveyed section ends. Stations and banks remain in the surveyed
    /// reference frame and exterior ground is ineffective without a wall.
    pub fn partition_approaches_at(
        &self,
        approaches: [&Section; 2],
        stations: &StagnationStations,
    ) -> Result<Vec<[Section; 2]>> {
        let count = self.openings.len();
        ensure!(count > 0, "{}: no openings", self.name);
        let faces = [&stations.upstream, &stations.downstream];
        let mut sides = Vec::with_capacity(2);
        for (section, interior) in approaches.into_iter().zip(faces) {
            ensure!(
                interior.len() + 1 == count,
                "{}: expected {} stagnation stations, found {}",
                self.name,
                count - 1,
                interior.len()
            );
            let extent = section_extent(section)?;
            let mut bounds = Vec::with_capacity(count + 1);
            bounds.push(extent.left);
            bounds.extend(interior.iter().copied());
            bounds.push(extent.right);
            ensure!(
                bounds.iter().all(|s| s.is_finite())
                    && bounds.windows(2).all(|pair| pair[0] <= pair[1]),
                "{}: stagnation stations are not ordered inside {}",
                self.name,
                section.id
            );
            sides.push(
                bounds
                    .windows(2)
                    .map(|pair| {
                        let kept = StagnationLimits {
                            left: pair[0],
                            right: pair[1],
                        };
                        opening_section(section, extent, kept)
                    })
                    .collect::<Vec<_>>(),
            );
        }
        let downstream = sides.pop().expect("two approaches");
        let upstream = sides.pop().expect("two approaches");
        Ok(upstream
            .into_iter()
            .zip(downstream)
            .map(|(upstream, downstream)| [upstream, downstream])
            .collect())
    }
}

/// The surveyed station extent of an approach section.
pub(super) fn section_extent(section: &Section) -> Result<StagnationLimits> {
    let (first, last) = section
        .points
        .first()
        .zip(section.points.last())
        .context("missing approach section endpoints")?;
    ensure!(
        first[0].is_finite() && last[0].is_finite() && first[0] < last[0],
        "invalid approach section extent"
    );
    Ok(StagnationLimits {
        left: first[0],
        right: last[0],
    })
}

/// The approach strip kept by one opening. Exterior ground is permanently
/// ineffective and its boundary adds no wall.
pub(super) fn opening_section(
    section: &Section,
    extent: StagnationLimits,
    kept: StagnationLimits,
) -> Section {
    let mut section = section.clone();
    if kept != extent {
        section.ineffective = opening_ineffective_limits(&section.ineffective, extent, kept);
        // Critical stages may be cached by section identifier.
        section.id = format!("{} [{}, {}]", section.id, kept.left, kept.right);
    }
    section
}

/// Total conveyance of the approach strip from its left end to `station`.
fn strip_conveyance(
    section: &Section,
    extent: StagnationLimits,
    station: f32,
    stage: f32,
) -> Result<f32> {
    if station <= extent.left {
        return Ok(0.0);
    }
    let kept = StagnationLimits {
        left: extent.left,
        right: station.min(extent.right),
    };
    let strip = opening_section(section, extent, kept);
    let row = crate::bridge::section_row(&strip, stage)?;
    let conveyance = sum_f32(row[7..10].iter().copied());
    ensure!(
        conveyance.is_finite() && conveyance >= 0.0,
        "invalid strip conveyance"
    );
    Ok(conveyance)
}

/// Bisect a continuous residual inside a stagnation range. Without a sign
/// change the point stays at the left limit when the residual there is
/// already nonnegative, otherwise at the right limit.
fn bisect_stagnation(
    range: StagnationLimits,
    mut residual: impl FnMut(f32) -> Result<f32>,
) -> Result<f32> {
    let (mut low, mut high) = (range.left, range.right);
    if residual(low)? >= 0.0 {
        return Ok(low);
    }
    if residual(high)? <= 0.0 {
        return Ok(high);
    }
    for _ in 0..MAX_BISECTIONS {
        if high - low <= STAGNATION_STATION_TOLERANCE {
            break;
        }
        let middle = 0.5 * (low + high);
        if middle <= low || middle >= high {
            break;
        }
        if residual(middle)? < 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    Ok(0.5 * (low + high))
}

#[cfg(test)]
mod tests {
    use super::super::tests::{
        flat_section, kentwood_crossing, kentwood_downstream, kentwood_upstream,
    };
    use super::super::{Opening, OpeningKind};
    use super::*;

    fn crossing(limits: &[[f32; 4]]) -> MultipleOpening {
        MultipleOpening {
            structure_index: 0,
            name: "synthetic".into(),
            openings: limits
                .iter()
                .map(|s| Opening {
                    kind: OpeningKind::Culvert,
                    upstream: StagnationLimits {
                        left: s[0],
                        right: s[1],
                    },
                    downstream: StagnationLimits {
                        left: s[2],
                        right: s[3],
                    },
                })
                .collect(),
        }
    }

    #[test]
    fn ranges_classify_fixed_floating_gap_and_covered_limits() -> Result<()> {
        let fixed_and_overlap = crossing(&[[0.0, 40.0, 0.0, 50.0], [40.0, 100.0, 30.0, 100.0]]);
        assert_eq!(
            fixed_and_overlap.stagnation_ranges(ApproachFace::Upstream)?,
            [StagnationLimits {
                left: 40.0,
                right: 40.0
            }]
        );
        assert_eq!(
            fixed_and_overlap.stagnation_ranges(ApproachFace::Downstream)?,
            [StagnationLimits {
                left: 30.0,
                right: 50.0
            }]
        );
        let gap = crossing(&[[0.0, 40.0, 0.0, 40.0], [45.0, 100.0, 40.0, 100.0]]);
        assert!(gap.stagnation_ranges(ApproachFace::Upstream).is_err());
        assert!(gap.stagnation_ranges(ApproachFace::Downstream).is_ok());
        // The middle opening's strip would be covered by both overlaps.
        let covered = crossing(&[
            [0.0, 60.0, 0.0, 60.0],
            [40.0, 70.0, 40.0, 70.0],
            [50.0, 100.0, 65.0, 100.0],
        ]);
        assert!(covered.stagnation_ranges(ApproachFace::Upstream).is_err());
        assert!(covered.stagnation_ranges(ApproachFace::Downstream).is_ok());
        Ok(())
    }

    #[test]
    fn meeting_limits_keep_the_fixed_partition_for_any_split() -> Result<()> {
        let crossing = crossing(&[[10.0, 45.0, 12.0, 55.0], [45.0, 80.0, 55.0, 85.0]]);
        let section = flat_section(100.0, 0.0);
        for split in [[1.0, 99.0], [50.0, 50.0], [99.0, 1.0], [0.0, 10.0]] {
            let stations =
                crossing.locate_stagnation_stations([&section, &section], [5.0, 5.0], &split)?;
            assert_eq!(stations.upstream, [45.0]);
            assert_eq!(stations.downstream, [55.0]);
            let floating = crossing.partition_approaches_at([&section, &section], &stations)?;
            let fixed = crossing.fixed_partition_approaches([&section, &section])?;
            for (a, b) in floating.iter().flatten().zip(fixed.iter().flatten()) {
                assert_eq!(a.id, b.id);
                assert_eq!(a.points, b.points);
                let blocks = |s: &Section| {
                    s.ineffective
                        .iter()
                        .map(|b| [b.left, b.right])
                        .collect::<Vec<_>>()
                };
                assert_eq!(blocks(a), blocks(b));
            }
        }
        Ok(())
    }

    #[test]
    fn uniform_section_places_the_point_at_the_discharge_fraction() -> Result<()> {
        // A wide flat channel with uniform roughness: strip conveyance is
        // nearly linear in width, so the stagnation point divides the width
        // in proportion to the discharges.
        let crossing = crossing(&[[0.0, 70.0, 0.0, 70.0], [30.0, 100.0, 30.0, 100.0]]);
        let section = flat_section(100.0, 0.0);
        for (left_share, expected) in [(0.4, 40.0), (0.5, 50.0), (0.6, 60.0)] {
            let flows = [left_share * 100.0, (1.0 - left_share) * 100.0];
            let points =
                crossing.locate_stagnation_points(ApproachFace::Upstream, &section, 5.0, &flows)?;
            assert!(
                (points[0] - expected).abs() < 1.0,
                "share {left_share}: {points:?}"
            );
            let whole = strip_conveyance(&section, section_extent(&section)?, 100.0, 5.0)?;
            let left = strip_conveyance(&section, section_extent(&section)?, points[0], 5.0)?;
            assert!(((left / whole) - left_share).abs() < 1.0e-3);
        }
        Ok(())
    }

    #[test]
    fn overlap_limits_clamp_the_conveyance_point() -> Result<()> {
        let crossing = crossing(&[[0.0, 60.0, 0.0, 60.0], [40.0, 100.0, 40.0, 100.0]]);
        let section = flat_section(100.0, 0.0);
        let at = |flows: [f32; 2]| {
            crossing
                .locate_stagnation_points(ApproachFace::Downstream, &section, 5.0, &flows)
                .map(|p| p[0])
        };
        assert_eq!(at([5.0, 95.0])?, 40.0);
        assert_eq!(at([95.0, 5.0])?, 60.0);
        assert_eq!(at([0.0, 10.0])?, 40.0);
        assert_eq!(at([10.0, 0.0])?, 60.0);
        // Dry approach: the floating point stays in the middle of its range.
        assert_eq!(
            crossing.locate_stagnation_points(
                ApproachFace::Upstream,
                &section,
                -1.0,
                &[1.0, 1.0]
            )?,
            [50.0]
        );
        assert!(at([0.0, 0.0]).is_err());
        Ok(())
    }

    #[test]
    fn deeper_ground_draws_the_stagnation_point_toward_it() -> Result<()> {
        // Left half deep, right half shallow. Equal discharges need less
        // than half the width on the deep (left) side.
        let mut section = flat_section(100.0, 0.0);
        section.points = vec![[0.0, 0.0], [50.0, 0.0], [50.0, 3.0], [100.0, 3.0]];
        let crossing = crossing(&[[0.0, 80.0, 0.0, 80.0], [20.0, 100.0, 20.0, 100.0]]);
        let point = crossing.locate_stagnation_points(
            ApproachFace::Upstream,
            &section,
            5.0,
            &[50.0, 50.0],
        )?[0];
        assert!((20.0..50.0).contains(&point), "{point}");
        Ok(())
    }

    #[test]
    fn three_openings_partition_each_overlap_from_cumulative_flow() -> Result<()> {
        let crossing = crossing(&[
            [0.0, 40.0, 0.0, 40.0],
            [20.0, 80.0, 25.0, 75.0],
            [60.0, 100.0, 60.0, 100.0],
        ]);
        let section = flat_section(100.0, 0.0);
        let flows = [30.0, 40.0, 30.0];
        let stations =
            crossing.locate_stagnation_stations([&section, &section], [5.0, 5.0], &flows)?;
        let extent = section_extent(&section)?;
        let whole = strip_conveyance(&section, extent, extent.right, 5.0)?;
        for side in [&stations.upstream, &stations.downstream] {
            assert_eq!(side.len(), 2);
            // Each point divides the conveyance at the cumulative discharge
            // fraction (0.3, then 0.7), close to the width fractions.
            for (&station, fraction) in side.iter().zip([0.3, 0.7]) {
                let left = strip_conveyance(&section, extent, station, 5.0)?;
                assert!(((left / whole) - fraction).abs() < 1.0e-3, "{side:?}");
                assert!((station - 100.0 * fraction).abs() < 2.0, "{side:?}");
            }
        }
        let partitions = crossing.partition_approaches_at([&section, &section], &stations)?;
        assert_eq!(partitions.len(), 3);
        // The middle opening is masked on both sides at the located stations.
        let middle = &partitions[1][0];
        let bounds: Vec<_> = middle
            .ineffective
            .iter()
            .map(|b| [b.left, b.right])
            .collect();
        assert_eq!(
            bounds,
            [[0.0, stations.upstream[0]], [stations.upstream[1], 100.0]]
        );
        // Out-of-order or misplaced stations are refused.
        let mut bad = stations.clone();
        bad.downstream.reverse();
        assert!(
            crossing
                .partition_approaches_at([&section, &section], &bad)
                .is_err()
        );
        bad = stations.clone();
        bad.upstream.pop();
        assert!(
            crossing
                .partition_approaches_at([&section, &section], &bad)
                .is_err()
        );
        Ok(())
    }

    #[test]
    fn bisection_stays_within_the_station_tolerance() -> Result<()> {
        let range = StagnationLimits {
            left: 10.0,
            right: 90.0,
        };
        let root = bisect_stagnation(range, |s| Ok(s - 37.3))?;
        assert!((root - 37.3).abs() <= STAGNATION_STATION_TOLERANCE);
        assert_eq!(bisect_stagnation(range, |_| Ok(0.0))?, 10.0);
        assert_eq!(bisect_stagnation(range, |_| Ok(-1.0))?, 90.0);
        assert!(bisect_stagnation(range, |_| anyhow::bail!("dry")).is_err());
        Ok(())
    }

    #[test]
    fn kentwood_layout_floats_inside_both_authored_overlaps() -> Result<()> {
        let crossing = kentwood_crossing();
        let ranges = |face| {
            crossing.stagnation_ranges(face).map(|ranges| {
                ranges
                    .into_iter()
                    .map(|r| [r.left, r.right])
                    .collect::<Vec<_>>()
            })
        };
        // Culvert/main bridge and main/relief bridge overlaps on both faces.
        assert_eq!(
            ranges(ApproachFace::Upstream)?,
            [[310.0, 390.0], [700.0, 880.0]]
        );
        assert_eq!(
            ranges(ApproachFace::Downstream)?,
            [[310.0, 390.0], [700.0, 880.0]]
        );
        assert!(
            crossing
                .fixed_partition_approaches([&kentwood_upstream(), &kentwood_downstream()])
                .is_err()
        );

        let [upstream, downstream] = [kentwood_upstream(), kentwood_downstream()];
        for (stage, flows) in [
            (214.0, [300.0, 3000.0, 1700.0]),
            (217.0, [600.0, 4000.0, 5400.0]),
            (219.5, [100.0, 9000.0, 900.0]),
        ] {
            let stations = crossing.locate_stagnation_stations(
                [&upstream, &downstream],
                [stage, stage - 0.5],
                &flows,
            )?;
            for (side, ranges) in [
                (&stations.upstream, ranges(ApproachFace::Upstream)?),
                (&stations.downstream, ranges(ApproachFace::Downstream)?),
            ] {
                for (station, [left, right]) in side.iter().zip(ranges) {
                    assert!((left..=right).contains(station), "{station} {left} {right}");
                }
            }
            let partitions =
                crossing.partition_approaches_at([&upstream, &downstream], &stations)?;
            assert_eq!(partitions.len(), 3);
            for [us, ds] in &partitions {
                assert_eq!(us.points, upstream.points);
                assert_eq!(ds.points, downstream.points);
            }
        }
        Ok(())
    }

    #[test]
    fn kentwood_ineffective_overlaps_hold_the_point_at_a_limit_until_overtopped() -> Result<()> {
        // The authored ineffective areas at 5.41 cover 303-420 and 677-930
        // (elevation 216.4), so both overlaps carry no conveyance below that
        // elevation and each stagnation point sits at a limit. Above the
        // blocks, the overlap ground is effective and the point can float.
        let crossing = kentwood_crossing();
        let upstream = kentwood_upstream();
        let low = crossing.locate_stagnation_points(
            ApproachFace::Upstream,
            &upstream,
            214.0,
            &[300.0, 3000.0, 1700.0],
        )?;
        assert!(low[0] == 310.0 || low[0] == 390.0, "{low:?}");
        assert!(low[1] == 700.0 || low[1] == 880.0, "{low:?}");

        // A culvert share that the 0-310 strip cannot carry moves the first
        // point to the right limit; a relief share smaller than the strip
        // right of 880 moves the second point to the right limit too.
        let k = |station| {
            strip_conveyance(
                &upstream,
                section_extent(&upstream).unwrap(),
                station,
                214.0,
            )
        };
        let whole = k(1850.0)?;
        assert!(k(310.0)? < 0.2 * whole && k(390.0)? == k(310.0)?);
        let shifted = crossing.locate_stagnation_points(
            ApproachFace::Upstream,
            &upstream,
            214.0,
            &[0.2 * 5000.0, 0.79 * 5000.0, 0.01 * 5000.0],
        )?;
        assert_eq!(shifted, [390.0, 880.0]);

        let high = crossing.locate_stagnation_points(
            ApproachFace::Upstream,
            &upstream,
            219.0,
            &[1000.0, 6000.0, 3000.0],
        )?;
        assert!(high[0] > 310.0 && high[0] <= 390.0, "{high:?}");
        Ok(())
    }
}
