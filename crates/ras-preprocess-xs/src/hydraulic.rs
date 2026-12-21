use anyhow::{Result, ensure};

use crate::{IneffectiveBlock, Levee, Section};

pub const VALUE_COLUMNS: usize = 23;
const MANNING_US: f32 = 1.48592;
const MAX_MANNING_BREAKS: usize = 20;
const CHANNEL: usize = 1;
const TWO_THIRDS: f32 = 2.0 / 3.0;
const FIVE_THIRDS: f32 = 5.0 / 3.0;
const THREE_HALVES: f32 = 1.5;
const COMPOSITE_CHANNEL_SLOPE: f32 = 5.0;
pub(crate) const WET_ELEVATION_TOLERANCE: f32 = 0.0001;
const MIN_STORED_CONVEYANCE: f32 = 0.0001;
const MIN_STORED_OVERBANK_AREA: f32 = 0.0001;

#[derive(Clone, Copy, Debug)]
pub struct ElevationGrid {
    pub start: f32,
    pub increment: f32,
    pub count: i32,
}

impl ElevationGrid {
    /// The first grid elevation: the requested start, or `ZMN` + 0.05 when
    /// the request is at or below `ZMN` = `bed` + 0.01. `bed` is the section's
    /// effective minimum ([`Section::effective_minimum`](crate::Section::effective_minimum)).
    pub(crate) fn effective_start(self, bed: f32) -> f32 {
        let minimum = bed + 0.01;
        if self.start <= minimum {
            minimum + 0.05
        } else {
            self.start
        }
    }

    /// Row 0 (`invert`), then the grid from the effective start over the
    /// effective minimum `bed`.
    pub fn elevations(self, invert: f32, bed: f32) -> Result<Vec<f32>> {
        ensure!(
            invert.is_finite() && bed.is_finite(),
            "cross-section invert is not finite"
        );
        ensure!(
            self.count > 0
                && self.start.is_finite()
                && self.increment.is_finite()
                && self.increment > 0.0,
            "invalid cross-section HTAB grid: {self:?}"
        );
        let start = self.effective_start(bed);
        let top = start + self.count as f32 * self.increment;
        ensure!(
            top.is_finite(),
            "cross-section HTAB top elevation is not finite"
        );

        let mut elevations = vec![invert];
        let mut elevation = start;
        while elevation <= top {
            elevations.push(elevation);
            let next = elevation + self.increment;
            ensure!(
                next > elevation,
                "cross-section HTAB increment does not advance at {elevation}"
            );
            elevation = next;
        }
        Ok(elevations)
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Point {
    station: f32,
    pub(crate) elevation: f32,
}

impl From<[f32; 2]> for Point {
    fn from([station, elevation]: [f32; 2]) -> Self {
        Self { station, elevation }
    }
}

impl Point {
    // Waterline station on the edge to `other`, interpolated from this point.
    fn crossing(self, other: Self, water: f32) -> f32 {
        self.station
            + (water - self.elevation) * (other.station - self.station)
                / (other.elevation - self.elevation)
    }

    pub(crate) fn at_station(self, other: Self, station: f32) -> Self {
        Self {
            station,
            elevation: other.elevation
                + (station - other.station) * (self.elevation - other.elevation)
                    / (self.station - other.station),
        }
    }
}

struct Segment {
    a: Point,
    b: Point,
    // The authored terrain segment containing this piece. Native finds the
    // waterline on the authored segment before applying station cuts.
    parent: [Point; 2],
    parent_index: usize,
    // Elevation of the authored point after the parent segment.
    after: Option<f32>,
    length: f32,
    // Manning row at or left of the left station. A vertical face takes the
    // roughness interval on its left (breakpoints strictly below it).
    roughness: usize,
    // The piece starts at a computational cut: a bank, Manning break,
    // ineffective-flow cut, levee station or slice station.
    starts_at_cut: bool,
}

#[derive(Clone, Copy, Default)]
struct Measures {
    area: f32,
    perimeter: f32,
    width: f64,
}

impl Measures {
    fn add(&mut self, other: Self) {
        self.area += other.area;
        self.perimeter += other.perimeter;
        self.width += other.width;
    }
}

/// The wet part of one sub-edge, with the bed elevations and the width its
/// area used.
#[derive(Clone, Copy, Default)]
struct Wet {
    measures: Measures,
    beds: [f32; 2],
    width: f32,
}

impl Wet {
    fn is_dry(&self) -> bool {
        self.measures.area == 0.0 && self.measures.perimeter == 0.0 && self.measures.width == 0.0
    }

    // Effective area inside a permanent block above its crest: the gross
    // expression with both beds raised to the crest.
    fn clamped_area(&self, water: f32, crest: f32) -> f32 {
        ((water - self.beds[0].max(crest)) + (water - self.beds[1].max(crest))) * self.width * 0.5
    }
}

impl Segment {
    // Recover the clipped wet extent exactly from the binary64 width.
    fn clipped_extent(&self, wet: Measures, water: f32, left_crest: bool) -> (f32, f32) {
        let left_wet = self.a.elevation < water
            || (self.a.elevation == water && self.parent[0].elevation < water);
        if left_wet || left_crest {
            (
                self.a.station,
                (f64::from(self.a.station) + wet.width) as f32,
            )
        } else {
            (
                (f64::from(self.b.station) - wet.width) as f32,
                self.b.station,
            )
        }
    }

    /// Whether the authored segment strictly straddles the surface and one
    /// end of this sub-edge is a cut lying exactly on it. The waterline is
    /// then the crossing on the authored segment, which can fall on either
    /// side of the cut.
    fn cut_on_surface(&self, water: f32) -> bool {
        let [pa, pb] = self.parent;
        pa.elevation.min(pb.elevation) < water
            && water < pa.elevation.max(pb.elevation)
            && ((self.a.elevation == water && self.a.station != pa.station)
                || (self.b.elevation == water && self.b.station != pb.station))
    }

    fn wet(&self, water: f32, left_crest: bool, right_crest: bool, outer_right: bool) -> Wet {
        let a = water - self.a.elevation;
        let b = water - self.b.elevation;
        let width = self.b.station - self.a.station;
        let on_surface = !left_crest && !right_crest && self.cut_on_surface(water);
        if a <= 0.0 && b <= 0.0 && !on_surface {
            return Wet::default();
        }
        if (a >= 0.0 || left_crest) && (b >= 0.0 || right_crest) && !on_surface {
            // A spill crest above the surface lies on the waterline: zero depth
            // in the area, and its edges measure perimeter to the surface.
            let perimeter = if left_crest || right_crest {
                let dz = self.b.elevation.min(water) - self.a.elevation.min(water);
                (width * width + dz * dz).sqrt()
            } else {
                self.length
            };
            return Wet {
                measures: Measures {
                    area: (a.max(0.0) + b.max(0.0)) * width * 0.5,
                    perimeter,
                    width: f64::from(self.b.station) - f64::from(self.a.station),
                },
                beds: [self.a.elevation.min(water), self.b.elevation.min(water)],
                width,
            };
        }
        if width == 0.0 {
            return Wet {
                measures: Measures {
                    perimeter: a.max(b),
                    ..Measures::default()
                },
                ..Wet::default()
            };
        }
        let [pa, pb] = self.parent;
        // Waterline stations interpolate from the right endpoint of the
        // authored segment. The section's outermost right crossing, where the
        // wet extent ends, interpolates from its wet left endpoint instead.
        let (other, base) = if outer_right { (pb, pa) } else { (pa, pb) };
        let intersection = (base.station
            + (water - base.elevation) * (other.station - base.station)
                / (other.elevation - base.elevation))
            .clamp(self.a.station, self.b.station);
        // The waterline station is rounded to binary32. Interpolate the bed at
        // that station from the right endpoint before integrating the clipped
        // segment. On steep faces the clipped bed can differ from the water level.
        let mut edge = pa.at_station(pb, intersection);
        let dry = if pa.elevation < water { pb } else { pa };
        if a <= 0.0 || intersection == dry.station {
            // The entering edge caps a rounded bed elevation at the surface. An
            // exit crossing caps it only when it rounds onto the dry point.
            edge.elevation = edge.elevation.min(water);
        }
        // The wet side is the authored segment's: on a sub-edge with a cut
        // exactly on the surface it need not be the sub-edge end below it.
        let left_wet = pa.elevation < water;
        let wet = if left_wet { self.a } else { self.b };
        let width = if left_wet {
            edge.station - wet.station
        } else {
            wet.station - edge.station
        };
        let dz = edge.elevation - wet.elevation;
        Wet {
            measures: Measures {
                area: ((water - wet.elevation) + (water - edge.elevation)) * width * 0.5,
                perimeter: (width * width + dz * dz).sqrt(),
                width: (f64::from(edge.station) - f64::from(wet.station)).abs(),
            },
            beds: [wet.elevation, edge.elevation],
            width,
        }
    }
}

impl Segment {
    // The wet part of a sub-edge whose run starts at `start`, inside the
    // sub-edge, with the bed there capped at the surface. When the sub-edge's
    // right end is dry the run is an ordinary short run that ends at the exit
    // crossing, interpolated from the authored segment's right endpoint.
    fn wet_from(&self, start: f32, bed: f32, water: f32) -> Wet {
        let edge = Point {
            station: start,
            elevation: bed.min(water),
        };
        let end = if self.b.elevation < water {
            self.b
        } else {
            let [pa, pb] = self.parent;
            Point {
                station: pb.crossing(pa, water).clamp(start, self.b.station),
                elevation: water,
            }
        };
        let width = end.station - edge.station;
        let dz = edge.elevation - end.elevation;
        Wet {
            measures: Measures {
                area: ((water - end.elevation) + (water - edge.elevation)) * width * 0.5,
                perimeter: (width * width + dz * dz).sqrt(),
                width: f64::from(end.station) - f64::from(edge.station),
            },
            beds: [end.elevation, edge.elevation],
            width,
        }
    }
}

/// One evaluated sub-edge.
struct Raw {
    wet: Wet,
    left: f32,
    right: f32,
    gap_before: bool,
}

/// A native interval: the wet sub-edges between two computational cuts within
/// one wet run. Its flags come from the binary32 midpoint of its wet extent.
#[derive(Default)]
struct Interval {
    start: usize,
    end: usize,
    first: Option<usize>,
    last: usize,
    left: f32,
    right: f32,
    gross: Measures,
    effective_area: f32,
    // Edge perimeters, with the left terminal wall on the first sub-edge.
    perimeter: f32,
    // Overtopped levee faces, added after the edges.
    face: f32,
    zone: usize,
    roughness: usize,
    inactive: bool,
    // Crest of the overtopped permanent block that holds the interval.
    crest: Option<f32>,
    gap_before: bool,
    // Top width of the lid merged into the interval.
    lid_width: f64,
}

impl Interval {
    fn is_wet(&self) -> bool {
        self.first.is_some()
    }
}

/// Per-thread buffers reused by every evaluation, which avoids contending on
/// the allocator when sections are evaluated in parallel.
#[derive(Default)]
struct Scratch {
    raws: Vec<Raw>,
    intervals: Vec<Interval>,
}

thread_local! {
    static SCRATCH: std::cell::RefCell<Scratch> = std::cell::RefCell::new(Scratch::default());
}

// A NaN (blank) crest is never overtopped: it behaves as an infinite crest,
// for the cut and for the classification.
pub(crate) fn crest(block: &IneffectiveBlock) -> f32 {
    if block.elevation.is_nan() {
        f32::MAX
    } else {
        block.elevation
    }
}

// The bed at a station: an authored elevation at an authored station,
// otherwise interpolated on the bracketing pair from its right point. At a
// station with two authored points, the lower-bound lookup (rightward walks,
// left block cuts) returns the first and the upper-bound lookup (leftward
// walks, right block cuts) the last.
pub(crate) fn bed_at(points: &[[f32; 2]], station: f32, last_duplicate: bool) -> f32 {
    if last_duplicate {
        let index = points.partition_point(|p| p[0] <= station);
        if index == 0 {
            return points[0][1];
        }
        if points[index - 1][0] == station || index == points.len() {
            return points[index - 1][1];
        }
        return Point::from(points[index - 1])
            .at_station(Point::from(points[index]), station)
            .elevation;
    }
    let index = points.partition_point(|p| p[0] < station);
    if index == points.len() {
        return points[index - 1][1];
    }
    if index == 0 || points[index][0] == station {
        return points[index][1];
    }
    Point::from(points[index - 1])
        .at_station(Point::from(points[index]), station)
        .elevation
}

// The native walker's retry starts: s_k = s_(k-1) + (k * k) * 0.001, each
// operation rounded to binary32, for k = 1 to 21, stopping once a start
// passes the last authored station.
fn retry_starts(origin: f32, last: f32) -> impl Iterator<Item = f32> {
    (1..=21u8)
        .scan(origin, |start, k| {
            let k = f32::from(k);
            *start += (k * k) * 0.001;
            Some(*start)
        })
        .take_while(move |start| *start <= last)
}

// Crest crossing on the authored pair a-b, interpolated from the below-crest
// point b.
fn crest_crossing(a: [f32; 2], b: [f32; 2], crest: f32) -> f32 {
    if a[1] == crest {
        return a[0];
    }
    if a[0] == b[0] {
        return b[0];
    }
    ((b[0] - a[0]) * (b[1] - crest)) / (a[1] - b[1]) + b[0]
}

// Walk inward from a station to the first authored point strictly below the
// crest and return the crest crossing before it.
fn crest_walk(points: &[[f32; 2]], station: f32, crest: f32, rightward: bool) -> Option<f32> {
    if rightward {
        let start = points.partition_point(|p| p[0] < station);
        (start..points.len())
            .find(|&j| points[j][1] < crest)
            .map(|j| {
                if j == 0 {
                    points[0][0]
                } else {
                    crest_crossing(points[j - 1], points[j], crest)
                }
            })
    } else {
        let end = points.partition_point(|p| p[0] <= station);
        (0..end).rev().find(|&j| points[j][1] < crest).map(|j| {
            if j + 1 == points.len() {
                points[j][0]
            } else {
                crest_crossing(points[j + 1], points[j], crest)
            }
        })
    }
}

// The two cuts of a permanent block above its crest. When the bed at a block
// edge lies above the crest, the cut moves inward to the first crest crossing.
// A failed walk retries from starts shifted toward increasing station.
pub(crate) fn crest_cuts(points: &[[f32; 2]], block: &IneffectiveBlock) -> Option<[f32; 2]> {
    let first = points[0][0];
    let last = points[points.len() - 1][0];
    if block.elevation.is_nan() || !(first < block.right && block.left < last) {
        return None;
    }
    let c = block.elevation;
    let cut = |edge: f32, rightward: bool| {
        let clamp = |x: f32| if rightward { x.max(edge) } else { x.min(edge) };
        // The left cut walks rightward from the first duplicate, the right
        // cut leftward from the last.
        if bed_at(points, edge, !rightward) <= c {
            return edge;
        }
        if let Some(x) = crest_walk(points, edge, c, rightward) {
            return clamp(x);
        }
        // Retries begin only when the walk found no below-crest point beyond
        // the edge, so any crossing a retry's walk finds lies between the edge
        // and the shifted start and clamps back onto the edge. Only a shifted
        // start can end the retries; it is not clamped.
        for start in retry_starts(edge, last) {
            // In retry mode the bed is looked up on the far side of a face.
            if bed_at(points, start, rightward) <= c {
                // The authored point strictly beyond the shifted start on the
                // walking side.
                let side = if rightward {
                    points.iter().find(|p| p[0] > start)
                } else {
                    points.iter().rev().find(|p| p[0] < start)
                };
                if side.is_some_and(|p| p[1] < c) {
                    return start;
                }
            }
        }
        edge
    };
    Some([
        cut(block.left.max(first), true),
        cut(block.right.min(last), false),
    ])
}

// Walk right from authored point `from` to the first point below the surface
// and return the entering crossing before it, interpolated from that point.
fn water_walk(points: &[[f32; 2]], from: usize, water: f32) -> Option<f32> {
    (from..points.len())
        .find(|&j| points[j][1] < water)
        .map(|j| {
            if j == 0 {
                points[0][0]
            } else {
                crest_crossing(points[j - 1], points[j], water)
            }
        })
}

// The start of an interior wet run whose entering crossing clamped onto the
// previous run's exit station: the native walker's retry with the waterline
// as its target. A shifted start whose bed is at or below the surface, with
// the next authored point strictly to its right below the surface, starts the
// run itself. Otherwise a walk to the right must find a crossing that differs
// from the exit station once clamped to it.
fn interior_run_start(points: &[[f32; 2]], exit: f32, water: f32) -> Option<f32> {
    let last = points[points.len() - 1][0];
    retry_starts(exit, last).find_map(|start| {
        let next = points.partition_point(|p| p[0] <= start);
        // In retry mode a rightward walk looks the bed up past a face.
        let from = if bed_at(points, start, true) <= water {
            if points.get(next).is_some_and(|p| p[1] < water) {
                return Some(start);
            }
            next
        } else {
            points.partition_point(|p| p[0] < start)
        };
        water_walk(points, from, water)
            .map(|x| x.max(exit))
            .filter(|x| *x != exit)
    })
}

// The interior walker's test at a start exactly on a vertical face
// With the builder's face argument set, a rightward walk whose
// start station is shared by two or more authored points reads the first
// duplicate (lower-bound lookup) and the last (upper-bound lookup). When the
// face's upper point is at or above the surface, its lower point below it and
// the surface above the face's mid-height, the walk returns the start itself:
// the run starts on the face. Otherwise the round-3 test applies.
fn starts_on_face(points: &[[f32; 2]], start: f32, water: f32) -> bool {
    let first = points.partition_point(|p| p[0] < start);
    let end = points.partition_point(|p| p[0] <= start);
    if end < first + 2 {
        return false;
    }
    let (upper, lower) = (points[first][1], points[end - 1][1]);
    upper >= water && lower < water && (upper - water) < (water - lower)
}

// The block that owns an interval with this midpoint. Native searches the
// block right stations for the first one above the midpoint and accepts that
// block when its left station lies strictly below the midpoint. Blocks are
// disjoint and in station order (`read_geometry` sorts them, as HEC-RAS does).
pub(crate) fn owning_block(blocks: &[IneffectiveBlock], mid: f32) -> Option<&IneffectiveBlock> {
    blocks
        .get(blocks.partition_point(|block| block.right <= mid))
        .filter(|block| block.left < mid)
}

#[derive(Clone, Copy)]
enum LeftWallOrder {
    BeforeEdges,
    AfterEdges,
}

pub(crate) struct PreparedSection<'a> {
    section: &'a Section,
    profile_points: Vec<[f32; 2]>,
    // Set when an evaluation meets geometry whose native result is unknown.
    unresolved: std::cell::Cell<Option<&'static str>>,
    profile_changes: Vec<f32>,
    profiles: Vec<Vec<Segment>>,
    // Each levee with the ground at its station.
    levee_walls: [Option<(Levee, f32)>; 2],
    // Terminal walls above the end points. A multi-piece (lidded) section
    // has none.
    walls: bool,
    independent_right_wall: bool,
    // Piece 2 of a lidded section, prepared with the same cuts.
    lid_piece: Option<Box<PreparedSection<'a>>>,
    // True when a main-channel Manning sub-interval has a side slope steeper
    // than HEC-RAS's Composite Channel Slope (5H:1V), combining the main
    // channel into one Horton-Einstein composite roughness.
    composite_channel: bool,
}

fn ground_elevation_at(points: &[[f32; 2]], station: f32) -> f32 {
    let idx = points.partition_point(|p| p[0] < station);
    if idx == 0 {
        return points[0][1];
    }
    if idx >= points.len() {
        return points[points.len() - 1][1];
    }
    let right = Point::from(points[idx]);
    if right.station == station {
        return right.elevation;
    }
    Point::from(points[idx - 1])
        .at_station(right, station)
        .elevation
}

pub(crate) fn has_composite_channel(
    points: &[[f32; 2]],
    banks: [f32; 2],
    manning: &[[f32; 2]],
) -> bool {
    let [left, right] = banks;
    let mut stations = Vec::with_capacity(manning.len() + 2);
    stations.push(left);
    for row in &manning[1..] {
        if left < row[0] && row[0] < right && stations.last() != Some(&row[0]) {
            stations.push(row[0]);
        }
    }
    if stations.len() == 1 {
        return false;
    }
    stations.push(right);
    stations.windows(2).any(|pair| {
        let dx = pair[1] - pair[0];
        let dz =
            (ground_elevation_at(points, pair[1]) - ground_elevation_at(points, pair[0])).abs();
        dz > 0.0 && dx < COMPOSITE_CHANNEL_SLOPE * dz
    })
}

impl<'a> PreparedSection<'a> {
    pub(crate) fn new(section: &'a Section) -> Result<Self> {
        Self::with_cuts(section, &[])
    }

    /// Prepare the section with additional station cuts, such as the
    /// interior flow-distribution slice boundaries.
    pub(crate) fn with_cuts(section: &'a Section, extra_cuts: &[f32]) -> Result<Self> {
        let points = &section.points;
        ensure!(
            points.len() >= 2
                && points.iter().flatten().all(|v| v.is_finite())
                && points.windows(2).all(|p| p[0][0] <= p[1][0]),
            "invalid station/elevation profile"
        );
        let [left, right] = section.banks;
        ensure!(
            points[0][0] <= left && left < right && right <= points[points.len() - 1][0],
            "invalid bank stations"
        );
        ensure!(
            !section.manning.is_empty()
                && section.manning.len() <= MAX_MANNING_BREAKS
                && section
                    .manning
                    .iter()
                    .all(|p| p[0].is_finite() && p[1].is_finite() && p[1] > 0.0)
                && section.manning.windows(2).all(|p| p[0][0] <= p[1][0]),
            "invalid Manning's n stations or values"
        );
        // A NaN (blank) crest is admitted and behaves as an infinite crest.
        // Intentional conservative guard: requires positive-width, finite blocks (`left < right`).
        ensure!(
            section.ineffective.iter().all(|p| p.left.is_finite()
                && p.right.is_finite()
                && p.left < p.right
                && !p.elevation.is_infinite()),
            "invalid ineffective-flow limits"
        );

        // Intentional conservative guard: refuses equal left/right levee stations until
        // confirmed against native fixtures (`>=` vs native data check's `>`).
        ensure!(
            section.levees.iter().flatten().all(|levee| {
                points[0][0] <= levee.station && levee.station <= points[points.len() - 1][0]
            }) && !matches!(section.levees, [Some(l), Some(r)] if l.station >= r.station),
            "invalid cross-section levee limits"
        );
        let levee_walls = section.levees.map(|entry| {
            entry.map(|mut levee| {
                let index = points.partition_point(|p| p[0] < levee.station);
                let right = Point::from(points[index]);
                let ground = if right.station == levee.station {
                    right.elevation
                } else {
                    Point::from(points[index - 1])
                        .at_station(right, levee.station)
                        .elevation
                };
                if !levee.elevation.is_finite() {
                    levee.elevation = ground;
                }
                (levee, ground)
            })
        });
        let levees = levee_walls.map(|entry| entry.map(|(levee, _)| levee));
        let mut profile_changes: Vec<_> = section
            .ineffective
            .iter()
            .filter(|block| !block.elevation.is_nan())
            .map(|block| block.elevation.next_up())
            .chain(
                levees
                    .iter()
                    .flatten()
                    .map(|levee| levee.elevation.next_up()),
            )
            .collect();
        profile_changes.sort_by(f32::total_cmp);
        profile_changes.dedup();
        ensure!(
            section.obstructions.is_empty()
                || (section.ineffective.is_empty()
                    && section.levees.iter().flatten().all(|levee| {
                        section
                            .obstructions
                            .iter()
                            .all(|b| levee.station < b.left || b.right < levee.station)
                    })),
            "blocked obstructions combined with other flow limits require native preprocessing"
        );
        let obstruction_profile = stamp_obstructions(points, &section.obstructions)?;
        let profile = obstruction_profile.as_deref().unwrap_or(points);
        let moved: Vec<_> = section
            .ineffective
            .iter()
            .map(|block| {
                if block.permanent {
                    crest_cuts(profile, block)
                } else {
                    None
                }
            })
            .collect();
        let profiles = std::iter::once(f32::NEG_INFINITY)
            .chain(profile_changes.iter().copied())
            .map(|water| Self::segments(section, profile, levees, water, extra_cuts, &moved))
            .collect();
        Ok(Self {
            section,
            profile_points: profile.to_vec(),
            unresolved: std::cell::Cell::new(None),
            profile_changes,
            profiles,
            levee_walls,
            walls: section.lid.is_none(),
            independent_right_wall: false,
            lid_piece: match section.lid.as_ref().and_then(|lid| lid.piece.as_deref()) {
                Some(piece) => {
                    let mut prepared = Self::with_cuts(piece, extra_cuts)?;
                    prepared.walls = false;
                    Some(Box::new(prepared))
                }
                None => None,
            },
            composite_channel: has_composite_channel(points, section.banks, &section.manning),
        })
    }

    /// Whether this section applies HEC-RAS's composite main-channel roughness
    /// rule (`Composite Channel Slope = 5H:1V`).
    pub(crate) fn is_composite_channel(&self) -> bool {
        self.composite_channel
    }

    /// The wet edges of a lidded section's piece 2 at `water`, or `None`
    /// below binary32(lid minimum + 0.01), where the lid is not evaluated.
    pub(crate) fn lid_edges(&self, water: f32) -> Option<Vec<WetEdge>> {
        let lid = self.section.lid.as_ref()?;
        if water >= lid.deck() {
            self.mark_unresolved("a lidded section evaluated at its deck (piece 3)");
        }
        if water < lid.activation() {
            return None;
        }
        let piece = self.lid_piece.as_ref()?;
        let edges = piece.wet_edges_with(water, &mut Scratch::default());
        if let Some(reason) = piece.unresolved() {
            self.mark_unresolved(reason);
        }
        Some(edges)
    }

    fn segments(
        section: &Section,
        points: &[[f32; 2]],
        levees: [Option<Levee>; 2],
        water: f32,
        extra_cuts: &[f32],
        moved: &[Option<[f32; 2]>],
    ) -> Vec<Segment> {
        let [left, right] = section.banks;
        let [left_levee, right_levee] = levees.map(|entry| {
            entry
                .filter(|levee| water <= levee.elevation)
                .map(|levee| levee.station)
        });
        let mut cuts = vec![left, right];
        cuts.extend_from_slice(extra_cuts);
        cuts.extend(section.manning.iter().skip(1).map(|p| p[0]));
        for (block, moved) in section.ineffective.iter().zip(moved) {
            if water <= crest(block) {
                // At or below its crest, any block cuts at its edges. A blank
                // (NaN) crest is infinite, so such a block, permanent or not,
                // is always cut at its edges.
                cuts.extend([block.left, block.right]);
            } else if let Some(stations) = moved {
                // An overtopped permanent block cuts at its crest crossings.
                // An overtopped nonpermanent block is not cut.
                cuts.extend(stations);
            }
        }
        cuts.extend(left_levee);
        cuts.extend(right_levee);
        cuts.sort_by(f32::total_cmp);
        cuts.dedup();

        // Add the vertical extensions at the water surface during evaluation. Their
        // length depends on the elevation grid and their area and width are zero.
        let mut segments = Vec::new();
        for (parent_index, pair) in points.windows(2).enumerate() {
            let a = Point::from(pair[0]);
            let b = Point::from(pair[1]);
            let mut last = a;
            let mut push = |p: Point, q: Point| {
                // Below its crest a levee standing on a face truncates the
                // profile at the face's channel-side point: a right levee at
                // its first duplicate and a left levee at its last
                // The face itself is not integrated, and the
                // terminal wall rises from that point.
                if left_levee.is_some_and(|station| {
                    p.station < station || (p.station == station && q.station == station)
                }) || right_levee.is_some_and(|station| {
                    q.station > station || (p.station == station && q.station == station)
                }) {
                    return;
                }
                let at = p.station;
                let dx = q.station - at;
                let dz = q.elevation - p.elevation;
                let roughness = if dx == 0.0 {
                    section.manning[1..].partition_point(|n| n[0] < at)
                } else {
                    section
                        .manning
                        .partition_point(|n| n[0] <= at)
                        .saturating_sub(1)
                };
                segments.push(Segment {
                    a: p,
                    b: q,
                    parent: [a, b],
                    parent_index,
                    after: points.get(parent_index + 2).map(|p| p[1]),
                    length: (dx * dx + dz * dz).sqrt(),
                    roughness,
                    starts_at_cut: cuts.binary_search_by(|c| c.total_cmp(&at)).is_ok(),
                });
            };
            let first_cut = cuts.partition_point(|cut| *cut <= a.station);
            for &cut in cuts[first_cut..].iter().take_while(|cut| **cut < b.station) {
                let p = a.at_station(b, cut);
                push(last, p);
                last = p;
            }
            push(last, b);
        }
        segments
    }

    /// Record unresolved native behaviour met outside the evaluator.
    pub(crate) fn mark_unresolved(&self, reason: &'static str) {
        self.unresolved.set(Some(reason));
    }

    /// The unresolved native behaviour met by an earlier evaluation, if any.
    pub(crate) fn unresolved(&self) -> Option<&'static str> {
        self.unresolved.get()
    }

    fn profile(&self, water: f32) -> usize {
        self.profile_changes
            .partition_point(|crest| water >= *crest)
    }

    /// Evaluate every sub-edge at a water surface and group the sub-edges into
    /// native intervals, with their flags, effective areas and levee faces.
    fn evaluate(
        &self,
        water: f32,
        state: f32,
        scratch: &mut Scratch,
        left_wall_order: LeftWallOrder,
    ) -> &[Segment] {
        let segments = &self.profiles[self.profile(state)];
        // The evaluated profile ends at a levee below its crest.
        let [left_limit, right_limit] = self.levee_walls.map(|wall| {
            wall.filter(|(levee, _)| state <= levee.elevation)
                .map(|(levee, _)| levee.station)
        });
        let walls = self.walls_at(segments, water);
        let dry = shallow_isolated(&self.profile_points, water, [left_limit, right_limit]);
        let outer = outer_crossing(segments, water, &dry);
        let points = &self.profile_points;
        let Scratch { raws, intervals } = scratch;
        raws.clear();
        intervals.clear();
        let mut right_crest = false;
        let mut gap = true;
        // Right station of the last wet sub-edge: the exit of the previous run.
        let mut exit: Option<f32> = None;
        // A retried interior run start not yet reached.
        let mut run_start: Option<f32> = None;
        for (index, segment) in segments.iter().enumerate() {
            let left_crest = right_crest;
            // A profile truncated at a levee has no next segment to spill into.
            right_crest = index + 1 < segments.len() && spill_crest(segment, water);
            let mut wet = if dry.contains(&segment.parent_index) {
                Wet::default()
            } else {
                segment.wet(
                    water,
                    left_crest,
                    right_crest,
                    outer == Some(segment.parent_index),
                )
            };
            let (mut left, mut right) = segment.clipped_extent(wet.measures, water, left_crest);
            // A sub-edge starting at a cut exactly on the surface starts wet
            // when the crossing on its authored segment lies left of the cut.
            let starts_dry =
                if segment.cut_on_surface(water) && segment.a.elevation == water && !left_crest {
                    wet.is_dry() || left > segment.a.station
                } else {
                    water <= segment.a.elevation && !left_crest
                };
            gap |= starts_dry;
            // The interior wet-run builder walks from the previous run's exit
            // with retries on. An entering crossing that clamps onto that exit
            // counts as a failed walk and retries from shifted starts. The
            // outermost limits never retry.
            if gap && starts_dry && !wet.is_dry() && run_start.is_none() {
                let touch = segment.parent[0].elevation == water
                    && segment.parent_index > 0
                    && points[segment.parent_index - 1][1] < water;
                if let Some(exit) = exit.filter(|exit| left <= *exit && !touch) {
                    // A start exactly on a face with the surface above its
                    // mid-height starts the run on the face: the sub-edges are
                    // integrated as they stand, with no retry.
                    let on_face = starts_on_face(points, exit, water);
                    run_start = if on_face {
                        None
                    } else {
                        interior_run_start(points, exit, water)
                    };
                    // A failed retry needs stations of 8,388,608 or more, or a
                    // layout HEC-RAS rejects as a data error
                    // it stays refused as a guard.
                    if run_start.is_none() && !on_face {
                        self.unresolved
                            .set(Some("an interior wet run whose walker retries all fail"));
                    }
                }
            }
            if let Some(start) = run_start {
                if segment.b.station <= start {
                    wet = Wet::default();
                } else {
                    if segment.a.station < start {
                        // A start inside a sub-edge whose right end is dry is
                        // an ordinary short run from the start to the exit
                        // crossing.
                        let shifted = segment.wet_from(start, bed_at(points, start, false), water);
                        (left, right) = (start, (f64::from(start) + shifted.measures.width) as f32);
                        wet = shifted;
                    }
                    run_start = None;
                }
            }
            if !wet.is_dry() {
                exit = Some(right);
            }
            let gap_before = !wet.is_dry() && std::mem::take(&mut gap);
            // A zero-width face on an interval boundary joins the interval on
            // its left when it rises with its lower point below the surface,
            // and the interval on its right when it falls.
            let face_at_cut = |s: &Segment| s.starts_at_cut && s.a.station == s.b.station;
            let rising_face = face_at_cut(segment)
                && segment.a.elevation < water
                && segment.b.elevation >= segment.a.elevation;
            let after_falling_face = index > 0 && {
                let face = &segments[index - 1];
                face_at_cut(face)
                    && face.b.station == segment.a.station
                    && face.b.elevation < face.a.elevation
            };
            if index == 0
                || starts_dry
                || (segment.starts_at_cut && !rising_face && !after_falling_face)
            {
                intervals.push(Interval {
                    start: index,
                    ..Interval::default()
                });
            }
            let interval = intervals.last_mut().expect("interval pushed above");
            interval.end = index + 1;
            interval.gross.add(wet.measures);
            if !wet.is_dry() {
                if interval.first.is_none() {
                    interval.first = Some(index);
                    interval.left = left;
                    interval.gap_before = gap_before;
                }
                interval.last = index;
                interval.right = right;
            }
            raws.push(Raw {
                wet,
                left,
                right,
                gap_before,
            });
        }

        merge_zero_width(intervals, raws, segments);

        let [left_bank, right_bank] = self.section.banks;
        let blocks = &self.section.ineffective;
        for interval in intervals.iter_mut().filter(|i| i.is_wet()) {
            let mid = if interval.left == interval.right {
                interval.left
            } else {
                (interval.left + interval.right) * 0.5
            };
            interval.zone = usize::from(mid > left_bank) + usize::from(mid > right_bank);
            interval.roughness = self.section.manning[1..].partition_point(|n| n[0] < mid);
            // The interval belongs to at most one block, found by searching
            // the block right stations. A NaN crest is infinite.
            let block = owning_block(blocks, mid);
            interval.inactive = block.is_some_and(|block| state <= crest(block));
            interval.crest = block
                .filter(|block| block.permanent && crest(block) < state)
                .map(|block| block.elevation);
            let members = &raws[interval.start..interval.end];
            interval.effective_area = match interval.crest {
                Some(c) => members
                    .iter()
                    .fold(0.0, |total, raw| total + raw.wet.clamped_area(water, c)),
                None => interval.gross.area,
            };
            let left_wall = if interval.start == 0 && walls {
                (water - segments[0].a.elevation).max(0.0)
            } else {
                0.0
            };
            let (before, after) = match left_wall_order {
                LeftWallOrder::BeforeEdges => (left_wall, 0.0),
                LeftWallOrder::AfterEdges => (0.0, left_wall),
            };
            interval.perimeter = members
                .iter()
                .fold(before, |total, raw| total + raw.wet.measures.perimeter)
                + after;
        }

        // Overtopped levee faces, per interval: both faces inside an interval,
        // otherwise each face to the interval on its own side.
        for (side, (levee, ground)) in self
            .levee_walls
            .iter()
            .enumerate()
            .filter_map(|(side, entry)| entry.as_ref().map(|wall| (side, wall)))
        {
            let is_left = side == 0;
            if water <= levee.elevation {
                continue;
            }
            let station = levee.station;
            // The levee face routine is gated by a word of the interval table
            // that only the multi-piece driver sets; it is clear on ordinary
            // sections. With it clear, a levee exactly
            // on the first wet interval's left station adds no face, whether
            // the right end is wet or dry, and neither does a left levee
            // exactly on the last wet interval's right station. A right levee
            // there keeps its left face.
            let mut wet_intervals = intervals.iter().filter(|i| i.is_wet());
            let first_left = wet_intervals.next().map(|i| i.left);
            let last_right = intervals.iter().rev().find(|i| i.is_wet()).map(|i| i.right);
            if first_left == Some(station) || (is_left && last_right == Some(station)) {
                continue;
            }
            let height = |interval: &Interval| {
                let base = interval.crest.map_or(*ground, |c| ground.max(c));
                (levee.elevation.min(water) - base).max(0.0)
            };
            if let Some(interval) = intervals
                .iter_mut()
                .find(|i| i.is_wet() && i.left < station && station < i.right)
            {
                interval.face += height(interval) * 2.0;
                continue;
            }
            let ending = intervals
                .iter()
                .rposition(|i| i.is_wet() && i.right == station && i.left < station)
                .or_else(|| {
                    intervals
                        .iter()
                        .rposition(|i| i.is_wet() && i.right == station)
                });
            let starting = intervals
                .iter()
                .position(|i| i.is_wet() && i.left == station && station < i.right)
                .or_else(|| {
                    intervals
                        .iter()
                        .position(|i| i.is_wet() && i.left == station)
                });
            if let Some(index) = ending {
                let h = height(&intervals[index]);
                intervals[index].face += h;
            }
            if let Some(index) = starting.filter(|index| Some(*index) != ending) {
                let h = height(&intervals[index]);
                intervals[index].face += h;
            }
        }
        segments
    }

    /// Clipped wet sub-edges in station order, with the left terminal wall.
    pub(crate) fn wet_edges(&self, water: f32) -> Vec<WetEdge> {
        SCRATCH.with(|scratch| self.wet_edges_with(water, &mut scratch.borrow_mut()))
    }

    fn wet_edges_with(&self, water: f32, scratch: &mut Scratch) -> Vec<WetEdge> {
        let segments = self.evaluate(water, water, scratch, LeftWallOrder::AfterEdges);
        let Scratch { raws, intervals } = scratch;
        let mut edges = Vec::new();
        for interval in intervals.iter().filter(|i| i.is_wet()) {
            let first = interval.first.expect("wet interval");
            for index in first..=interval.last {
                let raw = &raws[index];
                if raw.wet.is_dry() {
                    continue;
                }
                let segment = &segments[index];
                let mut perimeter = raw.wet.measures.perimeter;
                if index == 0 && self.walls {
                    perimeter += (water - segment.a.elevation).max(0.0);
                }
                let area = raw.wet.measures.area;
                edges.push(WetEdge {
                    left: raw.left,
                    right: raw.right,
                    sub_left: segment.a.station,
                    roughness: segment.roughness,
                    area,
                    effective_area: interval
                        .crest
                        .map_or(area, |c| raw.wet.clamped_area(water, c)),
                    perimeter,
                    trailing: if index == interval.last {
                        interval.face
                    } else {
                        0.0
                    },
                    ineffective: interval.inactive,
                    over_crest: interval.crest.is_some(),
                    gap_before: raw.gap_before || (index == first && interval.gap_before),
                    new_interval: index == first,
                    face: segment.a.station == segment.b.station,
                });
            }
        }
        edges
    }

    /// Perimeter of the wall above the last authored point.
    pub(crate) fn right_wall(&self, water: f32) -> f32 {
        if !self.walls {
            return 0.0;
        }
        // The wall stands at the end of the evaluated profile: the last
        // authored point, or the ground at a right levee below its crest.
        let last = self.profiles[self.profile(water)]
            .last()
            .map_or(self.section.points[self.section.points.len() - 1][1], |s| {
                s.b.elevation
            });
        (water - last).max(0.0)
    }

    pub(crate) fn at(&self, water: f32) -> [f32; VALUE_COLUMNS] {
        // Stored cross-section rows accumulate the left wall with the first
        // edge. The bridge evaluator adds it after the edge sum.
        let mut row = SCRATCH.with(|scratch| {
            self.at_with(
                water,
                water,
                &mut scratch.borrow_mut(),
                LeftWallOrder::BeforeEdges,
            )
        });
        // The packed values omit negligible effective flow. The underlying
        // geometry and conveyance still contribute to the velocity coefficients.
        omit_negligible_effective_flow(&mut row);
        row
    }

    /// The evaluator row before negligible effective flow is packed out.
    pub(crate) fn at_unpacked(&self, water: f32) -> [f32; VALUE_COLUMNS] {
        self.at_state(water, water)
    }

    /// Merge the lid piece into the ground intervals. Each lid
    /// interval (its wet elements between banks and Manning breakpoints)
    /// goes to the first wet ground interval whose right station is at or
    /// beyond its midpoint, whose area it reduces, perimeter it extends and
    /// top width it reduces. The lid counts from binary32(lid minimum +
    /// 0.01).
    fn merge_lid(&self, water: f32, intervals: &mut [Interval]) {
        let Some(edges) = self.lid_edges(water) else {
            return;
        };
        let mut cuts: Vec<f32> = self.section.banks.to_vec();
        cuts.extend(self.section.manning.iter().skip(1).map(|p| p[0]));
        for b in &self.section.ineffective {
            if b.permanent
                || b.elevation.is_nan()
                || water.partial_cmp(&b.elevation) != Some(std::cmp::Ordering::Greater)
            {
                cuts.push(b.left);
                cuts.push(b.right);
            }
        }
        for o in &self.section.obstructions {
            cuts.push(o.left);
            cuts.push(o.right);
        }
        cuts.sort_by(f32::total_cmp);
        cuts.dedup();
        let blocked = |mid: f32| {
            self.section.ineffective.iter().any(|b| {
                (b.permanent
                    || b.elevation.is_nan()
                    || water.partial_cmp(&b.elevation) != Some(std::cmp::Ordering::Greater))
                    && b.left <= mid
                    && mid <= b.right
            }) || self
                .section
                .obstructions
                .iter()
                .any(|o| o.left <= mid && mid <= o.right && water <= o.elevation)
        };
        for ([mid, area, perimeter], width) in crate::lid::lid_intervals(&edges, &cuts) {
            if blocked(mid) {
                continue;
            }
            match intervals.iter_mut().find(|i| i.is_wet() && i.right >= mid) {
                Some(interval) => {
                    interval.gross.area -= area;
                    interval.effective_area -= area;
                    interval.perimeter += perimeter;
                    interval.lid_width += width;
                }
                None => self
                    .unresolved
                    .set(Some("a lid interval beyond the wet ground")),
            }
        }
    }

    /// Evaluate at `water` with the ineffective-flow and levee state of
    /// `state`. Native critical-depth searches evaluate a break elevation with
    /// its ineffective area released (`state` just above the break).
    pub(crate) fn at_state(&self, water: f32, state: f32) -> [f32; VALUE_COLUMNS] {
        SCRATCH.with(|scratch| {
            self.at_with(
                water,
                state,
                &mut scratch.borrow_mut(),
                LeftWallOrder::AfterEdges,
            )
        })
    }

    /// The diagnostic sloped-deck property tables retain the independently
    /// wetted right wall observed in native replay.
    pub(crate) fn with_independent_right_wall(mut self) -> Self {
        self.independent_right_wall = true;
        self
    }

    fn walls_at(&self, segments: &[Segment], water: f32) -> bool {
        self.walls
            && (!self.section.walls_above_both_ends
                || segments
                    .first()
                    .zip(segments.last())
                    .is_some_and(|(first, last)| {
                        water > first.a.elevation && water > last.b.elevation
                    }))
    }

    fn at_with(
        &self,
        water: f32,
        state: f32,
        scratch: &mut Scratch,
        left_wall_order: LeftWallOrder,
    ) -> [f32; VALUE_COLUMNS] {
        let segments = self.evaluate(water, state, scratch, left_wall_order);
        self.merge_lid(water, &mut scratch.intervals);
        let walls = self.walls_at(segments, water) || (self.walls && self.independent_right_wall);
        let intervals = &scratch.intervals;
        // Intervals add their gross area and width to the zone of their
        // midpoint. Effective intervals add their totals to the conveyance
        // subdivision of their zone and roughness interval, which ends only at
        // a change of either or at dry terrain, never at an inactive block.
        let mut gross = [Measures::default(); 3];
        let mut gross_width = [0.0f32; 3];
        let mut active = [Measures::default(); 3];
        let mut active_width = [0.0; 3];
        let mut conveyance = [0.0; 3];
        let mut roughness_numerator = [0.0; 3];
        let mut channel = [Measures::default(); MAX_MANNING_BREAKS];
        let mut slice = Measures::default();
        let mut owner: Option<(usize, usize)> = None;
        // Factor the unit conversion into the reciprocal roughness before multiplying.
        let manning = |m: Measures, roughness: usize| {
            let n = self.section.manning[roughness][1];
            let radius = m.area / m.perimeter;
            let k = m.area * (rounded_power(radius, TWO_THIRDS) * (MANNING_US / n));
            (k, n)
        };
        let composite_numerator = |m: Measures| {
            MANNING_US * rounded_power(m.area, FIVE_THIRDS) / rounded_power(m.perimeter, TWO_THIRDS)
        };
        let mut flush = |slice: &mut Measures, zone: usize, roughness: usize| {
            active[zone].add(*slice);
            if slice.area > 0.0 && slice.perimeter > 0.0 {
                if zone == CHANNEL {
                    // Channel conveyance uses one hydraulic radius per roughness
                    // interval, even if dry points separate its wet pieces.
                    channel[roughness].add(*slice);
                } else {
                    let (k, _) = manning(*slice, roughness);
                    conveyance[zone] += k;
                    // The native numerator uses the area and perimeter powers
                    // independently. This differs from k * n in binary32.
                    if slice.perimeter > 0.1 {
                        roughness_numerator[zone] += composite_numerator(*slice);
                    }
                }
            }
            *slice = Measures::default();
        };

        for interval in intervals.iter().filter(|i| i.is_wet()) {
            if interval.gap_before {
                if let Some((zone, roughness)) = owner.take() {
                    flush(&mut slice, zone, roughness);
                }
            }
            gross[interval.zone].add(interval.gross);
            gross_width[interval.zone] += lid_width(interval);
            if interval.inactive {
                continue;
            }
            let next_owner = Some((interval.zone, interval.roughness));
            if owner != next_owner {
                if let Some((zone, roughness)) = owner {
                    flush(&mut slice, zone, roughness);
                }
            }
            let mut perimeter = interval.perimeter;
            if interval.end == segments.len() && walls {
                perimeter += (water - segments[segments.len() - 1].b.elevation).max(0.0);
            }
            slice.area += interval.effective_area;
            slice.perimeter += perimeter + interval.face;
            // The effective width rounds at each interval.
            active_width[interval.zone] += lid_width(interval);
            owner = next_owner;
        }
        if let Some((zone, roughness)) = owner {
            flush(&mut slice, zone, roughness);
        }
        // A subdivided channel (with a Manning breakpoint strictly between its
        // bank stations) sums effective measures by roughness interval and uses
        // the composite roughness numerator. Gross measures retain wet-run order.
        let banks = self.section.banks;
        let subdivided_channel = self.section.manning[1..]
            .iter()
            .any(|n| banks[0] < n[0] && n[0] < banks[1]);
        let composite_channel = subdivided_channel && self.composite_channel;
        let mut channel_totals = Measures::default();
        let mut channel_n = 0.0;
        let mut wet_channel_intervals = 0;
        if composite_channel {
            let mut intervals = Vec::new();
            for (roughness, measures) in channel.into_iter().enumerate() {
                if measures.area > 0.0 && measures.perimeter > 0.0 {
                    channel_totals.add(measures);
                    let n = self.section.manning[roughness][1];
                    intervals.push((measures.area, measures.perimeter, n));
                    wet_channel_intervals += 1;
                }
            }
            let (k, nc) = composite_channel_conveyance(intervals);
            conveyance[CHANNEL] = k;
            channel_n = nc;
        } else {
            for (roughness, measures) in channel.into_iter().enumerate() {
                if measures.area > 0.0 && measures.perimeter > 0.0 {
                    let (k, n) = manning(measures, roughness);
                    conveyance[CHANNEL] += k;
                    if subdivided_channel {
                        channel_totals.add(measures);
                        roughness_numerator[CHANNEL] += composite_numerator(measures);
                    } else {
                        roughness_numerator[CHANNEL] += k * n;
                    }
                    channel_n = n;
                    wet_channel_intervals += 1;
                }
            }
        }

        let has_ineffective = self
            .section
            .ineffective
            .iter()
            .any(|block| block.permanent || state <= crest(block));

        if !has_ineffective {
            gross = active;
            gross_width = active_width;
        }
        if subdivided_channel {
            active[CHANNEL] = channel_totals;
        }
        let mut row = [0.0; VALUE_COLUMNS];
        for zone in 0..3 {
            row[1 + zone] = active[zone].area;
            row[4 + zone] = gross[zone].area;
            row[7 + zone] = conveyance[zone];
            row[10 + zone] = active[zone].perimeter;
            row[13 + zone] = roughness_numerator[zone];
            if zone != CHANNEL && conveyance[zone] > 0.01 {
                row[13 + zone] /= conveyance[zone];
            }
            row[17 + zone] = gross_width[zone];
        }
        if composite_channel {
            row[13 + CHANNEL] = channel_n;
        } else if wet_channel_intervals == 1 && !subdivided_channel {
            row[13 + CHANNEL] = channel_n;
        } else if conveyance[CHANNEL] > 0.0 {
            row[13 + CHANNEL] = roughness_numerator[CHANNEL] / conveyance[CHANNEL];
        }
        // Round each subsection width before summing from left to right.
        row[16] = sum_f32(active_width);
        let area = sum_f32(active.iter().map(|p| p.area));
        // Storage is the gross total less the effective total.
        row[21] = (sum_f32(row[4..7].iter().copied()) - area).max(0.0);

        let total_k = sum_f32(conveyance);
        row[20] = 1.0;
        row[22] = 1.0;
        if total_k > 0.0 {
            let mut alpha = 0.0;
            let mut beta = 0.0;
            for (k, p) in conveyance
                .into_iter()
                .zip(active)
                .filter(|(_, p)| p.area > 0.0)
            {
                alpha += cube(k) / (p.area * p.area);
                beta += (k * k) / p.area;
            }
            row[20] = (area * area) * alpha / cube(total_k);
            row[22] = area * beta / (total_k * total_k);
        }
        row
    }
}

fn omit_negligible_effective_flow(row: &mut [f32; VALUE_COLUMNS]) {
    for zone in 0..3 {
        if row[7 + zone] <= MIN_STORED_CONVEYANCE
            || (zone != CHANNEL && row[1 + zone] <= MIN_STORED_OVERBANK_AREA)
        {
            row[1 + zone] = 0.0;
            row[7 + zone] = 0.0;
            row[10 + zone] = 0.0;
        }
    }
}

// The interval's top width with its lid removed: T = T₁ − T₂, each the
// binary32 rounding of its exact sum.
fn lid_width(interval: &Interval) -> f32 {
    interval.gross.width as f32 - interval.lid_width as f32
}

// A wet interval of zero width holds only a vertical face. It contributes no
// area, perimeter or conveyance of its own: its face
// joins the neighbouring positive-width interval chosen by orientation, a
// falling face the interval on its right and a rising face the one on its
// left, when that interval continues the same wet run. Otherwise it is
// dropped. On ordinary sections the orientation rule of the interval builder
// already joins every wet face to a neighbour, so this is a guard.
fn merge_zero_width(intervals: &mut Vec<Interval>, raws: &[Raw], segments: &[Segment]) {
    let mut k = 0;
    while k < intervals.len() {
        let interval = &intervals[k];
        let Some(first) = interval.first.filter(|_| interval.left == interval.right) else {
            k += 1;
            continue;
        };
        let falling = segments[first..=interval.last]
            .iter()
            .any(|s| s.a.station == s.b.station && s.b.elevation < s.a.elevation);
        let station = interval.left;
        let target = if falling {
            intervals
                .get(k + 1)
                .filter(|next| next.is_wet() && next.left == station && !next.gap_before)
                .map(|_| k + 1)
        } else {
            k.checked_sub(1).filter(|&j| {
                let previous = &intervals[j];
                previous.is_wet() && previous.right == station && !interval.gap_before
            })
        };
        let removed = intervals.remove(k);
        match target {
            Some(j) => {
                let into = &mut intervals[if j > k { k } else { j }];
                into.start = into.start.min(removed.start);
                into.end = into.end.max(removed.end);
                if j > k {
                    into.first = removed.first;
                    into.gap_before = removed.gap_before;
                } else {
                    into.last = removed.last;
                }
                into.gross = raws[into.start..into.end].iter().fold(
                    Measures::default(),
                    |mut total, raw| {
                        total.add(raw.wet.measures);
                        total
                    },
                );
            }
            None => {
                // Dropped: a run that began on it begins at the next interval.
                if removed.gap_before {
                    if let Some(next) = intervals[k..].iter_mut().find(|i| i.is_wet()) {
                        next.gap_before = true;
                    }
                }
            }
        }
    }
}

/// Manning conveyance ((1.48592 / n) * R^(2/3)) * A, or zero without flow.
pub(crate) fn manning_conveyance(area: f32, perimeter: f32, n: f32) -> f32 {
    if area > 0.0 && perimeter > 0.0 {
        ((MANNING_US / n) * rounded_power(area / perimeter, TWO_THIRDS)) * area
    } else {
        0.0
    }
}

/// Composite main-channel conveyance and Horton-Einstein composite roughness `n_c`
/// over wet `(area, perimeter, n)` channel intervals. When every wet interval
/// shares one Manning's `n`, returns that `n` without a `powf` round-trip.
pub(crate) fn composite_channel_conveyance(
    intervals: impl IntoIterator<Item = (f32, f32, f32)>,
) -> (f32, f32) {
    let mut total_area = 0.0f32;
    let mut total_perimeter = 0.0f32;
    let mut composite_p_n = 0.0f32;
    let mut last_n = 0.0f32;
    let mut all_same_n = true;
    let mut count = 0usize;
    for (area, perimeter, n) in intervals {
        if area > 0.0 && perimeter > 0.0 {
            total_area += area;
            total_perimeter += perimeter;
            composite_p_n += perimeter * rounded_power(n, THREE_HALVES);
            if count > 0 && n != last_n {
                all_same_n = false;
            }
            last_n = n;
            count += 1;
        }
    }
    if total_area > 0.0 && total_perimeter > 0.0 {
        let nc = if all_same_n {
            last_n
        } else {
            rounded_power(composite_p_n / total_perimeter, TWO_THIRDS)
        };
        let radius = total_area / total_perimeter;
        let k = total_area * (rounded_power(radius, TWO_THIRDS) * (MANNING_US / nc));
        (k, nc)
    } else {
        (0.0, 0.0)
    }
}

/// One clipped wet sub-edge.
#[derive(Clone, Copy, Debug)]
pub(crate) struct WetEdge {
    pub left: f32,
    pub right: f32,
    /// Left station of the unclipped sub-edge.
    pub sub_left: f32,
    /// Roughness interval of the unclipped sub-edge.
    pub roughness: usize,
    /// Gross area.
    pub area: f32,
    /// Effective area: the gross area, or the crest-clamped area inside an
    /// overtopped permanent block.
    pub effective_area: f32,
    pub perimeter: f32,
    /// Levee-face perimeter added after the last sub-edge of an interval.
    pub trailing: f32,
    /// The interval lies in a block at or above the water surface.
    pub ineffective: bool,
    /// The interval lies in an overtopped permanent block.
    pub over_crest: bool,
    /// Dry terrain separates this edge from the previous wet edge.
    pub gap_before: bool,
    /// The edge is the first wet sub-edge of its interval.
    pub new_interval: bool,
    /// A vertical face: two authored points at one station.
    pub face: bool,
}

// Authored segments touching an isolated point wet by less than 0.0001, with
// dry authored points on both sides. Native treats the point as dry when the
// entering crossing, or the section's outermost exit, rounds onto its station.
// An interior exit crossing that rounds onto it leaves it wet. The outermost
// exit is the last wet point of the evaluated profile, which ends at a levee
// below its crest (Manning's n Calibration, Lower Miss. 880 row 52: the
// ground behind the right levee is below the surface, and the isolated
// point 8885.98, wet by one binary32 step, is dry).
fn shallow_isolated(points: &[[f32; 2]], water: f32, limits: [Option<f32>; 2]) -> Vec<usize> {
    let mut dry = Vec::new();
    let [left, right] = limits;
    let last_wet = points.iter().rposition(|p| {
        p[1] < water && left.is_none_or(|l| p[0] >= l) && right.is_none_or(|r| p[0] <= r)
    });
    for k in 1..points.len().saturating_sub(1) {
        let [before, point, after] = [points[k - 1], points[k], points[k + 1]].map(Point::from);
        let depth = water - point.elevation;
        if !(depth > 0.0
            && depth < WET_ELEVATION_TOLERANCE
            && before.elevation >= water
            && after.elevation >= water)
        {
            continue;
        }
        let entering = point.crossing(before, water) == point.station;
        // The section's outermost exit interpolates from the wet point.
        let outer_exit = last_wet == Some(k) && point.crossing(after, water) == point.station;
        if entering || outer_exit {
            dry.extend([k - 1, k]);
        }
    }
    dry
}

// The rightmost authored segment crossing the water surface, when it exits.
fn outer_crossing(segments: &[Segment], water: f32, dry: &[usize]) -> Option<usize> {
    segments
        .iter()
        .rev()
        .filter(|s| !dry.contains(&s.parent_index))
        .find(|s| (s.parent[0].elevation < water) != (s.parent[1].elevation < water))
        .filter(|s| s.parent[0].elevation < water)
        .map(|s| s.parent_index)
}

// A spill crest: an authored point at most 0.0001 above the surface whose next
// authored point is lower does not end the wet run.
fn spill_crest(segment: &Segment, water: f32) -> bool {
    segment.b.station == segment.parent[1].station
        && segment.a.elevation < water
        && water <= segment.b.elevation
        && segment.b.elevation < water + WET_ELEVATION_TOLERANCE
        && segment.after.is_some_and(|z| z < segment.b.elevation)
}

// Cube with one binary32 rounding: square in binary64, multiply by the
// promoted input, then round.
fn cube(value: f32) -> f32 {
    let x = f64::from(value);
    (std::hint::black_box(x * x) * x) as f32
}

// The native CPU-dispatched binary32 power.
fn rounded_power(base: f32, exponent: f32) -> f32 {
    crate::power::powf(base, exponent)
}

// Sum from positive zero in order. `Iterator::sum` starts at negative zero.
pub(crate) fn sum_f32(values: impl IntoIterator<Item = f32>) -> f32 {
    values.into_iter().fold(0.0, |total, value| total + value)
}

// Keep authored vertices within the raised bed. Each exposed horizontal segment
// contributes its own binary32 trapezoid to the area accumulation.
fn stamp_obstruction(
    points: &[[f32; 2]],
    block: &crate::ObstructionBlock,
) -> Result<Vec<[f32; 2]>> {
    let first = points[0][0];
    let last = points[points.len() - 1][0];
    ensure!(
        block.elevation.is_finite()
            && first <= block.left
            && block.left < block.right
            && block.right <= last
            && !(block.left == first && block.right == last),
        "unsupported blocked-obstruction limits"
    );
    let be = block.elevation;
    let at_left = block.left == first;
    let at_right = block.right == last;
    let left = points.partition_point(|point| point[0] < block.left);
    let right = points.partition_point(|point| point[0] <= block.right);
    let left_bed = if at_left {
        points[0][1]
    } else if points[left][0] == block.left {
        let after_left = points.partition_point(|point| point[0] <= block.left);
        points[after_left - 1][1]
    } else {
        Point::from(points[left - 1])
            .at_station(Point::from(points[left]), block.left)
            .elevation
    };
    let right_bed = if at_right {
        points[points.len() - 1][1]
    } else if points[right - 1][0] == block.right {
        points[right - 1][1]
    } else {
        Point::from(points[right - 1])
            .at_station(Point::from(points[right]), block.right)
            .elevation
    };

    // If every ground point on [block.left, block.right] is already at or above
    // the block elevation, the block leaves the ground profile untouched.
    if left_bed >= be && right_bed >= be && points[left..right].iter().all(|p| p[1] >= be) {
        return Ok(points.to_vec());
    }

    let push_dedup = |out: &mut Vec<[f32; 2]>, pt: [f32; 2]| {
        if out.last() != Some(&pt) {
            out.push(pt);
        }
    };

    // Build the clipped ground slice over [block.left, block.right].
    let mut inner: Vec<[f32; 2]> = Vec::new();
    push_dedup(&mut inner, [block.left, left_bed]);
    for &p in &points[left..right] {
        if block.left < p[0] && p[0] < block.right {
            push_dedup(&mut inner, p);
        }
    }
    push_dedup(&mut inner, [block.right, right_bed]);

    let mut profile = Vec::with_capacity(points.len() + 6);
    if !at_left {
        let keep_before = points.partition_point(|point| point[0] < block.left);
        profile.extend_from_slice(&points[..keep_before]);
        let at_edge_end = points.partition_point(|point| point[0] <= block.left);
        let at_edge = &points[keep_before..at_edge_end];
        if left_bed < be {
            // If an abutting preceding block ended with a vertical drop at
            // block.left ([bl, prev_e], [bl, left_bed]), step directly from
            // prev_e to be rather than dipping down to left_bed and back up.
            if at_edge.len() >= 2 && at_edge[at_edge.len() - 1][1] == left_bed {
                for &p in &at_edge[..at_edge.len() - 1] {
                    push_dedup(&mut profile, p);
                }
                push_dedup(&mut profile, [block.left, be]);
            } else {
                for &p in at_edge {
                    push_dedup(&mut profile, p);
                }
                push_dedup(&mut profile, [block.left, left_bed]);
                push_dedup(&mut profile, [block.left, be]);
            }
        } else {
            for &p in at_edge {
                push_dedup(&mut profile, p);
            }
        }
    } else {
        push_dedup(&mut profile, [block.left, left_bed.max(be)]);
    }

    let n_segs = inner.len().saturating_sub(1);
    for (idx, seg) in inner.windows(2).enumerate() {
        let [a, b] = [Point::from(seg[0]), Point::from(seg[1])];
        let a_hi = a.elevation >= be;
        let b_hi = b.elevation >= be;
        let emit_a = !(idx == 0 && !at_left && left_bed >= be);
        let emit_b = !(idx + 1 == n_segs && !at_right && right_bed >= be);
        if a_hi && b_hi {
            if emit_a {
                push_dedup(&mut profile, [a.station, a.elevation]);
            }
            if emit_b {
                push_dedup(&mut profile, [b.station, b.elevation]);
            }
        } else if !a_hi && !b_hi {
            if emit_a {
                push_dedup(&mut profile, [a.station, be]);
            }
            if emit_b {
                push_dedup(&mut profile, [b.station, be]);
            }
        } else {
            // Locate the crest on the original terrain edge before clipping it
            // to the obstruction stations. Interpolating the clipped edge
            // rounds its endpoint elevation before the crossing calculation.
            let parent_a = if idx == 0 && !at_left && points[left][0] > block.left {
                Point::from(points[left - 1])
            } else {
                a
            };
            let parent_b = if idx + 1 == n_segs && !at_right && points[right - 1][0] < block.right {
                Point::from(points[right])
            } else {
                b
            };
            let x = parent_a.crossing(parent_b, be);
            if emit_a {
                push_dedup(&mut profile, [a.station, a.elevation.max(be)]);
            }
            if a.station < x && x < b.station {
                push_dedup(&mut profile, [x, be]);
            }
            if emit_b {
                push_dedup(&mut profile, [b.station, b.elevation.max(be)]);
            }
        }
    }

    if !at_right {
        if right_bed < be {
            push_dedup(&mut profile, [block.right, be]);
            push_dedup(&mut profile, [block.right, right_bed]);
        }
        profile.extend_from_slice(&points[right..]);
    }
    Ok(profile)
}

pub(crate) fn stamp_obstructions(
    points: &[[f32; 2]],
    blocks: &[crate::ObstructionBlock],
) -> Result<Option<Vec<[f32; 2]>>> {
    if blocks.is_empty() {
        return Ok(None);
    }
    let first = points[0][0];
    let last = points[points.len() - 1][0];
    // Intentional conservative guard: requires finite elevation and positive-width blocks
    // (`left < right`) within the cross-section span.
    for b in blocks {
        ensure!(
            b.elevation.is_finite() && first <= b.left && b.left < b.right && b.right <= last,
            "unsupported blocked-obstruction limits"
        );
    }
    // Native geometry data check refuses overlapping blocked obstructions; sorted,
    // disjoint or abutting blocks are the only valid input.
    ensure!(
        blocks.windows(2).all(|pair| pair[0].right <= pair[1].left),
        "overlapping blocked obstructions are a HEC-RAS data error"
    );
    // Intentional conservative fail-closed coverage guard: refuse any obstruction union
    // covering the entire cross-section span (including abutting buried blocks) until native
    // HEC-RAS 7.0.2 HTAB outputs are qualified for full-span unions.
    let covers_whole_span = !blocks.is_empty()
        && blocks[0].left == first
        && blocks[blocks.len() - 1].right == last
        && blocks.windows(2).all(|pair| pair[0].right == pair[1].left);
    ensure!(!covers_whole_span, "unsupported blocked-obstruction limits");
    let mut profile = points.to_vec();
    for block in blocks {
        profile = stamp_obstruction(&profile, block)?;
    }
    Ok(Some(profile))
}

#[cfg(test)]
mod tests {
    //! Constructed profiles for the round-3 rules.

    use super::*;
    use crate::{IneffectiveBlock, Levee, Section};

    #[test]
    fn obstruction_crest_is_located_before_clipping_a_terrain_edge() {
        let terrain = [
            [172.4, 199.92],
            [174.4, 199.76],
            [278.4, 199.91],
            [280.0, 200.27],
        ];
        let block = crate::ObstructionBlock {
            left: 174.08,
            right: 278.87,
            elevation: 199.99,
        };
        let stamped = stamp_obstruction(&terrain, &block).unwrap();
        assert!(stamped.contains(&[f32::from_bits(0x438b60b6), block.elevation]));
        assert!(!stamped.contains(&[f32::from_bits(0x438b60b7), block.elevation]));

        // The block ends below the crossing, so it keeps the vertical step.
        let block = crate::ObstructionBlock {
            right: 278.7,
            ..block
        };
        let stamped = stamp_obstruction(&terrain, &block).unwrap();
        assert!(stamped.contains(&[block.right, block.elevation]));
        assert!(
            stamped
                .iter()
                .any(|&[x, z]| x == block.right && z < block.elevation)
        );
    }

    #[test]
    fn interior_obstruction_raises_the_floor_when_it_covers_the_lowest_bed() {
        let mut xs = section(
            &[[0.0, 4.0], [2.0, 1.0], [4.0, 3.0], [6.0, 4.0]],
            [0.0, 6.0],
        );
        xs.obstructions.push(crate::ObstructionBlock {
            left: 1.0,
            right: 3.0,
            elevation: 2.0,
        });
        assert_eq!(xs.profile_minimum(), 1.0);
        assert_eq!(xs.invert(), 2.0);
        assert_eq!(xs.elevations().unwrap()[0], 2.0);
    }

    #[test]
    fn shared_edge_of_two_ineffective_blocks_cannot_set_the_starting_elevation() {
        let mut xs = section(
            &[
                [0.0, 5.0],
                [2.0, 0.0],
                [4.0, 1.0],
                [6.0, 0.0],
                [8.0, 3.0],
                [10.0, 4.0],
            ],
            [0.0, 10.0],
        );
        xs.ineffective = vec![
            IneffectiveBlock {
                left: 0.0,
                right: 4.0,
                elevation: 5.0,
                permanent: true,
            },
            IneffectiveBlock {
                left: 4.0,
                right: 8.0,
                elevation: 5.0,
                permanent: true,
            },
        ];
        assert_eq!(xs.invert(), 0.0);
        assert_eq!(xs.effective_minimum(), 3.0);
    }

    fn section(points: &[[f32; 2]], banks: [f32; 2]) -> Section {
        Section {
            id: "constructed".into(),
            reach: ["River".into(), "Reach".into()],
            points: points.to_vec(),
            manning: vec![[points[0][0], 0.05]],
            banks,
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

    #[test]
    fn packing_omits_only_negligible_effective_overbank_fields() {
        let area = MIN_STORED_OVERBANK_AREA;
        for (effective, packed) in [
            (area.next_down(), 0.0),
            (area, 0.0),
            (area.next_up(), area.next_up()),
        ] {
            let mut row = [0.0; VALUE_COLUMNS];
            row[1..4].fill(effective);
            row[4..7].fill(1.0);
            row[7..10].fill(2.0);
            row[10..13].fill(3.0);
            row[20] = 4.0;
            omit_negligible_effective_flow(&mut row);
            assert_eq!([row[1], row[2], row[3]], [packed, effective, packed]);
            assert_eq!(&row[4..7], &[1.0; 3]);
            assert_eq!(row[20], 4.0);
            if packed == 0.0 {
                assert_eq!([row[7], row[8], row[9]], [0.0, 2.0, 0.0]);
                assert_eq!([row[10], row[11], row[12]], [0.0, 3.0, 0.0]);
            }
        }
    }

    #[test]
    fn terminal_wall_is_added_after_summing_the_wetted_edges() {
        let end = 16_777_220.0;
        let s = section(
            &[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0], [end, 0.0]],
            [0.0, end],
        );
        let row = PreparedSection::new(&s).unwrap().at_unpacked(1.25);
        assert_eq!(row[11].to_bits(), 16_777_224.0f32.to_bits());
    }

    #[test]
    fn full_width_channel_uses_a_composite_roughness_numerator() {
        let mut s = section(
            &[[0.0, 100.0], [1000.0, 0.0], [2000.0, 0.0], [3000.0, 100.0]],
            [0.0, 3000.0],
        );
        s.manning = vec![[0.0, 0.04], [1500.0, 0.04]];
        let row = PreparedSection::with_cuts(&s, &[]).unwrap().at(1.0);
        // The two roughness intervals each contain 500 square feet over
        // the flat bed and 5 square feet over the sloping bank.
        let area = 505.0;
        let perimeter = 500.0 + 101.0f32.sqrt();
        let conveyance = area * (rounded_power(area / perimeter, TWO_THIRDS) * (MANNING_US / 0.04));
        let numerator =
            MANNING_US * rounded_power(area, FIVE_THIRDS) / rounded_power(perimeter, TWO_THIRDS);
        assert_eq!(row[2], 2.0 * area);
        assert_eq!(row[8], 2.0 * conveyance);
        assert_eq!(row[14].to_bits(), (numerator / conveyance).to_bits());
    }

    #[test]
    fn interior_bank_subdivided_channel_uses_composite_roughness_numerator() {
        let mut s = section(
            &[
                [0.0, 20.0],
                [100.0, 10.0],
                [200.0, 5.0],
                [300.0, 0.0],
                [400.0, 10.0],
                [500.0, 20.0],
            ],
            [100.0, 400.0],
        );
        s.manning = vec![[0.0, 0.06], [250.0, 0.022], [400.0, 0.06]];
        // At water = 1.0 only the [250, 400] channel roughness interval is wet,
        // yet the subdivided channel still reports composite_numerator / K rather
        // than the raw authored Manning's n.
        let row = PreparedSection::with_cuts(&s, &[]).unwrap().at(1.0);
        let expected_n = (MANNING_US * rounded_power(row[2], FIVE_THIRDS)
            / rounded_power(row[11], TWO_THIRDS))
            / row[8];
        assert_eq!(row[14].to_bits(), expected_n.to_bits());
    }

    #[test]
    fn steep_composite_channel_preserves_exact_n_for_equal_roughness() {
        // Right sub-interval [180, 200] rises 10 ft over 20 ft (2H:1V < 5H:1V).
        let mut s = section(
            &[
                [0.0, 30.0],
                [100.0, 20.0],
                [120.0, 0.0],
                [180.0, 10.0],
                [200.0, 20.0],
                [300.0, 30.0],
            ],
            [100.0, 200.0],
        );
        s.manning = vec![[0.0, 0.075], [100.0, 0.065], [180.0, 0.065], [200.0, 0.075]];
        let prepared = PreparedSection::with_cuts(&s, &[]).unwrap();
        assert!(prepared.composite_channel);
        let row = prepared.at(18.0);
        assert_eq!(row[14].to_bits(), 0.065f32.to_bits());
        let expected_k =
            row[2] * (rounded_power(row[2] / row[11], TWO_THIRDS) * (MANNING_US / 0.065));
        assert_eq!(row[8].to_bits(), expected_k.to_bits());
    }

    #[test]
    fn steep_composite_channel_uses_horton_einstein_for_distinct_n() {
        // Left sub-interval [100, 110] drops 5 ft over 10 ft (2H:1V < 5H:1V).
        let mut s = section(
            &[
                [0.0, 20.0],
                [100.0, 10.0],
                [110.0, 5.0],
                [190.0, 5.0],
                [250.0, 10.0],
                [300.0, 20.0],
            ],
            [100.0, 250.0],
        );
        s.manning = vec![[0.0, 0.075], [100.0, 0.075], [110.0, 0.045], [250.0, 0.075]];
        let prepared = PreparedSection::with_cuts(&s, &[]).unwrap();
        assert!(prepared.composite_channel);
        let row = prepared.at(10.0);
        let p_left = (10.0f32 * 10.0 + 5.0 * 5.0).sqrt();
        let p_mid = 80.0 + (60.0f32 * 60.0 + 5.0 * 5.0).sqrt();
        let p_tot = p_left + p_mid;
        let p_n = p_left * rounded_power(0.075, THREE_HALVES)
            + p_mid * rounded_power(0.045, THREE_HALVES);
        let expected_nc = rounded_power(p_n / p_tot, TWO_THIRDS);
        assert_eq!(row[14].to_bits(), expected_nc.to_bits());
        let expected_k =
            row[2] * (rounded_power(row[2] / row[11], TWO_THIRDS) * (MANNING_US / expected_nc));
        assert_eq!(row[8].to_bits(), expected_k.to_bits());
    }

    #[test]
    fn channel_subinterval_at_exact_five_to_one_stays_subdivided() {
        // [100, 150] drops 10 ft over 50 ft -> exact 5H:1V (not strictly < 5).
        let mut s = section(
            &[
                [0.0, 20.0],
                [100.0, 10.0],
                [150.0, 0.0],
                [250.0, 0.0],
                [350.0, 10.0],
                [400.0, 20.0],
            ],
            [100.0, 350.0],
        );
        s.manning = vec![[0.0, 0.075], [100.0, 0.04], [150.0, 0.03], [350.0, 0.075]];
        let prepared = PreparedSection::with_cuts(&s, &[]).unwrap();
        assert!(!prepared.composite_channel);
    }

    #[test]
    fn boundary_obstruction_blocks_stamp_and_validate() {
        let points = [
            [0.0, 50.0],
            [10.0, 20.0],
            [20.0, 10.0],
            [30.0, 20.0],
            [40.0, 50.0],
        ];
        let blocks = [
            crate::ObstructionBlock {
                left: 0.0,
                right: 10.0,
                elevation: 99.0,
            },
            crate::ObstructionBlock {
                left: 30.0,
                right: 40.0,
                elevation: 99.0,
            },
        ];
        let stamped = stamp_obstructions(&points, &blocks).unwrap().unwrap();
        assert_eq!(
            stamped,
            vec![
                [0.0, 99.0],
                [10.0, 99.0],
                [10.0, 20.0],
                [20.0, 10.0],
                [30.0, 20.0],
                [30.0, 99.0],
                [40.0, 99.0],
            ]
        );

        // Full-span block and overlapping blocks are refused.
        assert!(
            stamp_obstructions(
                &points,
                &[crate::ObstructionBlock {
                    left: 0.0,
                    right: 40.0,
                    elevation: 99.0,
                }]
            )
            .is_err()
        );
        // Full-span abutting blocks and overlapping blocks are refused.
        assert!(
            stamp_obstructions(
                &points,
                &[
                    crate::ObstructionBlock {
                        left: 0.0,
                        right: 20.0,
                        elevation: 99.0,
                    },
                    crate::ObstructionBlock {
                        left: 20.0,
                        right: 40.0,
                        elevation: 99.0,
                    },
                ]
            )
            .is_err()
        );
        assert!(
            stamp_obstructions(
                &points,
                &[
                    crate::ObstructionBlock {
                        left: 5.0,
                        right: 25.0,
                        elevation: 99.0,
                    },
                    crate::ObstructionBlock {
                        left: 20.0,
                        right: 35.0,
                        elevation: 99.0,
                    },
                ]
            )
            .is_err()
        );
    }

    #[test]
    fn higher_ground_buried_and_abutting_obstructions() {
        let points = [
            [0.0, 50.0],
            [10.0, 20.0],
            [20.0, 10.0],
            [30.0, 35.0],
            [40.0, 15.0],
            [50.0, 50.0],
        ];
        // A block strictly below the ground leaves the profile untouched.
        let buried = stamp_obstructions(
            &points,
            &[crate::ObstructionBlock {
                left: 10.0,
                right: 20.0,
                elevation: 5.0,
            }],
        )
        .unwrap()
        .unwrap();
        assert_eq!(buried, points);

        // Two abutting interior blocks step directly across their shared edge
        // without dipping down to the bed, and clip against higher ground.
        let stamped = stamp_obstructions(
            &points,
            &[
                crate::ObstructionBlock {
                    left: 10.0,
                    right: 20.0,
                    elevation: 30.0,
                },
                crate::ObstructionBlock {
                    left: 20.0,
                    right: 35.0,
                    elevation: 25.0,
                },
            ],
        )
        .unwrap()
        .unwrap();
        assert_eq!(
            stamped,
            vec![
                [0.0, 50.0],
                [10.0, 20.0],
                [10.0, 30.0],
                [20.0, 30.0],
                [20.0, 25.0],
                [26.0, 25.0],
                [30.0, 35.0],
                [40.0, 15.0],
                [50.0, 50.0],
            ]
        );
    }

    // Round 6, 3.1: a slice station whose interpolated bed is exactly the
    // surface does not move the waterline. The crossing is taken on the
    // authored segment and the wet extent is clipped to it.
    #[test]
    fn crossings_beside_a_cut_on_the_surface_stay_on_the_authored_segment() {
        // Canal 600049, W 24.6: (0, 25) to (75, 24.5) crosses at 59.999943,
        // left of the slice station 60, whose bed is exactly W.
        let s = section(&[[0.0, 25.0], [75.0, 24.5], [150.0, 30.0]], [0.0, 150.0]);
        let prepared = PreparedSection::with_cuts(&s, &[60.0]).unwrap();
        let edges = prepared.wet_edges(24.6);
        assert_eq!(edges[0].left.to_bits(), 59.999943f32.to_bits());
        assert_eq!(edges[0].right, 60.0);
        // The run continues across the cut.
        assert!(!edges[1].gap_before);
        assert_eq!(edges[1].left, 60.0);
        // Canal 600500, W 23.4: (100, 23.5) to (300, 22.5) crosses at
        // 120.00008, right of the slice station 120; the piece to 180 stores
        // the native 8.999966.
        let s = section(&[[0.0, 30.0], [100.0, 23.5], [300.0, 22.5]], [0.0, 300.0]);
        let prepared = PreparedSection::with_cuts(&s, &[120.0, 180.0]).unwrap();
        let edges = prepared.wet_edges(23.4);
        assert_eq!(edges[0].left.to_bits(), 120.00008f32.to_bits());
        assert_eq!(edges[0].area.to_bits(), 8.999966f32.to_bits());
    }

    fn permanent(left: f32, right: f32, elevation: f32) -> IneffectiveBlock {
        IneffectiveBlock {
            left,
            right,
            elevation,
            permanent: true,
        }
    }

    // Study section 2(a): s_k = s_(k-1) + (k * k) * 0.001 in binary32, k = 1..21.
    #[test]
    fn walker_retry_starts_are_cumulative_binary32_for_21_steps() {
        let starts: Vec<f32> = retry_starts(50.0, 1.0e6).collect();
        assert_eq!(starts.len(), 21);
        let mut s = 50.0f32;
        for (k, start) in (1..=21u8).zip(&starts) {
            let k = f32::from(k);
            s += (k * k) * 0.001;
            assert_eq!(start.to_bits(), s.to_bits());
        }
        // The sum of k * k for k = 1..21 is 3311: 53.311.
        assert!((starts[20] - 53.311).abs() < 1.0e-4, "{}", starts[20]);
        // West Fork section 413's right edge takes 16 retries to 487.17386.
        let section_413 = retry_starts(485.6778, 1.0e6).nth(15).unwrap();
        assert!((section_413 - 487.17386).abs() < 1.0e-4, "{section_413}");
        // Retries stop once a start passes the last authored station.
        assert_eq!(retry_starts(50.0, 50.0141).count(), 3);
    }

    // Study section 2(b): a walked crossing found during a retry collapses
    // onto the edge and the retries continue. Native cuts at 50.649998 at
    // k = 12; the earlier engine stopped at k = 4 with 50.
    #[test]
    fn crest_cut_retries_continue_past_walked_crossings() {
        let points = [
            [0.0, 200.0],
            [50.0, 200.0],
            [50.02, 200.0],
            [50.025, 90.0],
            [50.03, 200.0],
            [50.6, 90.0],
            [60.0, 90.0],
        ];
        let [_, right] = crest_cuts(&points, &permanent(10.0, 50.0, 100.0)).unwrap();
        let expected = retry_starts(50.0, 60.0).nth(11).unwrap();
        assert_eq!(right.to_bits(), expected.to_bits());
        assert!((right - 50.649998).abs() < 1.0e-5, "{right}");
    }

    // Study section 2(a): the 21st retry is reached.
    #[test]
    fn crest_cut_retries_reach_k_21() {
        let points = [
            [0.0, 200.0],
            [50.0, 200.0],
            [53.0, 200.0],
            [53.3, 90.0],
            [60.0, 90.0],
        ];
        let [_, right] = crest_cuts(&points, &permanent(10.0, 50.0, 100.0)).unwrap();
        let expected = retry_starts(50.0, 60.0).nth(20).unwrap();
        assert_eq!(right.to_bits(), expected.to_bits());
        assert!((right - 53.311).abs() < 1.0e-4, "{right}");
    }

    // Study section 2(c): a left-edge retry never moves the cut.
    #[test]
    fn left_edge_crest_cut_retry_keeps_the_edge() {
        let points = [[0.0, 90.0], [5.0, 200.0], [60.0, 200.0]];
        let [left, _] = crest_cuts(&points, &permanent(10.0, 50.0, 100.0)).unwrap();
        assert_eq!(left, 10.0);
        // Last point exactly at the crest: still the edge.
        let points = [[0.0, 90.0], [5.0, 200.0], [60.0, 100.0]];
        let [left, _] = crest_cuts(&points, &permanent(10.0, 50.0, 100.0)).unwrap();
        assert_eq!(left, 10.0);
    }

    // Study section 4, emulated on section 176 at 1057.4: the lower-bound
    // lookup returns the first duplicate, the upper-bound lookup the last.
    #[test]
    fn station_lookups_choose_the_duplicate_by_direction() {
        let points = [
            [1050.0, 140.0],
            [1057.4, 146.0],
            [1057.4, 146.00999],
            [1057.8, 142.26],
        ];
        assert_eq!(bed_at(&points, 1057.4, false), 146.0);
        assert_eq!(bed_at(&points, 1057.4, true), 146.00999);
        let off = 1057.6;
        assert_eq!(
            bed_at(&points, off, false).to_bits(),
            bed_at(&points, off, true).to_bits()
        );
    }

    // Study section 1: West Fork reach cell 172 (section 176). Run A exits on
    // the face at 1057.4; the entering crossing on 212-213 clamps onto it, so
    // the walker retries once and run B starts at 1057.401 with a first
    // trapezoid of 0.7499805 (0.75001526 from 1057.4).
    #[test]
    fn interior_run_after_a_collapsed_crossing_starts_at_the_retried_start() {
        let water = f32::from_bits(0x4312_0285);
        let points = [
            [1000.0, 150.0],
            [1050.0, 140.0],
            [1057.4, 146.0],
            [1057.4, 146.00999],
            [1057.8, 142.26],
            [1060.0, 150.0],
        ];
        let start = 1057.4f32 + 0.001;
        assert_eq!(interior_run_start(&points, 1057.4, water), Some(start));
        assert!((bed_at(&points, start, true) - 146.00084).abs() < 1.0e-5);

        let section = section(&points, [1000.0, 1060.0]);
        let prepared = PreparedSection::new(&section).unwrap();
        let edges = prepared.wet_edges(water);
        let entering = edges
            .iter()
            .find(|edge| edge.gap_before && edge.left > 1057.0)
            .expect("run B");
        assert_eq!(entering.left.to_bits(), start.to_bits());
        assert!(
            (entering.area - 0.7499805).abs() < 2.0e-7,
            "{}",
            entering.area
        );
        // The face ends run A: perimeter W - 146.0 and no area.
        let face = edges.iter().find(|edge| edge.face).expect("face");
        assert_eq!(face.area, 0.0);
        assert_eq!(face.perimeter.to_bits(), (water - 146.0f32).to_bits());
        let _ = prepared.at(water);
        assert!(prepared.unresolved().is_none());
    }

    // A point exactly at the surface with both neighbours below is a spill
    // crest: it does not end the run, so there is no interior entry to retry
    // (native skips the retry for this point too).
    #[test]
    fn touching_point_does_not_retry() {
        let points = [
            [0.0, 100.0],
            [10.0, 90.0],
            [20.0, 95.0],
            [30.0, 90.0],
            [40.0, 100.0],
        ];
        let section = section(&points, [0.0, 40.0]);
        let prepared = PreparedSection::new(&section).unwrap();
        let edges = prepared.wet_edges(95.0);
        assert_eq!(edges.iter().filter(|edge| edge.gap_before).count(), 1);
        assert!(edges.iter().any(|edge| edge.left == 20.0));
        assert!(prepared.unresolved().is_none());
    }

    // Study section 7 (Upper 100): a falling face on the left bank joins the
    // channel interval on its right, so its 1.3 ft of perimeter leave the LOB.
    #[test]
    fn falling_face_on_a_bank_joins_the_interval_on_its_right() {
        let points = [
            [100.0, 90.0],
            [200.0, 81.3],
            [200.0, 80.0],
            [250.0, 75.0],
            [300.0, 85.0],
            [400.0, 90.0],
        ];
        let section = section(&points, [200.0, 300.0]);
        let prepared = PreparedSection::new(&section).unwrap();
        let water = 86.0;
        let edges = prepared.wet_edges(water);
        let face = edges.iter().position(|edge| edge.face).expect("face");
        assert!(edges[face].new_interval);
        assert!(!edges[face + 1].new_interval);
        let row = prepared.at(water);
        // LOB: the one clipped edge before the bank.
        assert_eq!(row[10].to_bits(), edges[face - 1].perimeter.to_bits());
        let channel_edges = edges[face + 1].perimeter + edges[face + 2].perimeter;
        assert!(
            ((row[11] - 1.3) - channel_edges).abs() < 1.0e-3,
            "{}",
            row[11]
        );
        // Z_OB_Store: the left overbank ends at the first point on the bank.
        assert_eq!(crate::overbank_storage_elevation(&section), Some(81.3));
    }

    // Study section 7 (Upper 99): a rising face on an interior slice station
    // joins the interval on its left.
    #[test]
    fn rising_face_on_a_cut_joins_the_interval_on_its_left() {
        let points = [
            [100.0, 90.0],
            [146.0, 82.0],
            [146.0, 82.6],
            [200.0, 81.0],
            [250.0, 75.0],
            [300.0, 85.0],
            [400.0, 90.0],
        ];
        let section = section(&points, [200.0, 300.0]);
        let prepared = PreparedSection::with_cuts(&section, &[146.0]).unwrap();
        let edges = prepared.wet_edges(86.0);
        let face = edges.iter().position(|edge| edge.face).expect("face");
        assert!(!edges[face].new_interval);
        assert!(edges[face + 1].new_interval);
    }

    fn rows_with_levees(
        points: &[[f32; 2]],
        levees: [Option<Levee>; 2],
        water: f32,
    ) -> ([f32; VALUE_COLUMNS], Option<&'static str>) {
        let mut section = section(points, [10.0, 20.0]);
        section.levees = levees;
        let prepared = PreparedSection::new(&section).unwrap();
        let row = prepared.at(water);
        (row, prepared.unresolved())
    }

    // Round 3 section 5 (Left Branch 95) and round 4 section 1 (Left Branch
    // 94, Lower 6): an overtopped levee on the first authored point adds no
    // face, whether the right end is dry or wet. The gating word is set only
    // for multi-piece sections.
    #[test]
    fn levee_on_the_first_point_adds_no_face() {
        let levee = Levee {
            station: 0.0,
            elevation: 90.0,
        };
        let dry_end = [[0.0, 88.0], [10.0, 80.0], [20.0, 80.0], [30.0, 100.0]];
        let (with, unresolved) = rows_with_levees(&dry_end, [Some(levee), None], 92.0);
        let (without, _) = rows_with_levees(&dry_end, [None, None], 92.0);
        assert!(unresolved.is_none());
        assert_eq!(with.map(f32::to_bits), without.map(f32::to_bits));

        // A wet right end, with an interior hump as on Lower 6, changes
        // nothing.
        let wet_end = [
            [0.0, 88.0],
            [10.0, 80.0],
            [15.0, 99.0],
            [20.0, 80.0],
            [30.0, 85.0],
        ];
        for water in [92.0f32, 99.2] {
            let (with, unresolved) = rows_with_levees(&wet_end, [Some(levee), None], water);
            let (without, _) = rows_with_levees(&wet_end, [None, None], water);
            assert!(unresolved.is_none());
            assert_eq!(with.map(f32::to_bits), without.map(f32::to_bits));
        }
    }

    // Round 4 section 1: with the gating word clear, a left levee exactly on
    // the last wet interval's right station adds no face either, while a
    // right levee there keeps its left face.
    #[test]
    fn left_levee_on_the_last_point_adds_no_face() {
        let points = [[0.0, 100.0], [10.0, 80.0], [20.0, 80.0], [30.0, 85.0]];
        let levee = Levee {
            station: 30.0,
            elevation: 90.0,
        };
        let (with, unresolved) = rows_with_levees(&points, [Some(levee), None], 92.0);
        let (without, _) = rows_with_levees(&points, [None, None], 92.0);
        assert!(unresolved.is_none());
        assert_eq!(with.map(f32::to_bits), without.map(f32::to_bits));
    }

    // Study section 5 (Left Branch 97): a levee on the last authored point
    // adds its left face only.
    #[test]
    fn levee_on_the_last_point_adds_its_left_face() {
        let points = [[0.0, 100.0], [10.0, 80.0], [20.0, 80.0], [30.0, 85.0]];
        let levee = Levee {
            station: 30.0,
            elevation: 90.0,
        };
        let (with, unresolved) = rows_with_levees(&points, [None, Some(levee)], 92.0);
        let (without, _) = rows_with_levees(&points, [None, None], 92.0);
        assert!(unresolved.is_none());
        assert!(((with[12] - without[12]) - 5.0).abs() < 1.0e-5);
    }

    // Study section 5 (Left Branch 96): below its crest, a right levee on a
    // rising face closes the profile with a wall from the face bottom.
    #[test]
    fn levee_on_a_face_below_its_crest_walls_from_the_face_bottom() {
        let points = [
            [300.0, 90.0],
            [340.0, 80.0],
            [350.0, 79.9],
            [350.0, 81.0],
            [360.0, 82.0],
            [400.0, 90.0],
        ];
        let mut section = section(&points, [300.0, 340.0]);
        section.levees[1] = Some(Levee {
            station: 350.0,
            elevation: 84.0,
        });
        let prepared = PreparedSection::new(&section).unwrap();
        for water in [80.4f32, 81.4, 82.4, 83.4] {
            assert_eq!(
                prepared.right_wall(water).to_bits(),
                (water - 79.9f32).to_bits()
            );
            assert!(!prepared.wet_edges(water).iter().any(|edge| edge.face));
        }
    }

    #[test]
    fn bridge_face_right_wall_requires_water_above_both_ends() {
        let mut face = section(&[[0.0, 5.0], [5.0, 0.0], [10.0, 0.0]], [0.0, 10.0]);
        face.walls_above_both_ends = true;
        let prepared = PreparedSection::new(&face).unwrap();

        for water in [2.0, 5.0, 6.0] {
            let mut scratch = Scratch::default();
            prepared.evaluate(water, water, &mut scratch, LeftWallOrder::AfterEdges);
            let evaluated: f32 = scratch
                .intervals
                .iter()
                .map(|interval| interval.perimeter)
                .sum();
            let row = prepared.at_unpacked(water);
            let right_wall = if water > 5.0 { water } else { 0.0 };
            assert_eq!(row[11], evaluated + right_wall, "stage {water}");
        }
    }

    // Round 4 section 6 (Right Branch 8), correcting round 3 section 8: a
    // nonpermanent block with a blank (NaN) crest is cut at its edges and is
    // inactive inside, as an infinite crest. Any crest above every row gives
    // the same rows bit for bit.
    #[test]
    fn nonpermanent_nan_crest_is_cut_at_its_edges() {
        let points = [[0.0, 100.0], [10.0, 90.0], [90.0, 90.0], [100.0, 100.0]];
        let block = |elevation| IneffectiveBlock {
            left: 40.0,
            right: 60.0,
            elevation,
            permanent: false,
        };
        let mut blank = section(&points, [0.0, 100.0]);
        blank.ineffective.push(block(f32::NAN));
        let prepared = PreparedSection::new(&blank).unwrap();
        let edges = prepared.wet_edges(95.0);
        assert_eq!(edges.iter().filter(|edge| edge.new_interval).count(), 3);
        for edge in &edges {
            let inside = 40.0 <= edge.left && edge.right <= 60.0;
            assert_eq!(edge.ineffective, inside, "{} to {}", edge.left, edge.right);
        }
        let row = prepared.at(95.0);
        assert!(row[2] > 0.0 && row[5] > row[2]);

        let mut high = section(&points, [0.0, 100.0]);
        high.ineffective.push(block(1000.0));
        let high = PreparedSection::new(&high).unwrap();
        for water in [91.0f32, 95.0, 99.5] {
            assert_eq!(
                prepared.at(water).map(f32::to_bits),
                high.at(water).map(f32::to_bits)
            );
        }
    }

    // Round 4 section 2c (Lower 5): a run start exactly on a vertical face.
    // The exit crossing on (99.99999, 80) to (100, 95) rounds onto 100, where
    // a face falls from 95 to 88; the next point (101, 96) is dry.
    fn lower_5() -> Section {
        let points = [
            [0.0, 100.0],
            [50.0, 80.0],
            [99.99999, 80.0],
            [100.0, 95.0],
            [100.0, 88.0],
            [101.0, 96.0],
            [150.0, 85.0],
            [200.0, 100.0],
        ];
        section(&points, [0.0, 200.0])
    }

    #[test]
    fn face_start_needs_the_surface_above_the_face_mid_height() {
        let section = lower_5();
        let points = &section.points;
        // Mid-height 91.5: the test is strict.
        assert!(starts_on_face(points, 100.0, 91.7));
        assert!(!starts_on_face(points, 100.0, 91.5));
        assert!(!starts_on_face(points, 100.0, 90.7));
        // The upper point must be at or above the surface, the lower below.
        assert!(!starts_on_face(points, 100.0, 95.5));
        assert!(!starts_on_face(points, 100.0, 87.9));
        // Only an authored station shared by two points is a face.
        assert!(!starts_on_face(points, 99.99999, 91.7));
        assert!(!starts_on_face(points, 100.5, 91.7));
    }

    #[test]
    fn interior_run_starts_on_the_face_above_its_mid_height() {
        let section = lower_5();
        let prepared = PreparedSection::new(&section).unwrap();
        for water in [88.7f32, 89.7, 90.7, 91.7, 92.7, 94.7] {
            // The exit of the first run rounds onto the face.
            assert_eq!(
                Point::from([100.0, 95.0]).crossing(Point::from([99.99999, 80.0]), water),
                100.0,
                "{water}"
            );
            let edges = prepared.wet_edges(water);
            let face = edges.iter().find(|edge| edge.face && edge.left == 100.0);
            let wedge = edges
                .iter()
                .any(|edge| !edge.face && 100.0 <= edge.left && edge.right < 101.0);
            if water > 91.5 {
                // The run starts on the face: its wet height and the wedge
                // to the exit on (100, 88) to (101, 96) are integrated.
                let face = face.expect("face");
                assert!(face.gap_before && face.new_interval, "{water}");
                assert_eq!(face.perimeter.to_bits(), (water - 88.0f32).to_bits());
                assert!(wedge, "{water}");
            } else {
                // The face is not integrated and the wedge right of it stays
                // dry: the walk goes on from (101, 96).
                assert!(face.is_none(), "{water}");
                assert!(!wedge, "{water}");
            }
            assert!(prepared.unresolved().is_none());
        }
    }

    // Round 4 section 2: a run start inside a sub-edge whose right end is dry
    // is an ordinary short run from the start to the exit crossing, which
    // interpolates from the authored segment's right endpoint.
    #[test]
    fn run_start_on_a_sub_edge_that_exits_is_a_short_run() {
        let a = Point::from([100.0, 88.0]);
        let b = Point::from([101.0, 96.0]);
        let segment = Segment {
            a,
            b,
            parent: [a, b],
            parent_index: 0,
            after: None,
            length: 0.0,
            roughness: 0,
            starts_at_cut: false,
        };
        let water = 91.7f32;
        let start = 100.25f32;
        let bed = 90.0f32;
        let wet = segment.wet_from(start, bed, water);
        let exit = b.crossing(a, water);
        assert_eq!(
            ((f64::from(start) + wet.measures.width) as f32).to_bits(),
            exit.to_bits()
        );
        assert_eq!(
            wet.measures.area.to_bits(),
            ((water - bed) * (exit - start) * 0.5).to_bits()
        );
        assert_eq!(wet.beds, [water, bed]);
        // A wet right end keeps the trapezoid to the authored point.
        let wet = segment.wet_from(start, bed, 97.0);
        assert_eq!(wet.measures.width, 101.0 - 100.25);
    }

    // Round 4 section 4 (Upper 101): below its crest, a left levee on a
    // falling face starts the profile at the face bottom (the last
    // duplicate), with a wall from 79.9 to the surface.
    #[test]
    fn left_levee_on_a_face_below_its_crest_walls_from_the_face_bottom() {
        let points = [
            [100.0, 82.0],
            [120.0, 81.0],
            [120.0, 79.9],
            [230.0, 77.9],
            [250.0, 75.0],
            [270.0, 78.0],
            [300.0, 90.0],
        ];
        let mut section = section(&points, [230.0, 270.0]);
        section.levees[0] = Some(Levee {
            station: 120.0,
            elevation: 84.0,
        });
        let prepared = PreparedSection::new(&section).unwrap();
        let length = {
            let (dx, dz) = (230.0f32 - 120.0, 77.9f32 - 79.9);
            (dx * dx + dz * dz).sqrt()
        };
        for water in [80.4f32, 81.4, 82.4, 83.4] {
            let edges = prepared.wet_edges(water);
            assert!(!edges.iter().any(|edge| edge.face), "{water}");
            assert_eq!(edges[0].left, 120.0);
            let row = prepared.at(water);
            assert_eq!(
                row[10].to_bits(),
                (length + (water - 79.9f32)).to_bits(),
                "{water}"
            );
        }
    }

    // Round 4 sections 8 and 9 (Upper 98): the left bank on the first station
    // with a falling face there leaves a zero-width left overbank, which gets
    // nothing; the face joins the channel. A rising face on the right bank
    // joins the channel too, and `Z_OB_Store` starts the right overbank at
    // the face's last point.
    #[test]
    fn zero_width_overbank_gets_nothing_and_faces_follow_orientation() {
        let points = [
            [110.0, 93.3],
            [110.0, 83.0],
            [175.0, 75.0],
            [240.0, 75.0],
            [240.0, 81.0],
            [300.0, 93.0],
        ];
        let section = section(&points, [110.0, 240.0]);
        let prepared = PreparedSection::new(&section).unwrap();
        let water = 85.0f32;
        let row = prepared.at(water);
        for column in [1, 4, 7, 10, 17] {
            assert_eq!(row[column], 0.0, "LOB column {column}");
        }
        let sloped = (65.0f32 * 65.0 + 8.0 * 8.0).sqrt();
        let channel = (water - 83.0) + sloped + 65.0 + 6.0;
        assert!(
            (row[11] - channel).abs() < 1.0e-3,
            "{} vs {channel}",
            row[11]
        );
        assert_eq!(crate::overbank_storage_elevation(&section), Some(81.0));
    }

    // Round 4 section 9: a wet interval of zero width contributes nothing;
    // its face joins the neighbour by orientation, or is dropped.
    #[test]
    fn zero_width_intervals_merge_by_orientation() {
        let segment = |a: [f32; 2], b: [f32; 2]| {
            let (a, b) = (Point::from(a), Point::from(b));
            Segment {
                a,
                b,
                parent: [a, b],
                parent_index: 0,
                after: None,
                length: 0.0,
                roughness: 0,
                starts_at_cut: true,
            }
        };
        let raw = |perimeter: f32, left: f32, right: f32| Raw {
            wet: Wet {
                measures: Measures {
                    area: right - left,
                    perimeter,
                    width: f64::from(right - left),
                },
                ..Wet::default()
            },
            left,
            right,
            gap_before: false,
        };
        let interval = |index: usize, left: f32, right: f32, gap_before: bool| Interval {
            start: index,
            end: index + 1,
            first: Some(index),
            last: index,
            left,
            right,
            gap_before,
            ..Interval::default()
        };
        let raws = [
            raw(1.0, 0.0, 10.0),
            raw(2.0, 10.0, 10.0),
            raw(1.0, 10.0, 20.0),
        ];
        let layout = |top: f32, bottom: f32| {
            [
                segment([0.0, 80.0], [10.0, 80.0]),
                segment([10.0, top], [10.0, bottom]),
                segment([10.0, 80.0], [20.0, 80.0]),
            ]
        };
        let three = |gap: bool, next_left: f32| {
            vec![
                interval(0, 0.0, 10.0, true),
                interval(1, 10.0, 10.0, gap),
                interval(2, next_left, 20.0, false),
            ]
        };

        // Falling: joins the interval on its right.
        let mut intervals = three(false, 10.0);
        merge_zero_width(&mut intervals, &raws, &layout(95.0, 88.0));
        assert_eq!(intervals.len(), 2);
        assert_eq!((intervals[1].start, intervals[1].end), (1, 3));
        assert_eq!(intervals[1].first, Some(1));
        assert_eq!(intervals[1].gross.perimeter, 3.0);

        // Rising: joins the interval on its left.
        let mut intervals = three(false, 10.0);
        merge_zero_width(&mut intervals, &raws, &layout(88.0, 95.0));
        assert_eq!(intervals.len(), 2);
        assert_eq!((intervals[0].start, intervals[0].end), (0, 2));
        assert_eq!(intervals[0].last, 1);
        assert_eq!(intervals[0].gross.perimeter, 3.0);

        // A falling face with no interval of its run on its right is dropped;
        // its run then begins at the next wet interval.
        let mut intervals = three(true, 12.0);
        merge_zero_width(&mut intervals, &raws, &layout(95.0, 88.0));
        assert_eq!(intervals.len(), 2);
        assert_eq!(intervals[1].start, 2);
        assert!(intervals[1].gap_before);
    }

    // Study section 8: the native block search over right stations. Abutting
    // blocks leave a midpoint on the shared station unflagged.
    #[test]
    fn intervals_take_the_block_found_by_the_right_station_search() {
        let blocks = [
            IneffectiveBlock {
                left: 118.0,
                right: 140.0,
                elevation: 85.0,
                permanent: false,
            },
            IneffectiveBlock {
                left: 140.0,
                right: 170.0,
                elevation: 86.0,
                permanent: false,
            },
        ];
        assert!(owning_block(&blocks, 140.0).is_none());
        assert_eq!(owning_block(&blocks, 130.0).unwrap().right, 140.0);
        assert_eq!(owning_block(&blocks, 150.0).unwrap().right, 170.0);
        assert!(owning_block(&blocks, 110.0).is_none());
        assert!(owning_block(&blocks, 170.0).is_none());
    }

    #[test]
    fn stored_rows_and_bridge_eval_use_distinct_left_wall_order() {
        // Four 0.1-ft horizontal channel edges with both terminal walls active
        // at water = 10.0 ft separate `BeforeEdges` (stored cross-section rows)
        // from `AfterEdges` (bridge evaluation) by 1 binary32 ULP in wetted perimeter.
        let points = [[0.0, 0.0], [0.1, 0.0], [0.2, 0.0], [0.3, 0.0], [0.4, 0.0]];
        let sec = section(&points, [0.0, 0.4]);
        let prepared = PreparedSection::new(&sec).unwrap();
        let water = 10.0_f32;
        let stored = prepared.at(water);
        let bridge = prepared.at_state(water, water);

        let before = points
            .windows(2)
            .fold(water, |acc, p| acc + (p[1][0] - p[0][0]))
            + water;
        let after = points
            .windows(2)
            .fold(0.0_f32, |acc, p| acc + (p[1][0] - p[0][0]))
            + water
            + water;
        assert_ne!(before.to_bits(), after.to_bits());
        assert_eq!(stored[11].to_bits(), before.to_bits());
        assert_eq!(bridge[11].to_bits(), after.to_bits());
    }

    #[test]
    fn stamp_obstructions_supports_multiple_and_overlapping_blocks() {
        let points = [[0.0, 100.0], [10.0, 80.0], [90.0, 80.0], [100.0, 100.0]];
        let three = [
            crate::ObstructionBlock {
                left: 10.0,
                right: 20.0,
                elevation: 85.0,
            },
            crate::ObstructionBlock {
                left: 30.0,
                right: 40.0,
                elevation: 86.0,
            },
            crate::ObstructionBlock {
                left: 50.0,
                right: 60.0,
                elevation: 84.0,
            },
        ];
        assert!(stamp_obstructions(&points, &three).unwrap().is_some());

        let overlapping = [
            crate::ObstructionBlock {
                left: 10.0,
                right: 30.0,
                elevation: 85.0,
            },
            crate::ObstructionBlock {
                left: 20.0,
                right: 40.0,
                elevation: 88.0,
            },
        ];
        assert!(stamp_obstructions(&points, &overlapping).is_err());

        let full_union = [
            crate::ObstructionBlock {
                left: 0.0,
                right: 60.0,
                elevation: 85.0,
            },
            crate::ObstructionBlock {
                left: 40.0,
                right: 100.0,
                elevation: 88.0,
            },
        ];
        assert!(stamp_obstructions(&points, &full_union).is_err());
    }

    #[test]
    fn census_rounded_profile_and_blank_field_boundaries() {
        let mut s = section(
            &[[0., 10.], [20., 6.], [50., 2.], [80., 6.], [100., 10.]],
            [20., 80.],
        );
        assert!(PreparedSection::new(&s).is_ok());
        let assert_profile = |s: &Section| {
            assert_eq!(
                PreparedSection::new(s).err().unwrap().to_string(),
                "invalid station/elevation profile"
            );
        };
        let ground = s.points.clone();
        s.points.splice(2..3, [[40., 10.], [39., 9.]]);
        assert_profile(&s);
        for value in [f32::NAN, f32::INFINITY, f32::NEG_INFINITY] {
            for field in 0..2 {
                s.points.clone_from(&ground);
                s.points[2][field] = value;
                assert_profile(&s);
            }
        }
        assert_eq!(crate::x_text(0.).as_deref(), Some("0"));
        assert_eq!(crate::x_text(-0.).as_deref(), Some("0"));
        assert_eq!(crate::x_round_trip(f32::MAX), None);
        for blank in [[f32::MAX, 2.], [50., f32::MAX]] {
            assert!(
                blank
                    .into_iter()
                    .any(|v| crate::x_text(v).is_some_and(|t| t.trim().is_empty()))
            );
        }
        let mut boundary = ground;
        boundary.splice(1..1, [[0.0012345, 9.], [0.00123456, 8.]]);
        s.points = boundary
            .iter()
            .map(|p| p.map(crate::text::x_value))
            .collect();
        assert!(boundary[1][0] < boundary[2][0]);
        assert!(s.points[1][0] > s.points[2][0]);
        assert_profile(&s);
    }

    #[test]
    fn legacy_horizontal_manning_pair_preserves_htab_bits() {
        use crate::geometry::prepare_manning_rows;

        let mut s = section(
            &[[0., 10.], [20., 6.], [50., 2.], [80., 6.], [100., 10.]],
            [20., 80.],
        );
        let first = [0., 0.05];
        let next = [80., 0.06];
        s.manning = vec![first, next];
        let elevations = [2., 3., 4., 5., 6., 7., 8., 9., 10., 11.];
        let bits = |s: &Section| {
            let prepared = PreparedSection::new(s).unwrap();
            elevations.map(|water| prepared.at(water).map(f32::to_bits))
        };
        let expected = bits(&s);
        let rows = [first, [40., f32::NAN], [60., -9999.], next];
        let (manning, omitted) = prepare_manning_rows(&rows, &rows, &s.points, "Horiz Mann n");
        assert!(omitted);
        assert_eq!(manning, [first, next]);
        s.manning = manning;
        assert_eq!(bits(&s), expected);

        let (manning, omitted) = prepare_manning_rows(&rows, &rows, &s.points, "Basic Mann n");
        assert!(!omitted);
        s.manning = manning;
        assert!(PreparedSection::new(&s).is_err());
    }

    #[test]
    fn legacy_horizontal_manning_pair_requires_ordered_rows_and_positive_predecessor() {
        use crate::geometry::prepare_manning_rows;

        let mut s = section(
            &[[0., 10.], [20., 6.], [50., 2.], [80., 6.], [100., 10.]],
            [20., 80.],
        );
        let first = [0., 0.05];
        let blank = [40., f32::NAN];
        let marker = [60., -9999.];
        let next = [80., 0.06];
        for rows in [
            vec![first, marker, next],
            vec![first, [40., -0.03], next],
            vec![first, [40., 0.], next],
            vec![first, blank, next],
            vec![first, marker, blank, next],
            vec![first, blank, [60., (-9999.0f32).next_down()], next],
            vec![first, [40., -9999.], [60., f32::NAN], next],
            vec![[0., 0.], blank, marker, next],
        ] {
            let rounded = rows
                .iter()
                .map(|row| row.map(crate::text::x_value))
                .collect::<Vec<_>>();
            let (manning, omitted) =
                prepare_manning_rows(&rows, &rounded, &s.points, "Horiz Mann n");
            assert!(!omitted, "{rows:?}");
            s.manning = manning;
            assert_eq!(
                PreparedSection::new(&s).err().unwrap().to_string(),
                "invalid Manning's n stations or values"
            );
        }
    }

    #[test]
    fn census_roughness_validates_active_slots_and_preserves_duplicate_order() {
        let mut s = section(
            &[[0., 10.], [20., 6.], [50., 2.], [80., 6.], [100., 10.]],
            [20., 80.],
        );
        let base = [[0., 0.05], [20., 0.035], [80., 0.06]];
        for (i, _) in base.iter().enumerate() {
            for n in [f32::NAN, 0., -0.01, -9999.] {
                s.manning = base.to_vec();
                s.manning[i][1] = n;
                assert_eq!(
                    PreparedSection::new(&s).err().unwrap().to_string(),
                    "invalid Manning's n stations or values"
                );
            }
        }
        s.manning = base.to_vec();
        assert!(PreparedSection::new(&s).is_ok());
        s.manning = vec![[0., 0.05], [f32::NAN, 0.04], [80., 0.06]];
        assert!(PreparedSection::new(&s).is_err());
        s.manning = vec![[0., 0.05], [40., f32::NAN], [80., 0.06]];
        assert!(PreparedSection::new(&s).is_err());
        s.manning = vec![[0., 0.05], [40., 0.04], [40., 0.08], [80., 0.06]];
        let one = PreparedSection::new(&s).unwrap().at(10.);
        s.manning.swap(1, 2);
        let two = PreparedSection::new(&s).unwrap().at(10.);
        assert_ne!(one[8].to_bits(), two[8].to_bits());
    }

    #[test]
    fn census_ineffective_width_crest_and_profile_extent() {
        let mut s = section(
            &[[0., 10.], [20., 6.], [50., 2.], [80., 6.], [100., 10.]],
            [20., 80.],
        );
        let block = |left, right, elevation, permanent| IneffectiveBlock {
            left,
            right,
            elevation,
            permanent,
        };
        let base = PreparedSection::new(&s).unwrap().at(9.);
        for (left, right) in [(-10., 10.), (90., 110.), (110., 120.)] {
            s.ineffective = vec![block(left, right, 8., false)];
            assert!(PreparedSection::new(&s).is_ok());
            assert_eq!(PreparedSection::new(&s).unwrap().at(9.), base);
        }
        for (a, b) in [(40., 40.), (41., 40.)] {
            s.ineffective = vec![block(a, b, 8., false)];
            assert!(PreparedSection::new(&s).is_err());
        }
        s.ineffective = vec![block(40., 41., 8., false)];
        assert!(PreparedSection::new(&s).is_ok());
        let waters = [8.0_f32.next_down(), 8., 8.0_f32.next_up()];
        let observations = |s: &Section| {
            let p = PreparedSection::new(s).unwrap();
            waters.map(|water| p.at(water))
        };
        s.ineffective = vec![block(10., 35., 8., false)];
        let normal = observations(&s);
        s.ineffective[0].permanent = true;
        let permanent = observations(&s);
        assert_eq!(permanent[..2], normal[..2]);
        s.ineffective[0].permanent = false;
        s.ineffective[0].elevation = f32::NAN;
        assert_eq!(observations(&s)[1], normal[1]);
        assert_ne!(observations(&s)[2], normal[2]);
        for crest in [f32::INFINITY, f32::NEG_INFINITY] {
            s.ineffective[0].elevation = crest;
            assert!(PreparedSection::new(&s).is_err());
        }
    }

    #[test]
    fn census_stamped_obstruction_and_levee_controls() {
        let ground = [[0., 10.], [20., 6.], [50., 2.], [80., 6.], [100., 10.]];
        let mut s = section(&ground, [20., 80.]);
        assert_eq!(stamp_obstructions(&ground, &[]).unwrap(), None);
        let obstacle = |left, right, elevation| crate::ObstructionBlock {
            left,
            right,
            elevation,
        };
        let original = PreparedSection::new(&s).unwrap().at(9.);
        for z in [-1., 2., 6., 12.] {
            s.obstructions = vec![obstacle(30., 70., z)];
            let prepared = PreparedSection::new(&s).unwrap();
            let row = prepared.at(9.);
            if z <= 2. {
                assert_eq!(row, original);
            } else {
                assert_ne!(row, original);
                for station in [30., 70.] {
                    assert!(prepared.profile_points.contains(&[station, z]));
                }
            }
        }
        for station in [0., 10., 90., 100.] {
            let levee = Some(Levee {
                station,
                elevation: 11.,
            });
            s.levees = if station < 50. {
                [levee, None]
            } else {
                [None, levee]
            };
            let prepared = PreparedSection::new(&s).unwrap();
            assert!(
                prepared
                    .levee_walls
                    .iter()
                    .any(|wall| wall.is_some_and(|(l, _)| l.station == station))
            );
            assert!(prepared.profile_points.contains(&[30., 12.]));
        }
        s.obstructions.clear();
        let equal = Some(Levee {
            station: 50.,
            elevation: 11.,
        });
        s.levees = [equal; 2];
        assert!(PreparedSection::new(&s).is_err());
    }

    #[test]
    fn census_pilot_and_ordinary_tables_enforce_authored_profile_refusals() {
        let mut s = section(
            &[[0., 10.], [20., 6.], [50., 2.], [80., 6.], [100., 10.]],
            [20., 80.],
        );
        let pilot = crate::Pilot {
            invert: 1.,
            width: 2.,
            mann: 0.03,
        };
        s.pilot = Some(pilot);
        assert!(crate::cross_section_rows(&s).is_ok());
        for variant in [
            crate::Pilot { width: 0., ..pilot },
            crate::Pilot { mann: 0., ..pilot },
            crate::Pilot {
                invert: f32::NAN,
                ..pilot
            },
        ] {
            s.pilot = Some(variant);
            assert!(crate::cross_section_rows(&s).is_err());
        }
        s.unsupported
            .push("consecutive duplicate station-elevation points are a HEC-RAS data error");
        s.points.insert(2, s.points[2]);
        for pilot in [None, Some(pilot)] {
            s.pilot = pilot;
            assert!(
                crate::cross_section_rows(&s)
                    .unwrap_err()
                    .to_string()
                    .contains("duplicate")
            );
        }
        s.pilot = None;
        s.lid = Some(crate::Lid {
            low: vec![[0., 11.], [100., 11.]],
            high: vec![[0., 12.], [100., 12.]],
            slot: false,
            piece: None,
        });
        assert!(
            crate::cross_section_rows(&s)
                .unwrap_err()
                .to_string()
                .contains("duplicate")
        );
    }
}
