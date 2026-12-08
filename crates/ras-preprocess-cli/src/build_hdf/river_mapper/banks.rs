//! Bank and edge offsets for a single river reach.

use std::cmp::Ordering;

use anyhow::{Context, Result, ensure};

use super::{Reach, XY, cross, delta, distance};

mod grid;

use grid::BankGrid;

#[derive(Clone, Copy)]
pub(super) struct Position {
    pub(super) segment: usize,
    pub(super) fraction: f64,
    pub(super) point: XY,
}

impl Position {
    pub(super) fn compare(self, other: Self) -> Ordering {
        self.segment
            .cmp(&other.segment)
            .then_with(|| self.fraction.total_cmp(&other.fraction))
    }
}

fn lerp(a: XY, b: XY, fraction: f64) -> XY {
    let [dx, dy] = delta(b, a);
    [a[0] + fraction * dx, a[1] + fraction * dy]
}

pub(super) fn length(line: &[XY]) -> f64 {
    // Each addition rounds before the next segment is accumulated.
    line.windows(2)
        .fold(0.0, |total, pair| total + distance(pair[0], pair[1]))
}

pub(super) fn position(line: &[XY], fraction: f64) -> Position {
    if fraction <= 0.0 {
        return Position {
            segment: 0,
            fraction: 0.0,
            point: line[0],
        };
    }
    if fraction >= 1.0 {
        return Position {
            segment: line.len() - 2,
            fraction: 1.0,
            point: line[line.len() - 1],
        };
    }
    let target = fraction * length(line);
    let mut start = 0.0;
    for (segment, pair) in line.windows(2).enumerate() {
        let width = distance(pair[0], pair[1]);
        if start + width >= target && width > 0.0 {
            let fraction = (target - start) / width;
            return Position {
                segment,
                fraction,
                point: lerp(pair[0], pair[1], fraction),
            };
        }
        start += width;
    }
    position(line, 1.0)
}

fn subsection(line: &[XY], from: Position, to: Position) -> Vec<XY> {
    extract(line, from, to, false)
}

pub(super) fn edge_subsection(line: &[XY], from: Position, to: Position) -> Vec<XY> {
    extract(line, from, to, true)
}

fn extract(line: &[XY], from: Position, to: Position, omit_duplicate_end: bool) -> Vec<XY> {
    let reverse = from.compare(to).is_gt();
    let [start, end] = if reverse { [to, from] } else { [from, to] };
    let mut points = vec![start.point];
    if start.segment < end.segment {
        points.extend_from_slice(&line[start.segment + 1..=end.segment]);
    }
    if !omit_duplicate_end || end.fraction > 0.0 {
        points.push(end.point);
    }
    if reverse {
        points.reverse();
    }
    points
}

fn intersection(a: &[XY], b: &[XY], i: usize, j: usize) -> Option<[Position; 2]> {
    let origin = a[0];
    let d = delta(a[1], origin);
    let e = delta(b[1], b[0]);
    let denom = cross(d, e);
    if denom == 0.0 {
        return None;
    }
    let relative = delta(b[0], origin);
    let t = cross(relative, e) / denom;
    let u = cross(relative, d) / denom;
    const TOLERANCE: f64 = 1.0e-6;
    let range = -TOLERANCE..1.0 + TOLERANCE;
    if !range.contains(&t) || !range.contains(&u) {
        return None;
    }
    let point = lerp(a[0], a[1], t);
    Some([
        Position {
            segment: i,
            fraction: t.clamp(0.0, 1.0),
            point,
        },
        Position {
            segment: j,
            fraction: u.clamp(0.0, 1.0),
            point,
        },
    ])
}

pub(super) fn filter_line(line: &[XY], tolerance: f64) -> Vec<XY> {
    if line.len() <= 2 {
        return line.to_vec();
    }
    let mut keep = vec![false; line.len()];
    let last = line.len() - 1;
    keep[0] = true;
    keep[last] = true;
    let mut stack = vec![(0, last)];
    while let Some((begin, end)) = stack.pop() {
        let direction = delta(line[end], line[begin]);
        let mut far = (0.0_f64, begin);
        for (i, point) in line.iter().enumerate().take(end).skip(begin + 1) {
            let scaled = cross(direction, delta(*point, line[begin])).abs();
            if scaled > far.0 {
                far = (scaled, i);
            }
        }
        if far.0 / distance(line[begin], line[end]) > tolerance && far.1 > begin {
            keep[far.1] = true;
            stack.extend([(begin, far.1), (far.1, end)]);
        }
    }
    line.iter()
        .zip(keep)
        .filter_map(|(&p, keep)| keep.then_some(p))
        .collect()
}

fn resample(line: &[XY], spacing: f64) -> Result<Vec<XY>> {
    let length = length(line);
    let intervals = (length / spacing).ceil();
    ensure!(
        intervals.is_finite() && (1.0..=1_000_000.0).contains(&intervals),
        "invalid offset resampling count"
    );
    let intervals = intervals as usize;
    let step = length / intervals as f64;
    let mut next = step;
    let mut start = 0.0;
    let mut points = Vec::with_capacity(intervals + 1);
    points.push(line[0]);
    for pair in line.windows(2) {
        let width = distance(pair[0], pair[1]);
        while next <= start + width && points.len() < intervals {
            ensure!(width > 0.0, "offset resampling hit a zero-length segment");
            points.push(lerp(pair[0], pair[1], (next - start) / width));
            next += step;
        }
        start += width;
    }
    points.push(line[line.len() - 1]);
    Ok(points)
}

fn signed_distance(point: XY, a: XY, b: XY) -> f64 {
    let [dx, dy] = delta(b, a);
    let [x, y] = delta(point, a);
    (-x * dy + y * dx) / distance(a, b)
}

pub(super) fn segment_distance(point: XY, a: XY, b: XY) -> f64 {
    let [dx, dy] = delta(b, a);
    let [x, y] = delta(point, a);
    let length = distance(a, b);
    if length == 0.0 {
        return distance(a, point);
    }
    let projection = (dx * x + dy * y) / length;
    if projection < 0.0 {
        return distance(a, point);
    }
    if projection > length {
        return distance(b, point);
    }
    // The rounded distance and projection squares determine whether an
    // intermediate vertex survives the collinearity filter.
    let from_start = distance(a, point);
    (from_start * from_start - projection * projection)
        .max(0.0)
        .sqrt()
}

fn append_collinear(line: &mut Vec<XY>, point: XY) {
    if let [.., before, last] = line.as_mut_slice()
        && (distance(*last, point) <= 1.0e-6 || segment_distance(*last, *before, point) < 1.0e-6)
    {
        *last = point;
    } else {
        line.push(point);
    }
}

fn remove_loops(line: &mut Vec<XY>) {
    let mut first = 0;
    while first + 2 < line.len() {
        for later in (first + 2..line.len() - 1).rev() {
            if let Some([at, _]) = intersection(
                &line[first..first + 2],
                &line[later..later + 2],
                first,
                later,
            ) {
                line[first + 1] = at.point;
                line.drain(first + 2..later + 1);
                break;
            }
        }
        first += 1;
    }
}

fn trim_start(line: &mut Vec<XY>, at: Position) {
    if at.segment != 0 || at.fraction > 0.0 {
        line.drain(..at.segment);
        line[0] = at.point;
    }
}

fn clip_at_cut(line: &mut Vec<XY>, cut: &mut Vec<XY>, start: bool) {
    let mut last: Option<[Position; 2]> = None;
    let mut count = 0;
    for (i, a) in line.windows(2).enumerate() {
        for (j, b) in cut.windows(2).enumerate() {
            if let Some(hit) = intersection(a, b, i, j) {
                count += 1;
                if last.is_none_or(|prior| {
                    (j, hit[1].fraction) > (prior[1].segment, prior[1].fraction)
                }) {
                    last = Some(hit);
                }
            }
        }
    }
    if let Some([at, on_cut]) = last.filter(|_| count > 1) {
        if start {
            trim_start(line, at);
        } else if at.segment != line.len() - 2 || at.fraction < 1.0 {
            line.truncate(at.segment + 2);
            line[at.segment + 1] = at.point;
        }
        trim_start(cut, on_cut);
    }
}

pub(super) fn offset(stream: &[XY], up: &[XY], down: &[XY]) -> Result<Vec<XY>> {
    offset_span(stream, up, down, None)
}

fn offset_span(
    stream: &[XY],
    up: &[XY],
    down: &[XY],
    bank_anchors: Option<[XY; 2]>,
) -> Result<Vec<XY>> {
    let (lu, ld) = (length(up), length(down));
    if lu < 0.2 && ld < 0.2 {
        let mut span = stream.to_vec();
        if let Some([start, end]) = bank_anchors {
            let [first, .., last] = span.as_mut_slice() else {
                anyhow::bail!("short bank span requires two endpoints");
            };
            *first = start;
            *last = end;
        }
        return Ok(span);
    }
    let reach_length = length(stream);
    let width = (lu + ld) * 0.5;
    let stages = (4..=16)
        .find(|&steps| (reach_length / (width / f64::from(steps))).round_ties_even() >= 8.0)
        .unwrap_or(16);
    let tolerance = (width / 64.0).max(0.001);
    let mut stream = filter_line(stream, tolerance);
    let mut up = filter_line(up, tolerance);
    let mut down = filter_line(down, tolerance);
    for remaining in (1..=stages).rev() {
        let fraction = 1.0 / f64::from(remaining);
        let a = position(&up, fraction);
        let b = position(&down, fraction);
        let spacing =
            (distance(a.point, stream[0]) + distance(b.point, stream[stream.len() - 1])) * 0.5;
        let rows = resample(&stream, spacing)?;
        let last = rows.len() - 1;
        let start_distance = signed_distance(a.point, rows[0], rows[1]);
        let end_distance = signed_distance(b.point, rows[last - 1], rows[last]);
        let mut next = vec![a.point];
        for j in 2..last.saturating_sub(1) {
            let [p, q] = [rows[j - 1], rows[j + 1]];
            let [dx, dy] = delta(q, p);
            let width = distance(p, q);
            let phase = j as f64 / rows.len() as f64;
            let s = -2.0 * phase.powf(3.0) + 3.0 * phase.powf(2.0);
            let lateral = start_distance + (end_distance - start_distance) * s;
            let [x, y] = lerp(p, q, 0.5);
            append_collinear(
                &mut next,
                [x + (-dy / width) * lateral, y + (dx / width) * lateral],
            );
        }
        append_collinear(&mut next, b.point);
        trim_start(&mut up, a);
        trim_start(&mut down, b);
        remove_loops(&mut next);
        clip_at_cut(&mut next, &mut up, true);
        clip_at_cut(&mut next, &mut down, false);
        ensure!(
            next.len() >= 2 && next.iter().flatten().all(|p| p.is_finite()),
            "degenerate offset line"
        );
        stream = next;
    }
    Ok(filter_line(&stream, tolerance))
}

pub(super) struct SectionPositions {
    pub(super) center: Position,
    pub(super) cut: Position,
    pub(super) banks: [Position; 2],
}

pub(super) fn locate_sections(reach: &Reach) -> Result<Vec<SectionPositions>> {
    let centerline = &reach.centerline;
    ensure!(
        centerline.len() >= 2 && reach.sections.len() >= 2,
        "missing bank offset geometry"
    );
    let mut sections = Vec::new();
    for cut in &reach.sections {
        let [left, right, first, last] = cut.stations;
        ensure!(
            first <= left && left < right && right <= last && cut.line.len() >= 2,
            "invalid bank stations"
        );
        let mut hits = centerline.windows(2).enumerate().flat_map(|(i, a)| {
            cut.line
                .windows(2)
                .enumerate()
                .filter_map(move |(j, b)| intersection(a, b, i, j))
        });
        let [on_center, on_cut] = hits
            .next()
            .context("cross section does not intersect its reach")?;
        ensure!(
            hits.all(|[other, _]| distance(other.point, on_center.point) < 1.0e-6),
            "reach crosses a cross section more than once"
        );
        let anchors = [left, right]
            .map(|bank| position(&cut.line, f64::from((bank - first) / (last - first))));
        sections.push(SectionPositions {
            center: on_center,
            cut: on_cut,
            banks: anchors,
        });
    }
    ensure!(
        sections
            .windows(2)
            .all(|pair| pair[0].center.compare(pair[1].center).is_lt()),
        "cross-section order disagrees with the reach"
    );
    Ok(sections)
}

pub(super) fn compile(reach: &Reach) -> Result<[Vec<XY>; 2]> {
    let sections = locate_sections(reach)?;
    let mut sides = [Vec::new(), Vec::new()];
    for (i, pair) in sections.windows(2).enumerate() {
        let (a, b) = (&pair[0], &pair[1]);
        let stream = subsection(&reach.centerline, a.center, b.center);
        for (side, line) in sides.iter_mut().enumerate() {
            let up = subsection(&reach.sections[i].line, a.cut, a.banks[side]);
            let down = subsection(&reach.sections[i + 1].line, b.cut, b.banks[side]);
            let span = offset_span(
                &stream,
                &up,
                &down,
                Some([a.banks[side].point, b.banks[side].point]),
            )?;
            if line.last().is_some_and(|last| *last != span[0]) {
                anyhow::bail!("bank offset no longer meets the previous span exactly");
            }
            line.extend(span.into_iter().skip(usize::from(!line.is_empty())));
        }
    }
    Ok(sides)
}

pub(super) fn edges_at_cut(bank: &[XY], reach: &Reach) -> Result<Vec<XY>> {
    let mut edge = vec![bank[0]];
    for (segment, cut) in bank.windows(2).zip(&reach.sections[1..]) {
        let at = cut
            .line
            .windows(2)
            .find_map(|section| intersection(segment, section, 0, 0))
            .context("bank segment does not meet the next cross section")?[0];
        ensure!(
            distance(at.point, segment[1]) <= distance(segment[0], segment[1]) * 1.0e-6,
            "edge intersection is not at the cut-line end"
        );
        edge.push(at.point);
    }
    Ok(edge)
}

#[derive(Clone, Copy)]
pub(super) struct BankCrossing {
    pub(super) bank: usize,
    pub(super) on_bank: Position,
    pub(super) on_cut: Position,
}

/// Enumerate cut segments first and bank segments in storage order within them.
pub(super) fn bank_crossings(cut: &[XY], sides: &[Vec<XY>; 2]) -> Vec<BankCrossing> {
    collect_crossings(cut, sides, |_| {
        sides
            .iter()
            .enumerate()
            .flat_map(|(bank, line)| (0..line.len() - 1).map(move |segment| (bank, segment)))
    })
}

fn collect_crossings<I>(
    cut: &[XY],
    sides: &[Vec<XY>; 2],
    candidates: impl Fn(&[XY]) -> I,
) -> Vec<BankCrossing>
where
    I: IntoIterator<Item = (usize, usize)>,
{
    // Each bit records which endpoint of a segment has already supplied a hit.
    let mut bank_ends = sides.each_ref().map(|line| vec![0_u8; line.len() - 1]);
    let mut cut_ends = sides.each_ref().map(|_| vec![0_u8; cut.len() - 1]);
    let mut result = Vec::new();
    for (j, cut_segment) in cut.windows(2).enumerate() {
        for (bank, i) in candidates(cut_segment) {
            let Some([on_bank, on_cut]) = intersection(&sides[bank][i..i + 2], cut_segment, i, j)
            else {
                continue;
            };
            if shares_endpoint(&bank_ends[bank], on_bank)
                || shares_endpoint(&cut_ends[bank], on_cut)
            {
                continue;
            }
            bank_ends[bank][i] |= endpoint(on_bank);
            cut_ends[bank][j] |= endpoint(on_cut);
            result.push(BankCrossing {
                bank,
                on_bank,
                on_cut,
            });
        }
    }
    result.sort_by(|a, b| a.on_cut.compare(b.on_cut));
    result
}

const SEGMENT_START: u8 = 1;
const SEGMENT_END: u8 = 2;

fn endpoint(at: Position) -> u8 {
    let tolerance = f64::from(1.0e-6_f32);
    if at.fraction < tolerance {
        SEGMENT_START
    } else if 1.0 - at.fraction < tolerance {
        SEGMENT_END
    } else {
        0
    }
}

fn shares_endpoint(seen: &[u8], at: Position) -> bool {
    match endpoint(at) {
        SEGMENT_START => at.segment > 0 && seen[at.segment - 1] & SEGMENT_END != 0,
        SEGMENT_END => seen
            .get(at.segment + 1)
            .is_some_and(|&mark| mark & SEGMENT_START != 0),
        _ => false,
    }
}

fn select_crossings(
    up: &[BankCrossing],
    down: &[BankCrossing],
    upstream_center: Position,
    downstream_center: Position,
    side: usize,
) -> Option<(BankCrossing, BankCrossing)> {
    let is_side = |crossing: BankCrossing, center: Position| {
        let order = crossing.on_cut.compare(center);
        if side == 0 {
            order.is_lt()
        } else {
            order.is_gt()
        }
    };
    up.iter()
        .flat_map(|&u| down.iter().map(move |&d| (u, d)))
        .filter(|&(u, d)| {
            u.bank == d.bank && is_side(u, upstream_center) && is_side(d, downstream_center)
        })
        .min_by(|&(au, ad), &(bu, bd)| {
            let score = |u: BankCrossing, d: BankCrossing| {
                distance(u.on_cut.point, upstream_center.point)
                    + distance(d.on_cut.point, downstream_center.point)
            };
            score(au, ad).total_cmp(&score(bu, bd))
        })
}

pub(super) fn compile_edges(reach: &Reach, banks: &[Vec<XY>; 2]) -> Result<[Vec<XY>; 2]> {
    let sections = locate_sections(reach)?;
    let grid = BankGrid::new(banks)?;
    let crossings = reach
        .sections
        .iter()
        .map(|cut| collect_crossings(&cut.line, banks, |line| grid.candidates(line)))
        .collect::<Vec<_>>();
    let mut sides = [Vec::new(), Vec::new()];
    let mut previous = [None, None];
    for (i, pair) in sections.windows(2).enumerate() {
        let (up, down) = (&pair[0], &pair[1]);
        let (up_line, down_line) = (&reach.sections[i].line, &reach.sections[i + 1].line);
        for (side, edge) in sides.iter_mut().enumerate() {
            let (stream, up_anchor, down_anchor) = if let Some((u, d)) =
                select_crossings(&crossings[i], &crossings[i + 1], up.cut, down.cut, side)
            {
                (
                    edge_subsection(&banks[u.bank], u.on_bank, d.on_bank),
                    u.on_cut,
                    d.on_cut,
                )
            } else {
                (
                    edge_subsection(&reach.centerline, up.center, down.center),
                    up.cut,
                    down.cut,
                )
            };
            ensure!(stream.len() >= 2, "degenerate edge baseline");
            let upstream = offset_cut(up_line, up_anchor, side);
            let downstream = offset_cut(down_line, down_anchor, side);
            let span = offset(&stream, &upstream, &downstream)?;
            for point in span {
                if previous[side].is_none_or(|last| distance(last, point) >= 1.0e-5) {
                    edge.push(point);
                }
                previous[side] = Some(point);
            }
        }
    }
    ensure!(
        sides.iter().all(|line| line.len() >= 2),
        "degenerate edge line"
    );
    Ok(sides)
}

fn offset_cut(line: &[XY], anchor: Position, side: usize) -> Vec<XY> {
    let mut cut = edge_subsection(line, anchor, position(line, side as f64));
    if cut.len() == 1 {
        cut.push(cut[0]);
    }
    cut
}

#[test]
fn collinearity_uses_rounded_projection_length() {
    let start = [0.0, 0.0];
    let end = [65_536.0, 0.0];
    let middle = [32_768.0, 1.0e-5];
    assert_eq!(segment_distance(middle, start, end).to_bits(), 0);
    let mut line = vec![start, middle];
    append_collinear(&mut line, end);
    assert_eq!(line, [start, end]);
}

#[test]
fn short_bank_spans_join_neighboring_normal_spans_at_the_authored_bank() -> Result<()> {
    use super::Cut;

    for left_banks in [[999.875, 999.875, 900.0], [900.0, 999.875, 999.875]] {
        let reach = Reach {
            centerline: vec![[1000.0, 2100.0], [1000.0, -100.0]],
            sections: left_banks
                .into_iter()
                .zip([2000.0, 1000.0, 0.0])
                .map(|(left, y)| Cut {
                    line: vec![[0.0, y], [2048.0, y]],
                    stations: [left, 1500.0, 0.0, 2048.0],
                })
                .collect(),
        };
        let [left, _] = compile(&reach)?;
        assert_eq!(left.first(), Some(&[f64::from(left_banks[0]), 2000.0]));
        assert_eq!(left.last(), Some(&[f64::from(left_banks[2]), 0.0]));
        assert_eq!(left.iter().filter(|&&p| p == [999.875, 1000.0]).count(), 1);
    }
    Ok(())
}

#[test]
fn coincident_cut_vertex_keeps_one_crossing_from_each_bank() {
    let cut = [[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]];
    let banks = [
        vec![[0.0, -1.0], [0.0, 0.0], [0.0, 1.0]],
        vec![[0.0, -2.0], [0.0, 2.0]],
    ];
    let hits = bank_crossings(&cut, &banks);
    assert_eq!(hits.len(), 2);
    assert_eq!(hits.iter().map(|hit| hit.bank).collect::<Vec<_>>(), [0, 1]);
    assert!(hits.iter().all(|hit| hit.on_cut.point == [0.0, 0.0]));
}
