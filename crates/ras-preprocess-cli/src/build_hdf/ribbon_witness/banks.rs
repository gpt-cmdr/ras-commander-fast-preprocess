//! Offset generation for the single-reach 1D qualification tests.

use anyhow::{Context, Result, ensure};

use super::{Reach, XY, cross, delta, distance};

#[derive(Clone, Copy)]
struct Position {
    segment: usize,
    fraction: f64,
    point: XY,
}

fn lerp(a: XY, b: XY, fraction: f64) -> XY {
    let [dx, dy] = delta(b, a);
    [a[0] + fraction * dx, a[1] + fraction * dy]
}

fn length(line: &[XY]) -> f64 {
    // Each addition rounds before the next segment is accumulated.
    line.windows(2)
        .fold(0.0, |total, pair| total + distance(pair[0], pair[1]))
}

fn position(line: &[XY], fraction: f64) -> Position {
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
    if from.segment > to.segment {
        let mut reversed = subsection(line, to, from);
        reversed.reverse();
        return reversed;
    }
    let mut points = vec![from.point];
    if from.segment < to.segment {
        points.extend_from_slice(&line[from.segment + 1..=to.segment]);
    }
    points.push(to.point);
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

fn filter_line(line: &[XY], tolerance: f64) -> Vec<XY> {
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

fn segment_distance(point: XY, a: XY, b: XY) -> f64 {
    let [dx, dy] = delta(b, a);
    let [x, y] = delta(point, a);
    let projection = ((dx * x + dy * y) / (dx * dx + dy * dy)).clamp(0.0, 1.0);
    if projection.is_nan() || projection == 0.0 {
        distance(a, point)
    } else if projection == 1.0 {
        distance(b, point)
    } else {
        signed_distance(point, a, b).abs()
    }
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

fn offset(stream: &[XY], up: &[XY], down: &[XY]) -> Result<Vec<XY>> {
    let (lu, ld) = (length(up), length(down));
    if lu < 0.2 && ld < 0.2 {
        return Ok(stream.to_vec());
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

pub(super) fn compile(reach: &Reach) -> Result<[Vec<XY>; 2]> {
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
        sections.push((on_center, on_cut, anchors));
    }
    ensure!(
        sections.windows(2).all(|pair| {
            let (a, b) = (pair[0].0, pair[1].0);
            (a.segment, a.fraction) < (b.segment, b.fraction)
        }),
        "cross-section order disagrees with the reach"
    );
    let mut sides = [Vec::new(), Vec::new()];
    for (i, pair) in sections.windows(2).enumerate() {
        let [a, b] = [pair[0], pair[1]];
        let stream = subsection(centerline, a.0, b.0);
        for (side, line) in sides.iter_mut().enumerate() {
            let up = subsection(&reach.sections[i].line, a.1, a.2[side]);
            let down = subsection(&reach.sections[i + 1].line, b.1, b.2[side]);
            let span = offset(&stream, &up, &down)?;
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
