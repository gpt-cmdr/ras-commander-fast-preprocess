//! Authored cross-section bands and longitudinal constraints for 1D TIN qualification.

use anyhow::{Context, Result, ensure};

use super::{
    Reach, XY,
    banks::{self, BankCrossing, Position, SectionPositions},
    distance,
    laplace::Stiffness,
    triangulation::{self, Point, Strip, near, xy},
};

const FILTER: f64 = 0.1;

struct Crossings {
    bank: Vec<BankCrossing>,
    edge: Vec<BankCrossing>,
}

fn forward(line: &[XY], start: Position, end: Position) -> Vec<XY> {
    let mut points = vec![start.point];
    if start.segment < end.segment {
        points.extend_from_slice(&line[start.segment + 1..=end.segment]);
    }
    if end.fraction > 0.0 {
        points.push(end.point);
    }
    points
}

fn linear_zm(line: &[XY], z: [f64; 2], m: [f64; 2]) -> Vec<Point> {
    let mut points = Vec::with_capacity(line.len());
    points.push([line[0][0], line[0][1], z[0], m[0]]);
    let length = banks::length(line);
    let mut walked = 0.0;
    for pair in line.windows(2) {
        walked += distance(pair[0], pair[1]);
        let t = walked / length;
        points.push([
            pair[1][0],
            pair[1][1],
            z[0] * (1.0 - t) + z[1] * t,
            m[0] * (1.0 - t) + m[1] * t,
        ]);
    }
    let last = points.len() - 1;
    points[last][2] = z[1];
    points[last][3] = m[1];
    points
}

fn check_band_order(cuts: [&SectionPositions; 2], use_straight: bool) -> Result<()> {
    let mut overrun = false;
    for at in cuts {
        let [left, right] = at.banks;
        let center = at.cut;
        if left.compare(center).is_le() && center.compare(right).is_le() {
            continue;
        }
        // The qualified curved triangulator handles a single right-bank
        // overrun on one cut segment. The straight zipper folds that band.
        ensure!(
            !use_straight
                && !overrun
                && left.segment == center.segment
                && right.segment == center.segment
                && left.compare(right).is_lt()
                && right.compare(center).is_lt(),
            "cross section requires an ordered left bank, center crossing, and right bank"
        );
        overrun = true;
    }
    Ok(())
}

fn bands(line: &[XY], at: &SectionPositions, z: f64) -> [Vec<Point>; 4] {
    let [left, right] = at.banks;
    let mut right_outer = vec![right.point];
    right_outer.extend_from_slice(&line[right.segment + 1..]);
    let spans = [
        forward(line, banks::position(line, 0.0), left),
        forward(line, left, at.cut),
        forward(line, at.cut, right),
        right_outer,
    ];
    let mut i = 0;
    spans.map(|band| {
        let lower_m = i as f64 - 2.0;
        i += 1;
        linear_zm(
            &banks::filter_line(&band, FILTER),
            [z; 2],
            [lower_m, lower_m + 1.0],
        )
    })
}

fn nearest(
    crossings: &[BankCrossing],
    target: Position,
    feature: Option<usize>,
) -> Option<BankCrossing> {
    crossings
        .iter()
        .copied()
        .filter(|x| {
            feature.is_none_or(|id| id == x.bank)
                && distance(x.on_cut.point, target.point) <= FILTER * 100.0
        })
        .min_by(|a, b| {
            distance(a.on_cut.point, target.point)
                .total_cmp(&distance(b.on_cut.point, target.point))
        })
}

fn constraint(
    stream: &[XY],
    targets: [Position; 2],
    contours: [&[XY]; 2],
    centers: [Position; 2],
    crosses: [&[BankCrossing]; 2],
    layer: &[Vec<XY>; 2],
) -> Result<Vec<XY>> {
    if let Some(up) = nearest(crosses[0], targets[0], None)
        && let Some(down) = nearest(crosses[1], targets[1], Some(up.bank))
    {
        ensure!(
            up.on_bank.compare(down.on_bank).is_le(),
            "reversed strip constraint"
        );
        let lane = forward(&layer[up.bank], up.on_bank, down.on_bank);
        ensure!(lane.len() >= 2, "degenerate strip constraint");
        return Ok(banks::filter_line(&lane, FILTER));
    }
    let widths = std::array::from_fn::<_, 2, _>(|i| {
        let mut width = banks::edge_subsection(contours[i], centers[i], targets[i]);
        if width.len() == 1 {
            width.push(width[0]);
        }
        width
    });
    banks::offset(stream, &widths[0], &widths[1])
}

fn straight(line: &[XY]) -> bool {
    line.len() <= 2
        || line[1..line.len() - 1]
            .iter()
            .all(|&p| banks::segment_distance(p, line[0], line[line.len() - 1]) <= FILTER * 2.0)
}

fn straight_strip(up: &[Vec<Point>; 4], down: &[Vec<Point>; 4]) -> Result<Strip> {
    let mut pts = Vec::new();
    let mut counts = [0; 2];
    for (bands, count) in [up, down].into_iter().zip(&mut counts) {
        let start = pts.len();
        for p in bands
            .iter()
            .enumerate()
            .flat_map(|(i, b)| b.iter().skip(usize::from(i > 0)))
        {
            if pts.len() == start || near(*p, pts[pts.len() - 1]) > FILTER {
                pts.push(*p);
            }
        }
        *count = pts.len() - start;
        ensure!(*count >= 2, "straight strip has fewer than two cut points");
    }
    let [up_count, down_count] = counts;
    let (mut u, mut d) = (0, up_count);
    let mut triangles = Vec::with_capacity(pts.len() - 2);
    while u + 1 < up_count || d + 1 < up_count + down_count {
        let step_up = d + 1 == up_count + down_count
            || (u + 1 < up_count && near(pts[u], pts[d + 1]) > near(pts[d], pts[u + 1]));
        triangles.push([u, d, if step_up { u + 1 } else { d + 1 }]);
        u += usize::from(step_up);
        d += usize::from(!step_up);
    }
    Ok((pts, triangles))
}

fn with_m(line: &[XY], m: f64) -> impl DoubleEndedIterator<Item = Point> + '_ {
    line.iter().map(move |&[x, y]| [x, y, f64::NAN, m])
}

fn run_strip(
    reach: &Reach,
    sections: &[SectionPositions],
    index: usize,
    bank_lines: &[Vec<XY>; 2],
    edge_lines: &[Vec<XY>; 2],
    crosses: &[Crossings],
) -> Result<Strip> {
    let (us, ds) = (&sections[index], &sections[index + 1]);
    let contours: [&[XY]; 2] = [&reach.sections[index].line, &reach.sections[index + 1].line];
    let stream = banks::filter_line(&forward(&reach.centerline, us.center, ds.center), FILTER);
    ensure!(stream.len() >= 2, "degenerate strip centerline");
    let cross = [&crosses[index], &crosses[index + 1]];
    let cuts = [us.cut, ds.cut];
    let lanes = |side: usize, edge: bool| {
        if edge {
            constraint(
                &stream,
                contours.map(|line| banks::position(line, side as f64)),
                contours,
                cuts,
                cross.map(|p| p.edge.as_slice()),
                edge_lines,
            )
        } else {
            constraint(
                &stream,
                [us.banks[side], ds.banks[side]],
                contours,
                cuts,
                cross.map(|p| p.bank.as_slice()),
                bank_lines,
            )
        }
    };
    let left_bank = lanes(0, false)?;
    let right_bank = lanes(1, false)?;
    let left_edge = lanes(0, true)?;
    let right_edge = lanes(1, true)?;
    let use_straight = [&left_bank, &right_bank, &left_edge, &right_edge, &stream]
        .into_iter()
        .all(|line| straight(line));
    check_band_order([us, ds], use_straight)?;
    let up = bands(contours[0], us, 1.0);
    let down = bands(contours[1], ds, 0.0);
    if use_straight {
        return straight_strip(&up, &down);
    }

    let mut perimeter = with_m(&left_edge, -2.0)
        .take(left_edge.len() - 1)
        .collect::<Vec<_>>();
    for (i, part) in down.iter().enumerate() {
        perimeter.extend(part.iter().copied().skip(usize::from(i > 0)));
    }
    perimeter.extend(
        with_m(&right_edge, 2.0)
            .rev()
            .skip(1)
            .take(right_edge.len() - 2),
    );
    for (i, part) in up.iter().rev().enumerate() {
        perimeter.extend(part.iter().rev().copied().skip(usize::from(i > 0)));
    }
    let max_edge = (banks::length(&stream) * 0.5)
        .max(banks::length(contours[0]) / 8.0)
        .max(banks::length(contours[1]) / 8.0);
    let bank_width = |at_end| {
        let get = |line: &[XY]| {
            if at_end {
                line[line.len() - 1]
            } else {
                line[0]
            }
        };
        distance(get(&left_bank), get(&right_bank))
    };
    let max_flat = bank_width(false).min(bank_width(true)) * 0.5;
    let constraints = [
        with_m(&left_bank, -1.0).collect(),
        linear_zm(&stream, [1.0, 0.0], [0.0; 2]),
        with_m(&right_bank, 1.0).collect(),
    ];
    let (mut points, triangles) =
        triangulation::constrained(&perimeter, &constraints, max_edge, max_flat)?;
    let xy = points.iter().copied().map(xy).collect::<Vec<_>>();
    let solve = Stiffness::new(&xy, &triangles)?;
    for axis in [2, 3] {
        let fixed = points
            .iter()
            .map(|p| p[axis].is_finite().then_some(p[axis]))
            .collect::<Vec<_>>();
        for (point, value) in points.iter_mut().zip(solve.solve(&fixed)?) {
            point[axis] = value;
        }
    }
    Ok((points, triangles))
}

pub(super) fn compile(
    reach: &Reach,
    banks: &[Vec<XY>; 2],
    edges: &[Vec<XY>; 2],
) -> Result<Vec<Strip>> {
    let sections = banks::locate_sections(reach)?;
    let crosses = reach
        .sections
        .iter()
        .map(|cut| Crossings {
            bank: banks::bank_crossings(&cut.line, banks),
            edge: banks::bank_crossings(&cut.line, edges),
        })
        .collect::<Vec<_>>();
    (0..sections.len() - 1)
        .map(|i| {
            run_strip(reach, &sections, i, banks, edges, &crosses)
                .with_context(|| format!("interpolation strip {i}"))
        })
        .collect()
}

#[test]
fn curved_constraints_allow_only_one_single_segment_right_bank_overrun() {
    let at = |segment, fraction| Position {
        segment,
        fraction,
        point: [fraction, 0.0],
    };
    let cut = |right| SectionPositions {
        center: at(0, 0.6),
        cut: at(0, 0.6),
        banks: [at(0, 0.4), right],
    };
    let ordered = cut(at(0, 0.8));
    let overrun = cut(at(0, 0.5));
    assert!(check_band_order([&overrun, &ordered], false).is_ok());
    assert!(check_band_order([&ordered, &overrun], false).is_ok());
    assert!(check_band_order([&overrun, &ordered], true).is_err());
    assert!(check_band_order([&overrun, &overrun], false).is_err());
    let across_segments = SectionPositions {
        cut: at(1, 0.2),
        ..cut(at(0, 0.5))
    };
    assert!(check_band_order([&ordered, &across_segments], false).is_err());
}
