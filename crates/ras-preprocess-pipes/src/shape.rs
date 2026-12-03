//! Cross-section points and the seventeen hydraulic property rows.

use std::f64::consts::PI;
use std::str::FromStr;

use anyhow::{Result, bail, ensure};

pub type Point = [f64; 2];
pub type FaceRow = [f32; 6];

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum Shape {
    Circular,
    Box,
    Ellipse,
    Arch,
    SemiCircle,
    LowArch,
    HighArch,
    ConspanArch,
}

impl FromStr for Shape {
    type Err = anyhow::Error;

    fn from_str(name: &str) -> Result<Self> {
        Ok(match name.to_ascii_lowercase().as_str() {
            "circular" => Self::Circular,
            "box" => Self::Box,
            "ellipse" => Self::Ellipse,
            "arch" => Self::Arch,
            "semi-circle" => Self::SemiCircle,
            "low arch" => Self::LowArch,
            "high arch" => Self::HighArch,
            "conspan arch" => Self::ConspanArch,
            "pipe arch" => {
                bail!("HEC-RAS 7.0.2 rejects Pipe Arch conduits and writes no pipe tables")
            }
            _ => bail!("unrecognized conduit shape {name:?}"),
        })
    }
}

const FRACTIONS: [f64; 17] = [
    0.0, 0.00600374, 0.0313633, 0.07589671, 0.13779113, 0.21451391, 0.30292433, 0.39940295, 0.5,
    0.60059705, 0.69707567, 0.78548609, 0.86220887, 0.92410329, 0.9686367, 0.99399626, 1.0,
];

/// Returns the display ring and the hydraulic table. Gravity is in project units.
pub fn section(
    shape: Shape,
    rise: f32,
    span: f32,
    roughness: f32,
    gravity: f32,
    correct_conspan_height: bool,
) -> Result<(Vec<[f32; 2]>, [FaceRow; 17])> {
    ensure!(
        rise.is_finite() && span.is_finite() && rise > 0.0 && span > 0.0,
        "conduit rise and span must be finite and positive"
    );
    let ring = points(shape, rise, span, correct_conspan_height)?;
    let rows = if shape == Shape::Circular {
        table(0.0, f64::from(rise), roughness, gravity, |depth, row| {
            circular(f64::from(rise), depth, row)
        })
    } else {
        let bottom = ring.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min);
        let top = ring.iter().map(|p| p[1]).fold(f64::NEG_INFINITY, f64::max);
        table(bottom, top - bottom, roughness, gravity, |chord, row| {
            polygon(&ring, chord, row)
        })
    };
    Ok((ring.iter().map(|p| p.map(|v| v as f32)).collect(), rows))
}

fn table(
    bottom: f64,
    height: f64,
    roughness: f32,
    gravity: f32,
    measure: impl Fn(f64, usize) -> [f64; 3],
) -> [FaceRow; 17] {
    std::array::from_fn(|index| {
        if index == 0 {
            return [0.0, 0.0, 0.0, 0.0, 0.0, roughness];
        }
        let depth = height * FRACTIONS[index];
        let [area, perimeter, width] = measure(bottom + depth, index).map(|v| v as f32);
        let velocity = (f64::from(gravity) * (f64::from(area) / f64::from(width))).sqrt() as f32;
        [depth as f32, area, perimeter, width, velocity, roughness]
    })
}

fn circular(diameter: f64, depth: f64, row: usize) -> [f64; 3] {
    let r = diameter / 2.0;
    let radius_squared = r * r;
    let full_area = PI * radius_squared;
    let circumference = PI * diameter;
    if row == 16 {
        return [full_area, circumference, 0.0];
    }
    let y = depth - r;
    let width = 2.0 * (radius_squared - y * y).sqrt();
    let theta = ((2.0 * radius_squared - width * width) / (2.0 * radius_squared))
        .clamp(-1.0, 1.0)
        .acos();
    let area = 0.5 * radius_squared * (theta - theta.sin());
    let arc = r * theta;
    if y > 0.0 {
        [full_area - area, circumference - arc, width]
    } else {
        [area, arc, width]
    }
}

fn polygon(ring: &[Point], chord: f64, row: usize) -> [f64; 3] {
    let mut area = 0.0;
    let mut wetted = 0.0;
    let mut crossings = Vec::new();
    for segment in ring.windows(2) {
        let [mut a, mut b] = [segment[0], segment[1]];
        if row != 16 {
            let a_wet = a[1] <= chord;
            let b_wet = b[1] <= chord;
            if !a_wet && !b_wet {
                continue;
            }
            if a_wet != b_wet {
                let x = a[0] + (b[0] - a[0]) * ((chord - a[1]) / (b[1] - a[1]));
                crossings.push(x);
                if a_wet {
                    b = [x, chord];
                } else {
                    a = [x, chord];
                }
            }
        }
        // Translate the origin to the chord. Closing segments at chord elevation contribute zero.
        area += a[0] * (b[1] - chord) - b[0] * (a[1] - chord);
        let dx = b[0] - a[0];
        let dy = b[1] - a[1];
        wetted += (dx * dx + dy * dy).sqrt();
    }
    crossings.sort_by(f64::total_cmp);
    let width = crossings
        .chunks_exact(2)
        .fold(0.0, |width, pair| width + pair[1] - pair[0]);
    [area.abs() / 2.0, wetted, width]
}

fn points(shape: Shape, rise: f32, span: f32, correct_conspan_height: bool) -> Result<Vec<Point>> {
    let r = f64::from(rise);
    let half = f64::from(span / 2.0);
    let mut points = Vec::new();
    match shape {
        Shape::Circular => {
            let step = (2.0 * PI / 22.0) as f32;
            let mut angle = 0.0;
            for _ in 0..22 {
                angle += step;
                let angle = f64::from(angle);
                points.push([r / 2.0 * angle.cos(), r / 2.0 * angle.sin()]);
            }
        }
        Shape::Box => points.extend([[half, 0.0], [half, r], [-half, r], [-half, 0.0]]),
        Shape::Ellipse => arc(
            &mut points,
            [0.0, r / 2.0],
            [half, r / 2.0],
            -PI / 2.0,
            PI / 24.0,
            48,
        ),
        Shape::Arch => arc(&mut points, [0.0, 0.0], [half, r], 0.0, PI / 50.0, 51),
        Shape::SemiCircle => arc(&mut points, [0.0, 0.0], [r, r], 0.0, PI / 50.0, 51),
        Shape::LowArch => {
            let base_angle = 0.5_f64.asin();
            arc(
                &mut points,
                [0.0, f64::from(rise / 3.0)],
                [half, f64::from(2.0 * rise / 3.0)],
                -base_angle,
                ((PI + base_angle) + base_angle) / 50.0,
                51,
            );
        }
        Shape::HighArch => {
            let center = [0.0, f64::from(0.625 * rise)];
            let step = 0.76 / 12.0;
            let end_radius = f64::from((0.625 * r / 0.76_f64.sin()) as f32);
            arc(&mut points, center, [half, end_radius], -0.76, step, 12);
            arc(
                &mut points,
                center,
                [half, f64::from(0.375 * rise)],
                0.0,
                PI / 24.0,
                24,
            );
            arc(&mut points, center, [half, end_radius], PI + step, step, 12);
        }
        Shape::ConspanArch => {
            let arch = conspan(span)?;
            points.push([half, 0.0]);
            if correct_conspan_height {
                let height = arch.iter().map(|p| p[1]).fold(0.0, f64::max);
                let wall = (r - height).max(0.0);
                let scale = r.min(height) / height;
                points.extend(arch.into_iter().map(|[x, y]| [x, y * scale + wall]));
            } else {
                points.extend(arch.into_iter().map(|[x, y]| [x, y + r]));
            }
            points.push([-half, 0.0]);
        }
    }
    points.push(points[0]);
    Ok(points)
}

fn arc(
    points: &mut Vec<Point>,
    center: Point,
    radii: Point,
    mut angle: f64,
    step: f64,
    count: usize,
) {
    for _ in 0..count {
        let (sin, cos) = arc_sin_cos(angle);
        points.push([center[0] + radii[0] * cos, center[1] + radii[1] * sin]);
        angle += step;
    }
}

fn arc_sin_cos(angle: f64) -> (f64, f64) {
    // Split π/2 in the argument reduction. The truncated low term preserves
    // the native arc kernel's residuals at the cardinal angles.
    const HALF_PI_HI: f64 = 1.570_796_326_734_125_6;
    const HALF_PI_LO: f64 = 6.077_100_506_303_966e-11;
    let quadrant = (angle / (PI / 2.0)).round();
    let reduced = (angle - quadrant * HALF_PI_HI) - quadrant * HALF_PI_LO;
    let (sin, cos) = reduced.sin_cos();
    match (quadrant as i32).rem_euclid(4) {
        0 => (sin, cos),
        1 => (cos, -sin),
        2 => (-sin, -cos),
        _ => (-cos, sin),
    }
}

const SPANS: [f32; 9] = [12.0, 14.0, 16.0, 20.0, 24.0, 28.0, 32.0, 36.0, 42.0];

fn conspan(span: f32) -> Result<Vec<Point>> {
    if matches!(span, 20.0) || (span > 16.0 && span < 24.0) {
        bail!(
            "Conspan Arch span {span}: HEC-RAS 7.0.2 generates NaN coordinates and writes no geometry"
        );
    }
    let upper = SPANS.partition_point(|v| *v < span);
    if upper == 0 || upper == SPANS.len() {
        let reference = SPANS[upper.min(SPANS.len() - 1)];
        let scale = f64::from(span) / f64::from(reference);
        return Ok(conspan_arch(reference)
            .into_iter()
            .map(|p| p.map(|v| v * scale))
            .collect());
    }
    if SPANS[upper] == span {
        return Ok(conspan_arch(span));
    }
    let lo = SPANS[upper - 1];
    let hi = SPANS[upper];
    let left = conspan_arch(lo);
    let right = conspan_arch(hi);
    ensure!(
        left.len() == right.len(),
        "Conspan Arch span {span}: HEC-RAS 7.0.2 fails when interpolating arches with different point counts"
    );
    let weight = f64::from((span - lo) / (hi - lo));
    Ok(left
        .into_iter()
        .zip(right)
        .map(|(a, b)| [a[0] + (b[0] - a[0]) * weight, a[1] + (b[1] - a[1]) * weight])
        .collect())
}

fn radians(degrees: f32) -> f32 {
    (f64::from(degrees) * (PI / 180.0)) as f32
}

fn arch_arc(
    points: &mut Vec<Point>,
    center: [f32; 2],
    radius: f32,
    start: f32,
    sweep: f32,
    n: usize,
) {
    arc(
        points,
        center.map(f64::from),
        [f64::from(radius); 2],
        f64::from(radians(start)),
        f64::from(radians(sweep) / n as f32),
        n,
    );
}

fn crown(points: &mut Vec<Point>, height: f32, radius: f32, start: f32, sweep: f32, n: usize) {
    arch_arc(points, [0.0, height - radius], radius, start, sweep, n);
}

fn conspan_arch(span: f32) -> Vec<Point> {
    let mut pts = Vec::with_capacity(50);
    match span as i32 {
        12 | 14 => {
            arch_arc(&mut pts, [3.5, 0.0], 2.5, 0.0, 73.74, 12);
            if span == 14.0 {
                for p in &mut pts {
                    p[0] += 1.0;
                }
                pts.push([0.5, pts.last().unwrap()[1]]);
            }
        }
        16 => {
            arch_arc(&mut pts, [5.0, 0.0], 3.0, 0.0, 65.85, 12);
            crown(&mut pts, 3.53, 12.59 / radians(28.85), 75.575, 14.425, 13);
        }
        24 => {
            arch_arc(&mut pts, [9.0, 0.0], 3.0, 0.0, 65.85, 12);
            crown(&mut pts, 4.93, 24.999422, 65.855, 24.145, 13);
        }
        28 => {
            arch_arc(&mut pts, [10.0, 0.0], 4.0, 0.0, 56.39, 8);
            arc(
                &mut pts,
                [f64::from(6.675_f32), f64::from(-4.998_f32)],
                [10.0; 2],
                f64::from(0.9841912_f32),
                f64::from(0.045269478_f32),
                8,
            );
            crown(&mut pts, 5.75, 39.99348, 77.135, 12.865, 9);
        }
        32 => {
            arch_arc(&mut pts, [12.0, 0.0], 4.0, 0.0, 50.37, 8);
            arc(
                &mut pts,
                [f64::from(8.182_f32), f64::from(-4.632_f32)],
                [10.0; 2],
                f64::from(0.8791223_f32),
                f64::from(0.051945362_f32),
                8,
            );
            crown(&mut pts, 6.51, 40.002014, 74.18, 15.82, 9);
        }
        36 => {
            arch_arc(&mut pts, [14.0, 0.0], 4.0, 0.0, 44.88, 8);
            arch_arc(&mut pts, [9.754, -4.236], 10.0, 44.88, 26.16, 8);
            crown(&mut pts, 7.39, 39.999794, 71.035, 18.965, 9);
        }
        42 => {
            arch_arc(&mut pts, [17.0, 0.0], 4.0, 0.0, 33.55, 8);
            arch_arc(&mut pts, [12.0, -3.3125], 10.0, 33.55, 32.87, 8);
            crown(&mut pts, 9.1875, 40.0, 66.42, 23.58, 9);
        }
        _ => unreachable!("validated Conspan table span"),
    }
    let count = pts.len();
    for i in (0..count).rev() {
        let [x, y] = pts[i];
        pts.push([-x, y]);
    }
    pts
}
