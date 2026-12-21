use std::sync::Arc;

use anyhow::{Result, ensure};

use super::shape_tables::{lookup, tables};

/// Customary-unit runtime globals read from the native trace:
/// g = 32.174, 2g = 64.348, Manning k = 1.48592.
pub(super) const GRAVITY: f32 = f32::from_bits(0x4200_b22d);
pub(super) const TWO_G: f32 = f32::from_bits(0x4280_b22d);
pub(super) const MANNING_K: f32 = f32::from_bits(0x3fbe_32a0);
/// Newton derivative step.
const NEWTON_STEP: f32 = f32::from_bits(0x3a83_126f);
const PI: f32 = f32::from_bits(0x40490fdc);
const QUARTER_MIDPOINT: f32 = f32::from_bits(0x3f490fdc);
/// pi/2 as binary32 (1.5707964), the arch's upper angle.
const HALF_PI: f32 = std::f32::consts::FRAC_PI_2;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shape {
    Circular,
    Box,
    Ellipse,
    Arch,
    Semicircle,
    PipeArch,
    PipeArch31,
    LowArch,
    HighArch,
    ConSpan,
}

#[derive(Clone, Debug)]
pub struct Barrel {
    shape: Shape,
    rise: f32,
    span: f32,
    crown: Option<[f32; 2]>,
    fill: f32,
    profile: Option<Arc<[ConSpanRow]>>,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct BarrelProperties {
    pub area: f32,
    pub perimeter: f32,
    pub hydraulic_radius: f32,
    pub top_width: f32,
}

/// Authored profile ordinates for a con/span barrel.
#[derive(Clone, Copy, Debug)]
pub struct ConSpanRow {
    pub depth: f32,
    pub area: f32,
    pub perimeter: f32,
    pub top_width: f32,
}

impl Barrel {
    pub fn new(shape: Shape, rise: f32, span: f32) -> Result<Self> {
        ensure!(
            shape != Shape::ConSpan,
            "con/span needs an authored profile"
        );
        let span = match shape {
            Shape::Circular => rise,
            Shape::Semicircle => 2.0 * rise,
            _ => span,
        };
        ensure!(
            rise.is_finite() && rise > 0.0 && span.is_finite() && span > 0.0,
            "culvert rise and span must be finite and positive"
        );
        let crown = if let Some((rows, _)) = tables(shape) {
            let key = match shape {
                Shape::PipeArch | Shape::PipeArch31 => rise,
                _ => span,
            };
            ensure!(
                key <= rows.last().expect("culvert shape table")[0]
                    && (shape != Shape::HighArch || key >= rows[1][0]),
                "dimensions are outside the calibrated culvert shape table"
            );
            Some(lookup(rows, key))
        } else {
            None
        };
        Ok(Self {
            shape,
            rise,
            span,
            crown,
            fill: 0.0,
            profile: None,
        })
    }

    pub fn from_conspan(span: f32, rows: Vec<ConSpanRow>) -> Result<Self> {
        ensure!(
            span.is_finite() && span > 0.0 && (2..=100).contains(&rows.len()),
            "invalid con/span dimensions or profile length"
        );
        ensure!(
            rows[0].depth == 0.0
                && rows.windows(2).all(|w| w[0].depth < w[1].depth)
                && rows
                    .iter()
                    .all(|r| [r.depth, r.area, r.perimeter, r.top_width]
                        .into_iter()
                        .all(|v| v.is_finite() && v >= 0.0))
                && rows
                    .iter()
                    .skip(1)
                    .all(|r| r.area > 0.0 && r.perimeter > 0.0),
            "invalid con/span hydraulic profile ordinates"
        );
        let rise = rows.last().expect("validated con/span profile").depth;
        Ok(Self {
            shape: Shape::ConSpan,
            rise,
            span,
            crown: None,
            fill: 0.0,
            profile: Some(rows.into()),
        })
    }

    pub fn with_fill(mut self, fill: f32) -> Result<Self> {
        ensure!(
            fill.is_finite() && fill >= 0.0 && fill < self.rise,
            "invalid culvert fill height"
        );
        self.fill = fill;
        Ok(self)
    }

    pub fn rise(&self) -> f32 {
        self.rise - self.fill
    }

    pub fn shape(&self) -> Shape {
        self.shape
    }

    pub fn span(&self) -> f32 {
        self.span
    }

    /// The depth the barrel's specific energy adds to the velocity head. The
    /// semicircle is the flagged circle routine evaluated at depth + r
    /// and its depth comes back as (depth + r) - r: the
    /// `qmax-semicircle` point 272 march needs it for 127/127 specific
    /// energies.
    pub(super) fn energy_depth(&self, depth: f32) -> f32 {
        match self.shape {
            Shape::Semicircle => (depth + self.rise) - self.rise,
            _ => depth,
        }
    }

    pub(super) fn bottom_width(&self) -> f32 {
        if self.fill > 0.0 {
            return self.at_unfilled(self.fill).top_width;
        }
        match self.shape {
            Shape::Box | Shape::Arch | Shape::Semicircle | Shape::ConSpan => self.span,
            Shape::LowArch => 0.87 * self.span,
            Shape::HighArch => 0.72 * self.span,
            _ => 0.0,
        }
    }

    pub fn at(&self, depth: f32) -> BarrelProperties {
        if depth <= 0.0 {
            return BarrelProperties::default();
        }
        if self.fill == 0.0 {
            return self.at_unfilled(depth);
        }
        let gross = self.at_unfilled(depth + self.fill);
        let fill = self.at_unfilled(self.fill);
        properties(
            gross.area - fill.area,
            (gross.perimeter - fill.perimeter) + fill.top_width,
            gross.top_width,
        )
    }

    fn at_unfilled(&self, depth: f32) -> BarrelProperties {
        let depth = depth.min(self.rise);
        match self.shape {
            Shape::Circular => circular_segment(self.rise * 0.5, depth),
            Shape::Box => {
                let perimeter = if depth < self.rise {
                    2.0 * depth + self.span
                } else {
                    2.0 * self.span + 2.0 * self.rise
                };
                properties(self.span * depth, perimeter, self.span)
            }
            Shape::Ellipse => self.ellipse(depth, false),
            Shape::Arch => self.ellipse(depth, true),
            Shape::Semicircle => semicircle(self.rise, depth),
            Shape::PipeArch | Shape::PipeArch31 | Shape::LowArch | Shape::HighArch => {
                self.tabulated(depth)
            }
            Shape::ConSpan => self.conspan(depth),
        }
    }

    fn conspan(&self, depth: f32) -> BarrelProperties {
        let rows = self.profile.as_ref().expect("authored con/span profile");
        let i = rows.partition_point(|row| row.depth < depth);
        let hi = rows[i];
        if hi.depth == depth {
            return properties(hi.area, hi.perimeter, hi.top_width);
        }
        let lo = rows[i - 1];
        let fraction = (depth - lo.depth) / (hi.depth - lo.depth);
        let blend = |a, b| a + fraction * (b - a);
        properties(
            blend(lo.area, hi.area),
            blend(lo.perimeter, hi.perimeter),
            blend(lo.top_width, hi.top_width),
        )
    }

    fn tabulated(&self, depth: f32) -> BarrelProperties {
        let [full_area, full_radius] = self.crown.expect("tabulated shape");
        let (area, hydraulic_radius, top_width) = if depth == self.rise {
            (full_area, full_radius, 0.0)
        } else {
            let (_, shape) = tables(self.shape).expect("tabulated shape");
            let ratio = depth / self.rise;
            let [area, radius] = lookup(shape, ratio);
            let lower = (ratio - 0.001).max(0.0);
            let upper = (ratio + 0.001).min(1.0);
            let width = ((lookup(shape, lower)[0] - lookup(shape, upper)[0]) * full_area)
                / ((lower - upper) * self.rise);
            (area * full_area, radius * full_radius, width)
        };
        BarrelProperties {
            area,
            hydraulic_radius,
            perimeter: area / hydraulic_radius,
            top_width,
        }
    }

    fn ellipse(&self, depth: f32, arch: bool) -> BarrelProperties {
        let a = if arch { self.rise } else { self.rise * 0.5 };
        let b = self.span * 0.5;
        let arc = |l, u| {
            quadrature(l, u, |angle| {
                let horizontal = b * sinf(angle);
                let vertical = a * cosf(angle);
                (horizontal * horizontal + vertical * vertical).sqrt()
            })
        };
        if depth == self.rise {
            let quarter = arc(0.0, 2.0 * QUARTER_MIDPOINT);
            return if arch {
                properties(PI * a * b * 0.5, self.span + 2.0 * quarter, 0.0)
            } else {
                properties(PI * a * b, 4.0 * quarter, 0.0)
            };
        }
        // Arc speed of: sqrt(((c b) c) b + ((s a) s) a),
        // native sin and cos, the cos term first.
        let speed = |t: f32| {
            let c = cosf(t);
            let s = sinf(t);
            ((((c * b) * c) * b) + (((s * a) * s) * a)).sqrt()
        };
        if arch {
            // Study 41/47: the angle runs from acos(y/a) to pi/2; the
            // perimeter is 2b + (((pi/2 - theta) S) 0.5) 2.
            let h = depth / a;
            let root = (1.0 - h * h).sqrt();
            let theta = acosf(h);
            let sum = gauss_forward(theta, HALF_PI, speed);
            // Subtract the segment above the water from the half ellipse.
            let half = ((PI * a) * b) * 0.5;
            let segment = ((asinf(1.0) * a) * a - (a * a - depth * depth).sqrt() * depth)
                - (asinf(h) * a) * a;
            return properties(
                half - segment * (b / a),
                (2.0 * b) + ((((HALF_PI - theta) * sum) * 0.5) * 2.0),
                (2.0 * b) * root,
            );
        }
        let u = a - depth;
        let root = (a * a - u * u).max(0.0).sqrt();
        let ratio = u / a;
        let area = ((asinf(1.0) * a * a - root * u) - asinf(ratio) * a * a) * (b / a);
        // theta = acos(u/a), nodes ((c theta) + theta) / 2 in the
        // order 0, +0.538, -0.538, +0.906, -0.906, summed forward;
        // P = ((theta S) 0.5) 2.
        let theta = acosf(ratio);
        let sum = gauss_forward(0.0, theta, speed);
        let perimeter = (((theta - 0.0) * sum) * 0.5) * 2.0;
        properties(area, perimeter, (2.0 * root) * (b / a))
    }

    /// Upper depth bound y_u of, shared by the critical and normal
    /// depth solvers.
    pub fn upper_bound(&self) -> f32 {
        let d = self.rise;
        let b = self.span;
        let bound = |d: f32| match self.shape {
            Shape::Box => d - 0.01,
            Shape::Circular => 0.938 * d,
            Shape::PipeArch | Shape::PipeArch31 => 0.9 * d,
            Shape::Semicircle => 0.927 * d,
            Shape::Ellipse | Shape::Arch => {
                let factor = if d >= 2.0 * b {
                    0.96
                } else if b < d {
                    0.95
                } else if b < 1.2 * d {
                    0.94
                } else if b < 2.0 * d {
                    0.93
                } else {
                    0.92
                };
                factor * d
            }
            _ => 0.93 * d,
        };
        if self.fill > 0.0 {
            // Fill is applied to the gross rise, then subtracted.
            bound(d) - self.fill
        } else {
            bound(d)
        }
    }

    /// Critical depth
    pub fn critical_depth(&self, flow: f32) -> Result<f32> {
        ensure!(flow.is_finite() && flow >= 0.0, "invalid barrel discharge");
        if flow == 0.0 {
            return Ok(0.0);
        }
        let rise = self.rise();
        if self.shape == Shape::Box && self.fill == 0.0 {
            let x = (flow * flow) / ((self.span * self.span) * GRAVITY);
            let depth = crate::native_powf(x, 1.0f32 / 3.0f32);
            return Ok(if depth < rise { depth } else { rise });
        }
        let qg = (flow * flow) / GRAVITY;
        let upper = self.upper_bound();
        let at_upper = self.at(upper);
        if cube(at_upper.area) / at_upper.top_width < 1.01 * qg {
            return Ok(rise);
        }
        let seed = match self.shape {
            Shape::Ellipse | Shape::Arch => {
                crate::native_powf(qg, 0.25) * (crate::native_powf(self.span, 0.22) * 0.84)
            }
            Shape::ConSpan => upper,
            _ => crate::native_powf(qg, 0.25) * (1.01 / crate::native_powf(rise, 0.26)),
        };
        let mut x = seed;
        let mut converged = false;
        if seed < rise {
            let mut overshoots = 0;
            for _ in 0..10 {
                let x0 = x;
                let plus = self.at(NEWTON_STEP + x);
                let here = self.at(x);
                let da = (plus.area - here.area) / NEWTON_STEP;
                let dt = (plus.top_width - here.top_width) / NEWTON_STEP;
                let a = here.area;
                x = x0 - (cube(a) - here.top_width * qg) / ((((a * a) * 3.0) * da) - dt * qg);
                if x < 0.01 {
                    break;
                }
                if x <= upper {
                    if (x - x0).abs() <= 0.01 {
                        converged = true;
                        break;
                    }
                } else {
                    overshoots += 1;
                    if overshoots == 3 {
                        break;
                    }
                    x = upper;
                }
            }
        }
        if !converged {
            let mut step = rise * 0.5;
            x = rise * 0.5;
            let residual = |x: f32| {
                let p = self.at(x);
                qg - cube(p.area) / p.top_width
            };
            let mut f = residual(x);
            let mut halvings = 0;
            loop {
                if step <= 0.01 || halvings == 29 {
                    break;
                }
                step *= 0.5;
                halvings += 1;
                if f >= 0.0 {
                    x += step;
                } else {
                    x -= step;
                }
                f = residual(x);
            }
            if !(step < 0.01) {
                x = rise;
            }
        }
        Ok(x.min(rise))
    }

    /// Momentum function q^2/(gA) + A ybar (property word 9). The first
    /// moment of area below the surface is exact for the box and a Gauss
    /// quadrature of the top width otherwise; only its comparison is used.
    pub fn momentum(&self, depth: f32, flow: f32) -> f32 {
        let area = self.at(depth).area;
        let moment = if self.shape == Shape::Box && self.fill == 0.0 {
            (area * depth) * 0.5
        } else if self.shape == Shape::Circular && self.fill == 0.0 {
            circle_moment(self.rise * 0.5, depth, area, self.at(depth).top_width)
        } else if self.shape == Shape::Semicircle && self.fill == 0.0 {
            let d = 2.0 * self.rise;
            let w = self.at(depth).top_width;
            let centroid = ((d * d) * d - (w * w) * w) / (12.0 * area);
            (depth - centroid) * area
        } else {
            quadrature(0.0, depth, |eta| self.at(eta).top_width * (depth - eta))
        };
        (flow * flow) / (GRAVITY * area) + moment
    }

    pub(super) fn velocity_head(&self, depth: f32, flow: f32) -> f32 {
        let velocity = flow / self.at(depth).area;
        (velocity * velocity) / TWO_G
    }
}

/// The circle's (y - y_c) A:
/// At or below the centreline y_c = r - w^3/(12 A);
/// above it, computed via the full-circle minus empty-segment first moment;
/// full, y_c = r.
fn circle_moment(r: f32, depth: f32, area: f32, w: f32) -> f32 {
    let w3 = (w * w) * w;
    let centroid = if depth >= r + r {
        r
    } else if depth <= r {
        r - w3 / (12.0 * area)
    } else {
        let full = (PI * r) * r;
        let empty = full - area;
        ((full * r - w3 / 12.0) - empty * r) / area
    };
    (depth - centroid) * area
}

fn circular_segment(radius: f32, depth: f32) -> BarrelProperties {
    let d = depth - radius;
    let s = asinf(d / radius);
    let theta = 2.0 * s + PI;
    let width = 2.0 * radius * cosf(s);
    properties(
        (d * 0.5 * width) + (radius * radius * theta * 0.5),
        theta * radius,
        width,
    )
}

/// The semicircle: the circle routine with its mode flag set. The section is the upper half of a circle of diameter twice
/// the rise `r`, with the depth measured from that circle's bottom; the
/// lower half is subtracted as R^2 * pi/2 and the perimeter is the flat
/// bottom plus the arc above the springline. Binary32 in this order, with
/// pi_f = 3.14159298 and pi/2 = 1.57079649.
fn semicircle(r: f32, depth: f32) -> BarrelProperties {
    const PI_F: f32 = f32::from_bits(0x4049_0fdc);
    const HALF_PI_F: f32 = f32::from_bits(0x3fc9_0fdc);
    let shifted = depth + r;
    let diameter = 2.0 * r;
    let radius = diameter * 0.5;
    let y = shifted.min(diameter);
    let theta = asinf((y - radius) / radius);
    let c = cosf(theta);
    let phi = (theta * 2.0) + PI_F;
    let width = (2.0 * radius) * c;
    let circle = (((y - radius) * 0.5) * width) + (((radius * radius) * phi) * 0.5);
    let area = circle - ((radius * radius) * HALF_PI_F);
    let perimeter = (2.0 * radius) + ((phi * radius) - (PI_F * radius));
    properties(area, perimeter, width)
}

/// Integer-power helper: A * (A * A) in binary64, rounded once.
fn cube(a: f32) -> f32 {
    let a = f64::from(a);
    (a * (a * a)) as f32
}

/// Native binary32 trigonometry of the 7.0.2 math wrappers: not
/// correctly rounded, and required for bitwise shape properties.
fn asinf(x: f32) -> f32 {
    crate::native_asinf(x)
}

fn cosf(x: f32) -> f32 {
    crate::native_cosf(x)
}

fn sinf(x: f32) -> f32 {
    crate::native_sinf(x)
}

fn acosf(x: f32) -> f32 {
    crate::native_acosf(x)
}

fn properties(area: f32, perimeter: f32, top_width: f32) -> BarrelProperties {
    BarrelProperties {
        area,
        perimeter,
        hydraulic_radius: area / perimeter,
        top_width,
    }
}

fn quadrature(lower: f32, upper: f32, f: impl Fn(f32) -> f32) -> f32 {
    const NODES: [f32; 5] = [0.906_179_85, -0.906_179_85, -0.538_469_3, 0.538_469_3, 0.0];
    const WEIGHTS: [f32; 5] = [
        0.236_926_88,
        0.236_926_88,
        0.478_628_67,
        0.478_628_67,
        0.568_888_9,
    ];
    let span = upper - lower;
    let mut sum = 0.0;
    for (x, w) in NODES.into_iter().zip(WEIGHTS) {
        let argument = ((span * x + lower) + upper) * 0.5;
        sum += w * f(argument);
    }
    sum * (span * 0.5)
}

/// Five-point Gauss-Legendre sum of: nodes
/// `((c (upper - lower)) + lower + upper) * 0.5` in the order 0, +0.538,
/// -0.538, +0.906, -0.906, and `S = (((0 + w0 g0) + w1 g1)...)` summed in
/// node order. Returns S; the caller scales it by the half span.
fn gauss_forward(lower: f32, upper: f32, f: impl Fn(f32) -> f32) -> f32 {
    const NODES: [f32; 5] = [0.0, 0.538_469_3, -0.538_469_3, 0.906_179_85, -0.906_179_85];
    const WEIGHTS: [f32; 5] = [
        0.568_888_9,
        0.478_628_67,
        0.478_628_67,
        0.236_926_88,
        0.236_926_88,
    ];
    let span = upper - lower;
    let mut sum = 0.0f32;
    for (c, w) in NODES.into_iter().zip(WEIGHTS) {
        let t = (((c * span) + lower) + upper) * 0.5;
        sum += w * f(t);
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn barrel_geometry_at_half_and_full_depth() {
        let circle = Barrel::new(Shape::Circular, 6.0, 0.0).unwrap();
        let half = circle.at(3.0);
        assert_eq!(
            (half.area, half.perimeter, half.top_width),
            (4.5 * PI, 3.0 * PI, 6.0)
        );
        let full = circle.at(6.0);
        assert!((full.area - 9.0 * PI).abs() < 4.0e-6);
        assert!((full.perimeter - 6.0 * PI).abs() < 4.0e-6);
        assert!(full.top_width.abs() < 1.0e-6);

        let rect = Barrel::new(Shape::Box, 4.0, 8.0).unwrap();
        let half = rect.at(2.0);
        assert_eq!(
            (half.area, half.perimeter, half.top_width),
            (16.0, 12.0, 8.0)
        );
        let full = rect.at(4.0);
        assert_eq!(
            (full.area, full.perimeter, full.top_width),
            (32.0, 24.0, 8.0)
        );

        let ellipse = Barrel::new(Shape::Ellipse, 4.0, 8.0).unwrap();
        assert_eq!(ellipse.at(4.0).area, PI * 2.0 * 4.0);
        let arch = Barrel::new(Shape::Arch, 2.0, 8.0).unwrap();
        assert_eq!(arch.at(2.0).area, PI * 2.0 * 4.0 * 0.5);
        assert_eq!(
            arch.at(2.0).perimeter,
            8.0 + 0.5 * ellipse.at(4.0).perimeter
        );
    }

    #[test]
    fn circle_moment_above_centreline_uses_full_minus_empty_order() {
        let circle = Barrel::new(Shape::Circular, 6.0, 0.0).unwrap();
        let r = 3.0f32;
        for depth in [3.003f32, 4.5, 5.997] {
            let p = circle.at(depth);
            let w3 = (p.top_width * p.top_width) * p.top_width;
            let full = (PI * r) * r;
            let empty = full - p.area;
            let expected_centroid = ((full * r - w3 / 12.0) - empty * r) / p.area;
            let expected = (depth - expected_centroid) * p.area;
            let got = circle_moment(r, depth, p.area, p.top_width);
            assert_eq!(got.to_bits(), expected.to_bits());
        }
    }

    #[test]
    fn semicircle_momentum_uses_analytic_centroid() {
        let semi = Barrel::new(Shape::Semicircle, 3.0, 6.0).unwrap();
        let depth = 1.8f32;
        let flow = 50.0f32;
        let p = semi.at(depth);
        let d = 6.0f32;
        let w = p.top_width;
        let centroid = ((d * d) * d - (w * w) * w) / (12.0 * p.area);
        let analytic_moment = (depth - centroid) * p.area;
        let expected = (flow * flow) / (GRAVITY * p.area) + analytic_moment;
        assert_eq!(semi.momentum(depth, flow).to_bits(), expected.to_bits());
        let numeric = quadrature(0.0, depth, |eta| semi.at(eta).top_width * (depth - eta));
        assert!((analytic_moment - numeric).abs() < 1.0e-3);
    }
}
