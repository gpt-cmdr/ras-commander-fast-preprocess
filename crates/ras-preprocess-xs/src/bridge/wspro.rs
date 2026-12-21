//! WSPRO low-flow bridge hydraulics.
//!
//! Discharge coefficients use the FHWA/USGS opening types, contraction
//! ratio, and the length-to-width ratio. The low-flow profile couples the
//! approach and exit sections to the bridge opening.

use anyhow::{Result, ensure};

use super::{EnergyBridge, Friction, ReachLoss, energy::HydraulicPoint};
use crate::geometry::{Record, floats, integer};
use crate::hydraulic::manning_conveyance;
use crate::{PreparedSection, Section};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Abutment {
    Vertical,
    SlopingEmbankment,
    SpillThrough,
    SlopingWithWingwalls,
}

#[derive(Clone, Copy, Debug)]
enum Wingwall {
    None,
    Angular { angle: f32, length: f32 },
    Rounded { radius: f32 },
}

#[derive(Clone, Copy, Debug)]
enum GuideBank {
    None,
    Straight {
        length: f32,
        offset: f32,
        angle: f32,
    },
    Elliptical {
        length: f32,
        offset: f32,
    },
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Parameters {
    abutment: Abutment,
    slope: f32,
    top: [f32; 2],
    toe: [f32; 2],
    width: f32,
    centroid: Option<f32>,
    wingwall: Wingwall,
    guide_bank: GuideBank,
    continuous_piers: bool,
    geometric_mean: bool,
    use_tables: bool,
    local_losses: [bool; 5],
    skew: f32,
}

impl Parameters {
    pub(super) fn read(row: &Record, skew: f32) -> Result<Self> {
        let finite = |name| -> Result<f32> {
            let value = floats(row, name)?;
            ensure!(value.is_finite(), "missing WSPRO parameter {name}");
            Ok(value)
        };
        let flag = |name| integer(row, name).map(|flag| flag != 0);
        let abutment = match integer(row, "WSPro Type")? {
            1 => Abutment::Vertical,
            2 => Abutment::SlopingEmbankment,
            3 => Abutment::SpillThrough,
            4 => Abutment::SlopingWithWingwalls,
            other => anyhow::bail!("invalid WSPRO abutment type {other}"),
        };
        let slope = if abutment == Abutment::Vertical {
            0.0
        } else {
            finite("WSPro Slope")?
        };
        let wingwall = match integer(row, "WSPro Wing Wall Type")? {
            0 => Wingwall::None,
            1 => Wingwall::Angular {
                angle: finite("WSPro Wing Wall Angle")?,
                length: finite("WSPro Wing Wall Width")?,
            },
            2 => Wingwall::Rounded {
                radius: finite("WSPro Wing Wall Radius")?,
            },
            other => anyhow::bail!("invalid WSPRO wingwall type {other}"),
        };
        let guide_bank = match integer(row, "WSPro Guide Banks Type")? {
            0 => GuideBank::None,
            1 => GuideBank::Straight {
                length: finite("WSPro Guide Banks Length")?,
                offset: finite("WSPro Guide Banks Offset")?,
                angle: finite("WSPro Guide Banks Angle")?,
            },
            2 => GuideBank::Elliptical {
                length: finite("WSPro Guide Banks Length")?,
                offset: finite("WSPro Guide Banks Offset")?,
            },
            other => anyhow::bail!("invalid WSPRO guide bank type {other}"),
        };
        let centroid = floats(row, "WSPro Centroid Sta")?;
        let width = finite("WSPro Width")?;
        ensure!(
            width >= 0.0 && slope >= 0.0,
            "negative WSPRO width or slope"
        );
        Ok(Self {
            abutment,
            slope,
            top: [finite("WSPro El Top L")?, finite("WSPro El Top R")?],
            toe: [finite("WSPro El Toe L")?, finite("WSPro El Toe R")?],
            width,
            centroid: centroid.is_finite().then_some(centroid),
            wingwall,
            guide_bank,
            continuous_piers: flag("WSPro Piers Continuous")?,
            geometric_mean: flag("WSPro Sf Geom Mean")?,
            use_tables: flag("WSPro Use Tables")?,
            local_losses: [
                flag("WSPro Use C/E DS BR")?,
                flag("WSPro Use C/E US BR")?,
                flag("WSPro Use C/E US XS")?,
                flag("WSPro Use C/E Guide Banks")?,
                flag("WSPro Use C/E Approach")?,
            ],
            skew,
        })
    }
}

#[derive(Clone, Copy)]
struct CoefficientTable {
    x: &'static [f32],
    y: &'static [f32],
    values: &'static [f32],
}

include!("wspro/tables.rs");
include!("wspro/fhwa.rs");

fn interpolate(x: f32, [left, right]: [f32; 2], [v_left, v_right]: [f32; 2]) -> f32 {
    if left == right {
        v_left
    } else {
        v_right + ((v_left - v_right) * (right - x)) / (right - left)
    }
}

fn bracket(axis: &[f32], value: f32) -> [usize; 2] {
    let upper = axis.partition_point(|&x| x < value).min(axis.len() - 1);
    if upper == 0 || value >= axis[upper] {
        [upper, upper]
    } else {
        [upper - 1, upper]
    }
}

impl CoefficientTable {
    fn at(self, x: f32, y: f32) -> f32 {
        let [lo, hi] = bracket(self.x, x);
        let rows = bracket(self.y, y);
        let row = |j| {
            interpolate(
                x,
                [self.x[lo], self.x[hi]],
                [
                    self.values[j * self.x.len() + lo],
                    self.values[j * self.x.len() + hi],
                ],
            )
        };
        interpolate(y, rows.map(|j| self.y[j]), rows.map(row))
    }
}

#[derive(Clone, Copy, Debug)]
struct Opening {
    contraction: f32,
    width: f32,
    length: f32,
    mean_abutment_depth: f32,
    unwetted_abutment: f32,
    froude: f32,
    pier_fraction: f32,
    conveyance_balance: f32,
    overtopping_depth: f32,
    reference_depth: f32,
}

impl Opening {
    fn coefficient(self, p: Parameters) -> f32 {
        if p.use_tables {
            return self.tabulated_coefficient(p);
        }
        let m = self.contraction;
        let length = self.length / self.width;
        let depth = self.mean_abutment_depth / self.width;
        let entrance = self.unwetted_abutment / self.width;
        let angle = match p.wingwall {
            Wingwall::Angular { angle, .. } => angle,
            _ => 0.0,
        };
        let scale = |table: CoefficientTable| table.at(m, length);
        let skew = |table: CoefficientTable| table.at(m, p.skew.abs());
        let through = match p.abutment {
            Abutment::Vertical => {
                let rounding = match p.wingwall {
                    Wingwall::Rounded { radius } => ROUNDING_I.at(radius / self.width, m),
                    _ => 1.0,
                };
                let wing = match p.wingwall {
                    Wingwall::Angular { angle, length } => {
                        angular_wingwall(angle, length / self.width, m)
                    }
                    _ => 1.0,
                };
                let froude = self.froude;
                let k_froude = (0.117 * froude + 0.167 * (froude * froude)) + 0.9;
                (((k_froude * scale(BASE_I)) * rounding) * wing) * skew(SKEW_I)
            }
            Abutment::SlopingEmbankment => {
                let one = (skew(SKEW_II_1) * scale(BASE_II_1)) * DEPTH_II_1.at(m, depth);
                let two = (skew(SKEW_II_2) * scale(BASE_II_2)) * DEPTH_II_2.at(m, depth);
                blend_slopes(p.slope, one, two)
            }
            Abutment::SpillThrough => {
                let one =
                    (scale(BASE_III_1) * skew(SKEW_III_1)) * ENTRANCE_III_1.at(entrance, length);
                let middle =
                    (scale(BASE_III_15) * ENTRANCE_III_15.at(entrance, length)) * skew(SKEW_III_15);
                let two =
                    (scale(BASE_III_2) * ENTRANCE_III_2.at(entrance, length)) * skew(SKEW_III_2);
                if p.slope <= 1.5 {
                    blend_slopes_between(p.slope, [1.0, 1.5], [one, middle])
                } else {
                    blend_slopes_between(p.slope, [1.5, 2.0], [middle, two])
                }
            }
            Abutment::SlopingWithWingwalls => {
                let one = (scale(BASE_IV_1) * skew(SKEW_IV_1)) * WING_IV_1.at(angle, m);
                let two = ((scale(BASE_IV_2) * skew(SKEW_IV_2)) * WING_IV_2.at(angle, m))
                    * (0.2 * self.froude + 0.9);
                blend_slopes(p.slope, one, two)
            }
        };

        let guide = match p.guide_bank {
            GuideBank::None => 1.0,
            GuideBank::Straight {
                length,
                offset,
                angle,
            } => {
                let k_length = GUIDE_STRAIGHT_LENGTH.at(length / self.width, m);
                let k_angle = if angle > 0.1 {
                    1.0 + (angle * (GUIDE_ELLIPTICAL_ANGLE.at(length / self.width, m) - 1.0)) / 20.0
                } else {
                    1.0
                };
                let ratio = offset / self.width;
                let k_offset = if ratio > 0.0 && ratio < 3.0 {
                    GUIDE_STRAIGHT_OFFSET.at(length / self.width, m)
                } else {
                    1.0
                };
                (k_angle * k_length) * k_offset
            }
            GuideBank::Elliptical { length, offset } => {
                let k_length = GUIDE_ELLIPTICAL_LENGTH.at(length / self.width, m);
                let k_angle = if offset > 0.1 {
                    1.0 + (offset * (GUIDE_ELLIPTICAL_ANGLE.at(length / self.width, m) - 1.0))
                        / 20.0
                } else {
                    1.0
                };
                (k_angle * k_length) * GUIDE_STRAIGHT_OFFSET.at(length / self.width, m)
            }
        };
        let pier = if p.continuous_piers {
            PIER_AREA.at(m, self.pier_fraction)
        } else {
            let pile = PILE_AREA.at(m, self.pier_fraction);
            pile + ((0.1 - self.pier_fraction) * ((1.0 - pile) * 10.0))
        };
        let eccentricity = if self.conveyance_balance < 0.12 {
            SIDE_CONVEYANCE_ADJUSTMENT.at(self.conveyance_balance, 0.0)
        } else {
            1.0
        };
        let submergence = if self.overtopping_depth > 0.0 {
            (1.085 - self.overtopping_depth / self.reference_depth).min(1.0)
        } else {
            1.0
        };
        (through * (((guide * pier) * eccentricity) * submergence)).min(1.0)
    }
}

fn blend_slopes(slope: f32, one: f32, two: f32) -> f32 {
    blend_slopes_between(slope, [1.0, 2.0], [one, two])
}

fn blend_slopes_between(slope: f32, [first, second]: [f32; 2], factors: [f32; 2]) -> f32 {
    let angle = |slope: f32| 90.0 - slope.atan().to_degrees();
    let bounds = [angle(second), angle(first)];
    interpolate(
        angle(slope.clamp(first, second)),
        bounds,
        [factors[1], factors[0]],
    )
}

fn angular_wingwall(angle: f32, width: f32, m: f32) -> f32 {
    if !(1.0..89.0).contains(&angle) {
        return 1.0;
    }
    let at_30 = || WING_I_30.at(width, m);
    let at_45 = || WING_I_45.at(width, m);
    let at_60 = || WING_I_60.at(width, m);
    if angle <= 30.0 {
        interpolate(angle, [0.0, 30.0], [1.0, at_30()])
    } else if angle <= 45.0 {
        interpolate(angle, [30.0, 45.0], [at_30(), at_45()])
    } else if angle <= 60.0 {
        interpolate(angle, [45.0, 60.0], [at_45(), at_60()])
    } else {
        interpolate(angle, [60.0, 90.0], [at_60(), 1.0])
    }
}

#[derive(Clone, Copy)]
struct Tube {
    station: f32,
    conveyance: f32,
}

struct FlowDistribution {
    tubes: Vec<Tube>,
    left: f32,
    right: f32,
    total: f32,
}

impl FlowDistribution {
    fn new(section: &Section, prepared: &PreparedSection<'_>, stage: f32) -> Option<Self> {
        let mut tubes = Vec::new();
        let mut total = 0.0;
        let mut left = f32::INFINITY;
        let mut right = f32::NEG_INFINITY;
        for edge in prepared.wet_edges(stage) {
            if edge.ineffective || edge.effective_area <= 0.0 || edge.perimeter <= 0.0 {
                continue;
            }
            let station = (edge.left + edge.right) * 0.5;
            let index = section.manning.partition_point(|point| point[0] <= station);
            let roughness = section.manning[index.saturating_sub(1)][1];
            let conveyance = manning_conveyance(edge.effective_area, edge.perimeter, roughness);
            if conveyance > 0.0 && conveyance.is_finite() {
                left = left.min(edge.left);
                right = right.max(edge.right);
                total += conveyance;
                tubes.push(Tube {
                    station,
                    conveyance: total,
                });
            }
        }
        (total > 0.0 && right > left).then_some(Self {
            tubes,
            left,
            right,
            total,
        })
    }

    fn station(&self, fraction: f32) -> f32 {
        if fraction >= 1.0 {
            return self.right;
        }
        let target = self.total * fraction;
        let index = self.tubes.partition_point(|tube| tube.conveyance < target);
        if index == self.tubes.len() {
            return self.right;
        }
        let lower = if index == 0 {
            Tube {
                station: self.left,
                conveyance: 0.0,
            }
        } else {
            self.tubes[index - 1]
        };
        let upper = self.tubes[index];
        interpolate(
            target,
            [lower.conveyance, upper.conveyance],
            [lower.station, upper.station],
        )
    }

    fn conveyance_at(&self, station: f32) -> f32 {
        if station <= self.left {
            return 0.0;
        }
        let index = self.tubes.partition_point(|tube| tube.station < station);
        if index == self.tubes.len() {
            return self.total;
        }
        let lower = if index == 0 {
            Tube {
                station: self.left,
                conveyance: 0.0,
            }
        } else {
            self.tubes[index - 1]
        };
        let upper = self.tubes[index];
        interpolate(
            station,
            [lower.station, upper.station],
            [lower.conveyance, upper.conveyance],
        )
    }
}

fn optimum_length(valley: f32, neck: f32, approach: f32) -> f32 {
    if neck <= 0.0 || neck >= valley {
        return approach;
    }
    let pi = std::f32::consts::PI.next_up();
    let tangent = ((1.0 - neck / (2.0 * valley)) * pi).tan();
    let delta = 2.0 / (tangent * tangent);
    let epsilon = (1.0 + delta) + ((2.0 * delta) + (delta * delta)).sqrt();
    let square = epsilon * epsilon;
    let inverse = 1.0 / epsilon;
    let a = ((8.0 / square + 8.0).sqrt() - 3.0 / epsilon) - epsilon;
    let b = (-(8.0 * square + 8.0).sqrt() - 3.0 * epsilon) - inverse;
    let phi = 0.5 * (a * b).ln() - (epsilon - inverse).ln();
    let contraction = 1.0 - neck / valley;
    let length = (2.0 * phi * neck) / ((1.0 - contraction) * pi);
    if length.is_finite() && length > 0.0 {
        length
    } else {
        approach
    }
}

fn effective_length(approach: &FlowDistribution, opening: &FlowDistribution, length: f32) -> f32 {
    if length <= 0.0 {
        return 0.0;
    }
    let center = approach.station(0.5);
    let throat = opening.station(0.5);
    let shift = center - throat;
    let left_length = optimum_length(center - approach.left, throat - opening.left, length);
    let right_length = optimum_length(approach.right - center, opening.right - throat, length);
    let streamline = |x: f32, y: f32, offset: f32, optimum: f32| {
        let mut lateral = (x - (y + shift)).abs();
        if optimum > length {
            let reach = ((length / 2.0 + offset) * (2.0 * length))
                .sqrt()
                .min(optimum);
            lateral = (lateral * length) / reach;
            (lateral * lateral + length * length).sqrt()
        } else {
            (lateral * lateral + optimum * optimum).sqrt() + (length - optimum)
        }
    };
    let mut left_sum = 0.0;
    let mut right_sum = 0.0;
    for tube in 0..=10 {
        let fraction = tube as f32 / 20.0;
        let left = approach.station(fraction);
        let right = approach.station(1.0 - fraction);
        let l = streamline(
            left,
            opening.station(fraction),
            left - approach.left,
            left_length,
        );
        let r = streamline(
            right,
            opening.station(1.0 - fraction),
            approach.right - right,
            right_length,
        );
        let weight = if tube == 0 || tube == 10 { 0.5 } else { 1.0 };
        left_sum += weight * l;
        right_sum += weight * r;
    }
    (left_sum + right_sum) / 20.0
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Solution {
    pub(super) stages: [f32; 4],
    pub(super) energy: f32,
}

pub(super) struct Profile<'a> {
    parameters: Parameters,
    valley: &'a Section,
    approach: PreparedSection<'a>,
    outlet: PreparedSection<'a>,
    open_upstream: &'a Section,
    opening: PreparedSection<'a>,
}

impl<'a> Profile<'a> {
    pub(super) fn new(
        p: Parameters,
        sections: &'a [Section; 4],
        open: &'a [Section; 2],
    ) -> Result<Self> {
        Ok(Self {
            parameters: p,
            valley: &sections[3],
            approach: PreparedSection::new(&sections[3])?,
            outlet: PreparedSection::new(&open[0])?,
            open_upstream: &open[1],
            opening: PreparedSection::new(&open[1])?,
        })
    }

    pub(super) fn solve(
        &self,
        engine: &mut EnergyBridge<'_>,
        flow: f32,
        seed: [f32; 4],
        mut losses: [ReachLoss; 3],
        chords: [f32; 2],
        deck_top: f32,
    ) -> Option<Solution> {
        let p = self.parameters;
        let floors = engine.critical_stages(flow).ok()?;
        let downstream = engine.at(0, seed[0], flow).ok()?;
        let mut current = seed;
        let mut relaxation = 0.8;
        let mut invalid_iterations = 0;
        let toler = 0.01;
        if seed[0] >= chords[0] {
            return None;
        }

        for iteration in 1..=20 {
            let stream = FlowDistribution::new(self.valley, &self.approach, current[3])?;
            let neck = FlowDistribution::new(self.open_upstream, &self.opening, current[2])?;
            let width = neck.right - neck.left;
            let centroid = p.centroid.unwrap_or_else(|| stream.station(0.5));
            let width = width.min(stream.right - stream.left);
            let start = (centroid - 0.5 * width)
                .clamp(stream.left, (stream.right - width).max(stream.left));
            let left = stream.conveyance_at(start);
            let right = stream.total - stream.conveyance_at(start + width);
            let bridge = engine.at(2, current[2], flow).ok()?;
            let downstream_face = engine.at(1, current[1], flow).ok()?;
            let end =
                HydraulicPoint::from_section(self.outlet.at(current[1]), current[1], flow).ok()?;
            let neck_area =
                HydraulicPoint::from_section(self.opening.at(current[2]), current[2], flow)
                    .ok()?
                    .total_area();
            let depth = p.toe.map(|toe| (current[2] - toe).max(0.0));
            let unwetted = ((p.top[0] + p.top[1]) * 0.5 - current[2]).max(0.0) * p.slope;
            let bridge_width = neck.right - neck.left;
            let coefficient = Opening {
                contraction: ((left + right) / stream.total).clamp(0.0, 1.0),
                width: bridge_width,
                length: p.width + unwetted,
                mean_abutment_depth: (depth[0] + depth[1]) * 0.5,
                unwetted_abutment: unwetted,
                froude: downstream_face.froude_simple(),
                pier_fraction: ((neck_area - bridge.total_area()) / neck_area).max(0.0),
                conveyance_balance: if left.max(right) > 0.0 {
                    left.min(right) / left.max(right)
                } else {
                    1.0
                },
                overtopping_depth: (current[3] - chords[1]).max(0.0),
                reference_depth: (current[3] - engine.beds[3]).max(0.01)
                    + (current[2] - engine.beds[2]).max(0.0),
            }
            .coefficient(p);
            if !coefficient.is_finite() || coefficient <= 0.0 {
                return None;
            }

            let exit_head = expansion_head(downstream, end.total_area(), coefficient);
            let original_lengths = losses[2].lengths;
            losses[2].lengths = [effective_length(&stream, &neck, original_lengths[1]); 3];
            let mut next = [seed[0]; 4];
            let mut known = downstream;
            for i in 0..3 {
                let mut loss = losses[i];
                if p.geometric_mean {
                    loss.friction = Friction::GeometricMean;
                }
                if !p.local_losses[i] && !(i == 2 && (p.local_losses[3] || p.local_losses[4])) {
                    loss.contraction = 0.0;
                    loss.expansion = 0.0;
                }

                let extra = if i == 0 { exit_head } else { 0.0 };
                let accepted = balance(engine, i + 1, known, loss, extra, floors[i + 1], deck_top)?;
                next[i + 1] = accepted.stage;
                known = accepted;
            }
            losses[2].lengths = original_lengths;
            if next[1] >= chords[0] || next[2] >= chords[1] || known.energy() >= deck_top {
                invalid_iterations += 1;
                if invalid_iterations >= 4 {
                    return None;
                }
            } else {
                invalid_iterations = 0;
            }
            if next
                .iter()
                .zip(current)
                .all(|(new, old)| (new - old).abs() <= toler)
            {
                return Some(Solution {
                    stages: next,
                    energy: known.energy(),
                });
            }
            if iteration < 8 {
                current = next;
            } else {
                relaxation *= 0.95;
                for i in 1..4 {
                    let bed = engine.beds[i];
                    current[i] = ((current[i] - bed) * (1.0 - relaxation)
                        + (next[i] - bed) * relaxation)
                        + bed;
                }
            }
        }
        None
    }
}

fn expansion_head(exit: HydraulicPoint, face_area: f32, coefficient: f32) -> f32 {
    let [area, _, alpha, _] = exit.parts();
    let two_beta = 2.0 * exit.wspro_beta();
    let cross = ((2.0 * (1.0 / coefficient)) * area) / face_area;
    let ratio = area / face_area;
    let face = (ratio * ratio) * (1.0 / (coefficient * coefficient));
    let res = ((two_beta - alpha) - cross) + face;
    let discharge = exit.flow;
    (((discharge * discharge) * res) / ((area * area) * 64.348)).max(0.0)
}

fn balance(
    engine: &mut EnergyBridge<'_>,
    section: usize,
    known: HydraulicPoint,
    loss: ReachLoss,
    extra: f32,
    floor: f32,
    limit: f32,
) -> Option<HydraulicPoint> {
    let rule = engine.rule;
    let residual = |point: HydraulicPoint| {
        let stage = loss.computed_stage(known, point, true, rule);
        point.stage - (stage + extra)
    };
    let mut low = floor.max(engine.beds[section]);
    let mut high = limit.max(low + 0.01);
    let at = |engine: &mut EnergyBridge<'_>, stage| engine.at(section, stage, known.flow).ok();
    let bottom = at(engine, low)?;
    if residual(bottom) >= 0.0 {
        return Some(bottom);
    }
    let mut upper = at(engine, high)?;
    if residual(upper) < 0.0 {
        return None;
    }
    for _ in 0..24 {
        let trial = low + (high - low) * 0.5;
        if trial == low || trial == high {
            break;
        }
        let point = at(engine, trial)?;
        if residual(point) < 0.0 {
            low = trial;
        } else {
            high = trial;
            upper = point;
        }
    }
    Some(upper)
}

impl CoefficientTable {
    fn fhwa(self, x: f32, y: f32) -> f32 {
        let xs = bracket(self.x, x);
        let [yl, yh] = bracket(self.y, y);
        let row = |i| {
            let a = self.values[yl * self.x.len() + i];
            let b = self.values[yh * self.x.len() + i];
            if yl == yh {
                a
            } else {
                a + ((b - a) * (y - self.y[yl])) / (self.y[yh] - self.y[yl])
            }
        };
        interpolate(x, xs.map(|i| self.x[i]), xs.map(row))
    }
}

impl Opening {
    fn tabulated_coefficient(self, p: Parameters) -> f32 {
        let m = self.contraction;
        let l_b = (self.length / self.width).min(2.0);
        let depth = self.mean_abutment_depth / self.width;
        let entrance = self.unwetted_abutment / self.width;
        let wing_angle = if let Wingwall::Angular { angle, .. } = p.wingwall {
            angle
        } else {
            0.0
        };
        let base = |table: CoefficientTable| table.fhwa(m, l_b);
        let discharge = match p.abutment {
            Abutment::Vertical => {
                let f = self.froude.clamp(0.0, 1.2);
                let mut k_f = 0.2 * f + 0.9;
                if f > 0.5 {
                    k_f = (k_f + 0.16 * f) - 0.08;
                }
                let rounding = if let Wingwall::Rounded { radius } = p.wingwall {
                    FHWA_ROUNDING.fhwa((radius / self.width).min(0.14), m)
                } else {
                    1.0
                };
                let wing = if let Wingwall::Angular { angle, length } = p.wingwall {
                    let ratio = length / self.width;
                    if angle <= 0.0 || angle >= 90.0 || ratio < 0.0005 {
                        1.0
                    } else if ratio <= 0.01 {
                        1.01
                    } else if angle <= 22.5 {
                        1.0 + (ratio.min(0.14) * base(FHWA_I))
                    } else {
                        let table = if angle <= 37.5 {
                            FHWA_WING_30
                        } else if angle <= 52.5 {
                            FHWA_WING_45
                        } else {
                            FHWA_WING_60
                        };
                        table.fhwa(ratio.min(0.14), m)
                    }
                } else {
                    1.0
                };
                ((base(FHWA_I) * k_f) * rounding) * wing
            }
            Abutment::SlopingEmbankment => {
                let (base_table, k_y) = if p.slope <= 1.5 {
                    (FHWA_II_1, FHWA_DEPTH_1)
                } else {
                    (FHWA_II_2, FHWA_DEPTH_2)
                };
                let adjust = if depth >= 0.15 {
                    1.0
                } else {
                    k_y.fhwa(m, depth.max(0.03))
                };
                base(base_table) * adjust
            }
            Abutment::SpillThrough => {
                if p.slope <= 1.25 {
                    base(FHWA_III_1) * FHWA_ENTRANCE_1.fhwa(entrance, l_b)
                } else if p.slope <= 1.75 {
                    base(FHWA_III_15) * FHWA_ENTRANCE_15.fhwa(entrance, l_b)
                } else {
                    let y = depth.min(0.3);
                    let mut adjustment = 1.0 + 0.3 * y;
                    if y > 0.2 {
                        adjustment = (adjustment + 0.02) - 0.1 * y;
                    }
                    base(FHWA_III_2) * adjustment
                }
            }
            Abutment::SlopingWithWingwalls => {
                let (table, slopes) = if p.slope <= 1.5 {
                    (FHWA_IV_1, FHWA_ANGLE_SLOPE_1)
                } else {
                    (FHWA_IV_2, FHWA_ANGLE_SLOPE_2)
                };
                let wing = if wing_angle > 30.0 {
                    let axis = [0.1, 0.2, 0.4, 0.6, 0.8, 1.0];
                    let pair = bracket(&axis, m);
                    1.0 + (wing_angle.min(75.0) - 30.0)
                        * interpolate(m, pair.map(|i| axis[i]), pair.map(|i| slopes[i]))
                } else {
                    1.0
                };
                base(table) * wing
            }
        };
        let j = self.pier_fraction.min(0.2);
        let m_piers = m.max(0.4);
        let pier = if j <= 0.0 {
            1.0
        } else if p.continuous_piers {
            FHWA_PIER.fhwa(m_piers, j)
        } else {
            let length = FHWA_PILE_LENGTH.fhwa(m_piers, l_b);
            if (0.095..=0.105).contains(&j) {
                length
            } else {
                FHWA_PILE_AREA.fhwa(j, length)
            }
        };
        let m_banks = m.clamp(0.2, 0.8);
        let (guide_len, guide_angle, guide_offset) = match p.guide_bank {
            GuideBank::None => (1.0, 1.0, 1.0),
            GuideBank::Straight { length, offset, .. } => (
                FHWA_STRAIGHT_LENGTH.fhwa(length / self.width, m_banks),
                1.0,
                if offset > 0.1 {
                    FHWA_STRAIGHT_OFFSET.fhwa((length / offset).min(2.8), m_banks)
                } else {
                    1.0
                },
            ),
            GuideBank::Elliptical { length, offset } => {
                let ratio = (length / self.width).min(1.5);
                (
                    FHWA_ELLIPTICAL_LENGTH.fhwa(ratio, m_banks),
                    if offset > 0.1 {
                        FHWA_ELLIPTICAL_ANGLE.fhwa(ratio, m_banks)
                    } else {
                        1.0
                    },
                    1.0,
                )
            }
        };
        ((((discharge * pier) * guide_len) * guide_angle) * guide_offset).min(1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn opening() -> Opening {
        Opening {
            contraction: 0.6,
            width: 100.0,
            length: 40.0,
            mean_abutment_depth: 5.0,
            unwetted_abutment: 6.0,
            froude: 0.5,
            pier_fraction: 0.0,
            conveyance_balance: 1.0,
            overtopping_depth: 0.0,
            reference_depth: 8.0,
        }
    }

    fn parameters(abutment: Abutment) -> Parameters {
        Parameters {
            abutment,
            slope: 1.0,
            top: [20.0; 2],
            toe: [5.0; 2],
            width: 40.0,
            centroid: None,
            wingwall: Wingwall::None,
            guide_bank: GuideBank::None,
            continuous_piers: true,
            geometric_mean: true,
            use_tables: false,
            local_losses: [false; 5],
            skew: 0.0,
        }
    }

    #[test]
    fn discharge_coefficients_at_knots_and_between_abutment_curves() {
        for (table, expected) in [
            (BASE_I, 0.842_f32),
            (BASE_II_1, 0.925),
            (BASE_III_1, 0.855),
            (BASE_IV_1, 0.86),
        ] {
            assert_eq!(table.at(0.1, 0.0).to_bits(), expected.to_bits());
            let center = (table.at(0.1, 0.0) + table.at(0.2, 0.0)) * 0.5;
            assert!((table.at(0.15, 0.0) - center).abs() < 1e-6);
            assert_eq!(table.at(-1.0, -1.0), 1.0);
        }

        for (table, expected) in [
            (FHWA_I, 0.83_f32),
            (FHWA_II_1, 0.92),
            (FHWA_III_1, 0.85),
            (FHWA_IV_1, 0.85),
        ] {
            assert_eq!(table.fhwa(0.1, 0.0).to_bits(), expected.to_bits());
            let mid = 0.5 * (table.fhwa(0.1, 0.0) + table.fhwa(0.3, 0.0));
            assert!((table.fhwa(0.2, 0.0) - mid).abs() < 1e-6);
        }
    }

    #[test]
    fn opening_adjustments_follow_abutment_geometry() {
        let o = opening();
        let second = parameters(Abutment::SlopingEmbankment);
        let spill = parameters(Abutment::SpillThrough);
        let fourth = parameters(Abutment::SlopingWithWingwalls);
        assert!(
            Opening {
                mean_abutment_depth: 10.0,
                ..o
            }
            .coefficient(second)
                > o.coefficient(second)
        );
        assert!(
            Opening {
                unwetted_abutment: 10.0,
                ..o
            }
            .coefficient(spill)
                > o.coefficient(spill)
        );
        let wingwall = Wingwall::Angular {
            angle: 60.0,
            length: 8.0,
        };
        assert!(o.coefficient(Parameters { wingwall, ..fourth }) > o.coefficient(fourth));

        let vertical = parameters(Abutment::Vertical);
        let c = o.coefficient(vertical);
        assert!(
            o.coefficient(Parameters {
                wingwall,
                ..vertical
            }) > c
        );
        assert!(Opening { froude: 0.75, ..o }.coefficient(vertical) > c);
        assert!(
            Opening {
                conveyance_balance: 0.0,
                ..o
            }
            .coefficient(vertical)
                < c
        );
        assert!(
            Opening {
                pier_fraction: 0.1,
                ..o
            }
            .coefficient(vertical)
                < c
        );
        assert!(
            Opening {
                overtopping_depth: 2.0,
                ..o
            }
            .coefficient(vertical)
                < c
        );
    }
}
