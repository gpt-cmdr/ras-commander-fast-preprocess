//! Momentum low-flow method (bridge-methods specification Sections 20 and
//! 27), upstream march for subcritical (class A) flow.
//!
//! The target is the momentum at the known
//! section in table mode, Q'^2 beta / (g A) + the interpolated
//! hydrostatic-moment column (`MomentumTable`; `beaver-momentum` call 421:
//! 2,507.398, native 2,507.39795), and the trial side is the native eight
//! terms summed in a fixed order: ((((((p5 + p12) + p6) + p7) + p8) + p9) +
//! p10) + p11, with p12 the trial's base term (table mode; 2,348.6426 at the
//! call-421 downstream face, native 2,348.64258) and p5 the friction term,
//! negated on the upstream march. Pier drag is
//! ((Q x Q) x Ap) x (0.5 x Cd) / ((A x A) x g).
//!
//! Not yet reproduced, and labelled in the B1 status note: the pier
//! hydrostatic term p9 (161.94 here against native 162.040726), the
//! area-difference term p11 (left at 0; native 0.032 at call 421), the
//! per-panel moment formula (this module's trapezoids over the panels that
//! count toward the top width) and the native trial update after the start.

use anyhow::{Result, ensure};

use super::{BridgeGeometry, EnergyBridge};
use crate::{PreparedSection, Section};

const GRAVITY: f32 = 32.174;

fn prismatic_weight_force(known_area: f32, trial_area: f32, bed_rise: f32) -> f32 {
    ((known_area + trial_area) / 2.0) * bed_rise
}

/// Reference elevation used for the weight of the water between the two
/// open bridge faces. Prefer the effective main channel where it has width.
fn hydraulic_reference(section: &Section, prepared: &PreparedSection<'_>, stage: f32) -> f32 {
    let row = prepared.at_unpacked(stage);
    let [left_bank, right_bank] = section.banks;
    let channel_width = if section.ineffective.is_empty() {
        row[18]
    } else {
        prepared
            .wet_edges(stage)
            .iter()
            .filter(|edge| !edge.ineffective)
            .map(|edge| (edge.right.min(right_bank) - edge.left.max(left_bank)).max(0.0))
            .sum()
    };
    let (area, width) = if channel_width > 0.1 && channel_width < 3.0e38 {
        (row[2], channel_width)
    } else {
        ((row[1] + row[2]) + row[3], row[16])
    };
    if width > 0.0001 {
        stage - area / width
    } else {
        stage
    }
}

/// First moment of the wet area about the water surface (A x ybar), with
/// the native edge rule: for each wet edge with
/// dx > 0, m = min(dL, dR) and h = |dL - dR| give ((0.5 m) m) dx, plus
/// ((h 0.5) dx)(m + h/3) when h > 0. A partly wet edge is cut at the
/// waterline (depth 0 there). Terms are summed left to right within each
/// wet piece, then the piece sums are added in station order. Ineffective
/// spans are not removed here (the bridge faces of the fixtures have none
/// below the low chord).
pub fn hydrostatic_moment(section: &Section, stage: f32) -> f32 {
    let mut total = 0.0f32;
    let mut piece = 0.0f32;
    let mut wet = false;
    for pair in section.points.windows(2) {
        let ([x1, y1], [x2, y2]) = (pair[0], pair[1]);
        let (d1, d2) = (stage - y1, stage - y2);
        if d1 <= 0.0 && d2 <= 0.0 {
            if wet {
                total += piece;
                piece = 0.0;
                wet = false;
            }
            continue;
        }
        if x2 <= x1 {
            continue;
        }
        let (dx, dl, dr) = if d1 >= 0.0 && d2 >= 0.0 {
            (x2 - x1, d1, d2)
        } else if d1 > 0.0 {
            ((x2 - x1) * (d1 / (d1 - d2)), d1, 0.0)
        } else {
            ((x2 - x1) * (d2 / (d2 - d1)), 0.0, d2)
        };
        let m = dl.min(dr);
        let h = (dl - dr).abs();
        let mut term = ((0.5 * m) * m) * dx;
        if h > 0.0 {
            term += ((h * 0.5) * dx) * (m + h / 3.0);
        }
        piece += term;
        wet = true;
        if d1 > 0.0 && d2 <= 0.0 {
            total += piece;
            piece = 0.0;
            wet = false;
        }
    }
    if wet {
        total += piece;
    }
    total
}

/// the native routine word field A in table mode:
/// the section's property table with a hydrostatic-moment column.
/// Areas, conveyances and the moment are interpolated with `ip` between the
/// bracketing rows (a row hit takes the row directly); A = (A_ch + A_L) +
/// A_R, K likewise, beta = (sum_i K_i^2 / A_i) A / K^2 over the wet
/// subsections in the order L, ch, R, Q' = (Q K) / K, and
/// field A = ((Q' Q') beta) / (A g) + moment.
///
/// The moment column is filled from this module's `hydrostatic_moment` at
/// each row: native fills it with over the panels whose flag
/// field B is clear, a per-panel formula not yet isolated.
#[derive(Clone, Debug)]
pub struct MomentumTable {
    pub table: super::table::PropertyTable,
    pub moment: Vec<f32>,
}

/// The table-mode terms of field A at one stage.
#[derive(Clone, Copy, Debug)]
pub struct TableBase {
    pub area: f32,
    pub conveyance: f32,
    pub beta: f32,
    pub moment: f32,
    pub flow_word: f32,
    pub force: f32,
}

impl MomentumTable {
    pub fn build(section: &Section, spec: &super::table::TableSpec) -> Result<Self> {
        let table = super::table::PropertyTable::build(section, section.invert() + 0.01, spec)?;
        let moment = table
            .z
            .iter()
            .map(|&z| {
                if env_flag!("B1_MOM_ALL_PANELS") {
                    hydrostatic_moment(section, z)
                } else {
                    effective_hydrostatic_moment(section, z)
                }
            })
            .collect();
        Ok(Self { table, moment })
    }

    fn moment_at(&self, stage: f32) -> Option<f32> {
        use super::table::ip;
        let t = &self.table;
        if stage <= t.z[0] {
            return None;
        }
        let i = t.z.partition_point(|&r| r < stage);
        if i < t.z.len() && t.z[i] == stage {
            Some(self.moment[i])
        } else {
            let i = i.min(t.z.len() - 1);
            Some(ip(
                t.z[i - 1],
                self.moment[i - 1],
                t.z[i],
                self.moment[i],
                stage,
            ))
        }
    }

    /// The table-mode base term at `stage`, or `None` at or below row 0.
    pub fn base(&self, stage: f32, flow: f32) -> Option<TableBase> {
        use super::table::ip;
        let t = &self.table;
        if stage <= t.z[0] {
            return None;
        }
        let i = t.z.partition_point(|&r| r < stage);
        let (a, k, m) = if i < t.z.len() && t.z[i] == stage {
            (t.area[i], t.conveyance[i], self.moment[i])
        } else {
            let i = i.min(t.z.len() - 1);
            let (x1, x2) = (t.z[i - 1], t.z[i]);
            (
                std::array::from_fn(|c| ip(x1, t.area[i - 1][c], x2, t.area[i][c], stage)),
                std::array::from_fn(|c| {
                    ip(x1, t.conveyance[i - 1][c], x2, t.conveyance[i][c], stage)
                }),
                ip(x1, self.moment[i - 1], x2, self.moment[i], stage),
            )
        };
        let area = (a[1] + a[0]) + a[2];
        let conveyance = (k[1] + k[0]) + k[2];
        if !(area > 0.0 && conveyance > 0.0) {
            return None;
        }
        let mut sum = 0.0f32;
        for c in 0..3 {
            if a[c] > 0.0 {
                sum += (k[c] * k[c]) / a[c];
            }
        }
        let beta = (sum * area) / (conveyance * conveyance);
        let q = (flow * conveyance) / conveyance;
        let force = ((q * q) * beta) / (area * GRAVITY) + m;
        Some(TableBase {
            area,
            conveyance,
            beta,
            moment: m,
            flow_word: q,
            force,
        })
    }
}

/// `hydrostatic_moment` over the panels that count toward the top width
///
/// the ground is split at the stations of every ineffective block
/// still active at `stage` (elevation above the stage), and the panels
/// inside such a block are left out.
pub fn effective_hydrostatic_moment(section: &Section, stage: f32) -> f32 {
    let blocks: Vec<(f32, f32)> = section
        .ineffective
        .iter()
        .filter(|b| b.permanent || b.elevation > stage)
        .map(|b| (b.left, b.right))
        .collect();
    if blocks.is_empty() {
        return hydrostatic_moment(section, stage);
    }
    // Insert the block edges into the ground profile.
    let mut points: Vec<[f32; 2]> = Vec::with_capacity(section.points.len() + 2 * blocks.len());
    for pair in section.points.windows(2) {
        let ([x1, y1], [x2, y2]) = (pair[0], pair[1]);
        if points.last() != Some(&[x1, y1]) {
            points.push([x1, y1]);
        }
        let mut cuts: Vec<f32> = blocks
            .iter()
            .flat_map(|&(l, r)| [l, r])
            .filter(|&x| x1 < x && x < x2)
            .collect();
        cuts.sort_by(f32::total_cmp);
        for x in cuts {
            points.push([x, y1 + (y2 - y1) * ((x - x1) / (x2 - x1))]);
        }
        points.push([x2, y2]);
    }
    let mut total = 0.0f32;
    let mut run: Vec<[f32; 2]> = Vec::new();
    let flush = |run: &mut Vec<[f32; 2]>, total: &mut f32| {
        if run.len() >= 2 {
            let mut piece = section.clone();
            piece.points = std::mem::take(run);
            *total += hydrostatic_moment(&piece, stage);
        }
        run.clear();
    };
    for pair in points.windows(2) {
        let mid = (pair[0][0] + pair[1][0]) * 0.5;
        let blocked = blocks.iter().any(|&(l, r)| l <= mid && mid <= r);
        if blocked {
            flush(&mut run, &mut total);
            continue;
        }
        if run.is_empty() {
            run.push(pair[0]);
        }
        run.push(pair[1]);
    }
    flush(&mut run, &mut total);
    total
}

#[derive(Clone, Copy, Debug)]
struct Point {
    area: f32,
    beta: f32,
    conveyance: f32,
    moment: f32,
    /// the native routine word 4: Q (exact) or (Q K) / K (table).
    flow_word: f32,
    /// The table-mode field A, when the point came from the table.
    force: Option<f32>,
}

impl Point {
    /// Exact evaluation (at or below the table's row 0).
    fn at(prepared: &PreparedSection<'_>, section: &Section, stage: f32, flow: f32) -> Self {
        let row = prepared.at_unpacked(stage);
        Self {
            area: row[1] + row[2] + row[3],
            beta: row[22],
            conveyance: row[7] + row[8] + row[9],
            moment: if env_flag!("B1_MOM_ALL_PANELS") {
                hydrostatic_moment(section, stage)
            } else {
                effective_hydrostatic_moment(section, stage)
            },
            flow_word: flow,
            force: None,
        }
    }

    fn specific_force(self, flow: f32) -> f32 {
        self.force
            .unwrap_or_else(|| ((flow * flow) * self.beta) / (self.area * GRAVITY) + self.moment)
    }
}

/// The downstream specific force of a culvert point
/// the native routine word 0x41 of the downstream section at
/// the point's downstream state with the total discharge,
/// `((Q Q) beta) / (A g) + m` on the effective area `A` and the moment `m`
/// of the unflagged intervals only.
///
/// - A block not overtopped (non-permanent, or permanent below its crest)
///   flags its wet intervals: they leave `A` and `m`.
/// - An overtopped permanent block stays unflagged, but the area under its
///   crest leaves both `A` and `m`: the bed is floored at the crest within
///   the block.
///
/// Returns the value and whether its rule is bitwise-verified (always, from
/// round 11; the flag stays for diagnostics).
pub(crate) fn culvert_specific_force(
    prepared: &PreparedSection<'_>,
    section: &Section,
    stage: f32,
    flow: f32,
) -> (f32, bool) {
    let p = Point::at(prepared, section, stage, flow);
    let dynamic = ((flow * flow) * p.beta) / (p.area * GRAVITY);
    let ground = |x: f32| {
        let pts = &section.points;
        let i = pts.partition_point(|q| q[0] < x).clamp(1, pts.len() - 1);
        let ([s0, z0], [s1, z1]) = (pts[i - 1], pts[i]);
        if s1 == s0 {
            z1
        } else {
            z0 + ((x - s0) * (z1 - z0)) / (s1 - s0)
        }
    };
    let wet_in = |l: f32, r: f32| {
        section
            .points
            .iter()
            .any(|q| l < q[0] && q[0] < r && q[1] < stage)
            || ground(l) < stage
            || ground(r) < stage
    };
    let exact = true;
    // (left, right, floor): a flagged span is a dry wall; an overtopped
    // permanent block floors the bed at its crest.
    let wall = 3.4e38f32;
    let mut spans: Vec<(f32, f32, f32)> = Vec::new();
    for b in &section.ineffective {
        if !wet_in(b.left, b.right) {
            continue;
        }
        if stage <= b.elevation {
            spans.push((b.left, b.right, wall));
        } else if b.permanent {
            spans.push((b.left, b.right, b.elevation));
        }
    }
    if spans.is_empty() {
        return (dynamic + p.moment, exact);
    }
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut clipped = section.clone();
    let mut points: Vec<[f32; 2]> = Vec::new();
    let mut k = 0;
    let close = |points: &mut Vec<[f32; 2]>, (l, r, floor): (f32, f32, f32)| {
        points.push([r, ground(r).max(floor)]);
        points.push([r, ground(r)]);
        let _ = l;
    };
    let mut open = false;
    for q in &section.points {
        while k < spans.len() && q[0] > spans[k].1 {
            let (l, _, floor) = spans[k];
            if !open {
                points.push([l, ground(l)]);
                points.push([l, ground(l).max(floor)]);
            }
            close(&mut points, spans[k]);
            open = false;
            k += 1;
        }
        if k < spans.len() && q[0] >= spans[k].0 {
            let (l, _, floor) = spans[k];
            if !open {
                points.push([l, ground(l)]);
                points.push([l, ground(l).max(floor)]);
                open = true;
            }
            if q[0] > l {
                points.push([q[0], q[1].max(floor)]);
            }
            continue;
        }
        points.push(*q);
    }
    while k < spans.len() {
        let (l, _, floor) = spans[k];
        if !open {
            points.push([l, ground(l)]);
            points.push([l, ground(l).max(floor)]);
        }
        close(&mut points, spans[k]);
        open = false;
        k += 1;
    }
    clipped.points = points;
    (dynamic + hydrostatic_moment(&clipped, stage), exact)
}

/// Upstream momentum march from section 1 at `downstream` to section 4.
/// Returns the four stages, or an error when a step has no subcritical root.
///
/// `start` is the energy method's profile of the same call
/// Each step's pre-solver takes that section's energy stage as
/// its first trial when it lies strictly inside the outer bracket; if its
/// residual is below the tolerance the root solve
/// starts there with a 1 ft bracket. The step stores the trial with
/// the smallest |residual| (strictly smaller replaces), so when no later
/// trial beats the start the stored stage is the energy stage bit for bit
/// The trial update
/// after the start is this module's approximation: the native secant and
/// bisection arithmetic is read but not replayed.
#[allow(clippy::too_many_arguments)]
pub fn momentum_profile(
    bridge: &BridgeGeometry,
    flow: f32,
    downstream: f32,
    cd: f32,
    critical: [f32; 4],
    friction: bool,
    lengths: [f32; 3],
    start: Option<[f32; 4]>,
) -> Result<[f32; 4]> {
    let reference_stages = if bridge.methods.momentum_weight {
        Some(momentum_reference_stages(
            &mut bridge.energy_solver(false)?,
            flow,
            critical,
        ))
    } else {
        None
    };
    momentum_profile_with_control(
        bridge,
        flow,
        downstream,
        cd,
        critical,
        friction,
        lengths,
        start,
        reference_stages,
    )
    .map(|profile| profile.stages)
}

pub(super) fn momentum_reference_stages(
    energy: &mut EnergyBridge<'_>,
    flow: f32,
    critical: [f32; 4],
) -> [f32; 2] {
    [1, 2].map(|face| {
        energy
            .real_critical(face, flow)
            .map_or(critical[face], |(stage, _)| stage)
    })
}

pub(super) struct MomentumProfile {
    pub(super) stages: [f32; 4],
    pub(super) downstream_face_controls: bool,
}

#[allow(clippy::too_many_arguments)]
pub(super) fn momentum_profile_with_control(
    bridge: &BridgeGeometry,
    flow: f32,
    downstream: f32,
    cd: f32,
    critical: [f32; 4],
    friction: bool,
    lengths: [f32; 3],
    start: Option<[f32; 4]>,
    reference_stages: Option<[f32; 2]>,
) -> Result<MomentumProfile> {
    let sections = bridge.sections();
    let prepared: Vec<PreparedSection<'_>> = sections
        .iter()
        .map(PreparedSection::new)
        .collect::<Result<_>>()?;
    let open: Vec<PreparedSection<'_>> = bridge
        .open_faces()
        .iter()
        .map(PreparedSection::new)
        .collect::<Result<_>>()?;
    let ceilings = bridge.ceilings();
    // Table mode: the target and each trial's base term come
    // from the section's property table above its row 0. `B1_MOM_EXACT`
    // restores the exact evaluation throughout.
    let exact = bridge.uses_direct_opening_sections() || env_flag!("B1_MOM_EXACT");
    let tables: Option<Vec<MomentumTable>> = if exact {
        None
    } else {
        let specs = bridge.table_specs();
        sections
            .iter()
            .zip(&specs)
            .map(|(s, spec)| MomentumTable::build(s, spec))
            .collect::<Result<_>>()
            .ok()
    };
    let open_tables: Option<Vec<MomentumTable>> = if exact {
        None
    } else {
        let specs = bridge.table_specs();
        bridge
            .open_faces()
            .iter()
            .zip(&specs[1..3])
            .map(|(s, spec)| {
                let mut sp = spec.clone();
                sp.face = None;
                MomentumTable::build(s, &sp)
            })
            .collect::<Result<_>>()
            .ok()
    };
    let pier_moment = |face: usize, stage: f32| {
        let moment = |table: Option<&MomentumTable>, section: &Section| {
            table
                .and_then(|t| t.moment_at(stage))
                .unwrap_or_else(|| hydrostatic_moment(section, stage))
        };
        moment(
            open_tables.as_ref().map(|t| &t[face]),
            &bridge.open_faces()[face],
        ) - moment(tables.as_ref().map(|t| &t[face + 1]), &sections[face + 1])
    };
    let point = |k: usize, stage: f32| -> Point {
        if let Some(base) = tables.as_ref().and_then(|t| t[k].base(stage, flow)) {
            return Point {
                area: base.area,
                beta: base.beta,
                conveyance: base.conveyance,
                moment: base.moment,
                flow_word: base.flow_word,
                force: Some(base.force),
            };
        }
        Point::at(&prepared[k], &sections[k], stage, flow)
    };
    let upstream_pier_area = pier_drag_table(bridge.tables.enabled, exact, || {
        super::table::PierTable::build(
            &sections[2],
            &bridge.open_faces()[1],
            sections[2].invert() + 0.01,
            bridge.chords[1].0,
        )
    })?;
    let losses = bridge.losses();
    let bed_rises = if let Some(reference_stages) = reference_stages {
        let reference: [f32; 2] = std::array::from_fn(|face| {
            hydraulic_reference(
                &bridge.open_faces()[face],
                &open[face],
                reference_stages[face],
            )
        });
        [
            sections[1].invert() - sections[0].invert(),
            reference[1] - reference[0],
            sections[3].invert() - sections[2].invert(),
        ]
    } else {
        [0.0; 3]
    };
    let mut stages = [downstream, 0.0, 0.0, 0.0];
    let mut known = point(0, downstream);
    let mut downstream_face_controls = false;
    for trial in 1..4 {
        let known_stage = stages[trial - 1];
        // A subcritical crossing uses the flowing geometry at both bridge
        // faces. A crossing that starts from critical depth at the downstream
        // face retains the critical-stage weight references.
        let downstream_weight_reference =
            (trial == 2 && !downstream_face_controls && reference_stages.is_some())
                .then(|| hydraulic_reference(&bridge.open_faces()[0], &open[0], known_stage));
        let target = known.specific_force(flow);
        let (known_index, known_point) = (trial - 1, known);
        let force = |stage: f32| -> f32 {
            let p = point(trial, stage);
            // p5, friction: Sf from
            // by friction mode (side a known, side b trial, each
            // with its own word 4 and K) x length x (A_known + A_trial) / 2,
            // negated because the trial's native index is below the other's
            // on the upstream march.
            let mut p5 = 0.0f32;
            if friction {
                let (qa, qb) = (known_point.flow_word, p.flow_word);
                let (ka, kb) = (known_point.conveyance, p.conveyance);
                let sa = (qa / ka) * (qa / ka);
                let sb = (qb / kb) * (qb / kb);
                let sf = match losses[trial - 1].friction {
                    super::Friction::AverageSlope => (sa + sb) / 2.0,
                    super::Friction::GeometricMean => crate::power::powf(sa * sb, 0.5),
                    super::Friction::HarmonicMean => ((2.0 * sa) * sb) / (sa + sb),
                    super::Friction::Automatic if sb > sa => (sa + sb) / 2.0,
                    super::Friction::Automatic => ((2.0 * sa) * sb) / (sa + sb),
                    _ => {
                        let r = (qa + qb) / (ka + kb);
                        r * r
                    }
                };
                p5 = -(((sf * lengths[trial - 1]) * (known_point.area + p.area)) / 2.0);
                if env_flag!("B1_MOM_P5_PLUS") {
                    p5 = -p5;
                }
            }
            // p12, the trial's base term field A.
            let p12 = p.specific_force(flow);
            // The reach length cancels between the water volume and the
            // mean bed slope. An upward bed step adds force on this march.
            let bed_rise = downstream_weight_reference.map_or(bed_rises[trial - 1], |reference| {
                hydraulic_reference(&bridge.open_faces()[1], &open[1], stage) - reference
            });
            let p6 = prismatic_weight_force(known_point.area, p.area, bed_rise);
            let (mut p7, p8, mut p9, mut p10) = (0.0f32, 0.0f32, 0.0f32, 0.0f32);
            let mut embankment_pressure = 0.0f32;
            match trial {
                // Downstream face (native pair (3, 4)): the pier hydrostatic
                // term p9 at the trial stage.
                1 => {
                    let s = stage;
                    p9 = pier_moment(0, s);
                    // The receiving water surface loads the downstream
                    // embankment. Compare the active section with the
                    // pier-free opening so the pier moment stays separate.
                    embankment_pressure = (effective_hydrostatic_moment(&sections[0], known_stage)
                        - effective_hydrostatic_moment(&bridge.open_faces()[0], known_stage))
                    .max(0.0);
                }
                // Upstream approach (native current index 1): drag p7 and
                // the upstream pier hydrostatic term p10, both flipped.
                3 => {
                    let s = known_stage;
                    let face = open[1].at_unpacked(s);
                    let net = prepared[2].at_unpacked(s);
                    // The trial surface sets the projected area for drag.
                    let piers = upstream_pier_area.as_ref().map_or_else(
                        || (face[1] + face[2] + face[3]) - (net[1] + net[2] + net[3]),
                        |table| table.area_at(stage),
                    );
                    let drag =
                        (((flow * flow) * piers) * (0.5 * cd)) / ((p.area * p.area) * GRAVITY);
                    p7 = -drag;
                    // Only the water column common to both sections acts on
                    // the upstream obstruction.
                    p10 = -pier_moment(1, stage.min(known_stage));
                }
                _ => {}
            }
            // the native summation order.
            ((((((p5 + p12) + p6) + p7) + p8) + p9) + p10) + embankment_pressure
        };
        let _ = known_index;
        let lower = critical[trial];
        let upper = ceilings[trial];
        ensure!(lower < upper, "empty momentum interval");
        let residual = |stage: f32| force(stage) / target - 1.0;
        let (mut lo, mut hi) = (lower, upper);
        let (mut r_lo, mut r_hi) = (residual(lo), residual(hi));
        if trial == 1 && r_lo > 0.0 {
            // The approach's force cannot sustain subcritical flow at the
            // downstream face. Start the upstream profile at critical depth
            // there and solve the upstream face and approach normally.
            downstream_face_controls = true;
            stages[trial] = lower;
            known = point(trial, lower);
            continue;
        }
        ensure!(
            r_lo <= 0.0,
            "insufficient momentum: critical force exceeds target"
        );
        ensure!(r_hi >= 0.0, "momentum root above the bridge ceiling");
        let mut best = (r_lo.abs(), lo);
        if let Some(z) = start.map(|s| s[trial])
            && lower < z
            && z < upper
        {
            let r = residual(z);
            if env_flag!("B1_MOM_DEBUG") {
                eprintln!(
                    "momentum step {trial}: start {z} force {} target {target} r {r} bracket ({lower}, {upper}) r_ends ({r_lo}, {r_hi})",
                    force(z)
                );
            }
            best = (r.abs(), z);
            if r.abs() < 0.001 {
                // The upstream approach does not supply another reach.
                // Keep its guide when it already satisfies the force tolerance.
                if trial == 3 {
                    stages[trial] = z;
                    break;
                }
                // The 1 ft bracket about the accepted start.
                if r > 0.0 {
                    lo = (z - 1.0).max(lower);
                    r_lo = residual(lo);
                    (hi, r_hi) = (z, r);
                } else {
                    hi = (z + 1.0).min(upper);
                    r_hi = residual(hi);
                    (lo, r_lo) = (z, r);
                }
            }
        }
        let mut next = start
            .map(|s| s[trial])
            .filter(|&z| lo < z && z < hi)
            .unwrap_or((lo + hi) * 0.5);
        // Keep tightening the bracket after the first near balance.
        let mut refine = false;
        for count in 1..=100 {
            let r = residual(next);
            if env_flag!("B1_MOM_DEBUG") {
                eprintln!("  trial {next} force {} r {r}", force(next));
            }
            let error = r.abs();
            if error < best.0 {
                best = (error, next);
            }
            let width = hi - lo;
            if width < 0.01 {
                break;
            }
            if error < 0.001 {
                if width < 0.02 || count > 70 {
                    break;
                }
                refine = true;
            }
            if r > 0.0 {
                hi = next;
                r_hi = r;
            } else {
                lo = next;
                r_lo = r;
            }
            let mid = (hi + lo) * 0.5;
            if error <= 0.5 && count <= 20 {
                next = hi - (hi - lo) * (r_hi / (r_hi - r_lo));
                if next <= lo || next >= hi {
                    next = mid;
                }
                if refine {
                    next = (next + mid) * 0.5;
                }
            } else {
                next = if refine { (mid + lo) * 0.5 } else { mid };
            }
        }
        stages[trial] = best.1;
        known = point(trial, best.1);
    }
    Ok(MomentumProfile {
        stages,
        downstream_face_controls,
    })
}

fn pier_drag_table(
    tables_enabled: bool,
    exact: bool,
    build: impl FnOnce() -> Result<super::table::PierTable>,
) -> Result<Option<super::table::PierTable>> {
    (tables_enabled && !exact).then(build).transpose()
}

#[cfg(test)]
mod tests {
    use super::{PreparedSection, Section, hydraulic_reference, prismatic_weight_force};
    use crate::ElevationGrid;

    #[test]
    fn hydraulic_reference_uses_open_main_channel_depth() {
        let section = Section {
            id: String::new(),
            reach: [String::new(), String::new()],
            rs: String::new(),
            points: vec![[0.0, 12.0], [0.0, 10.0], [10.0, 10.0], [10.0, 12.0]],
            manning: vec![[0.0, 0.03]],
            banks: [0.0, 10.0],
            flow_slices: [0; 3],
            levees: [None; 2],
            grid: ElevationGrid {
                start: 10.0,
                increment: 1.0,
                count: 3,
            },
            lengths: [1.0; 3],
            ineffective: Vec::new(),
            obstructions: Vec::new(),
            unsupported: Vec::new(),
            manning_irregular: None,
            pilot: None,
            inline_auxiliary: false,
            lid: None,
            walls_above_both_ends: false,
        };
        let prepared = PreparedSection::new(&section).unwrap();
        assert_eq!(hydraulic_reference(&section, &prepared, 11.0), 10.0);

        let triangle = Section {
            points: vec![[0.0, 11.0], [5.0, 10.0], [10.0, 11.0]],
            ..section
        };
        let prepared = PreparedSection::new(&triangle).unwrap();
        assert_eq!(hydraulic_reference(&triangle, &prepared, 11.0), 10.5);
    }

    #[test]
    fn upstream_pier_drag_uses_table_only_in_table_mode() -> anyhow::Result<()> {
        use super::{super::table::PierTable, pier_drag_table};
        for (enabled, exact) in [(false, false), (true, true), (true, false)] {
            let mut built = false;
            let table = pier_drag_table(enabled, exact, || {
                built = true;
                Ok(PierTable {
                    z: vec![0.0, 2.0],
                    area: vec![0.0, 4.0],
                })
            })?;
            assert_eq!(built, enabled && !exact);
            assert_eq!(table.map(|table| table.area_at(1.0)), built.then_some(2.0));
        }
        Ok(())
    }

    #[test]
    fn prismatic_weight_follows_the_signed_bed_rise() {
        assert_eq!(prismatic_weight_force(40.0, 20.0, 1.5), 45.0);
        assert_eq!(prismatic_weight_force(40.0, 20.0, -1.5), -45.0);
        assert_eq!(prismatic_weight_force(40.0, 20.0, 0.0), 0.0);
    }
}
