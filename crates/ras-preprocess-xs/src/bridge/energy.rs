use anyhow::{Result, bail, ensure};

const TWICE_GRAVITY: f32 = 64.348;
const MANNING_US: f32 = f32::from_bits(0x3fbe32a0);

/// Friction law for a step in a US customary 7.0.2 bridge profile.
#[derive(Clone, Copy, Debug)]
pub enum Friction {
    Automatic,
    AverageConveyance,
    AverageSlope,
    GeometricMean,
    HarmonicMean,
    AverageSubsectionProperties,
}

#[derive(Clone, Copy, Debug)]
pub struct ReachLoss {
    pub lengths: [f32; 3],
    pub contraction: f32,
    pub expansion: f32,
    pub friction: Friction,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct HydraulicPoint {
    pub(super) stage: f32,
    pub(super) flow: f32,
    area: [f32; 3],
    perimeter: [f32; 3],
    roughness: [f32; 3],
    conveyance_by_zone: [f32; 3],
    conveyance: f32,
    alpha: f32,
    pub(super) velocity_head: f32,
    /// Mean velocity.
    velocity: f32,
    /// Total top width (0 when unknown).
    width: f32,
    /// the native routine result word 4: Q for an exactly computed record,
    /// (Q K) / K for a table-mode record.
    flow_word: f32,
}

impl HydraulicPoint {
    pub(super) fn from_section(row: [f32; 23], stage: f32, flow: f32) -> Result<Self> {
        let area = [row[1], row[2], row[3]];
        let conveyance_by_zone = [row[7], row[8], row[9]];
        let total_area: f32 = area.into_iter().sum();
        let conveyance: f32 = conveyance_by_zone.into_iter().sum();
        ensure!(
            total_area > 0.0 && conveyance > 0.0,
            "dry bridge section at stage {stage}"
        );
        let velocity = flow / total_area;
        Ok(Self {
            stage,
            flow,
            area,
            perimeter: [row[10], row[11], row[12]],
            roughness: [row[13], row[14], row[15]],
            conveyance_by_zone,
            conveyance,
            alpha: row[20],
            velocity_head: ((velocity * velocity) * row[20]) / TWICE_GRAVITY,
            velocity,
            width: row[16],
            flow_word: flow,
        })
    }

    /// Table-path point: totals are (channel + left) + right,
    /// alpha from the double-precision cubes, and V = ((Q K) / K) / A.
    pub(super) fn from_table(
        area: [f32; 3],
        conveyance_by_zone: [f32; 3],
        width: f32,
        stage: f32,
        flow: f32,
    ) -> Result<Self> {
        let total_area = (area[1] + area[0]) + area[2];
        let conveyance = (conveyance_by_zone[1] + conveyance_by_zone[0]) + conveyance_by_zone[2];
        ensure!(
            total_area > 0.0 && conveyance > 0.0,
            "dry bridge section at stage {stage}"
        );
        let cube = |v: f32| {
            let x = f64::from(v);
            x.powi(3) as f32
        };
        let mut s3 = 0.0f32;
        for zone in 0..3 {
            if area[zone] > 0.0 {
                s3 += cube(conveyance_by_zone[zone]) / (area[zone] * area[zone]);
            }
        }
        let alpha = ((total_area * total_area) * s3) / cube(conveyance);
        let q = (flow * conveyance) / conveyance;
        let velocity = q / total_area;
        Ok(Self {
            stage,
            flow,
            area,
            perimeter: [0.0; 3],
            roughness: [0.0; 3],
            conveyance_by_zone,
            conveyance,
            alpha,
            velocity_head: ((velocity * velocity) * alpha) / TWICE_GRAVITY,
            velocity,
            width,
            flow_word: q,
        })
    }

    pub(super) fn total_area(self) -> f32 {
        self.area.into_iter().sum()
    }

    pub(super) fn conveyance(self) -> f32 {
        self.conveyance
    }

    pub(super) fn wspro_beta(self) -> f32 {
        let mut weighted = 0.0;
        for zone in [1, 0, 2] {
            if self.area[zone] > 0.0 {
                let k = self.conveyance_by_zone[zone];
                weighted += (k * k) / self.area[zone];
            }
        }
        (self.total_area() * weighted) / (self.conveyance * self.conveyance)
    }

    pub(super) fn alpha(self) -> f32 {
        self.alpha
    }

    /// Sum of the subsection discharges (the native routine result word 4), the
    /// discharge of the critical guard's the native routine.
    pub(super) fn flow_sum(self) -> f32 {
        if env_flag!("B1_GUARD_FLOW_WORD") {
            return self.flow_word;
        }
        (self.zone_flow(1, 1) + self.zone_flow(0, 1)) + self.zone_flow(2, 1)
    }

    /// The record as an exactly computed one: word 4 is Q.
    pub(super) fn with_exact_flow_word(mut self) -> Self {
        self.flow_word = self.flow;
        self
    }

    /// Make velocity and velocity head consistent with the accepted discharge.
    pub(super) fn with_exact_discharge(mut self) -> Self {
        if self.flow_word != self.flow {
            let area = (self.area[1] + self.area[0]) + self.area[2];
            self.velocity = self.flow / area;
            self.velocity_head = ((self.velocity * self.velocity) * self.alpha) / TWICE_GRAVITY;
        }
        self.with_exact_flow_word()
    }

    /// Froude number V / sqrt(g A / T) (the round-4 reading).
    pub(super) fn froude_simple(self) -> f32 {
        let area = self.total_area();
        if !(self.width > 0.0) || !(area > 0.0) {
            return 0.0;
        }
        (self.flow / area) / (32.174 * (area / self.width)).sqrt()
    }

    /// Native Froude number. At or above the lid activation threshold the
    /// lidded form `sqrt(max(alpha, 1)) * V / sqrt(g * d)` applies; when the
    /// lidded depth or velocity check fails, native retains the saved Froude
    /// value instead of recomputing ordinary-channel Froude. Returns
    /// `(froude, valid)` where `valid` indicates whether the saved Froude
    /// value should be updated.
    pub(super) fn froude_native(
        self,
        lid: Option<(f32, f32, f32)>,
        saved_froude: f32,
    ) -> (f32, bool) {
        const G: f32 = 32.174;
        if let Some((lid_threshold, reference, ground)) = lid
            && self.stage >= lid_threshold
        {
            let mut d = self.stage - reference;
            if d <= 1.0e-4 {
                d = self.stage - ground;
            }
            if d < 0.0 || d > 1e38 || self.velocity > 1e38 {
                return (saved_froude, false);
            }
            let fr = (crate::power::powf(self.alpha.max(1.0), 0.5) * self.velocity)
                / crate::power::powf(d * G, 0.5);
            return (fr, true);
        }
        (self.froude_ordinary(), true)
    }

    fn froude_ordinary(self) -> f32 {
        const G: f32 = 32.174;
        let area = self.total_area();
        if !(area > 0.0) || area >= 1e38 {
            return 0.0;
        }
        let cube = {
            let x = f64::from(area);
            ((x * x) * x) as f32
        };
        let q = self.flow;
        crate::power::powf((((q * q) * self.alpha) * self.width) / (cube * G), 0.5)
    }

    /// (A, T, alpha, V) for diagnostics.
    pub(super) fn parts(self) -> [f32; 4] {
        [self.total_area(), self.width, self.alpha, self.velocity]
    }

    pub(super) fn energy(self) -> f32 {
        self.stage + self.velocity_head
    }

    /// Subdivision discharge from the conveyance split.
    pub(super) fn zone_flow(self, zone: usize, order: u8) -> f32 {
        let k = self.conveyance_by_zone[zone];
        match order {
            0 => self.flow * (k / self.conveyance),
            1 => (self.flow * k) / self.conveyance,
            _ => (self.flow / self.conveyance) * k,
        }
    }

    /// Rank interval solutions by the velocity-head change in a common
    /// flowing subsection when one is available.
    pub(super) fn interval_velocity_head_delta(self, trial: Self, order: u8) -> f32 {
        let velocity = |point: Self, zone: usize| {
            let area = point.area[zone];
            let flow = point.zone_flow(zone, order);
            (area > 0.0 && flow > 0.0)
                .then(|| flow / area)
                .filter(|&speed| speed < 3.0e38)
        };
        let paired = |zone| velocity(self, zone).zip(velocity(trial, zone));
        let (known, trial) = if let Some(channel) = paired(1) {
            channel
        } else if velocity(trial, 1).is_none()
            && velocity(trial, 0).is_some()
            && velocity(trial, 2).is_some()
        {
            (self.velocity, trial.velocity)
        } else {
            paired(0)
                .or_else(|| paired(2))
                .unwrap_or((self.velocity, trial.velocity))
        };
        (square(known) / TWICE_GRAVITY - square(trial) / TWICE_GRAVITY).abs()
    }

    fn radius(self, zone: usize) -> f32 {
        if self.perimeter[zone] > 0.0 {
            self.area[zone] / self.perimeter[zone]
        } else {
            0.0
        }
    }
}

fn square(value: f32) -> f32 {
    value * value
}

impl ReachLoss {
    fn effective_length(self, a: HydraulicPoint, b: HydraulicPoint, rule: TrialRule) -> f32 {
        let (a, b) = if rule.length_known_first {
            (b, a)
        } else {
            (a, b)
        };
        let mut weighted = 0.0;
        for (zone, length) in self.lengths.into_iter().enumerate() {
            weighted += a.zone_flow(zone, rule.zone_flow) * length;
            weighted += b.zone_flow(zone, rule.zone_flow) * length;
        }
        let length = weighted / (a.flow_word + b.flow_word);
        if length.is_nan() {
            self.lengths[1]
        } else {
            length
        }
    }

    /// Friction head and the friction slope Sf of one trial.
    fn friction_parts(
        self,
        a: HydraulicPoint,
        b: HydraulicPoint,
        upstream: bool,
        rule: TrialRule,
    ) -> (f32, f32) {
        if matches!(self.friction, Friction::AverageSubsectionProperties) {
            let mut equivalent_conveyance = 0.0;
            for (zone, length) in self.lengths.into_iter().enumerate() {
                let qa = a.zone_flow(zone, rule.zone_flow);
                let qb = b.zone_flow(zone, rule.zone_flow);
                if qa <= 0.0 && qb <= 0.0 {
                    continue;
                }
                let average_radius = (a.radius(zone) + b.radius(zone)) / 2.0;
                let average_area = (a.area[zone] + b.area[zone]) / 2.0;
                let n = (b.roughness[zone] * qb + a.roughness[zone] * qa) / (qa + qb);
                equivalent_conveyance += (average_radius.powf(2.0 / 3.0)
                    * ((MANNING_US / n) * average_area))
                    / length.sqrt();
            }
            let head = square(((a.flow + b.flow) / 2.0) / equivalent_conveyance);
            return (head, head);
        }

        // the native friction slope:
        // side a is the known record and side b the trial record, and each
        // reads its own the native routine word 4 and word 16 (K). Word 4 is Q for an
        // exactly computed record and (Q K) / K for a table-mode record
        // (`beaver-slope-2` call 234: 1631.36841 for 1631.36853).
        let (known, trial) = if upstream { (b, a) } else { (a, b) };
        let (qa, qb) = if env_flag!("B1_SF_PLAIN") {
            (known.flow, trial.flow)
        } else if env_flag!("B1_SF_KNOWN_Q") {
            (known.flow, trial.flow_word)
        } else {
            (known.flow_word, trial.flow_word)
        };
        let (ka, kb) = (known.conveyance, trial.conveyance);
        let sa = square(qa / ka);
        let sb = square(qb / kb);
        // Mode 0: S_b <= S_a gives mode 4 with the direction flag set (the
        // upstream march), else mode 3; S_b > S_a gives mode 2.
        let method = match self.friction {
            Friction::Automatic if sb > sa => Friction::AverageSlope,
            Friction::Automatic if upstream => Friction::HarmonicMean,
            Friction::Automatic => Friction::GeometricMean,
            method => method,
        };
        let slope = match method {
            Friction::AverageConveyance => square((qa + qb) / (ka + kb)),
            Friction::AverageSlope => (sa + sb) / 2.0,
            // The CRT pow with exponent 0.5, not sqrt.
            Friction::GeometricMean if !env_flag!("B1_SF_SQRT") => crate::power::powf(sa * sb, 0.5),
            Friction::GeometricMean => (sa * sb).sqrt(),
            Friction::HarmonicMean => ((2.0 * sa) * sb) / (sa + sb),
            Friction::Automatic | Friction::AverageSubsectionProperties => unreachable!(),
        };
        (self.effective_length(a, b, rule) * slope, slope)
    }

    pub(super) fn computed_stage(
        self,
        known: HydraulicPoint,
        trial: HydraulicPoint,
        upstream: bool,
        rule: TrialRule,
    ) -> f32 {
        self.computed_and_loss(known, trial, upstream, rule).0
    }

    /// Computed stage and the trial's total head loss HL.
    pub(super) fn computed_and_loss(
        self,
        known: HydraulicPoint,
        trial: HydraulicPoint,
        upstream: bool,
        rule: TrialRule,
    ) -> (f32, f32) {
        let (stage, loss, _) = self.computed_loss_slope(known, trial, upstream, rule);
        (stage, loss)
    }

    /// Computed stage, head loss HL and friction slope Sf of one trial.
    pub(super) fn computed_loss_slope(
        self,
        known: HydraulicPoint,
        trial: HydraulicPoint,
        upstream: bool,
        rule: TrialRule,
    ) -> (f32, f32, f32) {
        let (a, b) = if upstream {
            (trial, known)
        } else {
            (known, trial)
        };
        let coefficient = if a.velocity_head <= b.velocity_head {
            self.contraction
        } else {
            self.expansion
        };
        let transition = (a.velocity_head - b.velocity_head).abs() * coefficient;
        let (friction, slope) = self.friction_parts(a, b, upstream, rule);
        let loss = friction + transition;
        let stage = if rule.energy_grouped {
            known.stage + (known.velocity_head - trial.velocity_head)
        } else {
            known.energy() - trial.velocity_head
        };
        (
            if upstream { stage + loss } else { stage - loss },
            loss,
            slope,
        )
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Step {
    pub(super) point: HydraulicPoint,
    pub(super) residual: f32,
    pub(super) iterations: usize,
    /// The loss record's converged flag.
    pub(super) converged: bool,
    /// The first trial stage after the initial rule.
    pub(super) first: f32,
    /// Friction slope of the last evaluated trial (the static that seeds the
    /// next step's projection).
    pub(super) slope: f32,
}

/// The initial state of one step's critical guard: the unknown section's
/// critical record (the start-of-call the native routine on the real record) and the
/// Froude latch.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct StepInit {
    pub(super) critical: Option<(f32, f32)>,
}

/// Readings of the native trial-update rule that the specification leaves
/// open. `TrialRule::B1` is the reading used for the B1 comparisons.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrialRule {
    /// First trial projects the known depth onto the trial section; otherwise
    /// it starts at the known stage.
    pub project_depth: bool,
    /// Accept the computed (rather than assumed) stage at convergence.
    pub take_computed: bool,
    /// Secant window anchored on the previous (rather than current) trial.
    pub window_previous: bool,
    /// Limit the second trial to 0.7 x min(|e|, 5, 0.2 x depth) (Section 1.3);
    /// otherwise use assumed + 0.7 x error as in the HEC manual.
    pub limit_second: bool,
    /// Skip the secant when the error change is below this value (the
    /// manual's 0.01). Zero disables the guard.
    pub secant_delta: f32,
    /// Weight on the computed stage in the non-secant update.
    pub blend: f32,
    /// Convergence tolerance on |computed - assumed|.
    pub tolerance: f32,
    /// Require |error| strictly below the tolerance.
    pub strict: bool,
    /// Subdivision discharge: 0 = Q x (k/K), 1 = (Q x k)/K, 2 = (Q/K) x k.
    pub zone_flow: u8,
    /// Accumulate the weighted length with the known section first.
    pub length_known_first: bool,
    /// Form WS_K + (hv_K - hv_U) instead of (WS_K + hv_K) - hv_U.
    pub energy_grouped: bool,
    /// Native stop test: tolerance min(tol, |HL|) in the first half
    /// of the trials, then one confirmation trial at the computed stage
    /// that also needs EG_K <= EG_U.
    pub native_stop: bool,
    /// The first update limits the step by 0.2 x the known section's depth
    /// otherwise the trial depth.
    pub known_depth: bool,
    /// Native update: secant only when
    /// 0.01 < |(e_prev - WC) + WA| < 10, else 0.3 WA + 0.7 WC; the secant is
    /// clamped to the window around the previous trial; the below-bed and
    /// late-iteration rules.
    pub native_update: bool,
    /// the native Froude number
    /// in the guard; otherwise V / sqrt(g A / T).
    pub native_froude: bool,
    /// The late-iteration branch.
    pub late_branch: bool,
    /// Bisection on the flag-B bounds (words 8 and 9) instead of the
    /// always-updated bracket.
    pub flag_b_bisect: bool,
    /// The initial rule: caps, the Froude latch and
    /// 1.05 x critical depth on a valid critical record.
    pub native_init: bool,
}

impl TrialRule {
    pub const B1: Self = Self {
        project_depth: true,
        take_computed: true,
        window_previous: true,
        limit_second: true,
        secant_delta: 0.0,
        blend: 0.7,
        tolerance: 0.01,
        strict: false,
        zone_flow: 1,
        length_known_first: false,
        energy_grouped: false,
        native_stop: true,
        known_depth: true,
        native_update: true,
        native_froude: true,
        late_branch: true,
        flag_b_bisect: true,
        native_init: true,
    };

    /// Parse comma-separated `key=value` overrides of `B1`.
    pub fn parse(text: &str) -> Result<Self> {
        let mut rule = Self::B1;
        for item in text.split(',').filter(|s| !s.is_empty()) {
            let (key, value) = item.split_once('=').unwrap_or((item, "true"));
            let flag = || -> Result<bool> {
                Ok(match value {
                    "1" | "true" => true,
                    "0" | "false" => false,
                    _ => bail!("bad flag {item}"),
                })
            };
            match key {
                "project" => rule.project_depth = flag()?,
                "computed" => rule.take_computed = flag()?,
                "previous" => rule.window_previous = flag()?,
                "limit" => rule.limit_second = flag()?,
                "delta" => rule.secant_delta = value.parse()?,
                "blend" => rule.blend = value.parse()?,
                "tol" => rule.tolerance = value.parse()?,
                "strict" => rule.strict = flag()?,
                "zq" => rule.zone_flow = value.parse()?,
                "kfirst" => rule.length_known_first = flag()?,
                "egroup" => rule.energy_grouped = flag()?,
                "native" => rule.native_stop = flag()?,
                "kdepth" => rule.known_depth = flag()?,
                "nupdate" => rule.native_update = flag()?,
                "nfroude" => rule.native_froude = flag()?,
                "late" => rule.late_branch = flag()?,
                "bisect8" => rule.flag_b_bisect = flag()?,
                "ninit" => rule.native_init = flag()?,
                _ => bail!("unknown trial-rule key {key}"),
            }
        }
        Ok(rule)
    }
}

/// The unknown section of one standard step.
pub(super) trait StepSection {
    fn at(&mut self, stage: f32) -> Result<HydraulicPoint>;
    /// the native routine of the section at a discharge for the critical guard:
    /// (stage, depth), or `None` when no valid critical stage exists.
    fn critical(&mut self, _flow: f32) -> Option<(f32, f32)> {
        None
    }
    /// Apply the critical guard after every trial update.
    fn guarded(&self) -> bool {
        false
    }
    /// The native Froude number at a trial point, plus whether it updates the
    /// saved Froude state (false on invalid lidded depth/velocity fallback).
    fn froude(&self, point: HydraulicPoint, saved_froude: f32) -> (f32, bool) {
        point.froude_native(None, saved_froude)
    }
    /// Whether `stage` is in the open-channel flow regime (below the lid
    /// activation threshold on lidded bridge faces).
    fn is_open_channel(&self, _stage: f32) -> bool {
        true
    }
}

impl<F: FnMut(f32) -> Result<HydraulicPoint>> StepSection for F {
    fn at(&mut self, stage: f32) -> Result<HydraulicPoint> {
        self(stage)
    }
}

const CRITICAL_RESTART_LIMIT: u32 = 6;

/// State of the critical guard for one step
/// Subcritical regime only: the bridge steps march upstream.
struct Guard {
    /// Critical record C of the unknown section: (z_c, depth_c).
    critical: Option<(f32, f32)>,
    /// Froude latch (trial word 0xb) and its stage (word 5).
    latch: Option<f32>,
    /// Restart counter r.
    restarts: u32,
    /// Power counter c.
    power: i32,
    /// Trial word 0xc: forces the blend in the next update.
    blend: bool,
    /// the native Froude number instead of V / sqrt(g A / T).
    native_froude: bool,
    /// Saved Froude value retained when a lidded trial fails depth/velocity checks.
    saved_froude: f32,
}

impl Guard {
    fn froude(&mut self, section: &dyn StepSection, trial: HydraulicPoint) -> f32 {
        if self.native_froude {
            let (fr, valid) = section.froude(trial, self.saved_froude);
            if valid {
                self.saved_froude = fr;
            }
            fr
        } else {
            trial.froude_simple()
        }
    }

    fn fallback_stage(&self, best_stage: Option<f32>, excessive_residual: bool) -> Option<f32> {
        let (stage, _) = self.critical?;
        (self.restarts >= CRITICAL_RESTART_LIMIT
            || best_stage.is_none_or(|best| best < stage)
            || excessive_residual)
            .then_some(stage)
    }

    /// Not converged: returns the guarded WA_next.
    fn update(
        &mut self,
        section: &mut dyn StepSection,
        next: f32,
        assumed: f32,
        trial: HydraulicPoint,
        bed: f32,
    ) -> f32 {
        let mut next = next;
        match self.critical {
            None => {
                let fr = self.froude(section, trial);
                let v = if fr < 0.85 {
                    self.latch
                } else {
                    let v = self.latch.map_or(assumed, |l| l.max(assumed));
                    self.latch = Some(v);
                    Some(v)
                };
                if v.is_some_and(|v| next <= v) || fr >= 0.93 || next <= bed {
                    self.critical = section.critical(trial.flow_sum());
                }
                if let Some((zc, _)) = self.critical
                    && next < zc
                {
                    next = zc;
                }
            }
            Some((zc, depth)) if next <= zc => {
                let r0 = self.restarts;
                self.restarts += 1;
                next = zc;
                if r0 == 2 {
                    next = zc + 0.2 * depth;
                    self.blend = true;
                } else if r0 == 3 {
                    // The third critical-depth restart also sets the forced-blend flag;
                    // the subsequent trial still enters the bracket/late-iteration check.
                    next = zc + 0.4 * depth;
                    self.blend = true;
                }
            }
            Some(_) => {}
        }
        next
    }

    /// Converged at WA with WC: returns a restart stage, or `None` to keep it.
    fn converged(
        &mut self,
        section: &mut dyn StepSection,
        assumed: f32,
        computed: f32,
        trial: HydraulicPoint,
        tol: f32,
    ) -> Option<f32> {
        self.power += 1;
        if self.critical.is_none() {
            if self.froude(section, trial) < 0.9 {
                return None;
            }
            self.critical = section.critical(trial.flow_sum());
        }
        let (zc, _) = self.critical?;
        (assumed < zc || computed < zc).then(|| zc + 3.0f32.powi(self.power - 1) * tol)
    }
}

/// The initial rule, steps 2 to 6, from
/// the projected or carried trial `t`. Returns the first trial.
fn initial_trial(
    t: f32,
    known: HydraulicPoint,
    lowest_ground: f32,
    bed: f32,
    guard: &mut Guard,
    section: &mut dyn StepSection,
) -> Result<f32> {
    let mut t = t;
    let q = known.flow;
    let hv = known.velocity_head;
    let mut d = super::critical::minimum_depth(q);
    if hv < 0.1 {
        d *= 1000.0;
    } else if hv < 1.0 {
        d *= 100.0;
    }
    if 10.0 * d + bed < t {
        t = d * 10.0 + bed;
    }
    let mut d2 = super::critical::minimum_depth(q);
    if hv > 1.0 {
        d2 /= 3.0;
    }
    if t < d2 / 10.0 + bed {
        t = bed + d2 / 10.0;
    }
    // Subcritical regime.
    if guard.critical.is_none() {
        let point = section.at(t)?;
        let fr = guard.froude(section, point);
        if fr >= 1.5 {
            guard.critical = section.critical(point.flow_sum());
        } else if fr >= 1.0 {
            guard.latch = Some(t);
        }
    }
    if let Some((_, depth)) = guard.critical {
        let u = 1.05 * depth + lowest_ground;
        if t < u {
            t = u;
        }
    }
    Ok(t)
}

/// the native maximum-difference tolerance (the first word of its tolerance
/// argument; 0.3, 0.5, 0.01, 0.3 on the fixtures).
const MAX_DIFFERENCE: f32 = 0.3;

/// Single upstream standard-step candidate (Section 1.3 of the bridge
/// specification). `base` is the trial section's lowest bed elevation and
/// `floor` its critical stage (unused by guarded sections, which apply the
/// critical guard instead). `trace` receives (assumed, computed) pairs.
#[allow(clippy::too_many_arguments)]
pub(super) fn upstream_step(
    known: HydraulicPoint,
    known_invert: f32,
    loss: ReachLoss,
    base: f32,
    floor: f32,
    ceiling: f32,
    max_iterations: usize,
    rule: TrialRule,
    critical: Option<f32>,
    first: Option<f32>,
    bed: Option<f32>,
    init: StepInit,
    mut trace: Option<&mut Vec<[f32; 3]>>,
    section: &mut dyn StepSection,
) -> Result<Step> {
    let window_bed = bed.unwrap_or(base);
    let guarded = section.guarded();
    let mut guard = Guard {
        critical: init.critical,
        latch: None,
        restarts: 0,
        power: 0,
        blend: false,
        native_froude: rule.native_froude,
        saved_froude: 0.0,
    };
    let native_init = guarded && rule.native_init;
    // With the guard, the critical stage is not a floor of the trials.
    let floor = if guarded { f32::MIN } else { floor };
    ensure!(floor < ceiling, "empty standard-step interval");
    let start = match first {
        Some(stage) => stage,
        None if rule.project_depth && native_init => {
            known.stage.max(base + (known.stage - known_invert))
        }
        None if rule.project_depth => base + (known.stage - known_invert),
        None => known.stage,
    };
    let start = if native_init {
        initial_trial(start, known, base, window_bed, &mut guard, section)?
    } else {
        start
    };
    let mut stage = if first.is_some() || native_init {
        start
    } else {
        start.clamp(floor, ceiling)
    };
    let first_trial = stage;
    let mut previous_stage = first_trial;
    // Confirmation, critical-depth retries after convergence, and the late
    // energy adjustment advance the stage without recording a secant residual.
    let mut previous_error = 0.0;
    let mut low: Option<f32> = None;
    let mut high: Option<f32> = None;
    let mut best = None::<Step>;
    // Native stop-test state.
    let mut pending = false;
    let mut upper = f32::MAX;
    let mut lower = f32::MIN;
    let mut best_computed: Option<(f32, f32)> = None;
    let mut last_slope = 0.0f32;
    // The native standard-step driver evaluates trial 0 plus `max_iterations`
    // updates (`0..=max_iterations`, i.e., 21 trials when `max_iterations == 20`).
    let trial_limit = if rule.native_stop {
        max_iterations + 1
    } else {
        max_iterations
    };
    for iteration in 0..trial_limit {
        let trial = section.at(stage)?;
        let (computed, head_loss, slope) = loss.computed_loss_slope(known, trial, true, rule);
        last_slope = slope;
        if let Some(trace) = trace.as_deref_mut() {
            trace.push([stage, computed, head_loss]);
        }
        let error = computed - stage;
        ensure!(
            error.is_finite(),
            "non-finite standard-step residual at {stage}"
        );
        let residual = error.abs();
        let result = Step {
            point: trial,
            residual,
            iterations: iteration + 1,
            converged: true,
            first: first_trial,
            slope,
        };
        if rule.native_stop {
            let tol = rule.tolerance;
            // Flag B: a valid critical record and WA at or above it; without
            // one (guarded steps), open-channel regime and Fr < 0.85.
            let flag_b = if guarded {
                match guard.critical {
                    Some((zc, _)) => stage >= zc,
                    None => section.is_open_channel(stage) && guard.froude(section, trial) < 0.85,
                }
            } else {
                critical.is_some_and(|c| stage >= c)
            };
            if flag_b {
                if computed < stage {
                    upper = upper.min(stage);
                } else {
                    lower = lower.max(stage);
                }
            }
            if best_computed.is_none_or(|(a, _)| residual < a)
                && window_bed < computed
                && known.energy() <= tol / 2.0 + trial.energy()
                && !pending
            {
                best_computed = Some((residual, computed));
            }
            let tau = if iteration < max_iterations / 2 && head_loss.abs() <= tol {
                head_loss.abs()
            } else {
                tol
            };
            let mut confirm = false;
            let mut done = false;
            if !pending {
                if residual < tau {
                    pending = true;
                    if lower <= computed && computed <= upper {
                        confirm = true;
                    } else {
                        done = true;
                    }
                }
            } else if residual < tau && known.energy() <= trial.energy() {
                done = true;
            } else {
                pending = false;
            }
            if done {
                if guarded
                    && let Some(restart) = guard.converged(section, stage, computed, trial, tol)
                {
                    // The guard clears convergence; the pending flag stays.
                    previous_stage = stage;
                    if !rule.native_update {
                        previous_error = error;
                    }
                    stage = restart;
                    continue;
                }
                return Ok(result);
            }
            if confirm {
                previous_stage = stage;
                if !rule.native_update {
                    previous_error = error;
                }
                if error > 0.0 {
                    low = Some(low.map_or(stage, |bound| bound.max(stage)));
                } else {
                    high = Some(high.map_or(stage, |bound| bound.min(stage)));
                }
                stage = if guarded {
                    guard.update(section, computed, stage, trial, window_bed)
                } else {
                    computed
                };
                if guard.restarts >= CRITICAL_RESTART_LIMIT {
                    break;
                }
                continue;
            }
        }
        if best.is_none_or(|candidate| residual < candidate.residual) {
            best = Some(result);
        }
        let converged = !rule.native_stop
            && if rule.strict {
                residual < rule.tolerance
            } else {
                residual <= rule.tolerance
            };
        if converged {
            if rule.take_computed && computed != stage {
                let point = section.at(computed.clamp(floor, ceiling))?;
                return Ok(Step { point, ..result });
            }
            return Ok(result);
        }
        if error > 0.0 {
            low = Some(low.map_or(stage, |bound| bound.max(stage)));
        } else {
            high = Some(high.map_or(stage, |bound| bound.min(stage)));
        }
        let bracket = low.zip(high).filter(|(lo, hi)| lo < hi);
        let blended = rule.blend * computed + (1.0 - rule.blend) * stage;
        let next = if rule.native_update {
            let (s, candidate) = if iteration == 0 {
                let s0 = if rule.limit_second {
                    let depth = if rule.known_depth {
                        known.stage - known_invert
                    } else {
                        stage - base
                    };
                    stage + (0.7 * residual.min(5.0).min(0.2 * depth)).copysign(error)
                } else {
                    stage + 0.7 * error
                };
                (s0, true)
            } else {
                let forced = guard.blend;
                // Words 8 and 9: the flag-B bounds.
                let words = (lower > -1e38 && upper < 1e38).then_some((lower, upper));
                let (s_next, is_candidate) = native_next(NativeTrial {
                    assumed: stage,
                    computed,
                    prior: previous_stage,
                    prior_error: previous_error,
                    bed: window_bed,
                    bracket: if rule.flag_b_bisect { words } else { bracket },
                    iteration,
                    max_iterations,
                    tol: rule.tolerance,
                    energy_violated: trial.energy() < known.energy(),
                    forced_blend: forced,
                });
                // Native leaves the forced-blend flag live across the late
                // quarter-tolerance early return and clears it on the normal
                // candidate path.
                if is_candidate {
                    guard.blend = false;
                    previous_error = error;
                }
                (s_next, is_candidate)
            };
            let best_abs = best_computed.map_or(f32::MAX, |(a, _)| a);
            if candidate && rule.late_branch {
                // Late-iteration candidate selection uses the existing flag-B
                // bounds (searching critical depth inside the one-sided lower
                // branch), with the ordinary Froude guard running afterward in
                // `guard.update`.
                let closed = !(lower <= -1e38 || upper >= 1e38);
                if !closed {
                    if residual <= 4.0 * best_abs && iteration < max_iterations / 2 {
                        s
                    } else if lower < -1e38 {
                        let zc = if guarded {
                            if guard.critical.is_none() {
                                guard.critical = section.critical(trial.flow_sum());
                            }
                            guard.critical.map(|c| c.0)
                        } else {
                            critical
                        };
                        match zc {
                            Some(zc) => (s.min(upper) + zc) * 0.5,
                            None => s,
                        }
                    } else {
                        s + (s.max(lower) - window_bed).min(1.0) * 0.1
                    }
                } else if lower < s && s < upper {
                    s
                } else {
                    (upper + lower) * 0.5
                }
            } else {
                s
            }
        } else if iteration == 0 {
            if rule.limit_second {
                let depth = if rule.known_depth {
                    known.stage - known_invert
                } else {
                    stage - base
                };
                stage + (0.7 * residual.min(5.0).min(0.2 * depth)).copysign(error)
            } else {
                stage + 0.7 * error
            }
        } else if let Some((lo, hi)) = bracket
            && iteration > max_iterations / 2
            && iteration % 2 == 0
        {
            (lo + hi) * 0.5
        } else if (previous_error - error).abs() < rule.secant_delta {
            blended
        } else {
            let secant = previous_stage
                - previous_error * (previous_stage - stage) / (previous_error - error);
            let anchor = if rule.window_previous {
                previous_stage
            } else {
                stage
            };
            let depth = anchor - base;
            if (depth * 0.5 + base..=depth * 1.5 + base).contains(&secant) {
                secant
            } else {
                blended
            }
        };
        previous_stage = stage;
        if !rule.native_update || iteration == 0 {
            previous_error = error;
        }
        let next = if guarded {
            guard.update(section, next, stage, trial, window_bed)
        } else {
            next
        };
        if guard.restarts >= CRITICAL_RESTART_LIMIT {
            break;
        }
        let next = next.clamp(floor, ceiling);
        if next == stage && !guarded {
            break;
        }
        stage = next;
    }
    // Exhausting the critical-depth restarts selects critical depth. An
    // ordinary iteration-limit exit can still use the best computed stage.
    let best_abs = best_computed.map_or(f32::MAX, |(a, _)| a);
    if guarded
        && let Some(zc) = guard.fallback_stage(
            best_computed.map(|(_, stage)| stage),
            !env_flag!("B1_NO_MAX_DIFFERENCE") && best_abs > MAX_DIFFERENCE,
        )
    {
        let point = section.at(zc)?;
        let best = best.expect("at least one iteration");
        return Ok(Step {
            point,
            converged: false,
            slope: last_slope,
            ..best
        });
    }
    if rule.native_stop
        && let Some((_, stage)) = best_computed
    {
        // Unconverged: native returns the best computed stage seen.
        let point = section.at(stage.clamp(floor, ceiling))?;
        let best = best.expect("at least one iteration");
        return Ok(Step {
            point,
            converged: false,
            slope: last_slope,
            ..best
        });
    }
    let best = best.expect("at least one iteration");
    if best.point.stage == floor && loss.computed_stage(known, best.point, true, rule) <= floor {
        return Ok(Step {
            converged: false,
            ..best
        });
    }
    bail!(
        "standard step did not converge after {} trials; stage {}, residual {}",
        max_iterations,
        best.point.stage,
        best.residual,
    )
}

#[derive(Clone, Copy)]
struct NativeTrial {
    assumed: f32,
    computed: f32,
    prior: f32,
    prior_error: f32,
    bed: f32,
    bracket: Option<(f32, f32)>,
    iteration: usize,
    max_iterations: usize,
    tol: f32,
    energy_violated: bool,
    /// Trial word 0xc set by the critical guard.
    forced_blend: bool,
}

/// Trial update for n >= 1. Returns
/// the next trial and whether it is the candidate S of steps 1 to 4 (secant,
/// blend or below-bed rule), which the late-iteration branch may still move.
fn native_next(t: NativeTrial) -> (f32, bool) {
    let NativeTrial {
        assumed: wa,
        computed: wc,
        prior,
        prior_error,
        bed,
        ..
    } = t;
    let error = wc - wa;
    let n = t.iteration;
    if error.abs() < t.tol && n + 4 >= t.max_iterations && t.energy_violated {
        return (wa + t.tol / 4.0, false);
    }
    if let Some((lo, hi)) = t.bracket
        && n > t.max_iterations / 2
        && (n / 2) as f32 == n as f32 / 2.0
    {
        return ((lo + hi) * 0.5, true);
    }
    if wc < bed && n < 4 {
        return (prior * 0.7 + 0.3 * wa, true);
    }
    if t.forced_blend {
        return (0.3 * wa + wc * 0.7, true);
    }
    let d = (prior_error - wc) + wa;
    if d.abs() <= 0.01 || d.abs() >= 10.0 {
        return (0.3 * wa + wc * 0.7, true);
    }
    let mut s = prior - (prior_error * (prior - wa)) / d;
    let upper = 1.5 * (prior - bed) + bed;
    let lower = (prior - bed) * 0.5 + bed;
    if s > upper {
        s = upper;
    }
    if s < lower {
        s = lower;
    }
    (s, true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exhausted_critical_restarts_discard_a_usable_best_stage() {
        let mut guard = Guard {
            critical: Some((12.5, 2.5)),
            latch: None,
            restarts: CRITICAL_RESTART_LIMIT - 1,
            power: 0,
            blend: false,
            native_froude: true,
            saved_froude: 0.0,
        };

        assert_eq!(guard.fallback_stage(Some(12.75), false), None);
        guard.restarts += 1;
        assert_eq!(guard.fallback_stage(Some(12.75), false), Some(12.5));
    }

    #[test]
    fn exact_discharge_refreshes_table_velocity_and_head() -> Result<()> {
        let discharge = 123.45_f32;
        let area = 125.0_f32;
        let point =
            HydraulicPoint::from_table([0.0, area, 0.0], [0.0, 1500.1, 0.0], 20.0, 4.0, discharge)?;
        assert_ne!(point.flow_word.to_bits(), discharge.to_bits());

        let updated = point.with_exact_discharge();
        let velocity = discharge / area;
        let velocity_head = ((velocity * velocity) * point.alpha) / TWICE_GRAVITY;
        assert_eq!(updated.flow_word.to_bits(), discharge.to_bits());
        assert_eq!(updated.velocity.to_bits(), velocity.to_bits());
        assert_eq!(updated.velocity_head.to_bits(), velocity_head.to_bits());
        assert_ne!(
            updated.velocity_head.to_bits(),
            point.velocity_head.to_bits()
        );
        Ok(())
    }

    #[test]
    fn interval_ranking_uses_channel_velocity_head_when_both_sections_have_flow() -> Result<()> {
        let known = HydraulicPoint::from_table([5.0, 10.0, 5.0], [1.0, 8.0, 1.0], 20.0, 1.0, 10.0)?;
        let trial = HydraulicPoint::from_table([4.0, 8.0, 20.0], [2.0, 6.0, 2.0], 32.0, 1.0, 10.0)?;
        let channel_delta = (square(0.8) / TWICE_GRAVITY - square(0.75) / TWICE_GRAVITY).abs();
        assert_eq!(
            known.interval_velocity_head_delta(trial, 1).to_bits(),
            channel_delta.to_bits()
        );
        Ok(())
    }

    #[test]
    fn interval_ranking_uses_total_velocity_head_when_trial_has_two_overbanks_only() -> Result<()> {
        let known = HydraulicPoint::from_table([5.0, 10.0, 5.0], [1.0, 8.0, 1.0], 20.0, 1.0, 10.0)?;
        let trial = HydraulicPoint::from_table([4.0, 0.0, 20.0], [2.0, 0.0, 8.0], 24.0, 1.0, 10.0)?;
        let total_delta = (square(0.5) / TWICE_GRAVITY - square(10.0 / 24.0) / TWICE_GRAVITY).abs();
        assert_eq!(
            known.interval_velocity_head_delta(trial, 1).to_bits(),
            total_delta.to_bits()
        );
        Ok(())
    }

    #[test]
    fn interval_ranking_uses_shared_overbank_when_only_trial_has_channel_flow() -> Result<()> {
        let known = HydraulicPoint::from_table([5.0, 2.0, 5.0], [8.0, 0.0, 2.0], 12.0, 1.0, 10.0)?;
        let trial = HydraulicPoint::from_table([4.0, 8.0, 20.0], [2.0, 6.0, 2.0], 32.0, 1.0, 10.0)?;
        let overbank_delta = (square(1.6) / TWICE_GRAVITY - square(0.5) / TWICE_GRAVITY).abs();
        assert_eq!(
            known.interval_velocity_head_delta(trial, 1).to_bits(),
            overbank_delta.to_bits()
        );
        Ok(())
    }

    #[test]
    fn reach_length_uses_the_evaluated_section_discharge() -> Result<()> {
        let point = HydraulicPoint::from_table([0.0, 1.0, 0.0], [0.0, 55.12, 0.0], 1.0, 1.0, 0.3)?;
        let loss = ReachLoss {
            lengths: [3.0, 1.0, 19.0],
            contraction: 0.1,
            expansion: 0.3,
            friction: Friction::AverageConveyance,
        };
        assert_ne!(point.flow_word.to_bits(), point.flow.to_bits());
        assert_eq!(loss.effective_length(point, point, TrialRule::B1), 1.0);
        Ok(())
    }

    #[test]
    fn native_next_routes_forced_blend_and_bisection_through_late_branch() {
        let base = NativeTrial {
            assumed: 100.0,
            computed: 102.0,
            prior: 99.0,
            prior_error: 3.0,
            bed: 90.0,
            bracket: Some((98.0, 104.0)),
            iteration: 12,
            max_iterations: 20,
            tol: 0.01,
            energy_violated: false,
            forced_blend: false,
        };
        let (mid, candidate) = native_next(base);
        assert_eq!(mid, 101.0);
        assert!(candidate);

        let forced = NativeTrial {
            bracket: None,
            iteration: 5,
            forced_blend: true,
            ..base
        };
        let (blended, candidate) = native_next(forced);
        assert_eq!(blended, 0.3 * 100.0 + 102.0 * 0.7);
        assert!(candidate);

        let bump = NativeTrial {
            assumed: 100.0,
            computed: 100.005,
            iteration: 16,
            max_iterations: 20,
            energy_violated: true,
            forced_blend: true,
            ..base
        };
        let (step, candidate) = native_next(bump);
        assert_eq!(step, 100.0 + 0.01 / 4.0);
        assert!(!candidate);
    }

    #[test]
    fn third_critical_restart_sets_forced_blend() {
        struct Fixed;
        impl StepSection for Fixed {
            fn at(&mut self, stage: f32) -> Result<HydraulicPoint> {
                HydraulicPoint::from_table(
                    [0.0, 100.0, 0.0],
                    [0.0, 5000.0, 0.0],
                    20.0,
                    stage,
                    100.0,
                )
            }
        }
        let mut guard = Guard {
            critical: Some((10.0, 4.0)),
            latch: None,
            restarts: 3,
            power: 0,
            blend: false,
            native_froude: true,
            saved_froude: 0.0,
        };
        let mut section = Fixed;
        let pt = section.at(10.0).unwrap();
        let next = guard.update(&mut section, 9.5, 10.5, pt, 6.0);
        assert_eq!(next, 10.0 + 0.4 * 4.0);
        assert!(guard.blend);
    }

    #[test]
    fn froude_native_uses_lid_threshold_at_lid_min_plus_0_01() -> Result<()> {
        let lid = Some((648.10_f32 + 0.01_f32, 640.0_f32, 607.35_f32));
        let below = HydraulicPoint::from_table(
            [0.0, 1000.0, 0.0],
            [0.0, 100_000.0, 0.0],
            100.0,
            648.105,
            5000.0,
        )?;
        assert_eq!(
            below.froude_native(lid, 0.0).0.to_bits(),
            below.froude_ordinary().to_bits()
        );
        let at_lid = HydraulicPoint::from_table(
            [0.0, 1000.0, 0.0],
            [0.0, 100_000.0, 0.0],
            100.0,
            648.11,
            5000.0,
        )?;
        assert_ne!(
            at_lid.froude_native(lid, 0.0).0.to_bits(),
            at_lid.froude_ordinary().to_bits()
        );
        // Invalid lidded depth (negative after ground fallback) retains saved Froude (0.95)
        // rather than recomputing ordinary-channel Froude.
        let bad_lid = Some((648.11_f32, 650.0_f32, 650.0_f32));
        let (retained, valid) = at_lid.froude_native(bad_lid, 0.95);
        assert!(!valid);
        assert_eq!(retained, 0.95);
        assert!(at_lid.froude_ordinary() < 0.85);
        Ok(())
    }

    #[test]
    fn failed_confirmation_keeps_the_previous_secant_residual() -> Result<()> {
        let mut known =
            HydraulicPoint::from_table([0.0, 100.0, 0.0], [0.0, 100.0, 0.0], 10.0, 12.0, 100.0)?;
        known.velocity_head = 0.0;
        let loss = ReachLoss {
            lengths: [0.0; 3],
            contraction: 0.1,
            expansion: 0.1,
            friction: Friction::AverageConveyance,
        };
        let mut residuals = [0.2, 0.005, 0.16, -0.5].into_iter();
        let mut section = |stage: f32| {
            let Some(residual) = residuals.next() else {
                bail!("end of test trials");
            };
            Ok(HydraulicPoint {
                stage,
                velocity_head: (known.stage - (stage + residual)) / 0.9,
                ..known
            })
        };
        let mut trace = Vec::new();
        let rule = TrialRule {
            late_branch: false,
            ..TrialRule::B1
        };
        let _ = upstream_step(
            known,
            0.0,
            loss,
            0.0,
            0.0,
            100.0,
            20,
            rule,
            None,
            Some(10.0),
            None,
            StepInit::default(),
            Some(&mut trace),
            &mut section,
        );
        assert_eq!(trace.len(), 4);
        let [first_assumed, first_computed, _] = trace[0];
        let [prior_assumed, _, _] = trace[1];
        let [assumed, computed, _] = trace[2];
        let previous_error = first_computed - first_assumed;
        let expected = prior_assumed
            - previous_error * (prior_assumed - assumed) / ((previous_error - computed) + assumed);
        assert_eq!(trace[3][0].to_bits(), expected.to_bits());
        Ok(())
    }

    #[test]
    fn native_stop_runs_max_iterations_plus_one_trials() -> Result<()> {
        struct ConvergesOn21st {
            calls: usize,
        }
        impl StepSection for ConvergesOn21st {
            fn at(&mut self, stage: f32) -> Result<HydraulicPoint> {
                self.calls += 1;
                // Keep computed stage well above `stage` so none of the 21 trials converge early.
                let k = if self.calls % 2 == 1 { 50.0 } else { 40.0 };
                HydraulicPoint::from_table([0.0, 500.0, 0.0], [0.0, k, 0.0], 50.0, stage, 100.0)
            }
        }
        let known =
            HydraulicPoint::from_table([0.0, 500.0, 0.0], [0.0, 1.0e8, 0.0], 50.0, 100.0, 100.0)?;
        let loss = ReachLoss {
            lengths: [0.0, 100.0, 0.0],
            contraction: 0.0,
            expansion: 0.0,
            friction: Friction::AverageSlope,
        };
        let mut sec = ConvergesOn21st { calls: 0 };
        let step = upstream_step(
            known,
            90.0,
            loss,
            90.0,
            0.0,
            10_000.0,
            20,
            TrialRule::B1,
            None,
            Some(100.0),
            None,
            StepInit::default(),
            None,
            &mut sec,
        )?;
        assert!(!step.converged);
        // 21 trials (0..=max_iterations) plus 1 post-loop evaluation at the best computed stage.
        assert_eq!(sec.calls, 22);
        Ok(())
    }
}
