//! Outlet boundary and direct-step profile.

use anyhow::{Result, ensure};

use super::shape::MANNING_K;
use super::{Barrel, Coefficients, inlet_head};
use crate::native_powf;

/// Native full-flow friction literal (2g / k^2 with g = 32.2).
pub const FULL_FRICTION: f32 = f32::from_bits(0x41e9568b);
/// The corrected coefficient 2g / k^2 with the runtime constants.
pub fn corrected_full_friction() -> f32 {
    super::shape::TWO_G / (MANNING_K * MANNING_K)
}
const PARTIAL_FRICTION: f32 = f32::from_bits(0x400d4f22);
const RADIUS_EXPONENT: f32 = 4.0 / 3.0;
const TWO_THIRDS: f32 = 2.0f32 / 3.0f32;
/// Native dry normal-depth sentinel.
pub const NORMAL_SENTINEL: f32 = f32::from_bits(0x7f7f_c99e);
/// The saved normal depth (barrel record word 8) that the full-state test
/// of reads. Normal depth is computed later, by the direct step, so
/// the word still holds the unset sentinel and "critical below the saved
/// normal depth" always holds: `qmax-beaver` curve 50 (tailwater at the
/// outlet crown) keeps the full state at 1,889–3,149 cfs although critical
/// depth is above normal depth, and all 509 traced below-roadway energies
/// stay bitwise.
const SAVED_NORMAL: f32 = NORMAL_SENTINEL;

thread_local! {
    static MARCH_TRACE: std::cell::RefCell<Option<Vec<[f32; 6]>>> =
        const { std::cell::RefCell::new(None) };
}

/// Diagnostics: record every direct step (depth, specific energy, friction
/// slope, step distance, accumulated distance, inlet depth) of the marches
/// run inside `f`.
pub fn trace_march<T>(f: impl FnOnce() -> T) -> (T, Vec<[f32; 6]>) {
    MARCH_TRACE.with(|t| *t.borrow_mut() = Some(Vec::new()));
    let out = f();
    let steps = MARCH_TRACE
        .with(|t| t.borrow_mut().take())
        .unwrap_or_default();
    (out, steps)
}

fn record(step: [f32; 6]) {
    MARCH_TRACE.with(|t| {
        if let Some(v) = t.borrow_mut().as_mut() {
            v.push(step);
        }
    });
}

#[derive(Clone, Debug)]
pub struct BarrelRun {
    pub barrel: Barrel,
    pub inlet_invert: f32,
    pub outlet_invert: f32,
    pub length: f32,
    pub roughness: f32,
    pub bottom_roughness: Option<(f32, f32)>,
    pub entrance_loss: f32,
    pub exit_loss: f32,
    pub tolerance: f32,
    /// Full-flow friction coefficient: the native literal [`FULL_FRICTION`]
    /// unless the `culvert-full-flow-gravity` correction is selected.
    pub full_friction: f32,
}

#[derive(Clone, Copy, Debug)]
pub struct Boundary {
    pub stage: f32,
    pub energy: f32,
    pub velocity_head: f32,
    /// The downstream section's specific force at this state with the total
    /// discharge.
    pub force: DownstreamForce,
}

/// Context word field A.
#[derive(Clone, Copy, Debug)]
pub struct DownstreamForce {
    pub value: f32,
    /// Bitwise-established (see `bridge::momentum::culvert_specific_force`).
    pub exact: bool,
}

impl DownstreamForce {
    /// No downstream section (unit tests and probes): a decision that needs
    /// it is refused.
    pub const UNKNOWN: Self = Self {
        value: f32::NAN,
        exact: false,
    };
}

impl Boundary {
    /// The boundary of the downstream section at `stage` with its energy.
    pub fn from_section(
        downstream: &crate::bridge::SectionHydraulics<'_>,
        stage: f32,
        energy: f32,
        flow: f32,
    ) -> Result<Self> {
        let (value, exact) = downstream.specific_force(stage, flow);
        Ok(Self {
            stage,
            energy,
            velocity_head: downstream.velocity_head(stage, flow)?,
            force: DownstreamForce { value, exact },
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FlowState {
    Partial,
    Mixed,
    Full,
}

#[derive(Clone, Copy, Debug)]
pub struct OutletHead {
    pub energy: f32,
    pub full_length: f32,
    pub depths: [f32; 16],
    pub entrance_loss: f32,
    pub exit_loss: f32,
    pub friction_loss: f32,
    pub state: FlowState,
}

/// One barrel solve: the selected energy and control, and the inlet and
/// outlet candidate energies.
#[derive(Clone, Copy, Debug)]
pub struct BarrelResult {
    pub energy: f32,
    pub control: Control,
    pub inlet: f32,
    pub outlet: f32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Control {
    Inlet,
    Outlet,
}

impl BarrelRun {
    pub fn solve(
        &self,
        flow: f32,
        boundary: Boundary,
        coefficients: Coefficients,
        forced: Option<Control>,
    ) -> Result<(f32, Control)> {
        self.evaluate(flow, boundary, coefficients, forced)
            .map(|r| (r.energy, r.control))
    }

    /// The barrel solve with the inlet and outlet candidate energies
    /// (result words 2 and 3).
    pub fn evaluate(
        &self,
        flow: f32,
        boundary: Boundary,
        coefficients: Coefficients,
        forced: Option<Control>,
    ) -> Result<BarrelResult> {
        let inlet = inlet_head(
            &self.barrel,
            flow,
            self.inlet_slope(),
            self.entrance_loss,
            coefficients,
        )?
        .head
            + self.inlet_invert;
        let head = self.outlet_head(flow, boundary)?;
        let outlet = head.energy;
        // the override steers the choice; unforced, the higher
        // energy (outlet only when strictly higher). A full outlet result
        // never forces outlet control.
        let chosen = forced.unwrap_or(if outlet > inlet {
            Control::Outlet
        } else {
            Control::Inlet
        });
        // / 50.2: the single-group wrapper runs the
        // post-choice check after every choice, forced or not.
        let (control, outlet) =
            self.post_choice_check(flow, &head, inlet, outlet, chosen, forced, boundary)?;
        Ok(BarrelResult {
            energy: match control {
                Control::Inlet => inlet,
                Control::Outlet => outlet,
            },
            control,
            inlet,
            outlet,
        })
    }

    /// The post-choice check.
    /// Returns the control after the check: an outlet result can become
    /// inlet (code 2 with the inlet depth below the crown), and an inlet
    /// result can become outlet through (a failed full-flow test,
    /// or code 2 with the inlet depth at the crown) unless inlet is forced.
    /// Code 3 keeps the result.
    fn post_choice_check(
        &self,
        flow: f32,
        head: &OutletHead,
        inlet_energy: f32,
        outlet_energy: f32,
        control: Control,
        forced: Option<Control>,
        boundary: Boundary,
    ) -> Result<(Control, f32)> {
        if flow <= 0.0 {
            return Ok((control, outlet_energy));
        }
        let critical = self.barrel.critical_depth(flow)?;
        let rise = self.barrel.rise();
        let (outlet_depth, mut inlet_depth) = (head.depths[0], head.depths[15]);
        if !(control == Control::Inlet || inlet_depth == critical || outlet_depth == critical) {
            return Ok((control, outlet_energy));
        }
        // A crown-depth inlet converts to outlet control if the profile reaches
        // the crown before the inlet and inlet control was not forced. If the
        // barrel was previously non-full and the outlet depth reaches the crown,
        // recompute full-flow friction over the barrel length.
        let crown_control = |inlet_depth: f32| -> (Control, f32) {
            let submerges_crown =
                outlet_depth >= rise || head.depths[1..=14].iter().any(|&y| y >= rise);
            let convert = inlet_depth >= rise && submerges_crown && forced != Some(Control::Inlet);
            if !convert {
                return (control, outlet_energy);
            }
            let new_outlet = if head.state != FlowState::Full && outlet_depth >= rise {
                let full_vh = self.barrel.velocity_head(rise, flow);
                let entrance = self.entrance_loss * full_vh;
                let friction = self.full_friction(flow, self.length);
                ((head.exit_loss + entrance) + friction) + boundary.energy
            } else {
                outlet_energy
            };
            (Control::Outlet, new_outlet)
        };
        // The full-flow root seeds the supercritical march.
        let mut root = None;
        if control == Control::Inlet && inlet_energy - self.inlet_invert >= 1.5 * rise {
            // Clamp inlet depth to rise before searching for a full-flow root;
            // only raise inlet_depth to rise when a root is actually found.
            inlet_depth = inlet_depth.min(rise);
            root = self.full_flow_root(flow, inlet_energy, critical);
            if root.is_none() {
                return Ok(crown_control(inlet_depth));
            }
            inlet_depth = rise;
        }
        let normal = self.normal_depth(flow);
        if !(normal < critical || root.is_some()) {
            return Ok(if control == Control::Inlet {
                crown_control(inlet_depth)
            } else {
                (control, outlet_energy)
            });
        }
        if !self.code_two(flow, head, critical, normal, root, boundary)? {
            // Code 3.
            return Ok((control, outlet_energy));
        }
        Ok(if inlet_depth < rise {
            (Control::Inlet, outlet_energy)
        } else {
            crown_control(inlet_depth)
        })
    }

    /// The full-flow test, in binary32: the residual
    /// F(y) = ((S_f(y) + S_f,D)/2 - S0) * 3D + E_s(y) against the target
    /// T = (E_in - k_e h_v,D) - z_i. No root when F(y_c) > T. The bracket is
    /// [y_c/2, y_c] when F(y_c/2) > T; otherwise the depth is divided by 3
    /// (at most 10 times, and not below z_i + 0.02) until F > T. The first
    /// estimate is the native interpolation at T between the high and low
    /// points; then at most 100 trials of plain regula falsi on the relative
    /// residuals r = F/T - 1 (bisection when |r| > 0.5), accepting the first
    /// trial with |F - T| < 0.01. Returns the root.
    pub fn full_flow_root(&self, flow: f32, inlet_energy: f32, critical: f32) -> Option<f32> {
        let rise = self.barrel.rise();
        let distance = rise * 3.0;
        let s0 = self.slope();
        let (_, s_full) = self.specific_energy_and_slope(rise, flow);
        let hv_full = self.barrel.velocity_head(rise, flow);
        let target = (inlet_energy - self.entrance_loss * hv_full) - self.inlet_invert;
        let residual = |y: f32| {
            let (e, sf) = self.specific_energy_and_slope(y, flow);
            (((sf + s_full) / 2.0) - s0) * distance + e
        };
        let debug = std::env::var_os("C1_DEBUG_ROOT").is_some() || super::gated();
        let f_c = residual(critical);
        if debug {
            eprintln!(
                "root q {flow} T {target} X {distance} SfD {s_full} S0 {s0} y_c {critical} F {f_c}"
            );
        }
        if f_c > target {
            return None;
        }
        let mut low = (critical, f_c);
        let mut y = critical / 2.0;
        let mut f = residual(y);
        if debug {
            eprintln!("root   y {y} F {f}");
        }
        // each division evaluates F, takes the point as the low
        // end (F <= T) or the high end, and only then runs the stop test:
        // the counter before its increment above 9, or the depth below the
        // inlet invert ELEVATION + 0.02. A bracket found
        // on the stopping pass is discarded.
        let mut divisions = 0;
        while !(f > target) {
            low = (y, f);
            y /= 3.0;
            f = residual(y);
            let stop = divisions > 9 || y < self.inlet_invert + 0.02;
            divisions += 1;
            if stop {
                if debug {
                    eprintln!("root   no root after {divisions} divisions");
                }
                return None;
            }
        }
        let high = (y, f);
        let ratio = |f: f32| f / target - 1.0;
        let (mut y_lo, mut r_lo) = (low.0, ratio(low.1));
        let (mut y_hi, mut r_hi) = (high.0, ratio(high.1));
        let mut y = super::family::interpolate(high.1, high.0, low.1, low.0, target);
        // At most 100 evaluations.
        for _ in 0..100 {
            let f = residual(y);
            if debug {
                eprintln!("root   y {y} ({:#x}) F {f}", y.to_bits());
            }
            if (f - target).abs() < 0.01 {
                return Some(y);
            }
            let r = ratio(f);
            if r < 0.0 {
                (y_lo, r_lo) = (y, r);
            } else {
                (y_hi, r_hi) = (y, r);
            }
            y = if r.abs() <= 0.5 {
                y_lo - (y_lo - y_hi) * (r_lo / (r_lo - r_hi))
            } else {
                (y_lo + y_hi) / 2.0
            };
        }
        None
    }

    /// The code of and, on code 3,: `true` for
    /// code 2.
    ///
    /// marches the supercritical profile over 3D from the start
    /// depth toward normal depth; its depth at 3D is y_s. The
    /// comparison depth y_cmp is the outlet depth y_o below the crown, and
    /// (E_d + h_x - h_v(y_o)) - z_o at the crown. Code 2 when
    /// M(y_cmp) >= M(y_s). Otherwise compares M(y_s) with the
    /// downstream specific force M_d: code 2 when M(y_s) < M_d at the crown,
    /// code 3 otherwise.
    ///
    /// The start depth is the full-flow root when the test ran; a steep barrel
    /// without the test starts from critical depth at distance 0.0.
    fn code_two(
        &self,
        flow: f32,
        head: &OutletHead,
        critical: f32,
        normal: f32,
        root: Option<f32>,
        boundary: Boundary,
    ) -> Result<bool> {
        let rise = self.barrel.rise();
        let outlet = head.depths[0];
        let supercritical = self.supercritical_march(
            flow,
            root.unwrap_or(critical),
            root.is_some(),
            critical,
            normal,
        );
        let comparison = if outlet < rise {
            outlet.max(critical)
        } else {
            let hv = self.barrel.velocity_head(outlet, flow);
            ((boundary.energy + head.exit_loss) - hv) - self.outlet_invert
        };
        let m_s = self.barrel.momentum(supercritical, flow);
        if std::env::var_os("C1_DEBUG_CHECK").is_some() || super::gated() {
            eprintln!(
                "check q {flow} y_o {outlet} y_cmp {comparison} y_s {supercritical} M_cmp {} M_s {m_s} M_d {:?} start {:?} y_c {critical} y_n {normal}",
                self.barrel.momentum(comparison, flow),
                boundary.force,
                root
            );
        }
        if self.barrel.momentum(comparison, flow) >= m_s {
            return Ok(true);
        }
        if !(outlet >= rise) {
            return Ok(false);
        }
        let force = boundary.force;
        ensure!(
            force.value.is_finite(),
            "culvert check without the downstream specific force"
        );
        Ok(m_s < force.value)
    }

    /// The march of: from `start` toward
    /// normal depth over 3D with the stop tests (crown, critical
    /// when falling from above it, normal; a non-positive step stops at
    /// critical) and the interpolation at 3D. Returns the depth at 3D.
    fn supercritical_march(
        &self,
        flow: f32,
        start: f32,
        from_root: bool,
        critical: f32,
        normal: f32,
    ) -> f32 {
        let rise = self.barrel.rise();
        // The full-flow root is the depth 3D into the barrel: the march from
        // it starts at distance 3D
        //
        // From critical depth it starts at the
        // inlet. Both interpolate at the authored length.
        let (mut distance, length) = if from_root {
            if 3.0 * rise >= self.length {
                return start;
            }
            (3.0 * rise, self.length)
        } else {
            (0.0f32, self.length)
        };
        if normal >= critical && start >= critical {
            return critical;
        }
        if (start - normal).abs() < self.tolerance {
            return normal;
        }
        let slope = self.slope();
        let mut increment = ((self.inlet_invert - self.outlet_invert).abs() + rise) / 400.0;
        increment = increment.max(0.02);
        if start > normal {
            increment = -increment;
        }
        let mut depth = start;
        let (mut energy, mut sf) = self.specific_energy_and_slope(depth, flow);
        for _ in 0..500 {
            let trial = depth + increment;
            if trial >= rise {
                return rise;
            }
            if increment < 0.0 && trial <= critical && start > critical {
                return critical;
            }
            if (increment < 0.0 && trial <= normal) || (increment > 0.0 && trial >= normal) {
                return normal;
            }
            let (new_energy, mut new_sf) = self.specific_energy_and_slope(trial, flow);
            let step = if new_sf.is_nan() {
                new_sf = 0.0;
                0.0
            } else {
                let denominator = slope - (new_sf + sf) / 2.0;
                if denominator == 0.0 {
                    0.0
                } else {
                    -((energy - new_energy) / denominator)
                }
            };
            if step > 0.0 {
                distance = step + distance;
                if distance >= length {
                    return (((length + step) - distance) * (trial - depth)) / step + depth;
                }
            } else {
                return critical;
            }
            depth = trial;
            energy = new_energy;
            sf = new_sf;
        }
        normal.max(critical)
    }

    pub fn outlet_head(&self, flow: f32, boundary: Boundary) -> Result<OutletHead> {
        ensure!(
            [self.length, self.tolerance, self.roughness]
                .into_iter()
                .all(|v| v.is_finite() && v > 0.0)
                && [self.entrance_loss, self.exit_loss, boundary.velocity_head]
                    .into_iter()
                    .all(|v| v.is_finite() && v >= 0.0)
                && [
                    self.inlet_invert,
                    self.outlet_invert,
                    boundary.stage,
                    boundary.energy
                ]
                .into_iter()
                .all(f32::is_finite),
            "invalid culvert barrel or downstream boundary"
        );
        if let Some((depth, roughness)) = self.bottom_roughness {
            ensure!(
                depth.is_finite() && depth >= 0.0 && roughness.is_finite() && roughness > 0.0,
                "invalid barrel bottom roughness"
            );
        }
        let critical = self.barrel.critical_depth(flow)?;
        let rise = self.barrel.rise();
        if flow == 0.0 {
            let outlet = (boundary.energy - self.outlet_invert).clamp(0.0, rise);
            let inlet = (boundary.energy - self.inlet_invert).clamp(0.0, rise);
            return Ok(OutletHead {
                energy: boundary.energy.max(self.inlet_invert),
                full_length: 0.0,
                depths: std::array::from_fn(|i| outlet + (i as f32 / 15.0) * (inlet - outlet)),
                entrance_loss: 0.0,
                exit_loss: 0.0,
                friction_loss: 0.0,
                state: FlowState::Partial,
            });
        }

        let outlet_depth = self.outlet_depth(flow, boundary, critical);
        let normal = self.normal_depth(flow);
        let exit_loss = self.exit_loss_at(flow, boundary, outlet_depth);
        let full_velocity_head = self.barrel.velocity_head(rise, flow);
        if outlet_depth == rise {
            let friction = self.full_friction(flow, self.length);
            let entrance = self.entrance_loss * full_velocity_head;
            let inlet_surplus = ((exit_loss + friction) + boundary.energy)
                - full_velocity_head
                - rise
                - self.inlet_invert;
            if inlet_surplus >= 0.0
                || (inlet_surplus >= -0.5 && critical < SAVED_NORMAL)
                || critical == rise
            {
                let head = OutletHead {
                    energy: ((exit_loss + friction) + entrance) + boundary.energy,
                    full_length: self.length,
                    depths: [rise; 16],
                    entrance_loss: entrance,
                    exit_loss,
                    friction_loss: friction,
                    state: FlowState::Full,
                };
                return Ok(self.correct(flow, boundary, head, critical, normal));
            }
            // a_o = (((E_d + h_x) - v_h) - D) - z_o; L_f is the native
            // interpolator at 0 between (a_o, 0) and (a_i, L).
            let outlet_surplus =
                (((boundary.energy + exit_loss) - full_velocity_head) - rise) - self.outlet_invert;
            let full_length = if outlet_surplus > 0.0 {
                crate::culvert::interpolate(outlet_surplus, 0.0, inlet_surplus, self.length, 0.0)
            } else {
                0.0
            };
            let mut head = self.march(flow, outlet_depth, critical, normal, exit_loss, full_length);
            head.state = FlowState::Mixed;
            return Ok(self.correct(flow, boundary, head, critical, normal));
        }
        let head = self.march(flow, outlet_depth, critical, normal, exit_loss, 0.0);
        if head.state == FlowState::Partial {
            return Ok(head);
        }
        Ok(self.correct(flow, boundary, head, critical, normal))
    }

    /// Correction. It runs on a
    /// full or mixed result whose implied inlet static elevation
    /// `E - h_e - v_h` is below the inlet crown and whose energy is below
    /// `((z_i + y_i) + v_h) + h_e`.
    fn correct(
        &self,
        flow: f32,
        boundary: Boundary,
        head: OutletHead,
        critical: f32,
        normal: f32,
    ) -> OutletHead {
        let rise = self.barrel.rise();
        let zi = self.inlet_invert;
        let zo = self.outlet_invert;
        let inlet = head.depths[15];
        let vh = self.barrel.velocity_head(inlet, flow);
        let static_elevation = (head.energy - head.entrance_loss) - vh;
        let partial = ((zi + inlet) + vh) + head.entrance_loss;
        if !(static_elevation < zi + rise && head.energy < partial) {
            return head;
        }
        if zi < zo || boundary.stage <= zo + rise {
            // Branch A: the inlet depth closest to E_t = (h_x + h_f) + E_d.
            let target = (head.exit_loss + head.friction_loss) + boundary.energy;
            let residual =
                |y: f32| (target - ((zi + y) + self.barrel.velocity_head(y, flow))).abs();
            let mut best = f32::INFINITY;
            let mut depth = rise;
            for k in (1..=100).rev() {
                let y = (k as f32 * rise) / 100.0;
                let r = residual(y);
                if r < best {
                    best = r;
                    depth = y;
                }
            }
            let mut span = rise - depth;
            if span > 0.0 {
                let low = (depth - span / 2.0).max(0.0);
                if low + span > rise {
                    span = rise - low;
                }
                for k in (0..=20).rev() {
                    let y = (k as f32 * span) / 20.0 + low;
                    let r = residual(y);
                    if r < best {
                        best = r;
                        depth = y;
                    }
                }
            }
            let vh = self.barrel.velocity_head(depth, flow);
            let entrance_loss = self.entrance_loss * vh;
            let mut out = head;
            out.energy = ((depth + zi) + vh) + entrance_loss;
            out.entrance_loss = entrance_loss;
            out.depths[15] = depth;
            out.state = FlowState::Mixed;
            return out;
        }
        // Branch B: the crown line meets a straight grade line from the
        // downstream stage to the implied inlet static elevation.
        let crown = zo + rise;
        let [full_length, _] = crate::culvert::intersect(
            [0.0, 0.0],
            [self.length, zi - zo],
            [0.0, boundary.stage - crown],
            [self.length, static_elevation - crown],
        );
        let full_length = full_length.clamp(0.0, self.length);
        let mut out = self.march(flow, rise, critical, normal, head.exit_loss, full_length);
        out.state = FlowState::Mixed;
        out
    }

    /// Barrel slope: the invert drop over the horizontal projection of the
    /// barrel length, `dz / sqrt(L^2 - dz^2)`. Native uses it in the inlet
    /// equations, in normal depth and in the direct-step denominator.
    pub fn slope(&self) -> f32 {
        let drop = self.inlet_invert - self.outlet_invert;
        drop / (self.length * self.length - drop * drop).sqrt()
    }

    /// The inlet-control slope; the same as [`Self::slope`].
    pub fn inlet_slope(&self) -> f32 {
        self.slope()
    }

    fn outlet_depth(&self, flow: f32, boundary: Boundary, critical: f32) -> f32 {
        let rise = self.barrel.rise();
        let crown = self.outlet_invert + rise;
        let critical_stage = self.outlet_invert + critical;
        if critical >= rise {
            return rise;
        }
        let update = |stage: f32| {
            let vh = self.barrel.velocity_head(stage - self.outlet_invert, flow);
            (boundary.energy + self.exit_loss * (vh - boundary.velocity_head).max(0.0)) - vh
        };
        let mut guess;
        if self.exit_loss < 1.0 {
            if !(update(crown) + 0.1 < crown) {
                return rise;
            }
            if update(critical_stage) <= critical_stage {
                return critical;
            }
            guess = critical_stage + 0.7 * (boundary.stage.min(crown) - critical_stage);
        } else {
            if boundary.stage >= crown {
                return rise;
            }
            // y_t is the tailwater depth, or y_c
            // when the tailwater is below critical, kept as a depth (the
            // stage round trip (z_o + y_c) - z_o moves it by up to 16 ulps).
            let tailwater = boundary.stage - self.outlet_invert;
            let depth = if tailwater < critical {
                critical
            } else {
                tailwater
            };
            let energy = (depth + self.barrel.velocity_head(depth, flow)) + self.outlet_invert;
            if boundary.energy <= energy {
                return depth.clamp(critical, rise);
            }
            guess = ((energy + boundary.energy) / 2.0).min(crown);
        }
        // the first estimate's error is kept but
        // never tested; the loop always runs at least once, floors each
        // guess at the critical stage, keeps the best-error new stage and
        // stops when that error is within the tolerance (at most 15 loop
        // evaluations).
        let mut next = update(guess);
        let mut best_stage = next;
        let mut best_error = (guess - next).abs();
        for _ in 0..15 {
            guess = next.max(critical_stage);
            next = update(guess);
            let error = (guess - next).abs();
            if error < best_error {
                best_error = error;
                best_stage = next;
            }
            if best_error <= self.tolerance {
                break;
            }
        }
        if best_stage >= crown {
            rise
        } else {
            (best_stage.max(critical_stage) - self.outlet_invert).clamp(critical, rise)
        }
    }

    fn exit_loss_at(&self, flow: f32, boundary: Boundary, depth: f32) -> f32 {
        let vh = self.barrel.velocity_head(depth, flow);
        let loss = self.exit_loss * (vh - boundary.velocity_head).max(0.0);
        let energy = (depth + vh) + self.outlet_invert;
        if boundary.energy < energy - loss {
            energy - boundary.energy
        } else {
            loss
        }
    }

    fn full_friction(&self, flow: f32, distance: f32) -> f32 {
        let crown = self.barrel.at(self.barrel.rise());
        let radius_power = native_powf(crown.hydraulic_radius, RADIUS_EXPONENT);
        let vh = self.barrel.velocity_head(self.barrel.rise(), flow);
        let n = self.effective_roughness(self.barrel.rise(), crown.perimeter);
        (n * n) * ((self.full_friction * distance) / radius_power) * vh
    }

    fn effective_roughness(&self, depth: f32, perimeter: f32) -> f32 {
        match self.bottom_roughness {
            Some((bottom_depth, n)) if n != self.roughness => {
                let bottom = if bottom_depth > 0.0 {
                    self.barrel.at(depth.min(bottom_depth)).perimeter
                } else {
                    self.barrel.bottom_width()
                }
                .min(perimeter);
                let lower = bottom * native_powf(n, 1.5);
                let upper = (perimeter - bottom) * native_powf(self.roughness, 1.5);
                native_powf((lower + upper) / perimeter, 2.0 / 3.0)
            }
            _ => self.roughness,
        }
    }

    fn specific_energy_and_slope(&self, depth: f32, flow: f32) -> (f32, f32) {
        let props = self.barrel.at(depth);
        let velocity = flow / props.area;
        let nv = self.effective_roughness(depth, props.perimeter) * velocity;
        let radius_power = native_powf(props.hydraulic_radius, RADIUS_EXPONENT);
        (
            self.barrel.energy_depth(depth) + self.barrel.velocity_head(depth, flow),
            (nv * nv) / (radius_power * PARTIAL_FRICTION),
        )
    }

    /// Normal depth A slope
    /// below 1e-6 returns the native dry sentinel 3.4e38; a barrel that
    /// cannot carry the flow below the upper bound returns the clear rise.
    pub fn normal_depth(&self, flow: f32) -> f32 {
        self.normal_depth_at(flow, self.slope())
    }

    /// [`Self::normal_depth`] at a given barrel slope.
    pub fn normal_depth_at(&self, flow: f32, slope: f32) -> f32 {
        if slope < 1.0e-6 {
            return NORMAL_SENTINEL;
        }
        let root = native_powf(slope, 0.5);
        let target = flow / (root * MANNING_K);
        let upper = self.barrel.upper_bound();
        let at_upper = self.barrel.at(upper);
        let n_upper = self.effective_roughness(upper, at_upper.perimeter);
        let capacity = ((root * native_powf(at_upper.hydraulic_radius, TWO_THIRDS))
            * (MANNING_K * at_upper.area))
            / n_upper;
        if !(flow <= capacity) {
            return self.barrel.rise();
        }
        let mut depth = upper;
        let mut step = upper;
        for _ in 0..31 {
            let p = self.barrel.at(depth);
            let n = self.effective_roughness(depth, p.perimeter);
            let f = target * n - native_powf(p.hydraulic_radius, TWO_THIRDS) * p.area;
            step = if f == 0.0 {
                0.0
            } else {
                ((step / 2.0).abs() * f) / f.abs()
            };
            depth += step;
            if step.abs() < 0.005 {
                break;
            }
        }
        depth
    }

    fn march(
        &self,
        flow: f32,
        outlet: f32,
        critical: f32,
        normal: f32,
        exit_loss: f32,
        initial_full: f32,
    ) -> OutletHead {
        let rise = self.barrel.rise();
        let slope = self.slope();
        let mut increment = ((self.inlet_invert - self.outlet_invert).abs() + rise) / 400.0;
        increment = increment.max(0.02);
        // Above the depth of maximum conveyance, friction can exceed
        // the barrel slope even when the outlet is above normal depth.
        // In that case the advancing profile rises toward the crown.
        let rising_above_normal = outlet > normal
            && outlet < rise
            && outlet > self.barrel.upper_bound()
            && self.specific_energy_and_slope(outlet, flow).1 > slope;
        if outlet > normal && !rising_above_normal {
            increment = -increment;
        }

        let mut profile = vec![(0.0, outlet)];
        let mut distance = initial_full;
        let mut depth = outlet;
        let mut crown_contact = None;
        let mut overshoot = f32::NAN;
        if initial_full > 0.0 {
            profile.push((initial_full, rise));
        }
        let mut inlet = normal.max(critical);
        // Compared as stages: the floored outlet depth is (z_o + y_c) - z_o,
        // which can round a hair above y_c (Culvert Hydraulics at 1,965.96,
        // 2,059.57 and 2,246.81 cfs, where native keeps critical depth).
        let z = self.outlet_invert;
        if z + outlet <= z + critical && z + normal <= z + critical {
            inlet = critical;
        } else if (outlet - normal).abs() < self.tolerance && normal < rise {
            inlet = normal;
        } else {
            // Direct step: stop tests in the order
            // crown, critical (falling), normal; then a step whose positive
            // distance accumulates; the inlet depth at L is interpolated as
            // (((L + dx) - X) (y' - y)) / dx + y.
            let (mut energy, mut sf) = self.specific_energy_and_slope(depth, flow);
            record([depth, energy, sf, f32::NAN, distance, f32::NAN]);
            // a mixed-state march from the crown
            // takes the first increment -max(D - y_s, delta), with y_s the
            // seed (0.938 D for a circle); later steps are regular.
            let mut first = if initial_full > 0.0 && increment < 0.0 {
                -(rise - self.barrel.upper_bound()).max(-increment)
            } else {
                increment
            };
            for _ in 0..500 {
                let trial = depth + first;
                first = increment;
                if trial >= rise {
                    inlet = rise;
                    crown_contact = Some(distance);
                    overshoot = trial;
                    // Samples upstream of first contact stay at the crown.
                    if distance < self.length {
                        profile.push((distance, rise));
                    }
                    break;
                }
                if increment < 0.0 && trial <= critical {
                    inlet = critical;
                    break;
                }
                if (increment < 0.0 && trial <= normal)
                    || (increment > 0.0 && !rising_above_normal && trial >= normal)
                {
                    inlet = normal;
                    break;
                }
                let (new_energy, mut new_sf) = self.specific_energy_and_slope(trial, flow);
                let step = if new_sf.is_nan() {
                    new_sf = 0.0;
                    0.0
                } else {
                    let denominator = slope - (new_sf + sf) / 2.0;
                    if denominator == 0.0 {
                        0.0
                    } else {
                        (energy - new_energy) / denominator
                    }
                };
                record([trial, new_energy, new_sf, step, step + distance, f32::NAN]);
                if step > 0.0 {
                    distance = step + distance;
                    if distance >= self.length {
                        inlet =
                            (((self.length + step) - distance) * (trial - depth)) / step + depth;
                        break;
                    }
                    profile.push((distance, trial));
                } else {
                    inlet = critical;
                    break;
                }
                depth = trial;
                energy = new_energy;
                sf = new_sf;
            }
        }
        record([f32::NAN, f32::NAN, f32::NAN, f32::NAN, distance, inlet]);
        profile.push((self.length, inlet));
        let depths = std::array::from_fn(|i| {
            if i == 0 {
                return outlet;
            }
            if i == 15 {
                return inlet;
            }
            let position = (i as f32 / 15.0) * self.length;
            let right = profile.partition_point(|&(x, _)| x < position);
            let (lo, ylo) = profile[right - 1];
            let (hi, yhi) = profile[right];
            ylo + ((position - lo) / (hi - lo)) * (yhi - ylo)
        });
        // Preserve the unclipped step in the penultimate sample when crown
        // contact leaves at least two profile samples to write.
        let mut depths: [f32; 16] = depths;
        if let Some(contact) = crown_contact {
            let written = (0..16)
                .filter(|&k| (k as f32 / 15.0) * self.length <= contact)
                .count();
            if written <= 14 {
                depths[14] = overshoot;
            }
        }
        let vh = self.barrel.velocity_head(inlet, flow);
        let entrance_loss = self.entrance_loss * vh;
        let (energy, full_length, friction_loss, state) = if let Some(contact) = crown_contact {
            let remaining = self.length - contact;
            let friction_loss = self.full_friction(flow, remaining);
            let crown_elevation = (self.inlet_invert - self.outlet_invert)
                * (contact / self.length)
                + self.outlet_invert
                + rise;
            (
                (crown_elevation + friction_loss + entrance_loss) + vh,
                remaining,
                friction_loss,
                FlowState::Mixed,
            )
        } else {
            // ((z_i + h_e) + y) + h_v.
            let energy = ((self.inlet_invert + entrance_loss) + inlet) + vh;
            let outlet_energy =
                (self.outlet_invert + outlet) + self.barrel.velocity_head(outlet, flow);
            let friction_loss = if initial_full > 0.0 {
                self.full_friction(flow, initial_full)
            } else {
                ((energy - entrance_loss) - outlet_energy).max(0.0)
            };
            let state = if initial_full > 0.0 {
                FlowState::Mixed
            } else {
                FlowState::Partial
            };
            (energy, initial_full, friction_loss, state)
        };
        OutletHead {
            energy,
            full_length,
            depths,
            entrance_loss,
            exit_loss,
            friction_loss,
            state,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::culvert::Shape;

    #[test]
    fn full_branch_preserves_stored_energy_addition_order() {
        let run = BarrelRun {
            barrel: Barrel::new(Shape::Box, 4.0, 8.0).unwrap(),
            inlet_invert: 10.0,
            outlet_invert: 9.0,
            length: 40.0,
            roughness: 0.013,
            bottom_roughness: None,
            entrance_loss: 0.5,
            exit_loss: 1.0,
            tolerance: 0.01,
            full_friction: FULL_FRICTION,
        };
        let boundary = Boundary {
            stage: 17.0,
            energy: 17.1,
            velocity_head: 0.1,
            force: DownstreamForce::UNKNOWN,
        };
        let solution = run.outlet_head(100.0, boundary).unwrap();
        assert_eq!(solution.state, FlowState::Full);
        assert_eq!(solution.depths, [4.0; 16]);
        assert_eq!(solution.full_length, 40.0);
        assert_eq!(
            solution.energy,
            ((solution.exit_loss + solution.friction_loss) + solution.entrance_loss)
                + boundary.energy
        );
    }

    fn run(shape: Shape, rise: f32, span: f32, drop: f32, length: f32) -> BarrelRun {
        BarrelRun {
            barrel: Barrel::new(shape, rise, span).unwrap(),
            inlet_invert: drop,
            outlet_invert: 0.0,
            length,
            roughness: 0.013,
            bottom_roughness: None,
            entrance_loss: 0.0,
            exit_loss: 1.0,
            tolerance: 0.01,
            full_friction: FULL_FRICTION,
        }
    }

    /// bitwise replays: 6 ft circle (n 0.013) at slope 0.05 and
    /// a 6 x 8 box at slope 0.002, 100 cfs per barrel.
    #[test]
    fn critical_and_normal_depth_match_the_native_replay() {
        crate::set_power_body(crate::PowerBody::L9);
        let circle = run(Shape::Circular, 6.0, 6.0, 2.0, 40.0);
        // The replays take the slope 0.05 as given.
        assert_eq!(
            circle.barrel.critical_depth(100.0).unwrap().to_bits(),
            0x402c_3ab0
        );
        assert_eq!(circle.normal_depth_at(100.0, 0.05).to_bits(), 0x3fa8_7cfe);
        let rect = run(Shape::Box, 6.0, 8.0, 2.0, 1000.0);

        assert_eq!(
            rect.barrel.critical_depth(100.0).unwrap().to_bits(),
            0x3fd8_c2e1
        );
        assert_eq!(rect.normal_depth_at(100.0, 0.002).to_bits(), 0x4000_f8e1);
        // The full-flag crown results at the mild slope.
        let mild_circle = run(Shape::Circular, 6.0, 6.0, 2.0, 1000.0);
        assert_eq!(mild_circle.normal_depth_at(250.0, 0.002), 6.0);
        assert_eq!(rect.normal_depth_at(600.0, 0.002), 6.0);
    }

    #[test]
    fn high_limb_friction_drives_circular_profile_toward_crown() {
        crate::set_power_body(crate::PowerBody::L9);
        let circle = run(Shape::Circular, 6.0, 6.0, 25.1_f32 - 25.0, 50.0);
        let flow = 203.72;
        let outlet = f32::from_bits(0x40bc_e9b8);
        let normal = circle.normal_depth(flow);
        let critical = circle.barrel.critical_depth(flow).unwrap();
        assert!(normal < circle.barrel.upper_bound() && outlet > circle.barrel.upper_bound());
        assert!(circle.specific_energy_and_slope(outlet, flow).1 > circle.slope());
        let head = circle.march(flow, outlet, critical, normal, 0.0, 0.0);
        assert_eq!(head.state, FlowState::Partial);
        assert!(head.depths.windows(2).all(|pair| pair[0] < pair[1]));
        assert!((head.depths[15] - 5.909_072).abs() < 2e-5, "{head:?}");
    }

    #[test]
    fn full_flow_gravity_correction_uses_runtime_constants() {
        assert_eq!(FULL_FRICTION.to_bits(), 0x41e9_568b);
        let corrected = corrected_full_friction();
        assert!((corrected - 29.1436).abs() < 1.0e-3, "{corrected}");
    }

    #[test]
    fn post_choice_keeps_inlet_when_root_absent_and_inlet_depth_below_rise() {
        let barrel = run(Shape::Box, 4.0, 8.0, 0.5, 40.0);
        let boundary = Boundary {
            stage: 5.0,
            energy: 5.1,
            velocity_head: 0.1,
            force: DownstreamForce::UNKNOWN,
        };
        let head = OutletHead {
            energy: 12.0,
            full_length: 0.0,
            depths: {
                let mut d = [3.0; 16];
                d[0] = 4.0;
                d[15] = 2.5;
                d
            },
            entrance_loss: 0.2,
            exit_loss: 0.3,
            friction_loss: 0.4,
            state: FlowState::Mixed,
        };
        // Flow large enough that full_flow_root returns None for a gentle inlet_energy >= 1.5*rise.
        let (control, energy) = barrel
            .post_choice_check(
                1000.0,
                &head,
                6.6,
                head.energy,
                Control::Inlet,
                None,
                boundary,
            )
            .unwrap();
        assert_eq!(control, Control::Inlet);
        assert_eq!(energy, head.energy);
    }

    #[test]
    fn crown_flip_from_non_full_state_recomputes_full_flow_outlet_energy() {
        let barrel = BarrelRun {
            entrance_loss: 0.5,
            ..run(Shape::Box, 4.0, 8.0, 0.2, 40.0)
        };
        let flow = 100.0;
        let boundary = Boundary {
            stage: 5.0,
            energy: 5.2,
            velocity_head: 0.2,
            force: DownstreamForce::UNKNOWN,
        };
        let head = OutletHead {
            energy: 7.0,
            full_length: 10.0,
            depths: [4.0; 16],
            entrance_loss: 0.1,
            exit_loss: 0.3,
            friction_loss: 0.2,
            state: FlowState::Mixed,
        };
        let (control, new_energy) = barrel
            .post_choice_check(
                flow,
                &head,
                5.5,
                head.energy,
                Control::Inlet,
                None,
                boundary,
            )
            .unwrap();
        assert_eq!(control, Control::Outlet);
        let full_vh = barrel.barrel.velocity_head(4.0, flow);
        let expected = ((head.exit_loss + barrel.entrance_loss * full_vh)
            + barrel.full_friction(flow, barrel.length))
            + boundary.energy;
        assert_eq!(new_energy.to_bits(), expected.to_bits());
    }

    #[test]
    fn supercritical_march_returns_start_on_short_barrel_from_root() {
        let short = run(Shape::Box, 4.0, 8.0, 1.0, 12.0);
        let y = short.supercritical_march(100.0, 2.25, true, 1.7, 1.0);
        assert_eq!(y, 2.25);
    }

    #[test]
    fn supercritical_march_pre_loop_guards_return_critical_and_normal() {
        let mild = run(Shape::Box, 4.0, 8.0, 0.1, 40.0);
        assert_eq!(mild.supercritical_march(100.0, 2.0, false, 1.7, 2.5), 1.7);
        assert_eq!(mild.supercritical_march(100.0, 1.005, false, 1.7, 1.0), 1.0);
    }
}
