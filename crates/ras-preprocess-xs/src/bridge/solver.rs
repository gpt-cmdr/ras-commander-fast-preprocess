//! Low-flow method dispatch and selection for one bridge solve.
//!
//! Selection rules established from native steady output (B1 status note):
//! the energy (standard-step) result is always computed. A selected Yarnell
//! result is kept only when its upstream energy is at or below the low chord
//! (bridge-methods specification Section 18) and not strictly below the
//! downstream energy (the end-of-bridge revert, Section 24). Otherwise the
//! energy result is used.

use anyhow::Result;

use anyhow::{Context, ensure};

use super::momentum::{momentum_profile_with_control, momentum_reference_stages};
use super::pressure::{
    Sluice, SplitControl, SplitInit, WeirFlow, energy_root, orifice_energy, pressure_weir_split,
    select_face, sluice_stage_with_area,
};
use super::{BridgeGeometry, EnergyBridge, YarnellReading, yarnell_stage};

/// Native method codes (bridge-methods specification Section 9).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MethodCode {
    Yarnell = 2,
    Wspro = 3,
    PressureWeir = 4,
    StandardStep = 5,
    Momentum = 6,
    Pressure = 7,
}

/// The pressure (method 7) or pressure plus weir (method 4) solution.
#[derive(Clone, Debug)]
pub struct PressureSolution {
    pub method: MethodCode,
    pub stage: f32,
    pub energy: f32,
    pub tailwater: f32,
    pub downstream_energy: f32,
    pub opening_area: f32,
    pub pressure_energy: f32,
    pub critical_stage: f32,
    pub critical_energy: f32,
    pub split: Option<super::pressure::Split>,
    pub face: u8,
    /// The roadway flow exceeds the bridge's maximum weir submergence.
    pub vetoed: bool,
    /// The pressure or pressure-weir solution failed.
    pub failed: bool,
    /// Pressure-only evaluation failed (used to gate Block 2 transition energy).
    pub pressure_only_failed: bool,
}

impl PressureSolution {
    fn htab_override(&self, low_chord_check: f32) -> Option<(MethodCode, f32, f32)> {
        if self.failed || self.vetoed || self.energy < low_chord_check || !self.energy.is_finite() {
            return None;
        }
        let (stage, energy) = if self.energy < self.critical_energy {
            (self.critical_stage, self.critical_energy)
        } else {
            (self.stage, self.energy)
        };
        Some((self.method, stage, energy))
    }
}

/// One bridge solver call.
#[derive(Clone, Debug)]
pub struct Call {
    pub flow: f32,
    pub method: MethodCode,
    /// Selected upstream stage.
    pub headwater: f32,
    /// Selected method's upstream energy.
    pub energy: f32,
    pub low: Headwater,
    /// The energy method's stored stages (the carry).
    pub energy_stages: Option<[f32; 4]>,
    /// The energy method's upstream energy.
    pub energy_energy: f32,
    /// Low-flow envelope water surface recorded for range Block 3 and submerged brackets.
    pub envelope_ws: f32,
    /// Low-flow envelope energy recorded for range Block 3 and submerged brackets.
    pub envelope_eg: f32,
    pub pressure: Option<PressureSolution>,
    /// High flow was tried and failed.
    pub failed: bool,
}

#[derive(Clone, Debug)]
pub struct Headwater {
    pub stage: f32,
    pub method: MethodCode,
    /// Downstream stage used by every method.
    pub tailwater: f32,
    pub energy_stage: f32,
    pub yarnell_stage: Option<f32>,
    /// Yarnell passed the low-chord and end-of-bridge tests.
    pub yarnell_valid: bool,
    /// Yarnell's own upstream energy.
    pub yarnell_energy: Option<f32>,
    pub momentum_stage: Option<f32>,
    /// Momentum's face stages are below the low chords.
    pub momentum_valid: bool,
    /// Momentum's upstream energy (pre-invalidation, used by pressure trigger).
    pub momentum_energy: Option<f32>,
    /// True when Momentum hit critical depth at the downstream face and stayed valid.
    pub controlled_momentum: bool,
    /// Pre-invalidation pressure-trigger envelope water surface and energy.
    pub pressure_trigger_ws: f32,
    pub pressure_trigger_eg: f32,
    pub momentum_error: Option<String>,
}

pub struct BridgeSolver<'a> {
    geometry: &'a BridgeGeometry,
    energy: EnergyBridge<'a>,
    wspro: Option<super::wspro::Profile<'a>>,
    /// Saved (opening, weir) split from the previous pressure-weir solve.
    pub saved_split: Option<(f32, f32)>,
    /// Apply the roadway-break bracket initialization.
    pub pressure_weir_bracket: bool,
    /// Receiving energy carried from the previous bridge call (used by NaN-Qmax start).
    pub stale_receiving: Option<f32>,
    /// Correct native defect B-1 (`docs/native-defects.md`): store the
    /// end-rule solve's own method code on its point. Native (false, the
    /// default) leaves slot i + 1's previous code there.
    pub correct_transition_codes: bool,
}

fn momentum_can_march(critical: [f32; 4], low_chord: [f32; 2], deck_top: [f32; 2]) -> bool {
    (0..2).all(|face| {
        critical[face + 1] < low_chord[face] && critical[face + 1] <= deck_top[face] + 0.01
    })
}

fn controlled_momentum_retains_stage(low: &Headwater, pressure_stage: f32) -> bool {
    low.controlled_momentum
        && low
            .momentum_stage
            .is_some_and(|stage| stage >= pressure_stage)
}

fn roadway_coupling_elevation(
    [low_ds, low_us]: [f32; 2],
    [deck_ds, deck_us]: [f32; 2],
    [road_ds, road_us]: [f32; 2],
    tailwater: f32,
) -> f32 {
    // A low roadway can pass flow before the opening reaches the deck top.
    // A receiving stage over both crests also enables the roadway path.
    let roadway = road_ds.max(road_us);
    let crest = if roadway < low_ds.min(low_us) || tailwater > roadway {
        roadway
    } else {
        deck_ds.max(deck_us)
    };
    crest + 0.01
}

fn weir_submergence_vetoed(submergence: f32, maximum: f32) -> bool {
    submergence >= maximum
}

fn invalid_pressure_result(
    stage: f32,
    energy: f32,
    low_chord: f32,
    downstream_energy: f32,
) -> bool {
    stage < low_chord || energy < downstream_energy
}

pub(super) fn pressure_criterion_level(stage: f32, energy: f32, fraction: f32) -> f32 {
    (energy - stage) * fraction + stage
}

fn meets_pressure_level(stage: f32, energy: f32, fraction: f32, check: f32) -> bool {
    pressure_criterion_level(stage, energy, fraction) >= check
}

struct WsproSolution {
    converged: bool,
    stages: [f32; 4],
    energy: f32,
}

impl WsproSolution {
    fn controls(
        &self,
        chosen_stage: f32,
        selected: i32,
        low_chords: [f32; 2],
        deck_top: f32,
    ) -> bool {
        self.converged
            && self.stages[1] < low_chords[0]
            && self.stages[2] < low_chords[1]
            && self.energy < deck_top
            && (selected == MethodCode::Wspro as i32 || self.stages[3] > chosen_stage)
    }
}

impl<'a> BridgeSolver<'a> {
    pub fn new(geometry: &'a BridgeGeometry, cache: bool) -> Result<Self> {
        Ok(Self {
            geometry,
            energy: geometry.energy_solver(cache)?,
            wspro: geometry
                .wspro
                .map(|p| super::wspro::Profile::new(p, geometry.sections(), geometry.open_faces()))
                .transpose()?,
            saved_split: None,
            pressure_weir_bracket: !env_flag!("B1_NO_PRESSURE_WEIR_BRACKET"),
            stale_receiving: None,
            correct_transition_codes: false,
        })
    }

    /// The energy method's solver (diagnostics: traces and probes).
    pub fn energy_mut(&mut self) -> &mut EnergyBridge<'a> {
        &mut self.energy
    }

    pub fn geometry(&self) -> &'a BridgeGeometry {
        self.geometry
    }

    /// The upstream face's area on the table path.
    pub fn upstream_face_area(&mut self, stage: f32) -> Result<f32> {
        self.energy.path_area(2, stage)
    }

    /// Exact upstream face area with over-deck clearing once `stage >= deck_low[1]`.
    pub fn upstream_face_area_mode4(&mut self, stage: f32) -> Result<f32> {
        self.energy
            .exact_area_mode4(2, stage, self.geometry.deck_low[1])
    }

    /// Exact upstream face opening area (without over-deck roadway flow).
    pub fn upstream_face_area_mode0(&mut self, stage: f32) -> Result<f32> {
        self.energy.exact_area_mode0(2, stage)
    }

    /// Seed the in-bridge first-trial carry (see `EnergyBridge::seed_previous`).
    pub fn seed_previous(&mut self, stages: Option<[f32; 4]>) {
        self.energy.seed_previous(stages);
    }

    /// Pressure or pressure plus weir
    /// at a flow and optional
    /// tailwater (absent: critical start). `warm` is the saved (opening,
    /// weir) split of the previous solve.
    pub fn pressure(
        &mut self,
        flow: f32,
        tailwater: Option<f32>,
        warm: Option<(f32, f32)>,
    ) -> Result<PressureSolution> {
        let g = self.geometry;
        let high = &g.high_flow;
        let [(lc_ds, hc_ds), (lc_us, _)] = g.chords;
        let explicit_tailwater = tailwater.is_some();
        let mut tailwater = self.energy.start_stage(flow, tailwater)?;
        if !explicit_tailwater && tailwater >= lc_ds {
            // A drowned opening uses the minimum-energy receiving depth.
            let inputs = &mut self.energy.critical[0];
            let original = std::mem::replace(&mut inputs.lowest_energy, true);
            let receiving = self.energy.critical(0, flow);
            self.energy.critical[0].lowest_energy = original;
            if receiving.stage >= lc_ds && receiving.stage.is_finite() {
                tailwater = receiving.stage;
            }
        }
        let downstream_energy = self.energy.exact_energy(0, tailwater, flow)?;
        // Pressure/weir setup records the downstream energy in shared run state;
        // subsequent NaN-Qmax range starts (including on later bridges in the
        // same geometry) read it until overwritten by another pressure/weir call.
        self.stale_receiving = Some(downstream_energy);
        let beds = g.sections().each_ref().map(|s| s.invert() + 0.01);
        let a_us = self.energy.pressure_opening_area(2, lc_us.max(beds[2]))?;
        let a_ds = self.energy.pressure_opening_area(1, lc_ds.max(beds[1]))?;
        let opening_area = a_us.min(a_ds);
        validate_pressure_cd_bounds(high.cd_pressure, high.cd_sluice, tailwater < lc_ds)?;
        let cd = high.cd_pressure;
        let critical = self.energy.critical(3, flow);
        // Sluice branch when the tailwater is strictly below the downstream
        // face's low chord.
        let sluice = (tailwater < lc_ds).then(|| {
            // Sluice gate hydraulic-depth reference: upstream face evaluated at
            // its maximum compiled ground-with-piers elevation (floored at invert + 0.01),
            // less exact hydraulic depth A / T.
            let us_ground_max = g.sections()[2]
                .points
                .iter()
                .map(|p| p[1])
                .fold(f32::NEG_INFINITY, f32::max);
            let z_ref = us_ground_max.max(beds[2]);
            let (a, t) = self.energy.exact_area_width(2, z_ref);
            Sluice {
                coefficient_area: high.cd_sluice * a_us,
                reference: z_ref - a / t,
                opening_top: lc_us,
                bed: beds[3],
                low_chord: g.low_chord_check,
                critical: critical.stage,
            }
        });
        // The upstream section's highest ineffective elevation: the first
        // trial of the first B_PR_SL call of the solve.
        let ineffective = g.sections()[3]
            .ineffective
            .iter()
            .filter(|b| !b.permanent)
            .map(|b| b.elevation)
            .fold(None, |m: Option<f32>, e| Some(m.map_or(e, |m| m.max(e))));
        let released = std::cell::Cell::new(false);
        let debug = std::env::var("B1_PR_DEBUG").is_ok_and(|v| {
            v.split(',')
                .any(|f| f.parse::<f32>().is_ok_and(|f| f == flow))
        });
        // Last B_PR_SL result of the solve: (stage, failed).
        let last_sluice: std::cell::Cell<Option<(f32, bool)>> = std::cell::Cell::new(None);
        // Opening energy at an opening discharge. On the sluice
        // path it is the upstream section's energy (total discharge) at the
        // last evaluated sluice stage.
        let opening = |energy: &mut EnergyBridge<'_>, q: f32| -> f32 {
            let ep = orifice_energy(q, cd, opening_area, tailwater);
            let Some(s) = sluice.as_ref() else { return ep };
            let start = if released.get() {
                ineffective.map(|_| s.bed)
            } else {
                ineffective
            };
            let automatic_area = high.cd_sluice.is_nan().then_some(a_us);
            let r = sluice_stage_with_area(s, q, ep, start, 0.01, 0.001, 20, automatic_area, |z| {
                energy.path_velocity_head(3, z, flow).unwrap_or(f32::NAN)
            });
            last_sluice.set(Some((r.stage, r.failed)));
            if debug {
                eprintln!(
                    "  B_PR_SL q {q} ep {ep} start {start:?} tw {tailwater} crit {} -> {} last {} failed {}",
                    s.critical, r.stage, r.last, r.failed
                );
            }
            energy.path_energy(3, r.last, flow).unwrap_or(f32::NAN)
        };
        let pressure_energy = opening(&mut self.energy, flow);
        let initial_sluice_failed = last_sluice.get().is_some_and(|(_, f)| f);
        let d4 = roadway_coupling_elevation(
            [lc_ds, lc_us],
            g.deck_low,
            high.roadways.each_ref().map(|road| road.lowest_crest()),
            tailwater,
        );
        let convert = |energy: &mut EnergyBridge<'_>, target: f32| {
            let entry = match std::env::var("B1_CONVERT_ENTRY").as_deref() {
                Ok("energy") => energy.last_stages().map_or(f32::INFINITY, |s| s[3]),
                _ => f32::INFINITY,
            };
            let record_hv = energy.path_velocity_head(3, target, flow)?;
            convert_energy(energy, flow, target, critical, entry, record_hv)
        };
        if pressure_energy <= d4 {
            let (stage, energy, failed) = match last_sluice.get() {
                Some((z, failed)) => (z, pressure_energy, failed),
                None => {
                    let (z, _) = if env_flag!("B1_CONVERT_EA630_ONLY") {
                        convert(&mut self.energy, pressure_energy)?
                            .context("energy-to-stage conversion did not converge")?
                    } else {
                        let hv_c = self.energy.exact_velocity_head(3, critical.stage, flow)?;
                        if env_flag!("B1_CONVERT_DEBUG") {
                            eprintln!(
                                "convert Q {flow} Et {pressure_energy} crit {} hv_c {hv_c}",
                                critical.stage
                            );
                        }
                        convert_energy(
                            &mut self.energy,
                            flow,
                            pressure_energy,
                            critical,
                            f32::INFINITY,
                            hv_c,
                        )?
                        .context("energy-to-stage conversion did not converge")?
                    };
                    (z, pressure_energy, false)
                }
            };
            let failed = failed || invalid_pressure_result(stage, energy, lc_us, downstream_energy);
            return Ok(PressureSolution {
                method: MethodCode::Pressure,
                stage,
                energy,
                tailwater,
                downstream_energy,
                opening_area,
                pressure_energy,
                critical_stage: critical.stage,
                critical_energy: critical.energy,
                split: None,
                face: 0,
                vetoed: false,
                failed,
                pressure_only_failed: failed,
            });
        }
        // The drowned roadway uses the downstream approach's interpolated
        // energy in its weir submergence correction. Below the downstream high
        // chord the correction uses the exact receiving section energy.
        let receiving_energy = if tailwater >= hc_ds {
            self.energy.path_energy(0, tailwater, flow)?
        } else {
            downstream_energy
        };
        let roadway_release_cutoff: std::cell::Cell<Option<f32>> = std::cell::Cell::new(None);
        let roads = &high.roadways;
        let roadway = |face: usize, energy: f32| {
            let road = &roads[face];
            let cutoff = roadway_release_cutoff.get();
            // Once the upstream blocks release, integrate the authored crest panels.
            if face == 0
                && let Some(authored) = &g.authored_upstream_roadway
                && road.section.as_ref().is_none_or(|section| {
                    section.blocks.iter().all(|block| {
                        !block.permanent
                            && (energy > block.elevation
                                || cutoff.is_some_and(|c| block.elevation <= c))
                    })
                })
            {
                authored
            } else {
                road
            }
        };
        let top = g.top_ground[1].max(g.top_ground[2]);
        let face = select_face(d4, top, |f, e| {
            roadway(f, e).flow(e, downstream_energy, tailwater).total
        });

        let weir = |e: f32| -> WeirFlow {
            let cutoff = roadway_release_cutoff.get();
            let us = || roadway(0, e).flow_with_cutoff(e, receiving_energy, tailwater, cutoff);
            let ds = || roads[1].flow(e, receiving_energy, tailwater);
            match face {
                2 => us(),
                3 => ds(),
                _ => {
                    let (a, b) = (us(), ds());
                    if b.total < a.total { b } else { a }
                }
            }
        };
        let lowest = match face {
            2 => roads[0].lowest_crest(),
            3 => roads[1].lowest_crest(),
            _ => roads[0].lowest_crest().min(roads[1].lowest_crest()),
        };
        let deck_top = g.upstream_deck_floor();
        let lower = (downstream_energy + 0.01)
            .max(lowest + 0.01)
            .max(deck_top + 0.01);
        if lc_us > tailwater && lc_us > d4 {
            let q_weir_lc = weir(lc_us).total;
            let q_rem = flow - q_weir_lc;
            if q_rem <= 0.0 || lc_us > pressure_energy {
                return Ok(PressureSolution {
                    method: MethodCode::PressureWeir,
                    stage: f32::NAN,
                    energy: pressure_energy,
                    tailwater,
                    downstream_energy,
                    opening_area,
                    pressure_energy,
                    critical_stage: critical.stage,
                    critical_energy: critical.energy,
                    split: None,
                    face,
                    vetoed: false,
                    failed: true,
                    pressure_only_failed: initial_sluice_failed,
                });
            }
        }
        ensure!(
            pressure_energy >= lower,
            "combined method fails: upper energy below the lower bound"
        );
        let mut init = SplitInit::default();
        // Check breaks from highest to lowest to initialize the
        // coupled opening and roadway flow brackets.
        if self.pressure_weir_bracket {
            let mut breaks = self.energy.critical_real[2].breaks.clone();
            breaks.reverse();
            let z_open = last_sluice.get().map(|(z, _)| z);
            let mut retained_break = None;
            for b in breaks {
                let mut z = b + 0.01;
                if z == b {
                    z = b + 0.1;
                }
                let eg = self.energy.path_energy(3, z, flow)?;
                if debug {
                    eprintln!(
                        "  pressure-weir bracket break {b} z {z} eg {eg} lower {lower} z_open {z_open:?}"
                    );
                }
                if eg <= lower && z_open.is_none_or(|zo| b < zo) {
                    released.set(true);
                    break;
                }
                let w = weir(eg).total;
                if w < flow {
                    let q_r = flow - w;
                    let e_r = opening(&mut self.energy, q_r);
                    if debug {
                        eprintln!(
                            "  pressure-weir bracket break {b} z {z} eg {eg} lower {lower} weir {w} q_r {q_r} e_r {e_r} z_open {z_open:?}"
                        );
                    }
                    let opens = eg <= e_r && last_sluice.get().is_none_or(|(z_r, _)| b < z_r);
                    if opens {
                        released.set(true);
                        init.tighten_at_break(q_r, eg, e_r);
                        break;
                    }
                }
                retained_break = Some(b);
            }
            if let Some(b) = retained_break
                && !released.get()
            {
                let break_energy = self.energy.path_energy(3, b, flow)?;
                if break_energy > lower {
                    let roadway_flow = weir(break_energy).total;
                    if roadway_flow < flow {
                        let opening_flow = flow - roadway_flow;
                        let opening_energy = opening(&mut self.energy, opening_flow);
                        init.tighten_at_break(opening_flow, break_energy, opening_energy);
                    }
                }
            }
        }
        let split = pressure_weir_split(
            flow,
            pressure_energy,
            lower,
            deck_top,
            SplitControl {
                tol: 0.01,
                flow_tol: 0.001,
                cap: 20,
            },
            warm,
            init,
            |q| opening(&mut self.energy, q),
            weir,
        );
        if debug {
            eprintln!(
                "  split lower {lower} upper {pressure_energy} face {face} -> opening {} energy {} converged {} weir {} trials {:?}",
                split.opening, split.energy, split.converged, split.weir.total, split.trials
            );
        }
        let (stage, energy, stage_failed) = match last_sluice.get() {
            // Sluice path: the headwater is the last sluice stage.
            Some((z, failed)) => (z, split.energy, failed),
            None if split.converged => match convert(&mut self.energy, split.energy)? {
                Some((stage, energy)) => (stage, energy, false),
                // Range classification still needs the pressure-only energy
                // when the combined method cannot resolve a stage.
                None => (f32::NAN, split.energy, true),
            },
            None => (f32::NAN, split.energy, true),
        };
        let failed = stage_failed
            || !split.converged
            || invalid_pressure_result(stage, energy, lc_us, downstream_energy);
        let vetoed = weir_submergence_vetoed(split.weir.submergence, high.max_submergence);
        Ok(PressureSolution {
            method: MethodCode::PressureWeir,
            stage,
            energy,
            tailwater,
            downstream_energy,
            opening_area,
            pressure_energy,
            critical_stage: critical.stage,
            critical_energy: critical.energy,
            face,
            vetoed,
            failed,
            pressure_only_failed: initial_sluice_failed,
            split: Some(split),
        })
    }

    /// One bridge-solver call: the low-flow methods,
    /// the selector's low-chord test, the pressure/weir solver, and the saved split.
    pub fn call(&mut self, flow: f32, tailwater: Option<f32>) -> Result<Call> {
        let g = self.geometry;
        let low = self.solve(flow, tailwater)?;
        let energy_stages = self.energy.last_stages();
        let energy_energy = self.energy.path_energy(3, low.energy_stage, flow)?;
        let (ws, eg) = match low.method {
            MethodCode::StandardStep => (low.energy_stage, energy_energy),
            _ => (low.stage, self.energy.path_energy(3, low.stage, flow)?),
        };
        let [(lc_ds, _), (lc_us, _)] = g.chords;
        let k = g.high_flow.eg_criteria;
        let check = g.low_chord_check;
        // Compute pre-invalidation low-flow envelope (WS, EG) as max of Momentum
        // and Yarnell (falling back to Energy when neither ran or single-method
        // Energy mode 1/5 is active).
        let mut mom_yarn_ws = f32::NEG_INFINITY;
        let mut mom_yarn_eg = f32::NEG_INFINITY;
        if let Some(ms) = low.momentum_stage.filter(|s| s.is_finite() && *s < 1e38) {
            let me = match low.momentum_energy {
                Some(e) if e.is_finite() => e,
                _ => self.energy.path_energy(3, ms, flow)?,
            };
            mom_yarn_ws = mom_yarn_ws.max(ms);
            mom_yarn_eg = mom_yarn_eg.max(me);
        }
        if let Some(ys) = low.yarnell_stage.filter(|s| s.is_finite() && *s < 1e38) {
            let ye = match low.yarnell_energy {
                Some(e) if e.is_finite() => e,
                _ => self.energy.path_energy(3, ys, flow)?,
            };
            mom_yarn_ws = mom_yarn_ws.max(ys);
            mom_yarn_eg = mom_yarn_eg.max(ye);
        }
        let has_mom_yarn = mom_yarn_ws.is_finite() && (g.methods.selected & !4) != 1;
        let mut env_ws = if has_mom_yarn {
            mom_yarn_ws
        } else {
            low.energy_stage
        };
        let mut env_eg = if has_mom_yarn {
            mom_yarn_eg
        } else {
            energy_energy
        };
        let criterion =
            pressure_criterion_level(low.pressure_trigger_ws, low.pressure_trigger_eg, k);
        if criterion < check {
            env_ws = ws;
            env_eg = eg;
        }
        let tried = !g.methods.high_energy
            && meets_pressure_level(low.pressure_trigger_ws, low.pressure_trigger_eg, k, check);
        let mut result = Call {
            flow,
            method: low.method,
            headwater: ws,
            energy: eg,
            low,
            energy_stages,
            energy_energy,
            envelope_ws: env_ws,
            envelope_eg: env_eg,
            pressure: None,
            failed: false,
        };
        if !tried {
            return Ok(self.finish_call(result));
        }
        if std::env::var("B1_PR_DEBUG").is_ok_and(|v| {
            v.split(',')
                .any(|f| f.parse::<f32>().is_ok_and(|f| f == flow))
        }) {
            eprintln!(
                "call q {flow} tw {:?} low {:?} stages {:?} ws {ws} eg {eg} saved {:?}",
                tailwater, result.low.method, energy_stages, self.saved_split
            );
        }
        let pressure = self.pressure(
            flow,
            tailwater.map(|_| result.low.tailwater),
            self.saved_split,
        );
        if std::env::var("B1_PR_DEBUG").is_ok_and(|v| {
            v.split(',')
                .any(|f| f.parse::<f32>().is_ok_and(|f| f == flow))
        }) {
            match &pressure {
                Ok(p) => eprintln!(
                    "  pressure {:?} stage {} energy {} pe {} failed {} vetoed {} ds_e {} split {:?}",
                    p.method,
                    p.stage,
                    p.energy,
                    p.pressure_energy,
                    p.failed,
                    p.vetoed,
                    p.downstream_energy,
                    p.split.as_ref().map(|s| (
                        s.opening,
                        s.energy,
                        s.converged,
                        s.weir.total,
                        s.weir.submergence
                    ))
                ),
                Err(e) => eprintln!("  pressure error {e:#}"),
            }
        }
        let Ok(p) = pressure else {
            result.failed = true;
            return Ok(self.finish_call(result));
        };
        if let Some(split) = &p.split {
            // the native routine saves the split whenever the combined path ran.
            self.saved_split = Some((split.opening, flow - split.opening));
        }
        result.failed = p.failed;
        let mom_beats_pressure = controlled_momentum_retains_stage(&result.low, p.stage);
        if !p.failed && !p.vetoed {
            let reached = energy_stages.is_some_and(|s| s[2] >= lc_us || s[1] >= lc_ds)
                || energy_energy > g.deck_low[1]
                || energy_energy > g.low_chord_check;
            let below_roadway = p.method == MethodCode::PressureWeir
                && p.tailwater < lc_ds
                && p.stage < g.deck_low[1];
            // Below the roadway, the combined result must raise the
            // headwater to displace the open-channel solution.
            let pressure_controls = reached && !below_roadway;
            if !mom_beats_pressure && (pressure_controls || ws < p.stage) {
                result.method = p.method;
                result.headwater = p.stage;
                result.energy = p.energy;
            } else if mom_beats_pressure {
                result.method = MethodCode::Momentum;
                result.headwater = result.low.momentum_stage.unwrap_or(ws);
                result.energy = result.low.momentum_energy.unwrap_or(eg);
            }
            // Revert when the selected energy falls below the downstream energy.
            if result.energy < p.downstream_energy {
                result.method = MethodCode::StandardStep;
                result.headwater = ws;
                result.energy = eg;
            }
        }
        // The combined method reports the energy that balances the opening
        // and roadway flows. The section energy from the stage solve remains
        // on the pressure solution and is used in the downstream-energy check.
        if result.method == MethodCode::PressureWeir
            && let Some(split) = &p.split
        {
            result.energy = split.energy;
        }
        if !mom_beats_pressure
            && !matches!(
                result.method,
                MethodCode::PressureWeir | MethodCode::Pressure
            )
            && let Some((method, stage, energy)) = p.htab_override(check)
        {
            result.method = method;
            result.headwater = stage;
            result.energy = energy;
        }
        result.pressure = Some(p);
        Ok(self.finish_call(result))
    }

    fn finish_call(&mut self, mut call: Call) -> Call {
        let wspro = (|| {
            let seed = call.energy_stages?;
            let geometry = self.geometry;
            let solution = self.wspro.as_ref()?.solve(
                &mut self.energy,
                call.flow,
                seed,
                *geometry.losses(),
                geometry.chords.map(|(low, _)| low),
                geometry.deck_low[1],
            )?;
            Some(WsproSolution {
                converged: true,
                stages: solution.stages,
                energy: solution.energy,
            })
        })();
        let g = self.geometry;
        let low_chords = g.chords.map(|(low, _)| low);
        if let Some(wspro) = wspro.filter(|profile| {
            profile.controls(
                call.headwater,
                g.methods.selected,
                low_chords,
                g.deck_low[1],
            )
        }) {
            call.method = MethodCode::Wspro;
            call.headwater = wspro.stages[3];
            call.energy = wspro.energy;
            call.envelope_ws = wspro.stages[3];
            call.envelope_eg = wspro.energy;
        }
        call
    }

    fn momentum_energies(&mut self, flow: f32, stages: [f32; 4]) -> Result<[f32; 4]> {
        let mut energies = [0.0; 4];
        for (index, stage) in stages.into_iter().enumerate() {
            energies[index] = self.energy.path_energy(index, stage, flow)?;
        }
        Ok(energies)
    }

    /// Headwater for a flow and optional tailwater (absent: critical start).
    pub fn solve(&mut self, flow: f32, tailwater: Option<f32>) -> Result<Headwater> {
        let methods = self.geometry.methods;
        let automatic_boundary = tailwater.is_none();
        let tailwater = self.energy.start_stage(flow, tailwater)?;
        let energy = self
            .energy
            .solve_profile(flow, Some(tailwater), automatic_boundary);
        let energy_profile = energy.as_ref().ok().map(|p| p.stages);
        let mut result = Headwater {
            stage: f32::NAN,
            method: MethodCode::StandardStep,
            tailwater,
            energy_stage: f32::NAN,
            yarnell_stage: None,
            yarnell_valid: false,
            yarnell_energy: None,
            momentum_stage: None,
            momentum_valid: false,
            momentum_energy: None,
            controlled_momentum: false,
            pressure_trigger_ws: tailwater,
            pressure_trigger_eg: tailwater,
            momentum_error: None,
        };
        let energy_error = match energy {
            Ok(profile) => {
                result.stage = profile.stages[3];
                result.energy_stage = profile.stages[3];
                None
            }
            Err(e) => Some(e),
        };
        if let Some(k) = methods.yarnell_k {
            let y = if self.geometry.tables.enabled {
                super::yarnell::yarnell_htab(self.geometry, &mut self.energy, flow, tailwater, k)?
            } else {
                let mut y =
                    yarnell_stage(self.geometry, flow, tailwater, k, YarnellReading::NATIVE)?;
                let floor = self.energy.critical(3, flow).stage;
                if y.stage <= floor {
                    y.stage = floor;
                    y.critical_invalid = true;
                    y.upstream_energy = self.energy.path_energy(3, y.stage, flow)?;
                }
                y.momentum_check_exceeded = super::momentum::yarnell_class_b(
                    self.geometry,
                    &self.energy,
                    flow,
                    y.stage,
                    k,
                )?;
                y
            };
            result.yarnell_stage = Some(y.stage);
            let low_chord = self.geometry.low_chord_check;
            let lc_us = self.geometry.chords[1].0;
            let blocked = y.stage >= lc_us
                && self.energy.pier_area(1, lc_us).is_some_and(|area| {
                    self.energy
                        .pressure_opening_area(2, lc_us)
                        .is_ok_and(|opening| area >= opening)
                });
            let valid = !y.critical_invalid
                && !(y.momentum_check_exceeded && y.stage >= lc_us)
                && !blocked
                && y.upstream_energy <= low_chord
                && y.upstream_energy > y.downstream_energy;
            result.yarnell_valid = valid;
            result.yarnell_energy = Some(y.upstream_energy);
            if valid && methods.selected == 2 {
                result.stage = y.stage;
                result.method = MethodCode::Yarnell;
            }
        }
        let deck_top = self.geometry.upstream_deck_floor();
        let [(lc_ds, _), (lc_us, _)] = self.geometry.chords;
        let mut controlled_momentum = false;
        if let Some(cd) = methods.momentum_cd {
            let critical = self.energy.critical_stages(flow)?;
            if momentum_can_march(critical, [lc_ds, lc_us], self.geometry.deck_low) {
                let lengths = self.energy.reach_lengths();
                let reference_stages = methods
                    .momentum_weight
                    .then(|| momentum_reference_stages(&mut self.energy, flow, critical));
                let run_march = |reference_stages| {
                    momentum_profile_with_control(
                        self.geometry,
                        flow,
                        tailwater,
                        cd,
                        critical,
                        methods.momentum_friction,
                        lengths,
                        energy_profile,
                        reference_stages,
                    )
                };
                let mut attempt = run_march(reference_stages);
                if reference_stages.is_some()
                    && let Ok(profile) = &attempt
                    && profile.complete
                    && profile.retry_without_weight(self.momentum_energies(flow, profile.stages)?)
                {
                    attempt = run_march(None);
                }
                match attempt {
                    Ok(profile) if profile.complete => {
                        let mut stages = profile.stages;
                        let [ds, face_ds, face_us, us] = self.momentum_energies(flow, stages)?;
                        let mut valid = true;
                        if profile.downstream_face_controls {
                            if ds > face_ds.min(face_us) || ds > us {
                                match self.energy.solve_from_downstream_face(flow, stages) {
                                    Ok(step) => stages[2..].copy_from_slice(&step.stages[2..]),
                                    Err(_) => valid = false,
                                }
                            }
                        } else if ds > us || face_ds.max(face_us) > us + 0.03 {
                            valid = false;
                        }
                        let upstream = self.energy.path_energy(3, stages[3], flow)?;
                        result.momentum_stage = Some(stages[3]);
                        result.momentum_energy = Some(upstream);
                        result.momentum_valid =
                            valid && stages[1] < lc_ds && stages[2] < lc_us && upstream <= deck_top;
                        controlled_momentum =
                            profile.downstream_face_controls && result.momentum_valid;
                        // High-flow Standard Step continues to control its
                        // single-method profile when low-flow Standard Step is disabled.
                        let select_control = controlled_momentum
                            && (methods.selected == 0 || methods.energy || !methods.high_energy);
                        if result.momentum_valid && (select_control || methods.selected == 6) {
                            result.stage = stages[3];
                            result.method = MethodCode::Momentum;
                        }
                    }
                    Ok(_) => result.momentum_error = Some("no subcritical momentum profile".into()),
                    Err(error) => result.momentum_error = Some(format!("{error:#}")),
                }
            }
        }
        if methods.selected == 0 && !controlled_momentum {
            let candidate = |stage: Option<f32>, valid: bool| stage.filter(|_| valid);
            let chosen = select_highest(
                candidate(result.momentum_stage, result.momentum_valid),
                candidate(result.yarnell_stage, result.yarnell_valid),
                (methods.energy && energy_error.is_none()).then_some(result.energy_stage),
            );
            result.method = chosen;
            result.stage = match chosen {
                MethodCode::Momentum => result.momentum_stage.unwrap_or(f32::NAN),
                MethodCode::Yarnell => result.yarnell_stage.unwrap_or(f32::NAN),
                _ => result.energy_stage,
            };
        }
        result.controlled_momentum = controlled_momentum;
        // Pre-invalidation pressure-trigger envelope (ws, eg): combines the
        // selected low-flow method with pre-invalidation Momentum and Yarnell
        // (when Yarnell EG >= downstream EG) using max.
        let sel_ws = if result.stage.is_finite() && result.stage < 1.0e38 {
            result.stage
        } else {
            tailwater
        };
        let sel_eg = self
            .energy
            .path_energy(3, sel_ws, flow)
            .unwrap_or(tailwater);
        let mut trig_ws = sel_ws;
        let mut trig_eg = sel_eg;
        if controlled_momentum {
            trig_ws = result.momentum_stage.unwrap_or(sel_ws);
            trig_eg = result.momentum_energy.unwrap_or(sel_eg);
        } else {
            if (methods.selected == 0 || methods.selected == 6)
                && let (Some(ms), Some(me)) = (result.momentum_stage, result.momentum_energy)
                && ms < 1.0e38
            {
                trig_ws = trig_ws.max(ms);
                trig_eg = trig_eg.max(me);
            }
            if (methods.selected == 0 || methods.selected == 2)
                && let (Some(ys), Some(ye)) = (result.yarnell_stage, result.yarnell_energy)
                && ys < 1.0e38
                && ye
                    >= self
                        .energy
                        .path_energy(0, tailwater, flow)
                        .unwrap_or(f32::NEG_INFINITY)
            {
                trig_ws = trig_ws.max(ys);
                trig_eg = trig_eg.max(ye);
            }
        }
        result.pressure_trigger_ws = trig_ws;
        result.pressure_trigger_eg = trig_eg;
        match energy_error {
            Some(e) if result.method == MethodCode::StandardStep => Err(e),
            _ => Ok(result),
        }
    }
}

/// The selector with bridge field L = 0
/// a running candidate over the headwater (upstream-section) stages
/// in the fixed order momentum, Yarnell, energy. The first valid answer
/// becomes the candidate; a later one replaces it only when its stage is
/// strictly higher, so ties keep the earlier method. With no candidate the
/// answer is the energy method (5). Each argument is the method's stage when
/// it was computed, valid and (momentum, energy) enabled. Method 1
/// is never enabled here.
pub fn select_highest(
    momentum: Option<f32>,
    yarnell: Option<f32>,
    energy: Option<f32>,
) -> MethodCode {
    let mut chosen: Option<(MethodCode, f32)> = None;
    let mut stage = -3.4e38f32;
    for (method, s) in [
        (MethodCode::Momentum, momentum),
        (MethodCode::Yarnell, yarnell),
        (MethodCode::StandardStep, energy),
    ] {
        let Some(s) = s else { continue };
        if s >= 1.0e38 {
            continue;
        }
        if chosen.is_none() || s > stage {
            chosen = Some((method, s));
            stage = s;
        }
    }
    chosen.map_or(MethodCode::StandardStep, |c| c.0)
}

fn validate_pressure_cd_bounds(
    cd_pressure: f32,
    cd_sluice: f32,
    sluice_branch: bool,
) -> Result<()> {
    ensure!(
        (0.001..=3.0e38).contains(&cd_pressure),
        "pressure coefficient outside [0.001, 3e38]"
    );
    if sluice_branch && !cd_sluice.is_nan() {
        ensure!(
            (0.001..=3.0e38).contains(&cd_sluice),
            "submerged inlet coefficient outside [0.001, 3e38]"
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{
        MethodCode, roadway_coupling_elevation, select_highest, validate_pressure_cd_bounds,
    };

    #[test]
    #[ignore = "requires the pinned Mountain Road Bridge HDF"]
    fn pressure_range_retains_pressure_energy_when_stage_conversion_fails() -> anyhow::Result<()> {
        let path = std::env::var_os("RAS_PREPROCESS_PRESSURE_RANGE_FIXTURE")
            .expect("set RAS_PREPROCESS_PRESSURE_RANGE_FIXTURE");
        let hdf =
            ras_commander_fast_preprocess_hdf::GeometryHdf::open(std::path::Path::new(&path))?;
        let (_, bridge) =
            crate::bridge::read_bridges(&hdf, crate::bridge::Friction::AverageConveyance)?
                .into_iter()
                .find(|(name, _)| name.ends_with("(58673)"))
                .expect("Mountain Road Bridge fixture");
        let bridge = bridge?;
        let mut solver = super::BridgeSolver::new(&bridge, false)?;
        let range = solver.range()?;
        let first = &range.calls[0];
        assert_eq!(first.method, MethodCode::StandardStep);
        assert!(first.failed);
        let pressure = first
            .pressure
            .as_ref()
            .expect("pressure-only energy record");
        assert!(pressure.failed);
        assert!(!pressure.pressure_only_failed);
        assert!(pressure.pressure_energy.is_finite());
        assert!(pressure.split.as_ref().is_some_and(|split| split.converged));
        assert!((38_560.0..38_565.0).contains(&range.low));
        assert!((39_526.0..39_530.0).contains(&range.transition.expect("pressure transition")));
        Ok(())
    }

    #[test]
    fn htab_pressure_override_checks_threshold_and_uses_critical_energy_floor() {
        let mut pressure = super::PressureSolution {
            method: MethodCode::Pressure,
            stage: 9.0,
            energy: 11.0,
            tailwater: 7.0,
            downstream_energy: 8.0,
            opening_area: 100.0,
            pressure_energy: 11.0,
            critical_stage: 10.0,
            critical_energy: 12.0,
            split: None,
            face: 0,
            vetoed: false,
            failed: false,
            pressure_only_failed: false,
        };
        assert_eq!(
            pressure.htab_override(11.0),
            Some((MethodCode::Pressure, 10.0, 12.0))
        );
        assert_eq!(pressure.htab_override(11.0_f32.next_up()), None);
        pressure.method = MethodCode::PressureWeir;
        pressure.energy = 13.0;
        assert_eq!(
            pressure.htab_override(11.0),
            Some((MethodCode::PressureWeir, 9.0, 13.0))
        );
        pressure.vetoed = true;
        assert_eq!(pressure.htab_override(11.0), None);
    }

    #[test]
    fn authored_pressure_check_uses_energy_at_an_inclusive_boundary() {
        assert!(!super::meets_pressure_level(9.5, 10.0, 0.0, 10.0));
        assert!(super::meets_pressure_level(9.5, 10.0, 1.0, 10.0));
        assert!(!super::meets_pressure_level(
            9.5,
            10.0,
            1.0,
            10.0_f32.next_up()
        ));
    }

    #[test]
    fn pressure_and_sluice_cd_bounds_are_inclusive_on_both_endpoints() {
        assert!(validate_pressure_cd_bounds(0.001, f32::NAN, true).is_ok());
        assert!(validate_pressure_cd_bounds(3.0e38, 3.0e38, true).is_ok());
        assert!(validate_pressure_cd_bounds(0.0009, 0.5, false).is_err());
        assert!(validate_pressure_cd_bounds(3.1e38, 0.5, false).is_err());
        assert!(validate_pressure_cd_bounds(0.8, 0.0009, true).is_err());
        assert!(validate_pressure_cd_bounds(0.8, 0.0009, false).is_ok());
    }

    #[test]
    fn weir_submergence_at_the_maximum_is_vetoed() {
        assert!(!super::weir_submergence_vetoed(1.0_f32.next_down(), 1.0));
        assert!(super::weir_submergence_vetoed(1.0, 1.0));
    }

    #[test]
    fn stepped_deck_uses_low_deck_elevation_for_coupling() {
        let elevation =
            roadway_coupling_elevation([579.0, 580.0], [581.6, 581.6], [581.6, 586.2], 579.0);
        assert_eq!(elevation, 581.6_f32 + 0.01);
    }

    #[test]
    fn pressure_result_respects_upstream_chord_and_downstream_energy() {
        assert!(!super::invalid_pressure_result(11.0, 12.0, 11.0, 12.0));
        assert!(super::invalid_pressure_result(
            11.0_f32.next_down(),
            12.0,
            11.0,
            12.0
        ));
        assert!(super::invalid_pressure_result(
            11.0,
            12.0_f32.next_down(),
            11.0,
            12.0
        ));
    }

    #[test]
    fn coupling_starts_earlier_for_a_submerged_roadway_or_low_bypass() {
        let low_chords = [100.0, 101.0];
        let deck_low = [108.0, 109.0];
        let just_below_low_chord = 100.0_f32.next_down();
        assert_eq!(
            roadway_coupling_elevation(low_chords, deck_low, [98.0, just_below_low_chord], 97.0),
            just_below_low_chord + 0.01
        );
        assert_eq!(
            roadway_coupling_elevation(low_chords, deck_low, [98.0, 100.0], 97.0),
            109.01
        );
        let crests = [98.0, 102.0];
        assert_eq!(
            roadway_coupling_elevation(low_chords, deck_low, crests, 102.0_f32.next_down()),
            109.01
        );
        assert_eq!(
            roadway_coupling_elevation(low_chords, deck_low, crests, 102.0),
            109.01
        );
        assert_eq!(
            roadway_coupling_elevation(low_chords, deck_low, crests, 102.0_f32.next_up()),
            102.01
        );
    }

    /// Round 9, Q6: momentum first, then Yarnell or energy only when
    /// strictly higher; ties keep the earlier method; none gives 5.
    #[test]
    fn controlling_momentum_retains_its_stage_on_a_pressure_tie() {
        let mut low = super::Headwater {
            stage: 10.0,
            method: MethodCode::Momentum,
            tailwater: 8.0,
            energy_stage: 9.0,
            yarnell_stage: None,
            yarnell_valid: false,
            yarnell_energy: None,
            momentum_stage: Some(10.0),
            momentum_valid: true,
            momentum_energy: Some(10.2),
            controlled_momentum: true,
            pressure_trigger_ws: 10.0,
            pressure_trigger_eg: 10.2,
            momentum_error: None,
        };
        assert!(super::controlled_momentum_retains_stage(&low, 10.0));
        assert!(!super::controlled_momentum_retains_stage(
            &low,
            10.0f32.next_up()
        ));
        low.controlled_momentum = false;
        assert!(!super::controlled_momentum_retains_stage(&low, 10.0));
    }

    #[test]
    fn multi_break_conversion_outside_the_break_energies_uses_the_real_section()
    -> anyhow::Result<()> {
        use super::super::{EnergyBridge, Friction, ReachLoss};
        use crate::IneffectiveBlock;

        let mut section = super::super::tests::rectangular_section();
        section.ineffective = vec![
            IneffectiveBlock {
                left: 0.0,
                right: 2.0,
                elevation: 12.0,
                permanent: false,
            },
            IneffectiveBlock {
                left: 8.0,
                right: 10.0,
                elevation: 14.0,
                permanent: false,
            },
        ];
        let loss = ReachLoss {
            lengths: [0.0; 3],
            contraction: 0.0,
            expansion: 0.0,
            friction: Friction::AverageSlope,
        };
        let mut energy = EnergyBridge::new([&section; 4], [20.0; 4], [loss; 3], false)?;
        let flow = 25.0;
        let real = energy.critical(3, flow);
        assert_eq!(energy.critical_real[3].breaks, vec![12.0, 14.0]);
        let target = energy.exact_energy(3, 17.0, flow)?;
        let by_intervals = super::convert_energy(&mut energy, flow, target, real, f32::NAN, 0.0)?;
        energy.critical_real[3].breaks.clear();
        let plain = super::convert_energy(&mut energy, flow, target, real, f32::NAN, 0.0)?;
        assert!(plain.is_some());
        assert_eq!(by_intervals, plain);
        Ok(())
    }

    #[test]
    fn rejected_momentum_trial_does_not_change_the_next_call() -> anyhow::Result<()> {
        use super::super::{Friction, read_bridges};
        use ras_commander_fast_preprocess_hdf::GeometryHdf;

        let Some(root) = std::env::var_os("RAS_PREPROCESS_BRIDGE_FIXTURES") else {
            return Ok(());
        };
        let path =
            std::path::PathBuf::from(root).join("junctionhyd-p01/JunctionHydraulics.g01.hdf");
        let hdf = GeometryHdf::open(&path)?;
        let bridge = read_bridges(&hdf, Friction::AverageConveyance)?
            .into_iter()
            .find(|(name, _)| name.ends_with("(0.22)"))
            .expect("Butte Creek bridge")
            .1?;
        let flow = 78.25;
        let expected = super::BridgeSolver::new(&bridge, false)?.solve(flow, None)?;
        assert!(expected.momentum_valid);

        let mut solver = super::BridgeSolver::new(&bridge, false)?;
        let large = solver.solve(15_074.023, None)?;
        assert!(!large.momentum_valid);
        solver.seed_previous(None);
        let actual = solver.solve(flow, None)?;
        assert_eq!(actual.momentum_valid, expected.momentum_valid);
        assert_eq!(
            actual.momentum_stage.map(f32::to_bits),
            expected.momentum_stage.map(f32::to_bits)
        );
        Ok(())
    }

    #[test]
    fn momentum_critical_guards_apply_to_each_call() {
        let low_chord = [10.0, 11.0];
        let deck_top = [12.0, 13.0];
        assert!(!super::momentum_can_march(
            [0.0, 10.0, 9.0, 0.0],
            low_chord,
            deck_top
        ));
        assert!(super::momentum_can_march(
            [0.0, 9.0, 9.0, 0.0],
            low_chord,
            deck_top
        ));
        assert!(!super::momentum_can_march(
            [0.0, 9.0, 11.0, 0.0],
            low_chord,
            deck_top
        ));
        assert!(super::momentum_can_march(
            [0.0, 9.0, 9.0, 0.0],
            low_chord,
            deck_top
        ));
    }

    #[test]
    fn wspro_hook_uses_the_selected_code_and_strict_stage_bounds() {
        let mut candidate = super::WsproSolution {
            converged: true,
            stages: [7.0, 8.0, 9.0, 10.0],
            energy: 10.2,
        };
        assert_eq!(MethodCode::Wspro as i32, 3);
        assert!(candidate.controls(10.0, 3, [9.0, 10.0], 12.0));
        assert!(!candidate.controls(10.0, 1, [9.0, 10.0], 12.0));
        assert!(candidate.controls(9.0, 1, [9.0, 10.0], 12.0));
        assert!(!candidate.controls(9.0, 3, [9.0, 9.0], 12.0));
        assert!(!candidate.controls(9.0, 3, [8.0, 10.0], 12.0));
        assert!(candidate.controls(9.0, 0, [9.0, 10.0], 12.0));
        assert!(!candidate.controls(10.1, 0, [9.0, 10.0], 12.0));
        assert!(!candidate.controls(9.0, 3, [9.0, 10.0], 10.2));
        candidate.converged = false;
        assert!(!candidate.controls(9.0, 3, [9.0, 10.0], 12.0));
    }

    #[test]
    fn highest_selector_order_and_ties() {
        use MethodCode::*;
        assert_eq!(select_highest(Some(10.0), Some(10.0), Some(10.0)), Momentum);
        assert_eq!(select_highest(Some(10.0), Some(10.5), Some(10.2)), Yarnell);
        assert_eq!(
            select_highest(Some(10.0), Some(9.0), Some(10.2)),
            StandardStep
        );
        assert_eq!(select_highest(None, Some(9.0), Some(9.0)), Yarnell);
        assert_eq!(select_highest(None, None, Some(9.0)), StandardStep);
        assert_eq!(select_highest(Some(11.0), None, None), Momentum);
        assert_eq!(select_highest(None, None, None), StandardStep);
        assert_eq!(select_highest(Some(3.4e38), Some(9.0), None), Yarnell);
    }
}

/// The energy-to-stage wrapper on the upstream section
/// With one break b, the driver compares the
/// target with the section's energy at b with the blocks active (E_act) and
/// released (E_rel):
/// - target outside (E_rel, E_act): one root solve in the original state;
/// - otherwise the intervals, each on a forced-state copy sharing one result
///   record: [z_c, b] with the blocks active, then [b, inf) with the blocks
///   released. If the critical energy exceeds the target in the first
///   interval, the next interval starts from that critical stage. The stored
///   stage is the highest successful one; its energy is the real section's.
///
/// `record_hv` is word 3 of the working record when the driver forms z1 =
/// target - record_hv: the critical record's
/// velocity head through (the native no-sluice pressure branch, where
/// the native routine overwrites the working record first), the native routine record at the
/// target through (method 4). replaces z1 by target - the
/// exact velocity head at the target only when z1 >= target or z1 is below
/// critical.
fn convert_energy(
    energy: &mut EnergyBridge<'_>,
    flow: f32,
    target: f32,
    critical_real: super::Critical,
    entry: f32,
    record_hv: f32,
) -> Result<Option<(f32, f32)>> {
    let real = (critical_real.stage, critical_real.energy);
    let hv = if env_flag!("B1_CONVERT_TABLE_HV") {
        energy.path_velocity_head(3, target, flow)?
    } else {
        energy.exact_velocity_head(3, target, flow)?
    };
    let entry = if entry.is_finite() {
        entry
    } else {
        target - record_hv
    };
    let breaks = energy.critical_real[3].breaks.clone();
    let z_c = real.0;
    let debug = env_flag!("B1_CONVERT_DEBUG");
    let plain = |energy: &mut EnergyBridge<'_>| {
        Ok(energy_root(target, entry, hv, real, None, |z| {
            energy.exact_energy(3, z, flow).unwrap_or(f32::NAN)
        })
        .map(|(stage, energy, _)| (stage, energy)))
    };
    if breaks.is_empty() || env_flag!("B1_CONVERT_PLAIN") {
        return plain(energy);
    }
    if let [b] = breaks[..] {
        use super::{FORCED_ACTIVE, FORCED_RELEASED};
        let e_act = energy.exact_energy_in_state(3, b, FORCED_ACTIVE, flow)?;
        let e_rel = energy.exact_energy_in_state(3, b, FORCED_RELEASED, flow)?;
        if debug {
            eprintln!(
                "convert Q {flow} T {target} hv {hv} b {b} E_act {e_act} E_rel {e_rel} z_c {real:?}"
            );
        }
        // Both branches can contain a root only between their energies at the
        // break. Outside that interval, search the real section using the
        // target energy as the upper stage bound.
        if target >= e_act || target <= e_rel {
            return plain(energy);
        }
        let mut record = entry;
        let mut best: Option<f32> = None;
        let mut attempt = |energy: &mut EnergyBridge<'_>,
                           state: f32,
                           preset: (f32, f32),
                           inside: bool| {
            let critical = if inside {
                real
            } else {
                let c = energy.critical_in_state(3, flow, state, false);
                (c.stage, c.energy)
            };
            if critical.1 > target {
                if debug {
                    eprintln!("  state {state} crit {critical:?}: critical energy above target");
                }
                record = critical.0;
                return;
            }
            let r = energy_root(target, record, hv, critical, Some(preset), |z| {
                energy
                    .exact_energy_in_state(3, z, state, flow)
                    .unwrap_or(f32::NAN)
            });
            if debug {
                eprintln!(
                    "  state {state} crit {critical:?} preset {preset:?} entry {record} -> {r:?}"
                );
            }
            if let Some((z, _, _)) = r {
                record = z;
                best = Some(best.map_or(z, |s: f32| s.max(z)));
            }
        };
        attempt(energy, FORCED_ACTIVE, (z_c, b), z_c <= b);
        attempt(energy, FORCED_RELEASED, (b, 3.4e38), b < z_c);
        if let Some(z) = best {
            return Ok(Some((z, energy.exact_energy(3, z, flow)?)));
        }
        return plain(energy);
    }
    // Multiple breaks: pre-scan break energies in both states; only split into
    // forced-state intervals when target is bracketed by some E_below > target
    // and some E_above < target.
    let n = breaks.len();
    let below = |energy: &mut EnergyBridge<'_>, b: f32| energy.exact_energy_in_state(3, b, b, flow);
    let above = |energy: &mut EnergyBridge<'_>, b: f32| {
        energy.exact_energy_in_state(3, b, b.next_up(), flow)
    };
    let mut e_below = Vec::with_capacity(n);
    let mut e_above = Vec::with_capacity(n);
    for &b in &breaks {
        e_below.push(below(energy, b)?);
        e_above.push(above(energy, b)?);
    }
    let has_below = e_below.iter().any(|&e| e > target);
    let has_above = e_above.iter().any(|&e| target > e);
    if !(has_below && has_above) {
        return plain(energy);
    }
    let mut record = entry;
    let mut best: Option<f32> = None;
    let mut tried = 0usize;
    let mut last_tried_stage = entry;
    let crit_alt_min = critical_real.alt_stage;
    let alt_gate = critical_real
        .alt_energy
        .is_some_and(|e_alt| real.1 >= target && target >= e_alt);
    let attempt = |energy: &mut EnergyBridge<'_>,
                   state: f32,
                   critical: (f32, f32),
                   preset: (f32, f32),
                   record: &mut f32,
                   tried: &mut usize,
                   last_tried_stage: &mut f32| {
        *tried += 1;
        if critical.1 > target {
            if env_flag!("B1_CONVERT_DEBUG") {
                eprintln!(
                    "convert Q {flow} T {target} state {state} crit {critical:?}: critical energy above target"
                );
            }
            *record = critical.0;
            *last_tried_stage = critical.0;
            return None;
        }
        let r = energy_root(target, *record, hv, critical, Some(preset), |z| {
            energy
                .exact_energy_in_state(3, z, state, flow)
                .unwrap_or(f32::NAN)
        });
        if env_flag!("B1_CONVERT_DEBUG") {
            eprintln!(
                "convert Q {flow} T {target} state {state} crit {critical:?} preset {preset:?} entry {} -> {:?}",
                *record, r
            );
        }
        if let Some((z, _, _)) = &r {
            *record = *z;
            *last_tried_stage = *z;
        }
        r.map(|r| r.0)
    };
    let accept = |best: &mut Option<f32>, z: f32| {
        if alt_gate && crit_alt_min.is_some_and(|alt| z < alt) {
            return;
        }
        *best = Some(best.map_or(z, |s: f32| s.max(z)));
    };
    // First interval (below B1).
    if target <= e_below[0] {
        let b = breaks[0];
        let critical = if z_c <= b {
            real
        } else {
            let c = energy.critical_in_state(3, flow, b, false);
            (c.stage, c.energy)
        };
        if let Some(z) = attempt(
            energy,
            b,
            critical,
            (z_c, b),
            &mut record,
            &mut tried,
            &mut last_tried_stage,
        ) {
            accept(&mut best, z);
        }
    }
    // Interior intervals (B_{k-1}, B_k].
    for k in 1..n {
        let (lo, hi) = (breaks[k - 1], breaks[k]);
        if e_above[k - 1] < target && target <= e_below[k] {
            let critical = if lo < z_c && z_c <= hi {
                real
            } else {
                let c = energy.critical_in_state(3, flow, hi, false);
                (c.stage, c.energy)
            };
            if let Some(z) = attempt(
                energy,
                hi,
                critical,
                (lo, hi),
                &mut record,
                &mut tried,
                &mut last_tried_stage,
            ) {
                accept(&mut best, z);
            }
        }
    }
    // Last interval (above Bn).
    let b = breaks[n - 1];
    if e_above[n - 1] < target {
        let critical = if b < z_c {
            real
        } else {
            let c = energy.critical_in_state(3, flow, b.next_up(), false);
            (c.stage, c.energy)
        };
        if let Some(z) = attempt(
            energy,
            b.next_up(),
            critical,
            (b, 3.4e38),
            &mut record,
            &mut tried,
            &mut last_tried_stage,
        ) {
            accept(&mut best, z);
        }
    }
    if let Some(z) = best {
        return Ok(Some((z, energy.exact_energy(3, z, flow)?)));
    }
    if tried == 0 {
        return plain(energy);
    }
    Ok(Some((
        last_tried_stage,
        energy.exact_energy(3, last_tried_stage, flow)?,
    )))
}
