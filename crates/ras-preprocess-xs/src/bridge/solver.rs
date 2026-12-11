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
    pub split: Option<super::pressure::Split>,
    pub face: u8,
    /// The roadway flow exceeds the bridge's maximum weir submergence.
    pub vetoed: bool,
    /// The last sluice iteration failed.
    pub failed: bool,
}

/// One the native routine call.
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
    pub pressure: Option<PressureSolution>,
    /// High flow was tried and failed (the native routine falls back).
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
    pub momentum_error: Option<String>,
}

pub struct BridgeSolver<'a> {
    geometry: &'a BridgeGeometry,
    energy: EnergyBridge<'a>,
    /// run field A / field B: the saved (opening, weir) split.
    pub saved_split: Option<(f32, f32)>,
    /// Apply the native bracket changes.
    pub pressure_weir_bracket: bool,
    /// run field C left by the previous the native routine call (the NaN-Qmax start's
    /// receiving energy).
    pub stale_receiving: Option<f32>,
    /// Correct native defect B-1 (`docs/native-defects.md`): store the
    /// end-rule solve's own method code on its point. Native (false, the
    /// default) leaves slot i + 1's previous code there.
    pub correct_transition_codes: bool,
    /// Whether the run has rejected a subcritical momentum result. A
    /// critical-control profile has its own validity check.
    pub momentum_invalid: bool,
}

fn roadway_coupling_elevation(
    [(low_ds, high_ds), (low_us, high_us)]: [(f32, f32); 2],
    [road_ds, road_us]: [f32; 2],
    tailwater: Option<f32>,
) -> f32 {
    // When the imposed tailwater covers both roadway crests below the
    // low chords, roadway flow can bypass the pressurized bridge opening.
    let roadway = road_ds.max(road_us);
    let crest = match tailwater {
        Some(stage) if roadway < low_ds.min(low_us) && stage > roadway => roadway,
        _ => high_ds.max(high_us),
    };
    crest + 0.01
}

pub(super) fn pressure_criterion_level(stage: f32, energy: f32, fraction: f32) -> f32 {
    (energy - stage) * fraction + stage
}

impl<'a> BridgeSolver<'a> {
    pub fn new(geometry: &'a BridgeGeometry, cache: bool) -> Result<Self> {
        Ok(Self {
            geometry,
            energy: geometry.energy_solver(cache)?,
            saved_split: None,
            pressure_weir_bracket: !env_flag!("B1_NO_PRESSURE_WEIR_BRACKET"),
            stale_receiving: None,
            correct_transition_codes: false,
            momentum_invalid: false,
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
        let beds = g.sections().each_ref().map(|s| s.invert() + 0.01);
        let a_us = self.energy.pressure_opening_area(2, lc_us.max(beds[2]))?;
        let a_ds = self.energy.pressure_opening_area(1, lc_ds.max(beds[1]))?;
        let opening_area = a_us.min(a_ds);
        ensure!(
            (0.001..3.0e38).contains(&high.cd_pressure),
            "pressure coefficient outside [0.001, 3e38]"
        );
        let cd = high.cd_pressure;
        let critical = self.energy.critical(3, flow);
        // Sluice branch when the tailwater is strictly below the downstream
        // face's low chord.
        let sluice = (tailwater < lc_ds).then(|| {
            // run field E: the first (upstream) face at its full-opening
            // elevation, less its hydraulic depth A / T (exact geometry).
            let z_ref = lc_us.max(beds[2]);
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
        // the native routine: the opening energy at an opening discharge. On the sluice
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
        let d4 = roadway_coupling_elevation(
            g.chords,
            high.roadways.each_ref().map(|road| road.lowest_crest()),
            explicit_tailwater.then_some(tailwater),
        );
        let convert = |energy: &mut EnergyBridge<'_>, target: f32| -> Result<(f32, f32)> {
            let entry = match std::env::var("B1_CONVERT_ENTRY").as_deref() {
                Ok("energy") => energy.last_stages().map_or(f32::INFINITY, |s| s[3]),
                _ => f32::INFINITY,
            };
            // (method 4): z1 from the native routine record at the target.
            let record_hv = energy.path_velocity_head(3, target, flow)?;
            convert_energy(
                energy,
                flow,
                target,
                (critical.stage, critical.energy),
                entry,
                record_hv,
            )
        };
        if pressure_energy <= d4 {
            let (stage, energy, failed) = match last_sluice.get() {
                Some((z, failed)) => (z, pressure_energy, failed),
                None => {
                    // (no sluice): the native routine overwrites the working
                    // record before z1 is formed, so z1 = Et - the critical
                    // velocity head.
                    let (z, _) = if env_flag!("B1_CONVERT_EA630_ONLY") {
                        convert(&mut self.energy, pressure_energy)?
                    } else {
                        let hv_c = self.energy.exact_velocity_head(3, critical.stage, flow)?;
                        if env_flag!("B1_CONVERT_DEBUG") {
                            eprintln!(
                                "ea690 Q {flow} Et {pressure_energy} crit {} hv_c {hv_c}",
                                critical.stage
                            );
                        }
                        convert_energy(
                            &mut self.energy,
                            flow,
                            pressure_energy,
                            (critical.stage, critical.energy),
                            f32::INFINITY,
                            hv_c,
                        )?
                    };
                    // The orifice relation supplies the energy of the pressure
                    // solution. The stage search converges to a tolerance.
                    (z, pressure_energy, false)
                }
            };
            return Ok(PressureSolution {
                method: MethodCode::Pressure,
                stage,
                energy,
                tailwater,
                downstream_energy,
                opening_area,
                pressure_energy,
                split: None,
                face: 0,
                vetoed: false,
                failed,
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
        let roads = &high.roadways;
        let roadway = |face: usize, energy: f32| {
            let road = &roads[face];
            // Once the upstream blocks release, integrate the authored crest panels.
            if face == 0
                && let Some(authored) = &g.authored_upstream_roadway
                && road.section.as_ref().is_none_or(|section| {
                    section
                        .blocks
                        .iter()
                        .all(|block| !block.permanent && energy > block.elevation)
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
            let us = || roadway(0, e).flow(e, receiving_energy, tailwater);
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
        // Section-array field F: word field G of the upstream face record,
        // the level above which the opening is in flow type 3 (the face's
        // high chord + 0.01; 216.939987 on Beaver). the native lower energy
        // bound takes it + 0.01 as a third floor term, and the opening-trial
        // guards compare against it.
        let deck_top = g.upstream_deck_floor();
        let lower = (downstream_energy + 0.01)
            .max(lowest + 0.01)
            .max(deck_top + 0.01);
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
                    let z_r = last_sluice.get().map(|(z, _)| z);
                    let opens = eg <= e_r && z_r.is_none_or(|zr| b < zr);
                    if opens {
                        released.set(true);
                        init = SplitInit::at_roadway_break(q_r, eg, e_r);
                        break;
                    }
                }
                retained_break = Some(b);
            }
            if let Some(b) = retained_break
                && !released.get()
            {
                // Evaluate with the ineffective blocks still active at the break.
                // The velocity head can change when the blocks release.
                let break_energy = self.energy.path_energy(3, b, flow)?;
                if break_energy > lower {
                    let roadway_flow = weir(break_energy).total;
                    if roadway_flow < flow {
                        let opening_flow = flow - roadway_flow;
                        let opening_energy = opening(&mut self.energy, opening_flow);
                        init =
                            SplitInit::at_roadway_break(opening_flow, break_energy, opening_energy);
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
        let failed = last_sluice.get().is_some_and(|(_, f)| f) || !split.converged;
        let (stage, energy) = match last_sluice.get() {
            // Sluice path: the headwater is the last sluice stage.
            Some((z, _)) => (z, split.energy),
            None if split.converged => convert(&mut self.energy, split.energy)?,
            None => (f32::NAN, split.energy),
        };
        let vetoed = split.weir.submergence > high.max_submergence;
        Ok(PressureSolution {
            method: MethodCode::PressureWeir,
            stage,
            energy,
            tailwater,
            downstream_energy,
            opening_area,
            pressure_energy,
            face,
            vetoed,
            failed,
            split: Some(split),
        })
    }

    /// One the native routine call: the low-flow methods,
    /// the selector's low-chord test, the native routines and the saved split.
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
        let tried = !g.methods.high_energy && pressure_criterion_level(ws, eg, k) >= lc_us;
        let mut result = Call {
            flow,
            method: low.method,
            headwater: ws,
            energy: eg,
            low,
            energy_stages,
            energy_energy,
            pressure: None,
            failed: false,
        };
        if !tried {
            return Ok(result);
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
            return Ok(result);
        };
        if let Some(split) = &p.split {
            // the native routine saves the split whenever the combined path ran.
            self.saved_split = Some((split.opening, flow - split.opening));
        }
        result.failed = p.failed;
        // An opening in a crossing keeps its candidate energy for the
        // discharge balance. Standalone bridge tables enforce the weir submergence limit.
        if !p.failed && (!p.vetoed || g.uses_direct_opening_sections()) {
            // run field H is cleared once the energy answer's faces reach
            // their low chords, or its
            // energy is above the upstream face's deck top field I
            // the pressure method then wins
            // outright.
            let reached = energy_stages.is_some_and(|s| s[2] >= lc_us || s[1] >= lc_ds)
                || energy_energy > g.deck_low[1];
            let below_roadway = p.method == MethodCode::PressureWeir
                && p.tailwater < lc_ds
                && p.stage < g.deck_low[1];
            // Below the roadway, the combined result must raise the
            // headwater to displace the open-channel solution.
            let pressure_controls = reached && !below_roadway;
            if pressure_controls || ws < p.stage {
                result.method = p.method;
                result.headwater = p.stage;
                result.energy = p.energy;
            }
            // the native routine revert: the selected energy below the downstream energy.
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
        result.pressure = Some(p);
        Ok(result)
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
                yarnell_stage(self.geometry, flow, tailwater, k, YarnellReading::NATIVE)?
            };
            result.yarnell_stage = Some(y.stage);
            let low_chord = self.geometry.ceilings()[3].next_up();
            let valid = y.upstream_energy <= low_chord && y.upstream_energy >= y.downstream_energy;
            result.yarnell_valid = valid;
            result.yarnell_energy = Some(y.upstream_energy);
            if valid && methods.selected == 2 {
                result.stage = y.stage;
                result.method = MethodCode::Yarnell;
            }
        }
        // Section-array field F.
        let deck_top = self.geometry.upstream_deck_floor();
        let mut controlled_momentum = false;
        if let Some(cd) = methods.momentum_cd {
            let critical = self.energy.critical_stages(flow)?;
            let lengths = self.energy.reach_lengths();
            let reference_stages = methods
                .momentum_weight
                .then(|| momentum_reference_stages(&mut self.energy, flow, critical));
            let attempt = momentum_profile_with_control(
                self.geometry,
                flow,
                tailwater,
                cd,
                critical,
                methods.momentum_friction,
                lengths,
                energy_profile,
                reference_stages,
            );
            if let Err(e) = &attempt {
                result.momentum_error = Some(format!("{e:#}"));
                // A march with no subcritical root leaves native's best
                // trial, which then fails validity (above the low chord or
                // the deck) and sets run field D.
                if !env_flag!("B1_MOM_ERROR_NOT_STICKY") {
                    self.momentum_invalid = true;
                }
            }
            if let Ok(profile) = attempt {
                let stages = profile.stages;
                result.momentum_stage = Some(stages[3]);
                // Run field D:
                // momentum is invalid when its word-1 (upstream face) stage
                // reaches section field J or its word-2 (downstream face)
                // stage reaches field K, the faces' low chords, or its
                // energy exceeds section field F.
                let e_mom = self.energy.path_energy(3, stages[3], flow)?;
                let sticky = self.momentum_invalid && !env_flag!("B1_MOM_NOT_STICKY");
                result.momentum_valid = (!sticky || profile.downstream_face_controls)
                    && stages[1..3]
                        .iter()
                        .zip(&self.geometry.ceilings()[1..3])
                        .all(|(s, c)| s < c)
                    && e_mom <= deck_top;
                controlled_momentum = profile.downstream_face_controls && result.momentum_valid;
                if !result.momentum_valid {
                    self.momentum_invalid = true;
                }
                // The selector: bridge field L (`BR Coef` field 11)
                // = 6 selects momentum when it is valid.
                if methods.selected == 6 && result.momentum_valid {
                    result.stage = stages[3];
                    result.method = MethodCode::Momentum;
                }
            }
        }
        if methods.selected == 0 {
            let candidate = |stage: Option<f32>, valid: bool| stage.filter(|_| valid);
            let chosen = if controlled_momentum {
                MethodCode::Momentum
            } else {
                select_highest(
                    candidate(result.momentum_stage, result.momentum_valid),
                    candidate(result.yarnell_stage, result.yarnell_valid),
                    (methods.energy && energy_error.is_none()).then_some(result.energy_stage),
                )
            };
            result.method = chosen;
            result.stage = match chosen {
                MethodCode::Momentum => result.momentum_stage.unwrap_or(f32::NAN),
                MethodCode::Yarnell => result.yarnell_stage.unwrap_or(f32::NAN),
                _ => result.energy_stage,
            };
        }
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

#[cfg(test)]
mod tests {
    use super::{MethodCode, roadway_coupling_elevation, select_highest};

    #[test]
    fn wetted_roadway_below_both_low_chords_starts_coupling_earlier() {
        let chords = [(100.0, 108.0), (101.0, 109.0)];
        let roadways = [98.0, 99.0];
        assert_eq!(
            roadway_coupling_elevation(chords, roadways, Some(99.5)),
            99.01
        );
        assert_eq!(
            roadway_coupling_elevation(chords, roadways, Some(99.0)),
            109.01
        );
        assert_eq!(roadway_coupling_elevation(chords, roadways, None), 109.01);
        assert_eq!(
            roadway_coupling_elevation(chords, [98.0, 102.0], Some(103.0)),
            109.01
        );
    }

    /// Round 9, Q6: momentum first, then Yarnell or energy only when
    /// strictly higher; ties keep the earlier method; none gives 5.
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
    real: (f32, f32),
    entry: f32,
    record_hv: f32,
) -> Result<(f32, f32)> {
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
    let plain = |energy: &mut EnergyBridge<'_>| -> Result<(f32, f32)> {
        let (z, e, _) = energy_root(target, entry, hv, real, None, |z| {
            energy.exact_energy(3, z, flow).unwrap_or(f32::NAN)
        })
        .context("energy-to-stage conversion did not converge")?;
        Ok((z, e))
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
                // fails right after the native routine and leaves its stage in
                // the shared record (Junction 9.55 call 5: 84.8483582).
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
            return Ok((z, energy.exact_energy(3, z, flow)?));
        }
        // No successful interval: on the real section with the
        // real critical record.
        return plain(energy);
    }
    // Several breaks: the round-6 interval reading (the multi-break index
    // scan of is read but not established; no fixture exercises it).
    let n = breaks.len();
    // The shared result record's stage.
    let mut record = f32::INFINITY;
    let mut best: Option<f32> = None;
    let attempt = |energy: &mut EnergyBridge<'_>,
                   state: f32,
                   critical: (f32, f32),
                   preset: (f32, f32),
                   record: &mut f32| {
        if critical.1 > target {
            // fails right after the native routine; its sweep leaves the
            // critical stage in the record.
            if env_flag!("B1_CONVERT_DEBUG") {
                eprintln!(
                    "convert Q {flow} T {target} state {state} crit {critical:?}: critical energy above target"
                );
            }
            *record = critical.0;
            return None;
        }
        let r = energy_root(target, *record, hv, critical, Some(preset), |z| {
            energy
                .exact_energy_in_state(3, z, state.max(z), flow)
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
        }
        r.map(|r| r.0)
    };
    let below = |energy: &mut EnergyBridge<'_>, b: f32| energy.exact_energy_in_state(3, b, b, flow);
    let above = |energy: &mut EnergyBridge<'_>, b: f32| {
        energy.exact_energy_in_state(3, b, b.next_up(), flow)
    };
    // First interval (below B1).
    if target <= below(energy, breaks[0])? {
        let b = breaks[0];
        let critical = if z_c <= b {
            real
        } else {
            let c = energy.critical_in_state(3, flow, b, true);
            (c.stage, c.energy)
        };
        if let Some(z) = attempt(energy, b, critical, (z_c, b), &mut record) {
            best = Some(best.map_or(z, |s: f32| s.max(z)));
        }
    }
    // Interior intervals (B_{k-1}, B_k].
    for k in 1..n {
        let (lo, hi) = (breaks[k - 1], breaks[k]);
        if above(energy, lo)? < target && target <= below(energy, hi)? {
            let critical = if lo < z_c && z_c <= hi {
                real
            } else {
                let c = energy.critical_in_state(3, flow, hi, true);
                (c.stage, c.energy)
            };
            if let Some(z) = attempt(energy, hi, critical, (lo, hi), &mut record) {
                best = Some(best.map_or(z, |s: f32| s.max(z)));
            }
        }
    }
    // Last interval (above Bn).
    let b = breaks[n - 1];
    if above(energy, b)? < target {
        let critical = if b < z_c {
            real
        } else {
            let c = energy.critical_in_state(3, flow, b.next_up(), true);
            (c.stage, c.energy)
        };
        if let Some(z) = attempt(energy, b.next_up(), critical, (b, 3.4e38), &mut record) {
            best = Some(best.map_or(z, |s: f32| s.max(z)));
        }
    }
    if let Some(z) = best {
        return Ok((z, energy.exact_energy(3, z, flow)?));
    }
    // No successful interval: on the real section with the real
    // critical record (call 1 of beaver-slope-1 at 50,000 cfs, where the
    // energy at the break exceeds the target in both states).
    let entry = if env_flag!("B1_CONVERT_FALLBACK_RECORD") {
        record
    } else {
        f32::INFINITY
    };
    let (z, e, _) = energy_root(target, entry, hv, real, None, |z| {
        energy.exact_energy(3, z, flow).unwrap_or(f32::NAN)
    })
    .context("energy-to-stage conversion did not converge")?;
    Ok((z, e))
}
