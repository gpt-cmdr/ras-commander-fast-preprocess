//! Experimental single-point bridge hydraulics for HEC-RAS 7.0.2.
mod critical;
pub(crate) use critical::minimum_depth as minimum_depth_floor;
mod energy;
pub(crate) mod geometry;
pub mod table;

use std::collections::HashMap;

use anyhow::{Context, Result, ensure};
use energy::{HydraulicPoint, StepInit, StepSection, upstream_step};

use crate::{PreparedSection, Section, VALUE_COLUMNS};

pub use energy::{Friction, ReachLoss, TrialRule};

/// The conversion's forced ineffective-flow states
/// as `state` arguments: every block raised to 1e32 (active at
/// any stage) or lowered to the bed (released at any stage).
pub const FORCED_ACTIVE: f32 = f32::MIN;
pub const FORCED_RELEASED: f32 = f32::MAX;
pub use critical::{
    Critical, CriticalEnergy, CriticalInputs, Parabolic, SectionEnergy, critical_water_surface,
    parabolic_critical,
};

mod generator;
mod range;
mod replay;
pub use generator::{
    cleanup_headwater, extension_flow, free_flow_discharges, free_flow_grid, grid_indices,
    lower_tailwater, tailwaters,
};
pub use range::{Block, RangeRecord, RangeTrial, blend_trial, range_search};
mod momentum;
pub use momentum::{
    MomentumTable, TableBase, effective_hydrostatic_moment, hydrostatic_moment, momentum_profile,
};
mod htab;
mod solver;
pub use htab::{FreeFlow, Range, SubmergedCurve};
pub mod encroach;
pub mod finalize;
pub mod pressure;
pub mod quad;
pub mod submerged;
mod wspro;
mod yarnell;
pub use geometry::{
    BridgeGeometry, HighFlow, HtabRequest, Methods, htab_requests, read_bridges, text8,
    validate_energy_deck_bridge_structure, validate_flat_bridge, validate_flat_bridge_structure,
};
pub use replay::{
    CriticalReplay, SectionHydraulics, StepReplay, computed_at, critical_stage_at,
    energy_and_flows_at, friction_slope_at, parabolic_stage_at, parabolic_start, properties_at,
    replay_step, steady_critical_at,
};
pub use solver::{BridgeSolver, Call, Headwater, MethodCode, PressureSolution};
pub use yarnell::{YarnellReading, YarnellResult, yarnell_stage};

#[derive(Clone, Copy, Debug)]
pub struct EnergyProfile {
    /// Downstream approach, downstream face, upstream face, upstream approach.
    pub stages: [f32; 4],
    pub residuals: [f32; 3],
    pub iterations: [usize; 3],
}

/// Solve successive upstream steps using the D1 hydraulic evaluator. Each cache
/// belongs to one immutable prepared section. Its geometry and evaluator mode
/// stay fixed for the lifetime of the cache.
pub struct EnergyBridge<'a> {
    authored: [&'a Section; 4],
    critical: [CriticalInputs; 4],
    /// Plan `Critical Tol` (native critical-control word 0).
    pub critical_tol: f32,
    sections: [PreparedSection<'a>; 4],
    inverts: [f32; 4],
    /// Unknown-section bed of the trial window and below-bed rule.
    pub beds: [f32; 4],
    ceilings: [f32; 4],
    losses: [ReachLoss; 3],
    cache: Option<[HashMap<u32, [f32; VALUE_COLUMNS]>; 4]>,
    pub rule: TrialRule,
    /// Ground under each pier at the two faces (experiment only).
    pier_ground: [Vec<Vec<[f32; 2]>>; 4],
    /// Experiment (B1 question 3, variant c): add the wetted ground under
    /// the piers to the channel perimeter. Off by default.
    pub pier_base_perimeter: bool,
    /// Per-bridge property tables (HTAB path); `None` evaluates exactly, as
    /// the steady bridge solve does.
    tables: Option<Box<[table::PropertyTable; 4]>>,
    /// Pier tables of the downstream and upstream faces.
    pier_tables: Option<Box<[table::PierTable; 2]>>,
    /// Known and computed stage of each step in the previous solve.
    previous: Option<[[f32; 2]; 3]>,
    /// Start each step at WS_K + (WS_U,prev - WS_K,prev)
    /// Requires solves in native call order.
    pub carry: bool,
    /// When set, receives (step, assumed, computed) for every trial.
    pub trace: Option<Vec<(usize, [f32; 3])>>,
    /// Apply the critical guard inside each step
    /// instead of flooring the trials at the critical stage.
    pub critical_guard: bool,
    /// the native routine inputs of the real section records (the start-of-call
    /// the native routine of the native routine): faces with their
    /// breaks, the high retry and the low-chord validity test.
    pub critical_real: [CriticalInputs; 4],
    /// Face lid data for the native Froude number: (lowest lid elevation
    /// field A, reference field B, lowest ground field C).
    pub lid: [Option<(f32, f32, f32)>; 4],
    /// The break-interval wrapper the native routine: a step on the
    /// section copy is accepted only when it converged inside the interval
    /// of its first trial; otherwise the real record is solved with the
    /// start-of-call critical record.
    pub standard_step_bridge: bool,
    /// Exact face evaluation at and above the low chord for the native routine.
    face_exact: [Option<Box<table::FaceExact<'a>>>; 4],
    /// Reuse the roofed upstream face's critical record on its unbroken copy.
    reuse_upstream_face_critical: bool,
    /// Use the open face profile for the provisional critical guard.
    pub copy_open_channel: bool,
    /// the native routine results by (section, real record, discharge bits). the native routine is a
    /// pure function of its inputs, the discharge and the tolerance, so a
    /// repeated call returns the stored result; each entry keeps the inputs
    /// and tolerance it was computed with and is reused only when they match.
    critical_memo: HashMap<(usize, u8, u32), (CriticalInputs, u32, bool, Critical)>,
    /// Set while the native routine solves on its section copy: TU's the native routine on the
    /// copy (only run when the critical record handed in is invalid) sees
    /// the copy's field D = -1, the no-break grid.
    in_copy: bool,
    /// Exact-geometry rows by (section, stage bits, state bits): the
    /// evaluator is a pure function of the stage and the ineffective-flow
    /// state, so the conversion's forced-state energies and velocity heads
    /// reuse them.
    exact_rows: HashMap<(usize, u32, u32), [f32; VALUE_COLUMNS]>,
    /// the native routine on a forced-state section copy by (section, discharge bits,
    /// state bits, break flag, tolerance bits).
    state_critical: HashMap<(usize, u32, u32, bool, u32), Critical>,
    /// Apply the copy's no-break grid (default on; `B1_COPY_BREAKS` keeps
    /// the break grid on the copy).
    pub copy_no_breaks: bool,
    /// the native exact-geometry rows by (section, released, stage bits): the
    /// evaluator is a pure function of the stage and the break state.
    critical_rows: HashMap<(usize, bool, u32), [f32; VALUE_COLUMNS]>,
    /// Last critical depth shared by the two simple approach sections.
    last_critical_depth: f32,
    /// Per-section cached (stage, flow) from the last parabolic critical hit.
    parabolic_cache: [Option<(f32, f32)>; 4],
    /// Scoped cutoff elevation below which non-permanent ineffective blocks are
    /// temporarily released on a section during a coupled pressure-weir solve.
    ineff_release_cutoff: [Option<f32>; 4],
}

impl<'a> EnergyBridge<'a> {
    pub fn new(
        sections: [&'a Section; 4],
        ceilings: [f32; 4],
        losses: [ReachLoss; 3],
        cache: bool,
    ) -> Result<Self> {
        for (section, ceiling) in sections.into_iter().zip(ceilings) {
            ensure!(
                section.unsupported.is_empty(),
                "{}: {}",
                section.id,
                section.unsupported.join(", ")
            );
            ensure!(
                ceiling.is_finite() && ceiling > table::profile_invert(section),
                "{}: invalid ceiling",
                section.id
            );
        }
        for loss in losses {
            ensure!(
                loss.lengths
                    .into_iter()
                    .chain([loss.contraction, loss.expansion])
                    .all(|value| value.is_finite() && value >= 0.0),
                "invalid bridge reach length or transition coefficient"
            );
        }
        Ok(Self {
            authored: sections,
            critical: sections.map(CriticalInputs::from_section),
            critical_tol: 0.01,
            sections: [
                PreparedSection::new(sections[0])?,
                PreparedSection::new(sections[1])?,
                PreparedSection::new(sections[2])?,
                PreparedSection::new(sections[3])?,
            ],
            inverts: sections.map(Section::invert),
            // field E of the trial window is bed + 0.01 (Junction 9.55 step 2:
            // the window clamps 70.1406937 and 70.0661469 need 68.21).
            beds: sections.map(|s| table::profile_invert(s) + 0.01),
            ceilings,
            losses,
            cache: cache.then(|| std::array::from_fn(|_| HashMap::new())),
            rule: TrialRule::B1,
            pier_ground: Default::default(),
            pier_base_perimeter: false,
            tables: None,
            pier_tables: None,
            previous: None,
            carry: false,
            trace: None,
            critical_guard: true,
            critical_real: sections.map(CriticalInputs::from_section),
            lid: [None; 4],
            standard_step_bridge: true,
            reuse_upstream_face_critical: false,
            face_exact: Default::default(),
            copy_open_channel: false,
            critical_memo: HashMap::new(),
            critical_rows: HashMap::new(),
            in_copy: false,
            exact_rows: HashMap::new(),
            state_critical: HashMap::new(),
            copy_no_breaks: !env_flag!("B1_COPY_BREAKS"),
            last_critical_depth: f32::INFINITY,
            parabolic_cache: [None; 4],
            ineff_release_cutoff: [None; 4],
        })
    }

    /// Build the four property tables and use them inside the step.
    pub fn use_tables(&mut self, specs: &[table::TableSpec; 4]) -> Result<()> {
        let mut built = Vec::with_capacity(4);
        for (section, spec) in self.authored.iter().zip(specs) {
            let r0 = table::profile_invert(section) + 0.01;
            built.push(table::PropertyTable::build(section, r0, spec)?);
        }
        let tables: [table::PropertyTable; 4] = built.try_into().ok().expect("four tables");
        self.tables = Some(Box::new(tables));
        Ok(())
    }

    /// Build the face pier tables from the faces without piers.
    pub fn use_pier_tables(
        &mut self,
        open: [&Section; 2],
        with_faces: Option<[&table::FaceAbove; 2]>,
        without_faces: Option<[&table::FaceAbove; 2]>,
        low_chords: [f32; 2],
    ) -> Result<()> {
        let mut built = Vec::with_capacity(2);
        for face in 0..2 {
            let with = self.authored[1 + face];
            built.push(table::PierTable::build(
                with,
                open[face],
                with_faces.map(|f| f[face]),
                without_faces.map(|f| f[face]),
                table::profile_invert(with) + 0.01,
                low_chords[face],
            )?);
        }
        let tables: [table::PierTable; 2] = built.try_into().ok().expect("two tables");
        self.pier_tables = Some(Box::new(tables));
        Ok(())
    }

    /// Evaluate the faces exactly above their low chords in the native routine.
    pub fn use_face_exact(&mut self, faces: [&'a table::FaceAbove; 2]) -> Result<()> {
        for face in 0..2 {
            self.face_exact[1 + face] = Some(Box::new(table::FaceExact::build(
                self.authored[1 + face],
                faces[face],
            )?));
        }
        Ok(())
    }

    /// Pier area of a face (0 downstream, 1 upstream) from its pier table.
    pub fn pier_area(&self, face: usize, stage: f32) -> Option<f32> {
        self.pier_tables.as_deref().map(|t| t[face].area_at(stage))
    }

    /// Total area of a section on the table path (exact below row 0).
    pub fn path_area(&mut self, section: usize, stage: f32) -> Result<f32> {
        Ok(self.at(section, stage, 1.0)?.total_area())
    }

    /// The pressure equation uses only the area under the bridge deck.
    fn pressure_opening_area(&mut self, section: usize, stage: f32) -> Result<f32> {
        if let Some(area) = self.face_exact[section]
            .as_deref()
            .and_then(|face| face.opening_area(stage))
        {
            return Ok(area);
        }
        self.path_area(section, stage)
    }

    /// Energy of a section on the table path (exact below row 0).
    pub fn path_energy(&mut self, section: usize, stage: f32, flow: f32) -> Result<f32> {
        Ok(self.at(section, stage, flow)?.energy())
    }

    /// Set or clear a scoped non-permanent ineffective-flow release cutoff on a
    /// section (releasing all non-permanent blocks with elevation <= cutoff).
    pub fn set_ineff_release_cutoff(&mut self, section: usize, cutoff: Option<f32>) {
        self.ineff_release_cutoff[section] = cutoff;
    }

    /// Exact cross-section flow area with over-deck clearing once `stage >= deck_low`.
    pub fn exact_area_mode4(&mut self, section: usize, stage: f32, deck_low: f32) -> Result<f32> {
        if let Some(face) = self.face_exact[section].as_deref()
            && stage >= face.low()
        {
            let (area, _, _) = if stage >= deck_low {
                face.row(stage)
            } else {
                face.row_without_roadway(stage)
            };
            return Ok((area[1] + area[0]) + area[2]);
        }
        let row = self.exact_row(section, stage, stage);
        Ok((row[1] + row[2]) + row[3])
    }

    /// Exact cross-section opening area without over-deck roadway flow.
    pub fn exact_area_mode0(&mut self, section: usize, stage: f32) -> Result<f32> {
        if let Some(face) = self.face_exact[section].as_deref()
            && stage >= face.low()
        {
            let (area, _, _) = face.row_without_roadway(stage);
            return Ok((area[1] + area[0]) + area[2]);
        }
        let row = self.exact_row(section, stage, stage);
        Ok((row[1] + row[2]) + row[3])
    }

    /// Exact-geometry row of a section in the ineffective-flow state of
    /// `state` (memoized).
    fn exact_row(&mut self, section: usize, stage: f32, state: f32) -> [f32; VALUE_COLUMNS] {
        let effective_state = match self.ineff_release_cutoff[section] {
            Some(cutoff) if state != FORCED_ACTIVE && state != FORCED_RELEASED => {
                state.max(cutoff.next_up())
            }
            _ => state,
        };
        let sections = &self.sections;
        *self
            .exact_rows
            .entry((section, stage.to_bits(), effective_state.to_bits()))
            .or_insert_with(|| sections[section].at_state(stage, effective_state))
    }

    /// Exact-geometry energy of a section.
    pub fn exact_energy(&mut self, section: usize, stage: f32, flow: f32) -> Result<f32> {
        let row = self.exact_row(section, stage, stage);
        Ok(HydraulicPoint::from_section(row, stage, flow)?.energy())
    }

    /// Exact-geometry energy of a section evaluated with the ineffective-flow
    /// state of `state` (a section copy set up on one side of a break).
    pub fn exact_energy_in_state(
        &mut self,
        section: usize,
        stage: f32,
        state: f32,
        flow: f32,
    ) -> Result<f32> {
        let row = self.exact_row(section, stage, state);
        Ok(HydraulicPoint::from_section(row, stage, flow)?.energy())
    }

    /// Exact-geometry velocity head of a section in the ineffective-flow
    /// state of `state` (the native routine word 3 on the record).
    pub fn exact_velocity_head_in_state(
        &mut self,
        section: usize,
        stage: f32,
        state: f32,
        flow: f32,
    ) -> Result<f32> {
        let row = self.exact_row(section, stage, state);
        Ok(HydraulicPoint::from_section(row, stage, flow)?.velocity_head)
    }

    /// Diagnostics: the exact face record's energy at and above its low
    /// chord (the native routine evaluator of the real face record), if any.
    pub fn face_energy(&self, section: usize, stage: f32, flow: f32) -> Option<f32> {
        let face = self.face_exact[section].as_deref()?;
        if stage < face.low() {
            return None;
        }
        let (area, conveyance, width) = face.row(stage);
        HydraulicPoint::from_table(area, conveyance, width, stage, flow)
            .ok()
            .map(|p| p.energy())
    }

    /// Exact-geometry velocity head of a section (the native routine word 3).
    pub fn exact_velocity_head(&mut self, section: usize, stage: f32, flow: f32) -> Result<f32> {
        let row = self.exact_row(section, stage, stage);
        Ok(HydraulicPoint::from_section(row, stage, flow)?.velocity_head)
    }

    /// the native routine on a section copy whose ineffective-flow state is held at that
    /// of `state`, with or without the break
    /// segmentation of the search.
    pub fn critical_in_state(
        &mut self,
        section: usize,
        flow: f32,
        state: f32,
        breaks: bool,
    ) -> Critical {
        let key = (
            section,
            flow.to_bits(),
            state.to_bits(),
            breaks,
            self.critical_tol.to_bits(),
        );
        if let Some(c) = self.state_critical.get(&key) {
            return *c;
        }
        struct StateEnergy<'p, 'a> {
            prepared: &'p PreparedSection<'a>,
            authored: &'a Section,
            state: f32,
            flow: f32,
            section: usize,
            rows: &'p mut HashMap<(usize, u32, u32), [f32; VALUE_COLUMNS]>,
        }
        impl CriticalEnergy for StateEnergy<'_, '_> {
            fn energy(&mut self, stage: f32, released: bool) -> f32 {
                let state = if released && env_flag!("B1_STATE_RELEASE") {
                    stage.next_up()
                } else {
                    self.state
                };
                let prepared = self.prepared;
                let row = *self
                    .rows
                    .entry((self.section, stage.to_bits(), state.to_bits()))
                    .or_insert_with(|| prepared.at_state(stage, state));
                critical::row_energy(&row, stage, self.flow)
            }
            fn energies_with_moved_breaks(
                &mut self,
                center: f32,
                shift: f32,
                stages: [f32; 3],
            ) -> [f32; 3] {
                critical::moved_energies(self.authored, self.flow, center, shift, stages)
            }
        }
        let mut inputs = self.critical[section].clone();
        if !breaks {
            inputs.breaks.clear();
            inputs.no_breaks = true;
        }
        // A forced state (blocks held active or released whatever the
        // stage) is a "simple" section copy: the native no-break grid.
        if state == FORCED_ACTIVE || state == FORCED_RELEASED {
            inputs.breaks.clear();
            inputs.no_breaks = true;
        }
        let tol = self.critical_tol;
        let mut energy = StateEnergy {
            prepared: &self.sections[section],
            authored: self.authored[section],
            state,
            flow,
            section,
            rows: &mut self.exact_rows,
        };
        let c = critical_water_surface(&inputs, &mut energy, flow, tol);
        self.state_critical.insert(key, c);
        c
    }

    /// Table-path (A, T, alpha, V) of a section (diagnostics).
    pub fn path_parts(&mut self, section: usize, stage: f32, flow: f32) -> Result<[f32; 4]> {
        Ok(self.at(section, stage, flow)?.parts())
    }

    /// Exact-geometry total area and top width of a section.
    pub fn exact_area_width(&mut self, section: usize, stage: f32) -> (f32, f32) {
        let row = self.exact_row(section, stage, stage);
        ((row[2] + row[1]) + row[3], row[16])
    }

    /// Exact area and top width of the ground profile with pier-top suppression
    /// intervals `[a, b]` excluded so dry pier tops do not inflate `A` or `T`.
    pub fn exact_area_width_suppressed(
        &mut self,
        section: usize,
        stage: f32,
        suppressed: &[(f32, f32)],
    ) -> (f32, f32) {
        if suppressed.is_empty() {
            return self.exact_area_width(section, stage);
        }
        let mut area = 0.0f32;
        let mut width = 0.0f32;
        for edge in self.sections[section].wet_edges(stage) {
            let mid = 0.5 * (edge.left + edge.right);
            if suppressed.iter().any(|&(a, b)| mid >= a && mid <= b) {
                continue;
            }
            if !edge.ineffective {
                area += edge.effective_area;
            }
            width += edge.right - edge.left;
        }
        (area, width)
    }

    /// Velocity head of a section on the table path.
    pub fn path_velocity_head(&mut self, section: usize, stage: f32, flow: f32) -> Result<f32> {
        Ok(self.at(section, stage, flow)?.velocity_head)
    }

    pub fn tables(&self) -> Option<&[table::PropertyTable; 4]> {
        self.tables.as_deref()
    }

    /// The four stages of the last successful solve (the carry record).
    pub fn last_stages(&self) -> Option<[f32; 4]> {
        self.previous.map(|p| [p[0][0], p[0][1], p[1][1], p[2][1]])
    }

    /// Seed the stage carry, as if the previous solve gave these four stages.
    pub fn seed_previous(&mut self, stages: Option<[f32; 4]>) {
        self.previous = stages.map(|s| [[s[0], s[1]], [s[1], s[2]], [s[2], s[3]]]);
    }

    fn at(&mut self, section: usize, stage: f32, flow: f32) -> Result<HydraulicPoint> {
        if let Some(cutoff) = self.ineff_release_cutoff[section]
            && stage <= cutoff
        {
            let row = self.exact_row(section, stage, stage);
            return HydraulicPoint::from_section(row, stage, flow);
        }
        if let Some(tables) = self.tables.as_deref()
            && let Some(point) = tables[section].point(stage, flow)
        {
            return Ok(point);
        }
        let geometry = &self.sections[section];
        // D1's prepared geometry only takes elevation. Flow is applied after
        // this lookup, so a flow change cannot reuse a discharge-dependent value.
        let mut row = match self.cache.as_mut() {
            Some(cache) => *cache[section]
                .entry(stage.to_bits())
                .or_insert_with(|| geometry.at_unpacked(stage)),
            None => geometry.at_unpacked(stage),
        };
        if self.pier_base_perimeter && !self.pier_ground[section].is_empty() {
            pier_base_adjust(&mut row, &self.pier_ground[section], stage);
        }
        HydraulicPoint::from_section(row, stage, flow)
    }

    /// Native routine (non-parabolic path) at one of the four sections.
    pub fn critical(&mut self, section: usize, flow: f32) -> Critical {
        self.critical_memoized(section, flow, false)
    }

    /// the native routine on a real section record: (stage, depth) when valid.
    pub fn real_critical(&mut self, section: usize, flow: f32) -> Option<(f32, f32)> {
        let c = self.critical_memoized(section, flow, true);
        c.stage
            .is_finite()
            .then(|| (c.stage, c.stage - self.inverts[section]))
    }

    /// The break-interval wrapper the native routine
    /// in the subcritical regime without the prepass override: the
    /// boundary probes choose the intervals solved on the section copy; a
    /// flagged candidate (converged and inside its interval) sets the sticky
    /// bit. Returns `None` when no interval was solved or none was flagged
    /// (the caller then solves the real record).
    #[allow(clippy::type_complexity)]
    fn standard_step_intervals(
        &mut self,
        face: usize,
        flow: f32,
        known: HydraulicPoint,
        breaks: &[f32],
        critical: Option<(f32, f32)>,
        solve_step: &dyn Fn(&mut Self, StepInit) -> Result<energy::Step>,
    ) -> Option<energy::Step> {
        let n = breaks.len();
        let z_c = critical.map_or(f32::NAN, |c| c.0);
        let debug = env_flag!("B1_STEP_DEBUG");
        // P(b): the native routine(b) on the copy, then one energy-equation evaluation
        // from the known record; the computed stage against b.
        let probe = |bridge: &mut Self, b: f32, above: bool| -> Option<std::cmp::Ordering> {
            // A tabulated probe on the released side starts just above the break.
            let b = if above && bridge.tables.is_some() {
                b + 0.01
            } else {
                b
            };
            let trial = bridge.at(face, b, flow).ok()?;
            let wc = bridge.losses[face - 1].computed_stage(known, trial, true, bridge.rule);
            wc.partial_cmp(&b)
        };
        use std::cmp::Ordering::{Equal, Greater, Less};
        let mut retained: Option<energy::Step> = None;
        let mut sticky = false;
        let mut count = 0usize;
        let rank_of = |s: &energy::Step| s.residual.abs();
        let zone_flow = self.rule.zone_flow;
        let dv_of = |s: &energy::Step| known.interval_velocity_head_delta(s.point, zone_flow);
        // 1. First interval (below B1): considered when z_c < B1.
        if z_c < breaks[0] {
            let p = probe(self, breaks[0], false);
            if debug {
                eprintln!(
                    "    standard_step_bridge first: P({}, 0) {:?}",
                    breaks[0], p
                );
            }
            if matches!(p, Some(Equal | Less)) {
                if let Ok(step) = solve_step(self, StepInit::default()) {
                    count += 1;
                    let flag = step.converged && step.point.stage <= breaks[0];
                    sticky = flag;
                    retained = Some(step);
                }
            }
        }
        // 4. Ranking of a counted interior or last-interval solve.
        let rank = |step: energy::Step,
                    flag: bool,
                    last: bool,
                    retained: &mut Option<energy::Step>,
                    sticky: &mut bool,
                    count: &mut usize| {
            *count += 1;
            let accept = if !flag && *sticky {
                false
            } else if *count == 1 || (flag && !*sticky) {
                true
            } else if flag && *sticky {
                let r = retained.as_ref().expect("retained");
                dv_of(&step) < dv_of(r) || (last && rank_of(&step) <= rank_of(r))
            } else {
                rank_of(&step) <= rank_of(retained.as_ref().expect("retained"))
            };
            if flag {
                *sticky = true;
            }
            if accept {
                *retained = Some(step);
            }
        };
        // 2. Interior intervals (B_{k-1}, B_k].
        for k in 1..n {
            let (lo, hi) = (breaks[k - 1], breaks[k]);
            let lower_ok = lo <= z_c || probe(self, lo, true) == Some(Greater);
            let upper_ok = !(hi < z_c) && probe(self, hi, false) == Some(Less);
            if !(lower_ok && upper_ok) {
                continue;
            }
            if let Ok(step) = solve_step(self, StepInit::default())
                && z_c < step.point.stage
            {
                let flag = step.converged && lo < step.point.stage && step.point.stage <= hi;
                rank(step, flag, false, &mut retained, &mut sticky, &mut count);
            }
        }
        // 3. Last interval (above Bn): always considered in the subcritical
        // regime. Reject a copy solve at or below the real-section critical
        // stage so the caller falls back to the guarded real-record solve.
        let p = probe(self, breaks[n - 1], true);
        if debug {
            eprintln!(
                "    standard_step_bridge last: P({}, -1) {:?}",
                breaks[n - 1],
                p
            );
        }
        if p == Some(Greater)
            && let Ok(step) = solve_step(self, StepInit::default())
            && z_c < step.point.stage
        {
            let flag = step.converged && step.point.stage > breaks[n - 1];
            rank(step, flag, true, &mut retained, &mut sticky, &mut count);
        }
        // 5. Fall back to the real record when nothing was counted or the
        // sticky bit is clear.
        if count == 0 || !sticky {
            return None;
        }
        retained
    }

    fn critical_memoized(&mut self, section: usize, flow: f32, real: bool) -> Critical {
        let copy = !real && self.in_copy && self.copy_no_breaks;
        let key = (section, u8::from(real) + 2 * u8::from(copy), flow.to_bits());
        let tol = self.critical_tol;
        let open = self.copy_open_channel;
        let mut inputs = if real {
            self.critical_real[section].clone()
        } else {
            self.critical[section].clone()
        };
        if copy {
            // The copy is "simple": no break points, the 40-point grid, and
            // the high retry stays available even on a mode-3 face.
            inputs.breaks.clear();
            inputs.no_breaks = true;
            inputs.fixed = false;
        }
        if let Some((stored, stored_tol, stored_open, result)) = self.critical_memo.get(&key)
            && *stored == inputs
            && *stored_tol == tol.to_bits()
            && *stored_open == open
        {
            return *result;
        }
        let parabolic = (section == 0 || section == 3)
            && self.authored[section]
                .ineffective
                .iter()
                .all(|block| block.permanent);
        let result = if parabolic {
            let mut last_depth = self.last_critical_depth;
            let cached = self.parabolic_cache[section];
            let authored = self.authored[section];
            let mut energy = BridgeSectionEnergy {
                bridge: self,
                section,
                flow,
                real,
            };
            let found = critical::parabolic_approach_critical(
                authored,
                &mut energy,
                flow,
                tol,
                &mut last_depth,
                cached,
            );
            self.last_critical_depth = last_depth;
            match found {
                Some(crit) => {
                    self.parabolic_cache[section] = Some((crit.stage, flow));
                    crit
                }
                None => {
                    inputs.forty = true;
                    let mut energy = BridgeSectionEnergy {
                        bridge: self,
                        section,
                        flow,
                        real,
                    };
                    critical_water_surface(&inputs, &mut energy, flow, tol)
                }
            }
        } else {
            let mut energy = BridgeSectionEnergy {
                bridge: self,
                section,
                flow,
                real,
            };
            critical_water_surface(&inputs, &mut energy, flow, tol)
        };
        if !parabolic {
            self.critical_memo
                .insert(key, (inputs, tol.to_bits(), open, result));
        }
        result
    }

    fn critical_stage(&mut self, section: usize, flow: f32) -> Result<f32> {
        let critical = self.critical(section, flow);
        ensure!(critical.stage.is_finite(), "no critical stage");
        Ok(critical.stage)
    }

    /// Critical-stage candidates of all four sections.
    pub fn critical_stages(&mut self, flow: f32) -> Result<[f32; 4]> {
        Ok([
            self.critical_stage(0, flow)?,
            self.critical_stage(1, flow)?,
            self.critical_stage(2, flow)?,
            self.critical_stage(3, flow)?,
        ])
    }

    pub fn reach_lengths(&self) -> [f32; 3] {
        self.losses.map(|loss| loss.lengths[1])
    }

    /// The downstream stage: the supplied tailwater raised to the critical
    /// candidate, or the minimum-energy critical stage for an automatic boundary. A submerged-curve tailwater
    /// below critical starts from critical (`beaver-slope-2` curve 1: points
    /// 10 to 14, tailwater 203.486908 below critical 203.4892 at 63.15 cfs,
    /// are bitwise only from critical; points 2 to 9 have tailwater above
    /// critical).
    pub fn start_stage(&mut self, flow: f32, tailwater: Option<f32>) -> Result<f32> {
        ensure!(flow.is_finite() && flow > 0.0, "invalid bridge discharge");
        let previous = self.critical[0].lowest_energy;
        self.critical[0].lowest_energy = previous || tailwater.is_none();
        let critical = self.critical_stage(0, flow);
        self.critical[0].lowest_energy = previous;
        match tailwater {
            Some(stage) => match critical {
                Ok(c) if stage < c => Ok(c),
                _ => Ok(stage),
            },
            None => critical,
        }
    }

    /// Calculate the standard-step candidate for a specified flow and optional
    /// downstream stage. An absent tailwater starts at the critical candidate.
    pub fn solve(&mut self, flow: f32, tailwater: Option<f32>) -> Result<EnergyProfile> {
        self.solve_profile(flow, tailwater, false)
    }

    pub(super) fn solve_profile(
        &mut self,
        flow: f32,
        tailwater: Option<f32>,
        automatic_boundary: bool,
    ) -> Result<EnergyProfile> {
        ensure!(flow.is_finite() && flow > 0.0, "invalid bridge discharge");
        let downstream = match tailwater {
            Some(stage) => stage,
            None => self.critical_stage(0, flow)?,
        };
        ensure!(downstream.is_finite(), "invalid bridge tailwater");
        self.march_energy(flow, [downstream, 0.0, 0.0, 0.0], 0, automatic_boundary)
    }

    pub(super) fn solve_from_downstream_face(
        &mut self,
        flow: f32,
        stages: [f32; 4],
    ) -> Result<EnergyProfile> {
        let saved = self.previous;
        let result = self.march_energy(flow, stages, 1, false);
        self.previous = saved;
        result
    }

    fn march_energy(
        &mut self,
        flow: f32,
        stages: [f32; 4],
        first_section: usize,
        automatic_boundary: bool,
    ) -> Result<EnergyProfile> {
        let mut known = self.at(first_section, stages[first_section], flow)?;
        if env_flag!("B1_SF_START_EXACT") {
            known = known.with_exact_flow_word();
        }
        let mut stations = EnergyProfile {
            stages,
            residuals: [0.0; 3],
            iterations: [0; 3],
        };
        let previous = self.previous.take();
        let mut record = [[0.0f32; 2]; 3];
        // the native routine runs the native routine on the four real records at the call's
        // discharge before the bridge steps.
        let call_critical: [Option<(f32, f32)>; 4] =
            if self.standard_step_bridge && self.critical_guard {
                let mut c = [None; 4];
                for section in [0usize, 3, 2, 1] {
                    c[section] = self.real_critical(section, flow);
                }
                c
            } else {
                [None; 4]
            };
        // The friction-slope static of the previous step.
        let mut slope = 0.0f32;
        for face in first_section + 1..4 {
            let guarded = self.critical_guard;
            let floor = if guarded {
                f32::MIN
            } else {
                self.critical_stage(face, flow)?
            };
            let carry = if self.carry {
                previous.map(|p| known.stage + (p[face - 1][1] - p[face - 1][0]))
            } else {
                None
            };
            let native_init = guarded && self.rule.native_init;
            let first = if native_init {
                // INIT step 1: the carry, or (n s) L + WS_K floored
                // at the lowest ground plus the known depth.
                let s = if face == 1 { 0.0 } else { slope };
                let length = self.losses[face - 1].lengths[2];
                Some(carry.unwrap_or_else(|| {
                    (s * length + known.stage)
                        .max(self.inverts[face] + (known.stage - self.inverts[face - 1]))
                }))
            } else {
                carry
            };
            let known_stage = known.stage;
            let ceiling = if self.tables.is_some() {
                f32::MAX
            } else {
                self.ceilings[face]
            };
            let breaks = self.critical_real[face].breaks.clone();
            let wrapper = self.standard_step_bridge && guarded;

            let solve_step = |bridge: &mut Self, init: StepInit| {
                let mut steps = bridge.trace.as_ref().map(|_| Vec::new());
                let result = upstream_step(
                    known,
                    bridge.inverts[face - 1],
                    bridge.losses[face - 1],
                    bridge.inverts[face],
                    floor,
                    ceiling,
                    20,
                    bridge.rule,
                    (!guarded).then_some(floor),
                    first,
                    Some(bridge.beds[face]),
                    init,
                    steps.as_mut(),
                    &mut StepAt {
                        bridge,
                        section: face,
                        flow,
                        guarded,
                    },
                );
                if let (Some(trace), Some(steps)) = (bridge.trace.as_mut(), steps) {
                    trace.extend(steps.into_iter().map(|t| (face, t)));
                }
                result
            };
            let accepted = if !wrapper {
                Some(
                    solve_step(self, StepInit::default())
                        .with_context(|| format!("bridge section {}", face + 1))?,
                )
            } else if breaks.is_empty() {
                // The unbroken upstream face of a sloped deck can keep its
                // start-of-call critical record. Recomputing critical depth
                // from a trial can select a different starting branch.
                let critical = if face == 2 && self.reuse_upstream_face_critical {
                    call_critical[face]
                } else {
                    None
                };
                solve_step(self, StepInit { critical })
                    .ok()
                    .filter(|s| s.converged)
            } else {
                self.in_copy = true;
                let r = self.standard_step_intervals(
                    face,
                    flow,
                    known,
                    &breaks,
                    call_critical[face],
                    &solve_step,
                );
                self.in_copy = false;
                r
            };
            let debug = env_flag!("B1_STEP_DEBUG");
            if debug {
                eprintln!(
                    "  Q {flow} face {face}: known {} copy {:?} crit {:?} breaks {:?}",
                    known.stage,
                    accepted.as_ref().map(|s: &energy::Step| (
                        s.first,
                        s.point.stage,
                        s.converged,
                        s.iterations
                    )),
                    call_critical[face],
                    breaks
                );
            }
            let result = match accepted {
                Some(mut step) => {
                    // A step accepted from the native routine copy hands on a record
                    // whose the native routine word 4 is Q, as an exactly computed record's
                    // is (inferred: `beaver-momentum` stored curve 14, call 266
                    // step 2, is bitwise only with Q on the known side there;
                    // round 12, Q3). `B1_SF_COPY_TABLE` keeps (Q K) / K.
                    if !env_flag!("B1_SF_COPY_TABLE") {
                        step.point = if automatic_boundary && face == 2 {
                            // The approach step takes the upstream face's
                            // accepted discharge and its corresponding velocity head.
                            step.point.with_exact_discharge()
                        } else {
                            step.point.with_exact_flow_word()
                        };
                    }
                    step
                }
                None => solve_step(
                    self,
                    StepInit {
                        critical: call_critical[face],
                    },
                )
                .with_context(|| format!("bridge section {}", face + 1))?,
            };
            if debug {
                eprintln!(
                    "    -> {} first {} conv {} it {}",
                    result.point.stage, result.first, result.converged, result.iterations
                );
            }
            slope = result.slope;
            record[face - 1] = [known_stage, result.point.stage];
            // With the face tables, the energy method continues above the
            // low chord.
            ensure!(
                self.tables.is_some() || result.point.stage < self.ceilings[face],
                "bridge section {}: the open-channel solve reaches the low chord",
                face + 1
            );
            known = result.point;
            stations.stages[face] = known.stage;
            stations.residuals[face - 1] = result.residual;
            stations.iterations[face - 1] = result.iterations;
        }
        self.previous = Some(record);
        Ok(stations)
    }
}

/// One bridge section as the unknown section of a standard step.
struct StepAt<'b, 'a> {
    bridge: &'b mut EnergyBridge<'a>,
    section: usize,
    flow: f32,
    guarded: bool,
}

impl StepSection for StepAt<'_, '_> {
    fn at(&mut self, stage: f32) -> Result<HydraulicPoint> {
        self.bridge.at(self.section, stage, self.flow)
    }

    fn critical(&mut self, flow: f32) -> Option<(f32, f32)> {
        let c = self.bridge.critical(self.section, flow);
        c.stage
            .is_finite()
            .then(|| (c.stage, c.stage - self.bridge.inverts[self.section]))
    }

    fn guarded(&self) -> bool {
        self.guarded
    }

    fn froude(&self, point: HydraulicPoint, saved_froude: f32) -> (f32, bool) {
        point.froude_native(self.bridge.lid[self.section], saved_froude)
    }

    fn is_open_channel(&self, stage: f32) -> bool {
        self.bridge.lid[self.section].is_none_or(|(lid_threshold, _, _)| stage < lid_threshold)
    }
}

struct BridgeSectionEnergy<'b, 'a> {
    bridge: &'b mut EnergyBridge<'a>,
    section: usize,
    flow: f32,
    /// The real record (start-of-call the native routine) rather than the copy.
    real: bool,
}

impl CriticalEnergy for BridgeSectionEnergy<'_, '_> {
    fn energy(&mut self, stage: f32, released: bool) -> f32 {
        if let Some(face) = self.bridge.face_exact[self.section].as_deref()
            && (self.real || !self.bridge.copy_open_channel)
            && stage >= face.low()
        {
            let copy = !self.real && self.bridge.in_copy && self.bridge.copy_no_breaks;
            let (area, conveyance, width) = face.row_in(stage, copy);
            return match HydraulicPoint::from_table(area, conveyance, width, stage, self.flow) {
                Ok(point) => point.energy(),
                Err(_) => 3.4e38,
            };
        }
        let prepared = &self.bridge.sections[self.section];
        let row = *self
            .bridge
            .critical_rows
            .entry((self.section, released, stage.to_bits()))
            .or_insert_with(|| {
                if released {
                    prepared.at_state(stage, stage.next_up())
                } else {
                    prepared.at_unpacked(stage)
                }
            });
        critical::row_energy(&row, stage, self.flow)
    }

    fn energies_with_moved_breaks(
        &mut self,
        center: f32,
        shift: f32,
        stages: [f32; 3],
    ) -> [f32; 3] {
        critical::moved_energies(
            self.bridge.authored[self.section],
            self.flow,
            center,
            shift,
            stages,
        )
    }
}

/// Experiment: add the wetted ground under the piers to the channel
/// perimeter and recompute channel conveyance and alpha.
fn pier_base_adjust(row: &mut [f32; VALUE_COLUMNS], piers: &[Vec<[f32; 2]>], stage: f32) {
    let mut extra = 0.0f32;
    for line in piers {
        for pair in line.windows(2) {
            let ([x0, z0], [x1, z1]) = (pair[0], pair[1]);
            let (d0, d1) = (stage - z0, stage - z1);
            if d0 <= 0.0 && d1 <= 0.0 {
                continue;
            }
            let full = ((x1 - x0) * (x1 - x0) + (z1 - z0) * (z1 - z0)).sqrt();
            extra += if d0 >= 0.0 && d1 >= 0.0 {
                full
            } else {
                full * d0.max(d1) / (d0 - d1).abs()
            };
        }
    }
    if extra <= 0.0 || row[2] <= 0.0 {
        return;
    }
    let area = row[2];
    let perimeter = row[11] + extra;
    let n = row[14];
    let k = ((1.48592 / n) * crate::native_powf(area / perimeter, 2.0 / 3.0)) * area;
    row[11] = perimeter;
    row[8] = k;
    let cube = |v: f32| {
        let x = f64::from(v);
        ((x * x) * x) as f32
    };
    let total_k: f32 = row[7] + row[8] + row[9];
    let total_a: f32 = row[1] + row[2] + row[3];
    let mut alpha = 0.0f32;
    for z in 0..3 {
        if row[1 + z] > 0.0 {
            alpha += cube(row[7 + z]) / (row[1 + z] * row[1 + z]);
        }
    }
    row[20] = (total_a * total_a) * alpha / cube(total_k);
}

/// Exact-geometry evaluator row of one section (diagnostics).
pub fn section_row(section: &Section, stage: f32) -> Result<[f32; VALUE_COLUMNS]> {
    Ok(PreparedSection::new(section)?.at_unpacked(stage))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ElevationGrid;

    pub(super) fn rectangular_section() -> Section {
        Section {
            id: "rect".into(),
            reach: ["R".into(), "1".into()],
            rs: "1".into(),
            points: vec![[0.0, 20.0], [0.0, 10.0], [10.0, 10.0], [10.0, 20.0]],
            manning: vec![[0.0, 0.03]],
            banks: [0.0, 10.0],
            flow_slices: [0; 3],
            levees: [None; 2],
            grid: ElevationGrid {
                start: 10.0,
                increment: 1.0,
                count: 11,
            },
            lengths: [10.0; 3],
            ineffective: Vec::new(),
            obstructions: Vec::new(),
            unsupported: Vec::new(),
            manning_irregular: None,
            pilot: None,
            inline_auxiliary: false,
            lid: None,
            walls_above_both_ends: false,
        }
    }

    #[test]
    fn simple_approach_reuses_same_flow_critical_and_rejects_large_velocity_head() {
        struct Energy {
            stages: Vec<f32>,
            offset: f32,
        }

        impl CriticalEnergy for Energy {
            fn energy(&mut self, stage: f32, _: bool) -> f32 {
                self.stages.push(stage);
                16.0 + self.offset + (stage - 15.0).powi(2)
            }

            fn energies_with_moved_breaks(&mut self, _: f32, _: f32, _: [f32; 3]) -> [f32; 3] {
                unreachable!("this section has no breaks")
            }
        }

        let section = rectangular_section();
        assert!(CriticalInputs::from_section(&section).no_breaks);
        let mut depth = f32::INFINITY;
        let mut energy = Energy {
            stages: Vec::new(),
            offset: 0.0,
        };
        let first = critical::parabolic_approach_critical(
            &section,
            &mut energy,
            100.0,
            0.01,
            &mut depth,
            None,
        )
        .unwrap();
        assert!((first.stage - 15.0).abs() < 0.01);
        assert_eq!(depth.to_bits(), (first.stage - section.invert()).to_bits());
        energy.stages.clear();
        let hit = critical::parabolic_approach_critical(
            &section,
            &mut energy,
            100.0,
            0.01,
            &mut depth,
            Some((first.stage, 100.0)),
        )
        .unwrap();
        assert_eq!(
            energy.stages,
            [first.stage - 0.05, first.stage + 0.05, first.stage]
        );
        assert_eq!(hit.stage.to_bits(), first.stage.to_bits());
        energy.offset = 16.0;
        assert!(
            critical::parabolic_approach_critical(
                &section,
                &mut energy,
                101.0,
                0.01,
                &mut depth,
                Some((first.stage, 100.0))
            )
            .is_none()
        );
    }

    #[test]
    fn tabulated_upper_break_probe_checks_released_side() -> Result<()> {
        let section = rectangular_section();
        let loss = ReachLoss {
            lengths: [0.0; 3],
            contraction: 0.0,
            expansion: 0.0,
            friction: Friction::AverageSlope,
        };
        let mut bridge = EnergyBridge::new([&section; 4], [20.0; 4], [loss; 3], false)?;
        let flow = 1.0;
        let breakpoint = 12.0;
        let critical = Some((breakpoint, 2.0));
        let known = bridge.at(0, 12.004, flow)?;
        let candidate = bridge.at(1, 12.1, flow)?;
        let solve_step = |_bridge: &mut EnergyBridge<'_>, _init: StepInit| {
            Ok(energy::Step {
                point: candidate,
                residual: 0.0,
                iterations: 2,
                converged: true,
                first: candidate.stage,
                slope: 0.0,
            })
        };

        assert!(
            bridge
                .standard_step_intervals(1, flow, known, &[breakpoint], critical, &solve_step)
                .is_some()
        );
        bridge.use_tables(&std::array::from_fn(|_| table::TableSpec {
            top: 20.0,
            chords: None,
            banks: Vec::new(),
            top_ground: None,
            face: None,
        }))?;
        assert!(
            bridge
                .standard_step_intervals(1, flow, known, &[breakpoint], critical, &solve_step)
                .is_none()
        );
        let known_above_release = bridge.at(0, 12.02, flow)?;
        assert!(
            bridge
                .standard_step_intervals(
                    1,
                    flow,
                    known_above_release,
                    &[breakpoint],
                    critical,
                    &solve_step
                )
                .is_some()
        );
        Ok(())
    }

    #[test]
    fn upper_break_interval_rejects_copy_stage_at_or_below_critical() -> Result<()> {
        let section = rectangular_section();
        let loss = ReachLoss {
            lengths: [10.0; 3],
            contraction: 0.1,
            expansion: 0.3,
            friction: Friction::AverageSlope,
        };
        let mut bridge = EnergyBridge::new([&section; 4], [20.0; 4], [loss; 3], false)?;
        let flow = 100.0;
        let known = bridge.at(0, 15.0, flow)?;
        let candidate = bridge.at(1, 14.0, flow)?;
        let solve_step = |_bridge: &mut EnergyBridge<'_>, _init: StepInit| {
            Ok(energy::Step {
                point: candidate,
                residual: 0.0,
                iterations: 2,
                converged: true,
                first: 14.0,
                slope: 0.0,
            })
        };

        let subcritical =
            bridge.standard_step_intervals(1, flow, known, &[12.0], Some((13.0, 3.0)), &solve_step);
        assert_eq!(subcritical.map(|s| s.point.stage), Some(14.0));

        assert!(
            bridge
                .standard_step_intervals(1, flow, known, &[12.0], Some((15.0, 5.0)), &solve_step)
                .is_none()
        );
        assert!(
            bridge
                .standard_step_intervals(1, flow, known, &[12.0], Some((14.0, 4.0)), &solve_step)
                .is_none()
        );
        assert!(
            bridge
                .standard_step_intervals(1, flow, known, &[12.0], None, &solve_step)
                .is_none()
        );
        Ok(())
    }
}
