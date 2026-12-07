//! Replays of single native steps for rule discovery. A steady 7.0.2 run
//! stores the converged stage at every cross section, so each step between
//! two ordinary sections has an exact native start and answer.

use anyhow::{Result, ensure};

use super::energy::{HydraulicPoint, ReachLoss, TrialRule, upstream_step};
use crate::{PreparedSection, Section};

#[derive(Clone, Debug)]
pub struct StepReplay {
    /// Accepted trial stage.
    pub stage: f32,
    /// (assumed, computed) per trial.
    pub trace: Vec<[f32; 3]>,
    /// Total area, conveyance, alpha and velocity head at the accepted stage.
    pub properties: [f32; 4],
}

#[derive(Clone, Copy, Debug)]
pub struct CriticalReplay {
    pub stage: f32,
    pub energy: f32,
}

fn point(section: &PreparedSection<'_>, stage: f32, flow: f32) -> Result<HydraulicPoint> {
    HydraulicPoint::from_section(section.at_unpacked(stage), stage, flow)
}

/// Evaluate one upstream step from a known native stage.
pub fn replay_step(
    known: &Section,
    known_stage: f32,
    trial: &Section,
    loss: ReachLoss,
    flow: f32,
    rule: TrialRule,
    critical: Option<f32>,
    first: Option<f32>,
) -> Result<StepReplay> {
    ensure!(
        known.unsupported.is_empty() && trial.unsupported.is_empty(),
        "unsupported section features"
    );
    let known_prepared = PreparedSection::new(known)?;
    let trial_prepared = PreparedSection::new(trial)?;
    let known_point = point(&known_prepared, known_stage, flow)?;
    let base = trial.invert();
    let mut trace = Vec::new();
    let step = upstream_step(
        known_point,
        known.invert(),
        loss,
        base,
        base + 0.01,
        f32::MAX,
        20,
        rule,
        critical,
        first,
        None,
        super::energy::StepInit::default(),
        Some(&mut trace),
        &mut |stage| point(&trial_prepared, stage, flow),
    )?;
    let p = step.point;
    Ok(StepReplay {
        stage: p.stage,
        trace,
        properties: [p.total_area(), p.conveyance(), p.alpha(), p.velocity_head],
    })
}

/// Native routine (non-parabolic path) with the plan critical tolerance.
pub fn critical_stage_at(section: &Section, flow: f32, tol: f32) -> Result<CriticalReplay> {
    let prepared = PreparedSection::new(section)?;
    let inputs = super::CriticalInputs::from_section(section);
    let mut energy = super::critical::SectionEnergy {
        section,
        prepared: &prepared,
        flow,
    };
    let c = super::critical_water_surface(&inputs, &mut energy, flow, tol);
    Ok(CriticalReplay {
        stage: c.stage,
        energy: c.energy,
    })
}

/// Total area, conveyance, alpha and velocity head at a stage.
pub fn properties_at(section: &Section, stage: f32, flow: f32) -> Result<[f32; 4]> {
    let prepared = PreparedSection::new(section)?;
    let p = point(&prepared, stage, flow)?;
    Ok([p.total_area(), p.conveyance(), p.alpha(), p.velocity_head])
}

/// Computed stage of one standard-step trial at an assumed upstream stage.
pub fn computed_at(
    known: &Section,
    known_stage: f32,
    trial: &Section,
    loss: ReachLoss,
    flow: f32,
    rule: TrialRule,
    assumed: &[f32],
) -> Result<Vec<f32>> {
    let known_prepared = PreparedSection::new(known)?;
    let trial_prepared = PreparedSection::new(trial)?;
    let known_point = point(&known_prepared, known_stage, flow)?;
    assumed
        .iter()
        .map(|&stage| {
            let trial_point = point(&trial_prepared, stage, flow)?;
            Ok(loss.computed_stage(known_point, trial_point, true, rule))
        })
        .collect()
}

/// Energy and subdivision discharges at a stage under the three split orders.
pub fn energy_and_flows_at(
    section: &Section,
    stage: f32,
    flow: f32,
) -> Result<(f32, [[f32; 3]; 3])> {
    let prepared = PreparedSection::new(section)?;
    let p = point(&prepared, stage, flow)?;
    let flows =
        std::array::from_fn(|order| std::array::from_fn(|zone| p.zone_flow(zone, order as u8)));
    Ok((p.energy(), flows))
}

/// Average-conveyance friction slope ((Q + Q) / (K_a + K_b))^2 of a step
/// between two sections at given stages.
pub fn friction_slope_at(a: &Section, za: f32, b: &Section, zb: f32, flow: f32) -> Result<f32> {
    let pa = PreparedSection::new(a)?;
    let pb = PreparedSection::new(b)?;
    let ka = point(&pa, za, flow)?.conveyance();
    let kb = point(&pb, zb, flow)?.conveyance();
    let r = (flow + flow) / (ka + kb);
    Ok(r * r)
}

/// Steady parabolic the native routine from a start stage (see `parabolic_critical`).
pub fn parabolic_stage_at(
    section: &Section,
    flow: f32,
    start: f32,
    tol: f32,
) -> Result<super::Parabolic> {
    let prepared = PreparedSection::new(section)?;
    let inputs = super::CriticalInputs::from_section(section);
    let mut energy = super::critical::SectionEnergy {
        section,
        prepared: &prepared,
        flow,
    };
    Ok(super::parabolic_critical(
        &inputs,
        &mut energy,
        start,
        tol,
        40,
    ))
}

/// Start of the steady parabolic search:
/// D = ((min bank ground - min ground) x 2, raised by the discharge minimum
/// depth) / 2, the previous call's critical depth clamped into
/// [0.2 D, 0.9 D], plus the bed; the mid-section stage when that start is at
/// or below bed + 1 or at or above the top of ground.
pub fn parabolic_start(section: &Section, flow: f32, previous_depth: f32) -> f32 {
    let inputs = super::CriticalInputs::from_section(section);
    let ground = |x: f32| -> f32 {
        let i = section.points.partition_point(|p| p[0] < x);
        match (section.points.get(i.wrapping_sub(1)), section.points.get(i)) {
            (_, Some(b)) if b[0] == x => b[1],
            (Some(a), Some(b)) => {
                crate::hydraulic::Point::from(*a)
                    .at_station(crate::hydraulic::Point::from(*b), x)
                    .elevation
            }
            (_, Some(b)) => b[1],
            (Some(a), None) => a[1],
            (None, None) => f32::NAN,
        }
    };
    let bank = ground(section.banks[0]).min(ground(section.banks[1]));
    let d = ((bank - section.invert()) * 2.0).max(super::critical::minimum_depth(flow)) / 2.0;
    let z = previous_depth.clamp(0.2 * d, 0.9 * d) + inputs.bed;
    if z <= inputs.bed + 1.0 || z >= inputs.top {
        (inputs.top + inputs.bed) / 2.0
    } else {
        z
    }
}

/// Steady the native routine: the parabolic answer when it converges with a velocity
/// head of at most 15, otherwise the grid search. Returns the stage and
/// whether the parabola was kept.
pub fn steady_critical_at(
    section: &Section,
    flow: f32,
    tol: f32,
    previous_depth: f32,
) -> Result<(f32, bool)> {
    let start = parabolic_start(section, flow, previous_depth);
    let p = parabolic_stage_at(section, flow, start, tol)?;
    if let Some(z) = p.stage {
        let (e, _) = energy_and_flows_at(section, z, flow)?;
        if e - z <= 15.0 {
            return Ok((z, true));
        }
    }
    Ok((critical_stage_at(section, flow, tol)?.stage, false))
}

/// Exact-geometry evaluation of one cross section at many stages, for the
/// culvert point solver (prepared once, unlike the single-call helpers).
pub struct SectionHydraulics<'s> {
    section: &'s Section,
    prepared: PreparedSection<'s>,
    inputs: super::CriticalInputs,
}

impl<'s> SectionHydraulics<'s> {
    pub fn new(section: &'s Section) -> Result<Self> {
        ensure!(
            section.unsupported.is_empty(),
            "{}: {}",
            section.id,
            section.unsupported.join(", ")
        );
        Ok(Self {
            section,
            prepared: PreparedSection::new(section)?,
            inputs: super::CriticalInputs::from_section(section),
        })
    }

    pub fn section(&self) -> &'s Section {
        self.section
    }

    /// Velocity head (alpha V^2 / 2g) at a stage.
    pub fn velocity_head(&self, stage: f32, flow: f32) -> Result<f32> {
        Ok(point(&self.prepared, stage, flow)?.velocity_head)
    }

    /// The culvert downstream specific force at a stage and whether it is exact (see
    /// `momentum::culvert_specific_force`).
    pub fn specific_force(&self, stage: f32, flow: f32) -> (f32, bool) {
        super::momentum::culvert_specific_force(&self.prepared, self.section, stage, flow)
    }

    /// Energy (stage + velocity head) at a stage.
    pub fn energy(&self, stage: f32, flow: f32) -> Result<f32> {
        Ok(point(&self.prepared, stage, flow)?.energy())
    }

    /// Energy at `stage` with the ineffective-flow state of `state`: blocks
    /// whose crest is at or above `state` are held (see `at_state`).
    pub fn energy_state(&self, stage: f32, state: f32, flow: f32) -> Result<f32> {
        Ok(
            HydraulicPoint::from_section(self.prepared.at_state(stage, state), stage, flow)?
                .energy(),
        )
    }

    /// Velocity head at `stage` with the ineffective-flow state of `state`.
    pub fn velocity_head_state(&self, stage: f32, state: f32, flow: f32) -> Result<f32> {
        Ok(
            HydraulicPoint::from_section(self.prepared.at_state(stage, state), stage, flow)?
                .velocity_head,
        )
    }

    /// Native routine (non-parabolic path).
    pub fn critical(&self, flow: f32, tol: f32) -> CriticalReplay {
        self.critical_grid(flow, tol, false)
    }

    /// Search a prepared section on the fixed 40-point grid used for bridge
    /// approach stages. The search can retry on a lower interval, while the
    /// upper search limit stays fixed.
    pub fn critical_fixed_grid(&self, flow: f32, tol: f32) -> CriticalReplay {
        let mut inputs = self.inputs.clone();
        inputs.fixed = true;
        self.critical_with_inputs(flow, tol, &inputs, false)
    }

    /// Native routine grid path; `forty` scans 40-point sub-grids (see
    /// `CriticalInputs::forty`).
    pub fn critical_grid(&self, flow: f32, tol: f32, forty: bool) -> CriticalReplay {
        self.critical_grid_with_retries(flow, tol, forty, false)
    }

    pub(crate) fn culvert_critical_grid(&self, flow: f32, tol: f32, forty: bool) -> CriticalReplay {
        self.critical_grid_with_retries(flow, tol, forty, true)
    }

    fn critical_grid_with_retries(
        &self,
        flow: f32,
        tol: f32,
        forty: bool,
        culvert: bool,
    ) -> CriticalReplay {
        let mut inputs = self.inputs.clone();
        inputs.forty = forty;
        self.critical_with_inputs(flow, tol, &inputs, culvert)
    }

    fn critical_with_inputs(
        &self,
        flow: f32,
        tol: f32,
        inputs: &super::CriticalInputs,
        culvert: bool,
    ) -> CriticalReplay {
        let mut energy = super::critical::SectionEnergy {
            section: self.section,
            prepared: &self.prepared,
            flow,
        };
        let c = super::critical::critical_water_surface_with_retries(
            inputs,
            &mut energy,
            flow,
            tol,
            culvert,
        );
        CriticalReplay {
            stage: c.stage,
            energy: c.energy,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hydraulic::ElevationGrid;

    #[test]
    fn fixed_critical_grid_keeps_the_upper_search_limit() -> Result<()> {
        let section = Section {
            id: String::new(),
            reach: [String::new(), String::new()],
            rs: String::new(),
            points: vec![[0.0, 3.0], [0.0, 0.0], [10.0, 0.0], [10.0, 3.0]],
            manning: vec![[0.0, 0.03]],
            banks: [0.0, 10.0],
            flow_slices: [0; 3],
            levees: [None; 2],
            grid: ElevationGrid {
                start: 0.5,
                increment: 0.5,
                count: 20,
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
        let approach = SectionHydraulics::new(&section)?;
        let flow = 1_000.0;
        let fixed = approach.critical_fixed_grid(flow, 0.01);
        let expandable = approach.critical_grid(flow, 0.01, true);
        assert!(fixed.stage <= section.invert() + 0.01 + 3.0);
        assert!(expandable.stage > fixed.stage);
        assert!(fixed.energy.is_finite());
        Ok(())
    }
}
