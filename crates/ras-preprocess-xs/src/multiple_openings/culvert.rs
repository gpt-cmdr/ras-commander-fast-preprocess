use anyhow::{Result, ensure};

use crate::bridge::pressure::Roadway;
use crate::culvert::internal::InternalWords;
use crate::culvert::roadway::{self, Inputs, Split};
use crate::culvert::{Boundary, Group};

/// Roadway and receiving state for one culvert opening. The caller supplies
/// the roadway profile and section summaries for that opening's station limits.
pub struct CulvertOpeningRoadway<'a> {
    pub profile: &'a Roadway,
    pub upstream: InternalWords,
    pub downstream: InternalWords,
    /// Use the opening's projected receiving level and energy when the
    /// downstream approach is evaluated at the opening's station limits.
    pub receiving: Boundary,
}

/// Evaluate a positive trial discharge through one culvert opening. When the
/// barrel energy reaches the roadway, solve the local barrel and weir flows
/// together. The outer opening balance uses the returned energy and the total
/// discharge assigned to the opening.
pub fn solve_culvert_opening(
    group: &Group,
    discharge: f32,
    barrel_boundary: Boundary,
    roadway: Option<CulvertOpeningRoadway<'_>>,
) -> Result<Split> {
    ensure!(
        discharge.is_finite() && discharge > 0.0,
        "invalid flowing culvert opening discharge"
    );
    let undivided = group.culvert_solve(discharge, barrel_boundary, None)?;
    let barrel_only = Split {
        energy: undivided.energy,
        culvert_flow: undivided.flow,
        weir_flow: 0.0,
    };
    let Some(roadway) = roadway else {
        return Ok(barrel_only);
    };
    let weir_minimum = roadway
        .upstream
        .road_minimum
        .max(roadway.downstream.road_minimum);
    if undivided.energy <= weir_minimum {
        return Ok(barrel_only);
    }
    let mut culvert = |flow, control| group.culvert_solve(flow, barrel_boundary, control);
    let weir = |energy| {
        roadway
            .profile
            .flow(energy, roadway.receiving.energy, roadway.receiving.stage)
            .total
    };
    let inputs = &mut Inputs {
        total: discharge,
        downstream_energy: roadway.receiving.energy,
        weir_minimum,
        cap: roadway.upstream.top,
        profile_minimum: roadway.upstream.road_minimum,
        undivided: undivided.energy,
        native_update: true,
        culvert: &mut culvert,
        weir: &weir,
    };
    Ok(roadway::balance(inputs)?.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bridge::pressure::WeirSection;
    use crate::culvert::internal::internal_words;
    use crate::culvert::{Barrel, BarrelRun, DownstreamForce, FULL_FRICTION, Shape, coefficients};

    #[test]
    fn culvert_opening_uses_its_roadway_only_after_overtopping() -> Result<()> {
        let group = Group {
            run: BarrelRun {
                barrel: Barrel::new(Shape::Box, 3.0, 5.0)?,
                inlet_invert: 150.1,
                outlet_invert: 150.0,
                length: 40.0,
                roughness: 0.013,
                bottom_roughness: None,
                entrance_loss: 0.2,
                exit_loss: 1.0,
                tolerance: 0.01,
                full_friction: FULL_FRICTION,
            },
            barrels: 2,
            coefficients: coefficients(10, 2, &[])?.0,
            forced_control: None,
        };
        // A 40 ft rectangular receiving section with 2 ft of water.
        let receiving = |flow: f32| {
            let area = 80.0;
            let velocity = flow / area;
            let velocity_head = velocity * velocity / (2.0 * 32.2);
            Boundary {
                stage: 152.0,
                energy: 152.0 + velocity_head,
                velocity_head,
                force: DownstreamForce {
                    value: area + flow * velocity / 32.2,
                    exact: true,
                },
            }
        };
        let points = vec![[0.0, 160.0], [10.0, 155.0], [30.0, 155.0], [40.0, 160.0]];
        let banks = [10.0, 30.0];
        let words = internal_words(&points, &[], banks);
        let road =
            Roadway::from_section(WeirSection::new(points, &[], banks, &[], 3.0), banks, 2.6);
        let roadway = |receiving| CulvertOpeningRoadway {
            profile: &road,
            upstream: words,
            downstream: words,
            receiving,
        };

        let low_boundary = receiving(50.0);
        let low = solve_culvert_opening(&group, 50.0, low_boundary, Some(roadway(low_boundary)))?;
        assert_eq!(
            low.energy.to_bits(),
            group.energy(50.0, low_boundary)?.to_bits()
        );
        assert_eq!(low.weir_flow, 0.0);

        let discharge = 400.0;
        let boundary = receiving(discharge);
        let barrels = solve_culvert_opening(&group, discharge, boundary, None)?;
        let split = solve_culvert_opening(&group, discharge, boundary, Some(roadway(boundary)))?;
        assert!(split.weir_flow > 0.0);
        assert!(split.culvert_flow < discharge);
        assert!((split.culvert_flow + split.weir_flow - discharge).abs() < 0.01 * discharge);
        assert!(split.energy < barrels.energy);
        Ok(())
    }
}
