//! Per-group hydraulic evaluation and experimental common-energy balance.

use anyhow::{Result, ensure};

use super::{BarrelRun, Boundary, Coefficients, Control};

#[derive(Clone, Debug)]
pub struct Group {
    pub run: BarrelRun,
    pub barrels: u32,
    pub coefficients: Coefficients,
    pub forced_control: Option<Control>,
}

impl Group {
    /// Solve the group at a group discharge under a control mode (the
    /// roadway balance's C(Q_c)): per-barrel discharge, inlet and outlet
    /// energies, and count times the per-barrel discharge.
    pub fn culvert_solve(
        &self,
        discharge: f32,
        boundary: Boundary,
        forced: Option<Control>,
    ) -> Result<super::roadway::CulvertSolve> {
        ensure!(self.barrels > 0, "empty culvert barrel group");
        let crown_area = self.run.barrel.at(self.run.barrel.rise()).area;
        let per_barrel = (discharge / self.barrels as f32).min(500.0 * crown_area);
        let r = self.run.evaluate(
            per_barrel,
            boundary,
            self.coefficients,
            forced.or(self.forced_control),
        )?;
        Ok(super::roadway::CulvertSolve {
            energy: r.energy,
            inlet: r.inlet,
            outlet: r.outlet,
            flow: self.barrels as f32 * per_barrel,
        })
    }

    pub fn energy(&self, discharge: f32, boundary: Boundary) -> Result<f32> {
        ensure!(self.barrels > 0, "empty culvert barrel group");
        let crown_area = self.run.barrel.at(self.run.barrel.rise()).area;
        let per_barrel = (discharge / self.barrels as f32).min(500.0 * crown_area);
        self.run
            .solve(per_barrel, boundary, self.coefficients, self.forced_control)
            .map(|(energy, _)| energy)
    }
}

#[derive(Clone, Debug)]
pub struct GroupBalance {
    pub energy: f32,
    pub discharge: Vec<f32>,
}

/// The culvert energy of a total discharge against a fixed downstream
/// boundary: one group takes all of it; two or more are allocated by the
/// native group solver, whose returned energy is the
/// discharge-weighted mean of the last evaluated allocation.
pub fn balance(groups: &[Group], flow: f32, boundary: Boundary) -> Result<GroupBalance> {
    balance_with(groups, flow, boundary, None, false)
}

/// [`balance`] under a control mode, with the barrel-count correction of the
/// initial split.
pub fn balance_with(
    groups: &[Group],
    flow: f32,
    boundary: Boundary,
    forced: Option<Control>,
    count_barrels: bool,
) -> Result<GroupBalance> {
    ensure!(!groups.is_empty(), "structure has no culvert groups");
    ensure!(flow.is_finite() && flow >= 0.0, "invalid total discharge");
    let energy =
        |g: &Group, q: f32| -> Result<f32> { Ok(g.culvert_solve(q, boundary, forced)?.energy) };
    if groups.len() == 1 {
        return Ok(GroupBalance {
            energy: energy(&groups[0], flow)?,
            discharge: vec![flow],
        });
    }
    let problem = super::GroupProblem {
        groups,
        flow,
        downstream_energy: boundary.energy,
        count_barrels,
    };
    let solution = super::solve_groups(&problem, |q| {
        groups
            .iter()
            .zip(q)
            .map(|(g, &q)| {
                if q > 0.0 && q < 3.0e38 {
                    energy(g, q)
                } else {
                    Ok(3.4e38)
                }
            })
            .collect()
    })?;
    Ok(GroupBalance {
        energy: solution.energy,
        discharge: solution.discharge,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::culvert::{Barrel, Shape, coefficients};

    /// The two-group fixture: 3 x 5 box (chart 10
    /// scale 2) at 212.1/212.0 and 6 ft circle (chart 1 scale 1) at
    /// 209.1/209.0, two barrels each, 40 ft, n 0.013.
    fn study_groups(box_barrels: u32) -> Vec<Group> {
        let group =
            |barrel: Barrel, up: f32, down: f32, ke: f32, chart: u16, scale: u8, barrels: u32| {
                Group {
                    run: BarrelRun {
                        barrel,
                        inlet_invert: up,
                        outlet_invert: down,
                        length: 40.0,
                        roughness: 0.013,
                        bottom_roughness: None,
                        entrance_loss: ke,
                        exit_loss: 1.0,
                        tolerance: 0.01,
                        full_friction: crate::culvert::FULL_FRICTION,
                    },
                    barrels,
                    coefficients: coefficients(chart, scale, &[]).unwrap().0,
                    forced_control: None,
                }
            };
        vec![
            group(
                Barrel::new(Shape::Box, 3.0, 5.0).unwrap(),
                212.1,
                212.0,
                0.2,
                10,
                2,
                box_barrels,
            ),
            group(
                Barrel::new(Shape::Circular, 6.0, 6.0).unwrap(),
                209.1,
                209.0,
                0.5,
                1,
                1,
                2,
            ),
        ]
    }

    /// The 776.84 cfs solve,
    /// replayed from the traced group energies: every allocation the native
    /// solver evaluated and the returned weighted mean.
    #[test]
    fn group_update_replays_776_cfs() {
        crate::set_power_body(crate::PowerBody::L9);
        let g = study_groups(2);
        let total = 776.837_646_f32;
        // The downstream energy whose split elevation gives the traced
        // initial split (both groups submerged at Z = E_d).
        let mut ed = 228.0f32;
        let target = [281.613_037_f32, 495.224_609];
        while initial_split(&g, total, ed, false)
            .iter()
            .zip(target)
            .any(|(a, b)| a.to_bits() != b.to_bits())
        {
            ed = ed.next_up();
            assert!(ed < 230.0, "no split elevation reproduces the traced split");
        }
        let trace: [([f32; 2], [f32; 2]); 6] = [
            (
                [281.613037109375, 495.224609375],
                [229.08309936523438, 229.24774169921875],
            ),
            (
                [283.35333251953125, 493.48431396484375],
                [229.09014892578125, 229.2425994873047],
            ),
            (
                [284.96826171875, 491.869384765625],
                [229.0967254638672, 229.23785400390625],
            ),
            (
                [286.4664001464844, 490.3712463378906],
                [229.10284423828125, 229.2334442138672],
            ),
            (
                [287.8551330566406, 488.9825134277344],
                [229.1085662841797, 229.22938537597656],
            ),
            (
                [307.1134033203125, 469.7242431640625],
                [229.19064331054688, 229.17422485351562],
            ),
        ];
        crate::culvert::reset_group_state();
        let mut step = 0;
        let problem = crate::culvert::GroupProblem {
            groups: &g,
            flow: total,
            downstream_energy: ed,
            count_barrels: false,
        };
        let solution = crate::culvert::solve_groups(&problem, |q| {
            let (alloc, energies) = trace[step];
            assert_eq!(
                q.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                alloc.map(f32::to_bits),
                "evaluation {step}"
            );
            step += 1;
            Ok(energies.to_vec())
        })
        .unwrap();
        assert_eq!(step, 6);
        assert_eq!(
            solution.energy.to_bits(),
            229.180_709_838_867_19_f32.to_bits()
        );
    }

    #[test]
    fn group_estimates_match_study_21() {
        crate::set_power_body(crate::PowerBody::L9);
        let g = study_groups(2);
        let (q, a) = group_estimate(&g[0], 213.1, false);
        assert_eq!(a, 5.0);
        assert!((q - 22.834).abs() < 5.0e-4, "{q}");
        let (q, a) = group_estimate(&g[1], 213.1, false);
        assert!(
            (a - 20.024).abs() < 5.0e-4 && (q - 165.987).abs() < 5.0e-4,
            "{a} {q}"
        );
        assert_eq!(group_estimate(&g[0], 228.514954, true).0, 316.220886);
        assert_eq!(group_estimate(&g[1], 228.514954, true).0, 556.083496);
        assert_eq!(split_elevation(&g, 205.0), 213.1);
    }

    #[test]
    fn initial_split_ignores_barrel_counts_unless_corrected() {
        crate::set_power_body(crate::PowerBody::L9);
        // Both submerged: the per-barrel capacity weights 0.36251: 0.63749,
        // also with four box barrels.
        for barrels in [2, 4] {
            let g = study_groups(barrels);
            let split = initial_split(&g, 776.837646, 228.514954, false);
            assert!(
                (split[0] / 776.837646 - 0.36251).abs() < 1.0e-5,
                "{split:?}"
            );
        }
        let g = study_groups(4);
        let corrected = initial_split(&g, 776.837646, 228.514954, true);
        assert!(corrected[0] / 776.837646 > 0.5, "{corrected:?}");
        // Floor: a tiny total gives each wet group 0.1.
        assert_eq!(
            initial_split(&study_groups(2), 0.01, 228.514954, false),
            [0.1, 0.1]
        );
    }

    #[test]
    fn area_weight_split_matches_west_fork() {
        // areas 3.62649632 and 7.28509188 at Q 100.530975.
        let (a1, a2, q) = (3.626_496_3_f32, 7.285_091_9_f32, 100.530_975_f32);
        let total = a1 + a2;
        assert_eq!(
            ((a1 / total) * q, (a2 / total) * q),
            (33.411_743, 67.119_23)
        );
    }

    #[test]
    fn split_elevations_skips_group_zero_and_returns_optional_second_trial() {
        let mut g = study_groups(2);
        // Group 0 floor = 100.0, group 1 floor = 103.0.
        // At Ed = 101.0, only group 0 satisfies floor + 0.5 < Ed (100.5 < 101.0),
        // so base must take max(Ed + 0.1, z_min + 1.0) = 101.1 rather than Ed = 101.0.
        // Because z_max (103.0) <= base + 2.0 (103.1), there is no second trial.
        g[0].run.inlet_invert = 100.0;
        g[0].run.outlet_invert = 99.5;
        g[1].run.inlet_invert = 103.0;
        g[1].run.outlet_invert = 102.5;
        assert_eq!(split_elevations(&g, 101.0), (104.0, None));
        assert_eq!(split_elevation(&g, 101.0), 104.0);

        // Raising group 1 floor to 104.0 puts z_max (104.0) > base + 2.0 (103.1),
        // so the solver also retains base (101.1) as the second trial.
        g[1].run.inlet_invert = 104.0;
        assert_eq!(split_elevations(&g, 101.0), (105.0, Some(101.1)));
    }

    #[test]
    fn initial_split_uses_higher_invert_for_adverse_slope_cutoff() {
        crate::set_power_body(crate::PowerBody::L9);
        let box_group = Group {
            run: BarrelRun {
                barrel: Barrel::new(Shape::Box, 4.0, 6.0).unwrap(),
                inlet_invert: 100.0,
                outlet_invert: 106.5,
                length: 40.0,
                roughness: 0.013,
                bottom_roughness: None,
                entrance_loss: 0.5,
                exit_loss: 1.0,
                tolerance: 0.01,
                full_friction: crate::culvert::FULL_FRICTION,
            },
            barrels: 1,
            coefficients: coefficients(8, 1, &[]).unwrap().0,
            forced_control: None,
        };
        let circ_group = Group {
            run: BarrelRun {
                barrel: Barrel::new(Shape::Circular, 4.0, 4.0).unwrap(),
                inlet_invert: 99.0,
                outlet_invert: 99.0,
                length: 40.0,
                roughness: 0.013,
                bottom_roughness: None,
                entrance_loss: 0.5,
                exit_loss: 1.0,
                tolerance: 0.01,
                full_friction: crate::culvert::FULL_FRICTION,
            },
            barrels: 1,
            coefficients: coefficients(1, 1, &[]).unwrap().0,
            forced_control: None,
        };
        let groups = [box_group, circ_group];
        // At z = 102.0 the adverse-slope box group (outlet invert 106.5) is dry,
        // so all flow goes to the circular group.
        assert_eq!(initial_split(&groups, 100.0, 102.0, false), [0.0, 100.0]);
        // When both groups are dry, the restart elevation uses the higher invert + rise
        // (106.5 + 4.0 = 110.5), wetting both groups on the retry pass.
        let dry_restart = initial_split(&groups, 100.0, 98.0, false);
        assert!(
            dry_restart[0] > 0.0 && dry_restart[1] > 0.0,
            "{dry_restart:?}"
        );
    }

    #[test]
    fn identical_barrels_use_one_per_barrel_solve() {
        let mut group = Group {
            run: BarrelRun {
                barrel: Barrel::new(Shape::Circular, 6.0, 6.0).unwrap(),
                inlet_invert: 10.0,
                outlet_invert: 9.0,
                length: 40.0,
                roughness: 0.013,
                bottom_roughness: None,
                entrance_loss: 0.5,
                exit_loss: 1.0,
                tolerance: 0.01,
                full_friction: crate::culvert::FULL_FRICTION,
            },
            barrels: 1,
            coefficients: coefficients(1, 1, &[]).unwrap().0,
            forced_control: None,
        };
        let boundary = Boundary {
            stage: 10.0,
            energy: 10.1,
            velocity_head: 0.1,
            force: crate::culvert::DownstreamForce::UNKNOWN,
        };
        let energy = group.energy(80.0, boundary).unwrap();
        group.barrels = 3;
        assert_eq!(
            group.energy(240.0, boundary).unwrap().to_bits(),
            energy.to_bits()
        );
    }
}

/// Group estimate at trial elevation `z`: a per-barrel
/// discharge and area. Unsubmerged, `max(A(y), S0^0.5 K(y))` at `y = z - z_u`
/// (`A(y)` alone on a flat or adverse barrel); submerged, the HDS-5
/// submerged-inlet discharge `(((z - z_u) - Y D) / c)^0.5 A_full` without the
/// slope term. Both powers are the native binary32 power.
pub fn group_estimate(group: &Group, z: f32, submerged: bool) -> (f32, f32) {
    let run = &group.run;
    let rise = run.barrel.rise();
    if submerged {
        let full = run.barrel.at(rise).area;
        let c = group.coefficients;
        let head = ((z - run.inlet_invert) - c.y * rise) / c.c;
        return (crate::native_powf(head, 0.5) * full, full);
    }
    let y = z - run.inlet_invert;
    let p = run.barrel.at(y);
    let slope = run.slope();
    if slope > 0.0 {
        let n = run.roughness;
        let conveyance = ((super::shape::MANNING_K / n) * p.area)
            * crate::native_powf(p.hydraulic_radius, 2.0 / 3.0);
        if std::env::var_os("C1_DEBUG_ESTIMATE").is_some() {
            eprintln!(
                "      estimate y {y:e} A {:e} R {:e} S {slope:e} n {n:e} K {conveyance:e} r23 {:e} s05 {:e} sqrt {:e} shape {:?}",
                p.area,
                p.hydraulic_radius,
                crate::native_powf(p.hydraulic_radius, 2.0 / 3.0),
                crate::native_powf(slope, 0.5),
                slope.sqrt(),
                run.barrel
            );
        }
        (
            p.area.max(crate::native_powf(slope, 0.5) * conveyance),
            p.area,
        )
    } else {
        (p.area, p.area)
    }
}

/// Initial trial elevation(s) of the group solver: the primary trial
/// `max(base, z_max + 1.0)` and the optional second trial `base` when
/// `z_max > base + 2.0`. Only groups from index 1 onward trigger the
/// downstream-energy branch (`z_f + 0.5 < downstream_energy`).
pub fn split_elevations(groups: &[Group], downstream_energy: f32) -> (f32, Option<f32>) {
    let inverts = groups
        .iter()
        .map(|g| g.run.inlet_invert.max(g.run.outlet_invert));
    let z_min = inverts.clone().fold(f32::INFINITY, f32::min);
    let z_max = inverts.clone().fold(f32::NEG_INFINITY, f32::max);
    let base = if inverts.skip(1).any(|zi| zi + 0.5 < downstream_energy) {
        downstream_energy
    } else {
        (downstream_energy + 0.1).max(z_min + 1.0)
    };
    let first = base.max(z_max + 1.0);
    let second = (z_max > base + 2.0).then_some(base);
    (first, second)
}

/// Primary initial trial elevation of the group solver.
pub fn split_elevation(groups: &[Group], downstream_energy: f32) -> f32 {
    split_elevations(groups, downstream_energy).0
}

/// Initial split: group discharges at trial elevation
/// `z`. Capacities and areas are per barrel; native ignores the barrel count
/// (a defect candidate). With `count_barrels` the weights are multiplied by
/// each group's barrel count (`--correct-culvert-group-split-barrel-count`).
pub fn initial_split(groups: &[Group], flow: f32, z: f32, count_barrels: bool) -> Vec<f32> {
    let mut z = z;
    loop {
        let mut wet: Vec<(usize, bool, f32, f32)> = Vec::new();
        let mut crown = f32::NEG_INFINITY;
        for (j, g) in groups.iter().enumerate() {
            let rise = g.run.barrel.rise();
            let floor = g.run.inlet_invert.max(g.run.outlet_invert);
            crown = crown.max(rise + floor);
            if z <= floor {
                continue;
            }
            let submerged = !(z < g.run.inlet_invert + rise);
            let (mut q, mut a) = group_estimate(g, z, submerged);
            if count_barrels {
                q *= g.barrels as f32;
                a *= g.barrels as f32;
            }
            wet.push((j, submerged, q, a));
        }
        if wet.is_empty() {
            z = crown;
            continue;
        }
        let mut out = vec![0.0f32; groups.len()];
        if wet.len() == 1 {
            out[wet[0].0] = flow;
            return out;
        }
        let first_slope = if wet[0].1 {
            0.0
        } else {
            groups[wet[0].0].run.slope()
        };
        let mut mixed = wet.windows(2).any(|w| w[0].1 != w[1].1);
        for &(j, submerged, _, _) in &wet {
            if !submerged {
                let s = groups[j].run.slope();
                if s <= 1.0e-5 || (first_slope / s - 1.0).abs() > 0.3 {
                    mixed = true;
                }
            }
        }
        if mixed {
            let total = wet.iter().fold(0.0f32, |s, w| s + w.3);
            for &(j, _, _, a) in &wet {
                out[j] = (a / total) * flow;
            }
        } else {
            let total = wet.iter().fold(0.0f32, |s, w| s + w.2);
            let ratio = flow / total;
            for &(j, _, q, _) in &wet {
                out[j] = q * ratio;
            }
        }
        for &(j, ..) in &wet {
            if out[j] < 0.1 {
                out[j] = f32::from_bits(0x3dcc_cccd);
            }
        }
        return out;
    }
}
