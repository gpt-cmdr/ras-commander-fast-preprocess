//! Replay ordinary standard steps from a native 7.0.2 steady run. Each step
//! starts from the native stage at the downstream section and is compared with
//! the native stage at the next upstream section. The command also compares
//! Rust's critical stage and section properties with the steady output.

use std::{
    collections::{BTreeMap, HashSet},
    path::PathBuf,
};

use anyhow::{Context, Result, ensure};
use clap::Parser;
use ras_commander_fast_preprocess_hdf::{AttrValue, GeometryHdf, attrs::decode_compound_records};
use ras_commander_fast_preprocess_xs::{
    bridge::{
        Friction, ReachLoss, TrialRule, computed_at, critical_stage_at, energy_and_flows_at,
        friction_slope_at, properties_at, replay_step, steady_critical_at,
    },
    read_geometry,
};
use serde_json::{Value, json};

const STEADY: &str =
    "Results/Steady/Output/Output Blocks/Base Output/Steady Profiles/Cross Sections";

#[derive(Parser)]
pub struct Args {
    /// Native 7.0.2 geometry HDF with the authored sections.
    geometry: PathBuf,
    /// Native 7.0.2 steady plan HDF from the same geometry.
    plan: PathBuf,
    /// Trial-rule overrides, for example `computed=1,delta=0.01`.
    #[arg(long, default_value = "")]
    rule: String,
    /// Print every step rather than the summary and first mismatches.
    #[arg(long)]
    all: bool,
    /// Include the trial trace for printed steps.
    #[arg(long)]
    trace: bool,
    /// For each mismatch, list assumed stages within this many float32 steps
    /// of the last Rust trial whose computed stage equals the native answer.
    #[arg(long)]
    invert: Option<u32>,
    /// Write each step's computed stage on every float32 assumed stage within
    /// 2 ft below and 4 ft above the first trial to DIR/<n>.bin (u32 pairs)
    /// with DIR/index.json, for offline rule fitting.
    #[arg(long)]
    dump: Option<PathBuf>,
    /// First trial from the previous step's friction slope
    /// WS_K + (Sf_prev x L_ch), floored at min ground + known depth.
    /// The previous step is the ordinary step that computed the known
    /// section; steps without one keep the projected-depth start.
    #[arg(long)]
    native_first: bool,
}

fn matrix(hdf: &GeometryHdf, name: &str) -> Result<(usize, Vec<f32>)> {
    let dataset = hdf.file().dataset(&format!("{STEADY}/{name}"))?;
    let profiles = dataset.shape()[0] as usize;
    Ok((
        profiles,
        dataset.read_array::<f32>()?.into_raw_vec_and_offset().0,
    ))
}

fn text(record: &BTreeMap<String, AttrValue>, key: &str) -> String {
    record
        .get(key)
        .and_then(|v| v.as_str())
        .unwrap_or("")
        .trim()
        .to_owned()
}

pub fn run(args: &Args) -> Result<()> {
    let rule = TrialRule::parse(&args.rule)?;
    let geometry_hdf = GeometryHdf::open(&args.geometry)?;
    let geometry = read_geometry(&geometry_hdf)?;
    let attributes = {
        let dataset = geometry_hdf
            .file()
            .dataset("Geometry/Cross Sections/Attributes")?;
        decode_compound_records(&dataset.read_raw_bytes()?, dataset.dtype())
            .context("expected compound records")?
    };
    let coefficient = |index: usize, key: &str| -> Result<f32> {
        attributes[index]
            .get(key)
            .and_then(|v| v.as_f32())
            .with_context(|| format!("missing {key}"))
    };
    // Sections adjacent to a structure are not ordinary steps.
    let mut structural = HashSet::new();
    if let Ok(dataset) = geometry_hdf
        .file()
        .dataset("Geometry/Structures/Attributes")
    {
        for row in decode_compound_records(&dataset.read_raw_bytes()?, dataset.dtype())
            .context("expected compound records")?
        {
            for face in ["US", "DS"] {
                structural.insert(format!(
                    "{}, {} ({})",
                    text(&row, &format!("{face} River")),
                    text(&row, &format!("{face} Reach")),
                    text(&row, &format!("{face} RS")),
                ));
            }
        }
    }

    let plan = GeometryHdf::open(&args.plan)?;
    let file = plan.file();
    let ids: Vec<String> = {
        let dataset =
            file.dataset("Results/Steady/Output/Geometry Info/Cross Section Attributes")?;
        decode_compound_records(&dataset.read_raw_bytes()?, dataset.dtype())
            .context("expected compound records")?
            .iter()
            .map(|r| {
                format!(
                    "{}, {} ({})",
                    text(r, "River"),
                    text(r, "Reach"),
                    text(r, "Station")
                )
            })
            .collect()
    };
    let n = ids.len();
    let (profiles, ws) = matrix(&plan, "Water Surface")?;
    let (_, flow) = matrix(&plan, "Flow")?;
    let (_, critical) = matrix(&plan, "Additional Variables/Critical Water Surface")?;
    let (_, conveyance) = matrix(&plan, "Additional Variables/Conveyance Total")?;
    let (_, area) = matrix(&plan, "Additional Variables/Area Flow Total")?;
    let (_, alpha) = matrix(&plan, "Additional Variables/Alpha")?;
    let (_, energy) = matrix(&plan, "Energy Grade")?;
    let zone_flows = [
        matrix(&plan, "Additional Variables/Flow Left OB")?.1,
        matrix(&plan, "Additional Variables/Flow Channel")?.1,
        matrix(&plan, "Additional Variables/Flow Right OB")?.1,
    ];
    let mut split_bitwise = [0u32; 3];
    let mut energy_bitwise = 0u32;
    ensure!(ws.len() == profiles * n, "unexpected steady output shape");
    let column = |id: &str| ids.iter().position(|x| x == id);

    let mut steps = Vec::new();
    let mut dump_index = Vec::new();
    if let Some(dir) = &args.dump {
        std::fs::create_dir_all(dir)?;
    }
    let mut counts = json!({"steps": 0, "bitwise": 0, "within_0.001": 0, "failed": 0, "skipped": 0,
        "critical_compared": 0, "critical_bitwise": 0, "properties_compared": 0,
        "conveyance_bitwise": 0, "area_bitwise": 0, "alpha_bitwise": 0});
    let bump = |counts: &mut Value, key: &str| {
        counts[key] = json!(counts[key].as_u64().unwrap_or(0) + 1);
    };
    // Steady the native routine with the native parabolic gate
    // no parabola for a record with levees or ineffective flow areas
    // (or a structure's approach section); otherwise every converged
    // parabola is kept. The start depth is one static shared by all calls in
    // run order (profiles in order, sections from downstream), clamped to
    // [0.2 D, 0.9 D]; a converged call stores z - min ground in it.
    let mut gated = std::collections::HashMap::new();
    {
        let mut depth = 0.0f32;
        let (mut kept, mut gated_count) = (0u32, 0u32);
        for p in 0..profiles {
            for section in geometry.sections.iter().rev() {
                let Some(c) = column(&section.id) else {
                    continue;
                };
                let at = p * n + c;
                if !section.unsupported.is_empty() || critical[at].is_nan() {
                    continue;
                }
                let blocked = section.levees.iter().any(Option::is_some)
                    || !section.ineffective.is_empty()
                    || structural.contains(&section.id);
                let answer = if blocked {
                    gated_count += 1;
                    critical_stage_at(section, flow[at], 0.01)
                        .map(|c| c.stage)
                        .ok()
                } else {
                    match steady_critical_at(section, flow[at], 0.01, depth) {
                        Ok((z, true)) => {
                            kept += 1;
                            depth = z - section.invert();
                            Some(if z == section.invert() + 0.01 {
                                z + 0.01
                            } else {
                                z
                            })
                        }
                        Ok((z, false)) => {
                            depth = ras_commander_fast_preprocess_xs::bridge::parabolic_start(
                                section, flow[at], depth,
                            ) - (section.invert() + 0.01);
                            Some(z)
                        }
                        Err(_) => None,
                    }
                };
                if let Some(z) = answer {
                    gated.insert((p, c), z);
                }
            }
        }
        counts["critical_gate_parabola_kept"] = json!(kept);
        counts["critical_gate_grid"] = json!(gated_count);
    }
    // Bridges by upstream approach section, for the friction slope handed to
    // the first ordinary step above a bridge.
    let mut bridges = std::collections::HashMap::new();
    if args.native_first
        && let Ok(list) = ras_commander_fast_preprocess_xs::bridge::read_bridges(
            &geometry_hdf,
            Friction::AverageConveyance,
        )
    {
        for (_, bridge) in list {
            if let Ok(mut bridge) = bridge {
                bridge.tables.enabled = false;
                bridges.insert(bridge.sections()[3].id.clone(), bridge);
            }
        }
    }
    let mut critical_diffs = Vec::new();
    for (index, section) in geometry.sections.iter().enumerate() {
        let Some(column_index) = column(&section.id) else {
            continue;
        };
        if !section.unsupported.is_empty() {
            continue;
        }
        for p in 0..profiles {
            let at = p * n + column_index;
            if let Ok(props) = properties_at(section, ws[at], flow[at]) {
                bump(&mut counts, "properties_compared");
                for (k, native) in [
                    ("area_bitwise", area[at]),
                    ("conveyance_bitwise", conveyance[at]),
                    ("alpha_bitwise", alpha[at]),
                ] {
                    let rust = match k {
                        "area_bitwise" => props[0],
                        "conveyance_bitwise" => props[1],
                        _ => props[2],
                    };
                    if rust.to_bits() == native.to_bits() {
                        bump(&mut counts, k);
                    }
                }
            }
            if let Ok((e, flows)) = energy_and_flows_at(section, ws[at], flow[at]) {
                energy_bitwise += u32::from(e.to_bits() == energy[at].to_bits());
                for (order, f) in flows.iter().enumerate() {
                    split_bitwise[order] += u32::from((0..3).all(|z| {
                        f[z].to_bits() == zone_flows[z][at].to_bits()
                            || (f[z] == 0.0 && zone_flows[z][at].is_nan())
                    }));
                }
            }
            if critical[at].is_nan() {
                continue;
            }
            // Steady parabolic path, with the previous call's depth taken as
            // the native critical depth of the next section downstream (an
            // approximation of the call-order global), or zero.
            let below_depth = geometry
                .sections
                .get(index + 1)
                .filter(|b| b.reach == section.reach)
                .and_then(|b| column(&b.id))
                .map(|c| critical[p * n + c] - geometry.sections[index + 1].invert())
                .filter(|d| d.is_finite())
                .unwrap_or(0.0);
            let mut parabolic = Vec::new();
            for (key, depth) in [
                ("critical_parabolic_low", 0.0f32),
                ("critical_parabolic_below", below_depth),
            ] {
                if let Ok((z, kept)) = steady_critical_at(section, flow[at], 0.01, depth) {
                    parabolic.push(json!({"stage": z, "kept": kept}));
                    if z.to_bits() == critical[at].to_bits() {
                        bump(&mut counts, key);
                    }
                    if kept {
                        bump(&mut counts, &format!("{key}_kept"));
                        if z.to_bits() == critical[at].to_bits() {
                            bump(&mut counts, &format!("{key}_kept_bitwise"));
                        }
                    }
                }
            }
            if let Some(z) = gated.get(&(p, column_index)) {
                bump(&mut counts, "critical_gate_compared");
                if z.to_bits() == critical[at].to_bits() {
                    bump(&mut counts, "critical_gate_bitwise");
                }
            }
            if let Ok(c) = critical_stage_at(section, flow[at], 0.01) {
                bump(&mut counts, "critical_compared");
                if c.stage.to_bits() == critical[at].to_bits() {
                    bump(&mut counts, "critical_bitwise");
                }
                critical_diffs.push(json!({"section": section.id, "profile": p,
                    "native": critical[at], "rust": c.stage, "diff": c.stage - critical[at],
                    "rust_energy": c.energy, "flow": flow[at], "invert": section.invert(), "parabolic": parabolic,
                    "native_energy": energy_and_flows_at(section, critical[at], flow[at]).map(|v| v.0).ok()}));
            }
        }
        // Step from the next downstream section in the same reach.
        let Some(known) = geometry.sections.get(index + 1) else {
            continue;
        };
        if known.reach != section.reach {
            continue;
        }
        let Some(known_column) = column(&known.id) else {
            continue;
        };
        if structural.contains(&section.id) && structural.contains(&known.id) {
            continue;
        }
        let loss = ReachLoss {
            lengths: section.lengths,
            contraction: coefficient(index, "Contr")?,
            expansion: coefficient(index, "Expan")?,
            friction: Friction::AverageConveyance,
        };
        for p in 0..profiles {
            let (known_at, trial_at) = (p * n + known_column, p * n + column_index);
            if flow[known_at] != flow[trial_at]
                || ws[trial_at] == critical[trial_at]
                || ws[known_at] == critical[known_at]
                || !known.unsupported.is_empty()
            {
                bump(&mut counts, "skipped");
                continue;
            }
            bump(&mut counts, "steps");
            let native = ws[trial_at];
            // The step that computed the known section, from native stages.
            let previous = geometry.sections.get(index + 2).filter(|below| {
                below.reach == known.reach
                    && below.unsupported.is_empty()
                    && !(structural.contains(&known.id) && structural.contains(&below.id))
            });
            // In a single-reach run, the first step of a profile follows the
            // last (most upstream) step of the previous profile in call order.
            let single_reach = geometry.sections.iter().all(|s| s.reach == section.reach);
            let profile_start = single_reach && p > 0 && index + 2 == geometry.sections.len();
            let carried = if profile_start {
                geometry
                    .sections
                    .first()
                    .zip(geometry.sections.get(1))
                    .and_then(|(top, below)| {
                        let (t, b) = (column(&top.id)?, column(&below.id)?);
                        let (t_at, b_at) = ((p - 1) * n + t, (p - 1) * n + b);
                        let ordinary = top.unsupported.is_empty()
                            && below.unsupported.is_empty()
                            && !(structural.contains(&top.id) && structural.contains(&below.id));
                        ordinary
                            .then(|| {
                                friction_slope_at(below, ws[b_at], top, ws[t_at], flow[t_at]).ok()
                            })
                            .flatten()
                    })
            } else {
                None
            };
            let first = match (args.native_first, previous, carried) {
                (true, _, Some(sf)) => {
                    let mut start = ((1.0 * sf) * section.lengths[1]) + ws[known_at];
                    let floor = section.invert() + (ws[known_at] - known.invert());
                    if start <= floor {
                        start = floor;
                    }
                    Some(start)
                }
                (true, Some(below), None) => column(&below.id)
                    .and_then(|c| {
                        let below_at = p * n + c;
                        (flow[below_at] == flow[known_at]).then_some(below_at)
                    })
                    .and_then(|below_at| {
                        let sf = friction_slope_at(
                            known,
                            ws[known_at],
                            below,
                            ws[below_at],
                            flow[known_at],
                        )
                        .ok()?;
                        let mut start = ((1.0 * sf) * section.lengths[1]) + ws[known_at];
                        let floor = section.invert() + (ws[known_at] - known.invert());
                        if start <= floor {
                            start = floor;
                        }
                        Some(start)
                    }),
                _ => None,
            };
            // Above a bridge: Sf of the bridge's last internal step (upstream
            // face to upstream section) at its accepted stage. The face stage
            // is Rust's exact-geometry energy solve from the native stage at
            // the downstream approach section.
            let first = first.or_else(|| {
                let bridge = bridges.get(&known.id)?;
                let below = bridge.sections()[0].clone();
                let below_at = p * n + column(&below.id)?;
                let mut solver = bridge.energy_solver(false).ok()?;
                let profile = solver.solve(flow[known_at], Some(ws[below_at])).ok()?;
                let sf = friction_slope_at(
                    &bridge.sections()[2],
                    profile.stages[2],
                    known,
                    ws[known_at],
                    flow[known_at],
                )
                .ok()?;
                bump(&mut counts, "bridge_handoff");
                let mut start = ((1.0 * sf) * section.lengths[1]) + ws[known_at];
                let floor = section.invert() + (ws[known_at] - known.invert());
                if start <= floor {
                    start = floor;
                }
                Some(start)
            });
            if args.native_first && first.is_none() {
                bump(&mut counts, "no_previous_step");
            }
            match replay_step(
                known,
                ws[known_at],
                section,
                loss,
                flow[trial_at],
                rule,
                Some(critical[trial_at]).filter(|c| c.is_finite()),
                first,
            ) {
                Ok(r) => {
                    let diff = r.stage - native;
                    let bitwise = r.stage.to_bits() == native.to_bits();
                    if bitwise {
                        bump(&mut counts, "bitwise");
                    }
                    if diff.abs() <= 0.001 {
                        bump(&mut counts, "within_0.001");
                    }
                    let mut entry = json!({"section": section.id, "profile": p, "flow": flow[trial_at],
                        "known": ws[known_at], "native": native, "rust": r.stage, "diff": diff,
                        "bitwise": bitwise, "trials": r.trace.len(), "native_first": first.is_some(),
                        "native_conveyance": conveyance[trial_at], "rust_conveyance": r.properties[1]});
                    if args.trace {
                        entry["trace"] = json!(r.trace);
                    }
                    if let Some(dir) = &args.dump {
                        let values = r.trace.iter().flatten().copied();
                        let lo = values.clone().fold(f32::INFINITY, f32::min) - 1.5;
                        let hi = values.fold(f32::NEG_INFINITY, f32::max) + 1.5;
                        let lo = lo.max(section.invert() + 0.01);
                        let mut grid = Vec::new();
                        let mut x = lo;
                        while x <= hi {
                            grid.push(x);
                            x = x.next_up();
                        }
                        let computed = computed_at(
                            known,
                            ws[known_at],
                            section,
                            loss,
                            flow[trial_at],
                            rule,
                            &grid,
                        )?;
                        let mut bytes = Vec::with_capacity(grid.len() * 8);
                        for (a, c) in grid.iter().zip(&computed) {
                            bytes.extend_from_slice(&a.to_bits().to_le_bytes());
                            bytes.extend_from_slice(&c.to_bits().to_le_bytes());
                        }
                        let n = dump_index.len();
                        std::fs::write(dir.join(format!("{n}.bin")), bytes)?;
                        dump_index.push(json!({"n": n, "section": section.id, "profile": p,
                            "known": ws[known_at], "known_invert": known.invert(), "invert": section.invert(),
                            "native": native, "trace": r.trace, "bitwise": bitwise}));
                    }
                    if let (Some(span), false) = (args.invert, bitwise) {
                        let last = r.trace.last().map_or(native, |t| t[0]);
                        let centre = last.to_bits() as i64;
                        let candidates: Vec<f32> = (-(span as i64)..=span as i64)
                            .map(|d| f32::from_bits((centre + d) as u32))
                            .collect();
                        let computed = computed_at(
                            known,
                            ws[known_at],
                            section,
                            loss,
                            flow[trial_at],
                            rule,
                            &candidates,
                        )?;
                        let hits: Vec<f32> = candidates
                            .iter()
                            .zip(&computed)
                            .filter(|(_, c)| c.to_bits() == native.to_bits())
                            .map(|(a, _)| *a)
                            .collect();
                        entry["assumed_giving_native"] = json!(hits);
                        entry["native_is_fixed_point"] = json!(
                            computed_at(
                                known,
                                ws[known_at],
                                section,
                                loss,
                                flow[trial_at],
                                rule,
                                &[native]
                            )?[0]
                        );
                    }
                    if let Ok(props) = properties_at(section, native, flow[trial_at]) {
                        entry["native_stage_conveyance_bitwise"] =
                            json!(props[1].to_bits() == conveyance[trial_at].to_bits());
                        entry["native_stage_alpha_bitwise"] =
                            json!(props[2].to_bits() == alpha[trial_at].to_bits());
                    }
                    if let Ok(props) = properties_at(known, ws[known_at], flow[known_at]) {
                        entry["known_conveyance_bitwise"] =
                            json!(props[1].to_bits() == conveyance[known_at].to_bits());
                    }
                    steps.push(entry);
                }
                Err(e) => {
                    bump(&mut counts, "failed");
                    steps.push(
                        json!({"section": section.id, "profile": p, "error": format!("{e:#}")}),
                    );
                }
            }
        }
    }
    if let Some(dir) = &args.dump {
        std::fs::write(dir.join("index.json"), serde_json::to_string(&dump_index)?)?;
    }
    let printed: Vec<&Value> = if args.all {
        steps.iter().collect()
    } else {
        steps
            .iter()
            .filter(|s| s["bitwise"] != json!(true))
            .take(40)
            .collect()
    };
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "rule": format!("{rule:?}"),
            "energy_bitwise": energy_bitwise,
            "zone_split_bitwise": split_bitwise,
            "counts": counts,
            "steps": printed,
            "critical": critical_diffs,
        }))?
    );
    Ok(())
}
