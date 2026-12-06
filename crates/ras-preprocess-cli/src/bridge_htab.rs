//! Compare the experimental B1 bridge family-curve generator with native
//! 7.0.2. Without `--generate` this solves headwater at the native free-flow
//! discharges. With `--generate` it runs Rust's own range search and free-flow
//! block (per range call: Q, method, headwater, energy), and with
//! `--submerged` the submerged curves and the stored-curve post-passes.

use std::{path::PathBuf, time::Instant};

use anyhow::{Context, Result, ensure};
use clap::Parser;
use ras_commander_fast_preprocess_hdf::{GeometryHdf, attrs::decode_attributes};
use ras_commander_fast_preprocess_xs::bridge::{
    BridgeGeometry, BridgeSolver, Friction, HtabRequest, read_bridges,
};

/// Free-flow block from Rust's range search, compared with native.
fn generated(
    bridge: &BridgeGeometry,
    native: &[[f32; 2]],
    native_curves: &[&[[f32; 2]]],
    requested: u32,
    submerged: Option<&HtabRequest>,
    correct_codes: bool,
) -> Value {
    let started = Instant::now();
    let mut solver = match BridgeSolver::new(bridge, false) {
        Ok(s) => s,
        Err(e) => return json!({"error": format!("{e:#}")}),
    };
    solver.correct_transition_codes = correct_codes;
    // Testing aid: the stale receiving energy of the NaN-Qmax start.
    if let Ok(v) = std::env::var(format!(
        "B1_STALE_{}",
        bridge
            .id
            .split('(')
            .nth(1)
            .unwrap_or("")
            .trim_end_matches(')')
    )) {
        solver.stale_receiving = v.parse().ok();
    }
    let curve = match solver.free_flow(requested) {
        Ok(c) => c,
        Err(e) => return json!({"error": format!("{e:#}")}),
    };
    let seconds = started.elapsed().as_secs_f64();
    let submerged = submerged.map(|r| {
        let started = Instant::now();
        let result = solver.submerged(&curve, r.curves, r.curve_points, r.tw_max);
        let seconds = started.elapsed().as_secs_f64();
        // Record field A: the sub-flow point count + 200.
        let capacity: usize = std::env::var("B1_CURVE_CAPACITY").ok().and_then(|v| v.parse().ok()).unwrap_or(r.curve_points as usize + 200);
        let stored = result.as_ref().ok().map(|curves| {
            let started = Instant::now();
            let stored = solver.stored_curves(&curve, curves, capacity);
            let post_seconds = started.elapsed().as_secs_f64();
            let pattern: String = stored.iter().enumerate().map(|(i, c)| {
                match native_curves.get(i + 1) {
                    Some(n) if n.len() == c.q.len() && n.len() == c.h.len() => {
                        if n.iter().zip(c.q.iter().zip(&c.h)).all(|(p, (q, h))| {
                            p[0].to_bits() == q.to_bits() && p[1].to_bits() == h.to_bits()
                        }) {
                            '1'
                        } else {
                            'v'
                        }
                    }
                    _ => '0',
                }
            }).collect();
            json!({
                "post_seconds": post_seconds,
                "bitwise_curves": pattern.matches('1').count(),
                "native_curves": native_curves.len() - 1,
                "pattern": pattern,
                "curves": stored.iter().map(|c| json!({"flow": c.q, "headwater": c.h})).collect::<Vec<_>>(),
            })
        });
        match result {
            Ok(curves) => json!({
                "stored": stored,
                "rust_seconds": seconds,
                "curves": curves.iter().map(|c| json!({
                    "tailwater": c.tailwater, "flow": c.flow, "headwater": c.headwater,
                    "methods": c.methods, "meeting": c.meeting, "refined": c.refined,
                    "transition_calls": c.transition_calls, "transition_verified": c.transition_verified,
                    "calls": c.calls.iter().map(|k| json!([k.flow, k.method as i32, k.headwater, k.low.tailwater, k.low.energy_stage, k.low.momentum_stage, k.low.momentum_valid])).collect::<Vec<_>>(),
                })).collect::<Vec<_>>(),
            }),
            Err(e) => json!({"error": format!("{e:#}"), "rust_seconds": seconds}),
        }
    });
    let n = native.len().min(curve.flow.len());
    let mut pattern = String::new();
    let (mut q_ok, mut hw_ok, mut max_hw, mut max_q) = (0, 0, 0.0f64, 0.0f64);
    for i in 0..n {
        let q = curve.flow[i].to_bits() == native[i][0].to_bits();
        let h = curve.headwater[i].to_bits() == native[i][1].to_bits();
        q_ok += usize::from(q);
        hw_ok += usize::from(h);
        pattern.push(match (q, h) {
            (true, true) => '1',
            (true, false) => 'h',
            (false, true) => 'q',
            _ => '0',
        });
        max_hw = max_hw.max((f64::from(curve.headwater[i]) - f64::from(native[i][1])).abs());
        max_q = max_q.max(
            ((f64::from(curve.flow[i]) - f64::from(native[i][0]))
                / f64::from(native[i][0]).max(1.0))
            .abs(),
        );
    }
    json!({
        "points": curve.flow.len(), "native_points": native.len(),
        "qmax": curve.range.maximum, "qt": curve.range.transition, "qlow": curve.range.low,
        "range_calls": curve.range.calls.iter().map(|c| json!([c.flow, c.method as i32, c.headwater, c.energy])).collect::<Vec<_>>(),
        "flow_bitwise": q_ok, "headwater_bitwise": hw_ok, "pattern": pattern,
        "max_headwater_error": max_hw, "max_relative_flow_error": max_q, "rust_seconds": seconds,
        "flow": curve.flow, "headwater": curve.headwater,
        "native_flow": native.iter().map(|p| p[0]).collect::<Vec<_>>(),
        "native_headwater": native.iter().map(|p| p[1]).collect::<Vec<_>>(),
        "calls": curve.calls.iter().map(|c| json!([c.flow, c.method as i32, c.headwater, c.energy, c.energy_stages])).collect::<Vec<_>>(),
        "curve_rows_bitwise": submerged.as_ref().and_then(|report| {
            let stored = report.get("stored")?;
            let matches = stored.get("pattern")?.as_str()?;
            Some(curve.flow.len() == native.len()
                && pattern.bytes().all(|b| b == b'1')
                && matches.len() == native_curves.len() - 1
                && matches.bytes().all(|b| b == b'1'))
        }),
        "submerged": submerged,
    })
}
use serde_json::{Value, json};

const TABLES: &str = "Geometry/Structures/Property Tables";

#[derive(Parser)]
pub struct Args {
    /// Native 7.0.2 geometry or plan HDF, opened read-only.
    pub hdf: PathBuf,
    /// Stages of the solve before free-flow point 1 (four sections), for the
    /// in-bridge first-trial carry when the range search is not run.
    #[arg(long, value_delimiter = ',')]
    pub seed: Vec<f32>,
    /// Print only the per-structure bitwise pattern.
    #[arg(long)]
    pub brief: bool,
    /// Generate the free-flow curve from Rust's own range search and
    /// compare discharges and headwater with the native table.
    #[arg(long)]
    pub generate: bool,
    /// With --generate, also solve the submerged curves, the transitions,
    /// the native routine and the stored-curve post-passes.
    #[arg(long)]
    pub submerged: bool,
    /// The plan file (`.p##`) whose encroachments apply. A bridge node with
    /// an encroachment of method 1 is refused.
    #[arg(long)]
    pub plan: Option<PathBuf>,
    /// Correct native defect B-1: the regime-transition end-rule point
    /// stores its own method code, not slot i + 1's previous one.
    #[arg(long)]
    pub correct_transition_method_code: bool,
}

fn friction(name: &str) -> Option<Friction> {
    Some(match name {
        "Average Conveyance" => Friction::AverageConveyance,
        "Average Friction Slope" => Friction::AverageSlope,
        "Geometric Mean Friction Slope" => Friction::GeometricMean,
        "Harmonic Friction Slope" => Friction::HarmonicMean,
        _ => return None,
    })
}

fn bits(values: &[f32]) -> Vec<u32> {
    values.iter().map(|v| v.to_bits()).collect()
}

/// Headwater on the native free-flow discharges. Stops at the first solve
/// outside the open-channel energy scope.
fn free_flow(
    bridge: &BridgeGeometry,
    flows: &[f32],
    cache: bool,
    seed: Option<[f32; 4]>,
) -> Result<(Vec<f32>, Option<String>)> {
    let (stages, stop, _) = free_flow_methods(bridge, flows, cache, seed)?;
    Ok((stages, stop))
}

/// Headwater, stop reason and per-point method detail.
fn free_flow_methods(
    bridge: &BridgeGeometry,
    flows: &[f32],
    cache: bool,
    seed: Option<[f32; 4]>,
) -> Result<(Vec<f32>, Option<String>, Vec<Value>)> {
    let mut detail = Vec::new();
    let mut solver = BridgeSolver::new(bridge, cache)?;
    solver.seed_previous(seed);
    let mut stages = Vec::with_capacity(flows.len());
    for &flow in flows {
        match solver.solve(flow, None) {
            Ok(headwater) => {
                stages.push(headwater.stage);
                detail.push(json!({"q": flow, "method": format!("{:?}", headwater.method),
                    "tailwater": headwater.tailwater, "energy": headwater.energy_stage,
                    "yarnell": headwater.yarnell_stage, "momentum": headwater.momentum_stage, "momentum_error": headwater.momentum_error}));
            }
            Err(e) => return Ok((stages, Some(format!("Q {flow}: {e:#}")), detail)),
        }
    }
    Ok((stages, None, detail))
}

/// Read the packed native flow/headwater curves in storage order.
fn property_curves<'a>(info: &[i32], values: &'a [f32]) -> Result<Vec<&'a [[f32; 2]]>> {
    let (index, extra_index) = info.as_chunks::<2>();
    let (rows, extra_values) = values.as_chunks::<2>();
    ensure!(
        !index.is_empty() && extra_index.is_empty() && extra_values.is_empty(),
        "malformed property table"
    );
    let mut next = 0;
    let mut curves = Vec::with_capacity(index.len());
    for &[start, count] in index {
        let start = usize::try_from(start).context("negative property table offset")?;
        let count = usize::try_from(count).context("negative property table count")?;
        ensure!(
            start == next && count > 0,
            "invalid property table curve index"
        );
        let end = start + count;
        curves.push(
            rows.get(start..end)
                .context("property table curve exceeds Values")?,
        );
        next = end;
    }
    ensure!(
        next == rows.len(),
        "property table has unindexed Values rows"
    );
    ensure!(curves[0].len() >= 2, "free-flow curve is incomplete");
    Ok(curves)
}

fn compare_structure(
    hdf: &GeometryHdf,
    name: &str,
    bridge: Result<BridgeGeometry>,
    seed: Option<[f32; 4]>,
    generate: Option<u32>,
    submerged: Option<&HtabRequest>,
    correct_codes: bool,
) -> Result<Value> {
    let file = hdf.file();
    let group = file.group(&format!("{TABLES}/{name}"))?;
    let attrs = decode_attributes(&group.attributes()?);
    let text = |key: &str| {
        attrs
            .get(key)
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_owned()
    };
    let int = |key: &str| attrs.get(key).and_then(|v| v.as_i64());
    let info = file.dataset(&format!("{TABLES}/{name}/Info"))?;
    let values = file.dataset(&format!("{TABLES}/{name}/Values"))?;
    ensure!(
        matches!(info.shape(), [_, 2]) && matches!(values.shape(), [_, 2]),
        "expected two-column property tables"
    );
    let info = info.read_array::<i32>()?.into_raw_vec_and_offset().0;
    let values = values.read_array::<f32>()?.into_raw_vec_and_offset().0;
    let curves = property_curves(&info, &values)?;
    let points = curves[0];
    let native = json!({
        "free_flow_points": int("Free Flow points"),
        "curves": int("Number Curves"),
        "total_points": int("Total number points"),
        "friction_slope_method": text("Friction Slope Method"),
    });
    let mut bridge = match bridge {
        Ok(bridge) => bridge,
        Err(e) => {
            return Ok(json!({"status": "refused", "reason": format!("{e:#}"), "native": native}));
        }
    };
    let methods = bridge.methods;
    let momentum = methods.momentum_cd.is_some() && methods.selected == 1;
    if !methods.energy && !momentum && !(methods.yarnell_k.is_some() && methods.selected == 2) {
        return Ok(
            json!({"status": "refused", "reason": "no implemented low-flow method", "native": native}),
        );
    }
    let Some(mode) = friction(&text("Friction Slope Method")) else {
        return Ok(
            json!({"status": "refused", "reason": "friction slope method", "native": native}),
        );
    };
    bridge.set_friction(mode);
    let generated =
        generate.map(|n| generated(&bridge, points, &curves, n, submerged, correct_codes));
    // The first point has no solve and the last is the HW-max extension.
    let solved = &points[1..points.len().saturating_sub(1)];
    let flows: Vec<f32> = solved.iter().map(|p| p[0]).collect();
    let started = Instant::now();
    let (cached, stop, detail) = free_flow_methods(&bridge, &flows, true, seed)?;
    let seconds = started.elapsed().as_secs_f64();
    let (uncached, _) = free_flow(&bridge, &flows, false, seed)?;
    let mut unequal = 0;
    let pattern: String = cached
        .iter()
        .zip(solved)
        .map(|(r, p)| {
            if r.to_bits() == p[1].to_bits() {
                '1'
            } else {
                '0'
            }
        })
        .collect();
    let mut max_absolute = 0.0f64;
    let mut first = Value::Null;
    for (i, (&rust, point)) in cached.iter().zip(solved).enumerate() {
        let error = (f64::from(rust) - f64::from(point[1])).abs();
        if rust.to_bits() != point[1].to_bits() {
            unequal += 1;
            if first.is_null() {
                first = json!({"point": i + 1, "q": point[0], "native": point[1], "rust": rust, "absolute": error});
            }
        }
        max_absolute = max_absolute.max(error);
    }
    Ok(json!({
        "status": "compared",
        "native": native,
        "methods": format!("{methods:?}"),
        "free_flow": {
            "native_solved_points": solved.len(),
            "bitwise": pattern.matches('1').count(),
            "pattern": pattern,
            "compared": cached.len(),
            "unequal": unequal,
            "max_absolute": max_absolute,
            "first_difference": first,
            "stopped": stop,
        },
        "cache_identical": bits(&cached) == bits(&uncached),
        "points": detail.iter().zip(solved).map(|(d, p)| {
            let mut d = d.clone();
            d["native"] = json!(p[1]);
            d
        }).collect::<Vec<_>>(),
        "rust_seconds": seconds,
        "generated": generated,
    }))
}

pub fn run(args: &Args) -> Result<()> {
    let hdf = GeometryHdf::open(&args.hdf)?;
    ensure!(
        hdf.root_attributes()?.file_version.as_deref() == Some("HEC-RAS 7.0.2 October 2026"),
        "bridge HTAB comparison requires a HEC-RAS 7.0.2 HDF"
    );
    let names = hdf
        .file()
        .group(TABLES)
        .and_then(|g| g.member_names())
        .context("no structure property tables")?
        .0;
    let mut bridges = read_bridges(&hdf, Friction::AverageConveyance)?;
    if let Some(plan) = &args.plan {
        let text = String::from_utf8_lossy(
            &std::fs::read(plan).with_context(|| format!("reading {}", plan.display()))?,
        )
        .into_owned();
        for (id, bridge) in &mut bridges {
            if let Some(reason) =
                ras_commander_fast_preprocess_xs::bridge::encroach::encroachment_refusal(&text, id)
            {
                *bridge = Err(anyhow::anyhow!(reason));
            }
        }
    }
    let requests = ras_commander_fast_preprocess_xs::bridge::htab_requests(&hdf)?;
    let mut structures = serde_json::Map::new();
    for name in names {
        let Some(i) = bridges.iter().position(|(id, _)| *id == name) else {
            continue;
        };
        let (_, bridge) = bridges.swap_remove(i);
        let seed = (args.seed.len() == 4)
            .then(|| [args.seed[0], args.seed[1], args.seed[2], args.seed[3]]);
        let request = requests.iter().find(|r| r.name == name);
        let requested = request.map(|r| r.free_flow_points);
        let result = compare_structure(
            &hdf,
            &name,
            bridge,
            seed,
            requested.filter(|_| args.generate),
            request.filter(|_| args.generate && args.submerged),
            args.correct_transition_method_code,
        )?;
        if args.brief && args.generate {
            let g = &result["generated"];
            println!(
                "{name}: {} gen q {}/{} hw {}/{} max hw {} Qmax {} Qt {} Qlow {} {}",
                result["status"].as_str().unwrap_or(""),
                g["flow_bitwise"],
                g["native_points"],
                g["headwater_bitwise"],
                g["native_points"],
                g["max_headwater_error"],
                g["qmax"],
                g["qt"],
                g["qlow"],
                g["pattern"]
                    .as_str()
                    .or(g["error"].as_str())
                    .unwrap_or(result["reason"].as_str().unwrap_or(""))
            );
            if args.submerged && !g.is_null() {
                let submerged = &g["submerged"];
                let stored = &submerged["stored"];
                if let Some(pattern) = stored["pattern"].as_str() {
                    println!(
                        "  stored submerged curves {}/{} bitwise: {pattern}",
                        stored["bitwise_curves"], stored["native_curves"]
                    );
                } else if let Some(error) = submerged["error"].as_str() {
                    println!("  submerged: {error}");
                }
            }
            continue;
        }
        if args.brief {
            let f = &result["free_flow"];
            println!(
                "{name}: {} {}/{} bitwise, max {} {}",
                result["status"].as_str().unwrap_or(""),
                f["bitwise"],
                f["native_solved_points"],
                f["max_absolute"],
                f["pattern"]
                    .as_str()
                    .unwrap_or(result["reason"].as_str().unwrap_or(""))
            );
            continue;
        }
        structures.insert(name.clone(), result);
    }
    if args.brief {
        return Ok(());
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "stage": "bridge-htab",
            "status": "unqualified",
            "generator": if args.generate { "Rust range search and free-flow block" } else { "native free-flow discharges reused" },
            "structures": structures,
        }))?
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::property_curves;

    #[test]
    fn property_curve_indices_must_cover_exactly_the_stored_rows() {
        let rows = [0.0, 210.0, 40.0, 212.0, 10.0, 213.0];
        let curves = property_curves(&[0, 2, 2, 1], &rows).unwrap();
        assert_eq!(
            curves,
            [&[[0.0, 210.0], [40.0, 212.0]][..], &[[10.0, 213.0]][..]]
        );

        for index in [[0, 2, 1, 2], [0, 3, 3, 1], [0, 2, 2, -1], [0, 2, 3, 1]] {
            assert!(property_curves(&index, &rows).is_err());
        }
        assert!(property_curves(&[0, 2], &rows).is_err());
    }
}
