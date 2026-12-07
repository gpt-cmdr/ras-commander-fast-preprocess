//! Read-only diagnostics for the unqualified 7.0.2 culvert HTAB path.

use std::{collections::BTreeMap, path::PathBuf, time::Instant};

use anyhow::{Context, Result, ensure};
use clap::Parser;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, Section,
    bridge::{SectionHydraulics, critical_stage_at, htab_requests, properties_at},
    culvert::{
        Boundary, Correction, Culvert, FreeFlowRow, NativeFamily, balance, downstream_boundary,
        lower_range, read_culverts_from_plan, read_culverts_run, replay_grid, runfile::RunFile,
        solve_point, upstream_stage,
    },
    read_geometry, set_power_body,
};
use serde_json::{Value, json};

#[derive(Parser)]
pub struct Args {
    /// HEC-RAS 7.0.2 geometry or plan HDF.
    pub hdf: PathBuf,
    /// The plan's run file (`.x##`) that Ras.exe wrote before
    /// preprocessing; the culvert internal sections and the weir exponent
    /// come from it. Default: the one run file beside the HDF.
    #[arg(long, value_name = "X##")]
    pub run_file: Option<PathBuf>,
    /// Use the authored plan and its referenced geometry in place of a run file.
    #[arg(long, value_name = "P##", conflicts_with = "run_file")]
    pub plan: Option<PathBuf>,
    /// Replay group hydraulics at native free-flow discharges using the
    /// downstream approach critical stage as the receiving boundary.
    #[arg(long)]
    pub replay_hydraulics: bool,
    /// Compare every stage of the point solver with a native point-solve
    /// CSV: downstream
    /// boundary, barrel energy from the native boundary, and the stored
    /// headwater from the native upstream energy. Single-culvert geometries.
    #[arg(long, value_name = "CSV")]
    pub point_solves: Option<PathBuf>,
    /// Upstream energy above which native runs the roadway iteration; the
    /// barrel comparison is split at it.
    #[arg(long, default_value_t = f32::INFINITY)]
    pub weir_minimum: f32,
    /// Solve every stored free-flow row with the Rust point solver and the
    /// Rust lower range search, and compare row by row.
    #[arg(long)]
    pub free_flow: bool,
    /// Solve every submerged curve with the Rust schedule, point solver and
    /// packing on the native free-flow table, and compare curve by curve.
    #[arg(long)]
    pub submerged: bool,
    /// Generate every culvert family with the Rust engine and compare the
    /// whole `Info` and `Values` datasets with the native file.
    #[arg(long)]
    pub generate: bool,
    /// With --generate: write the families that are bitwise to this bundle
    /// directory (manifest.json and raw little-endian arrays).
    #[arg(long, value_name = "DIR")]
    pub out: Option<PathBuf>,
    #[arg(long)]
    pub correct_culvert_chart_1_scale_2: bool,
    #[arg(long)]
    pub correct_culvert_chart_11_scale_1: bool,
    #[arg(long)]
    pub correct_culvert_chart_11_scale_3: bool,
    #[arg(long)]
    pub correct_culvert_chart_13_scale_3: bool,
    #[arg(long)]
    pub correct_culvert_chart_58_scale_1: bool,
    #[arg(long)]
    pub correct_culvert_chart_59_scale_1: bool,
    /// Use 2g / k^2 with the runtime g = 32.174 for full-barrel friction
    /// instead of the native literal built on g = 32.2.
    #[arg(long)]
    pub correct_culvert_full_flow_gravity: bool,
    /// Pass the energy lower bound to the bracket update of branch B3 of the
    /// roadway bracket routine instead of native's weir-discharge scratch.
    #[arg(long)]
    pub correct_culvert_roadway_bracket_update: bool,
    /// Weight the group solver's initial split by barrel count (native uses
    /// per-barrel capacities). Applies to multi-group culverts.
    #[arg(long)]
    pub correct_culvert_group_split_barrel_count: bool,
}

fn culverts(
    hdf: &GeometryHdf,
    corrections: &[Correction],
    geometry: &ras_commander_fast_preprocess_xs::Geometry,
    args: &Args,
) -> Result<Vec<(String, Result<Culvert>)>> {
    if let Some(plan) = &args.plan {
        return read_culverts_from_plan(hdf, corrections, geometry, plan);
    }
    let path = match args.run_file.clone() {
        Some(path) => Ok(Some(path)),
        None => ras_commander_fast_preprocess_xs::culvert::runfile::sibling(hdf.path()),
    };
    let run = path
        .and_then(|p| p.map(|p| RunFile::read(&p)).transpose())
        .map_err(|e| format!("{e:#}"));
    read_culverts_run(
        hdf,
        corrections,
        Some(geometry),
        run.as_ref().map(Option::as_ref).map_err(String::clone),
    )
}

pub fn run(args: &Args, common: &crate::Common) -> Result<()> {
    use Correction::*;
    // Culverts are not qualified: a bundle of generated culvert tables is a validation product
    // only, written on explicit request. Refuse before reading or writing anything.
    if args.out.is_some()
        && !common
            .allow_unqualified
            .contains(&ras_commander_fast_preprocess_hdf::Component::Culverts)
    {
        let message = format!(
            "refused: {}: 1D culverts are not qualified; `culvert-htab --out` writes culvert \
             tables for validation only and needs `--allow-unqualified-component culverts` \
             (nothing was written)",
            args.hdf.display()
        );
        let report = json!({
            "status": "refused",
            "command": "culvert-htab",
            "geometry": args.hdf.display().to_string(),
            "refused": {
                "reason": crate::scope::REASON,
                "message": message,
                "components": [{"id": "culverts"}],
            },
        });
        return Err(crate::scope::Refused { report, message }.into());
    }
    set_power_body(PowerBody::L9);
    let hdf = GeometryHdf::open(&args.hdf)?;
    ensure!(
        hdf.root_attributes()?.file_version.as_deref() == Some("HEC-RAS 7.0.2 October 2026"),
        "culvert comparison requires HEC-RAS 7.0.2"
    );
    let corrections: Vec<_> = [
        (Chart1Scale2, args.correct_culvert_chart_1_scale_2),
        (Chart11Scale1, args.correct_culvert_chart_11_scale_1),
        (Chart11Scale3, args.correct_culvert_chart_11_scale_3),
        (Chart13Scale3, args.correct_culvert_chart_13_scale_3),
        (Chart58Scale1, args.correct_culvert_chart_58_scale_1),
        (Chart59Scale1, args.correct_culvert_chart_59_scale_1),
        (FullFlowGravity, args.correct_culvert_full_flow_gravity),
        (
            RoadwayBracketUpdate,
            args.correct_culvert_roadway_bracket_update,
        ),
        (
            GroupSplitBarrelCount,
            args.correct_culvert_group_split_barrel_count,
        ),
    ]
    .into_iter()
    .filter_map(|(id, selected)| selected.then_some(id))
    .collect();
    if args.free_flow {
        return free_flow(&hdf, &corrections, args);
    }
    if args.submerged {
        return submerged(&hdf, &corrections, args);
    }
    if args.generate {
        return generate(&hdf, &corrections, args);
    }
    if let Some(csv) = &args.point_solves {
        return point_solves(&hdf, csv, &corrections, args);
    }
    let geometry = args
        .replay_hydraulics
        .then(|| read_geometry(&hdf))
        .transpose()?;
    let mut authored: BTreeMap<_, _> = culverts(&hdf, &corrections, &read_geometry(&hdf)?, args)?
        .into_iter()
        .collect();
    let mut applied: BTreeMap<&str, Vec<String>> = BTreeMap::new();
    let mut reports = BTreeMap::new();
    for request in htab_requests(&hdf)?
        .into_iter()
        .filter(|r| r.kind == "Culvert")
    {
        let native = match NativeFamily::read(&hdf, &request.name) {
            Ok(native) => native,
            Err(error) => {
                reports.insert(request.name, json!({"native_error": format!("{error:#}")}));
                continue;
            }
        };
        let grid = match replay_grid(&request, native.free_flow()) {
            Ok(grid) => json!({
                "branch": grid.branch, "fitted_qlow": grid.low, "fitted_qmax": grid.maximum,
                "discharges_bitwise": grid.matched, "stored_discharges": grid.points,
            }),
            Err(error) => json!({"error": format!("{error:#}")}),
        };
        let mut report = json!({
            "dataset_shapes": {"Info": [native.info.len(), 2], "Values": [native.values.len(), 2]},
            "native_grid_replay": grid,
        });
        match authored
            .remove(&request.name)
            .context("missing authored culvert")?
        {
            Ok(culvert) => {
                report["barrel_groups"] = json!(culvert.groups.len());
                if let Some(geometry) = &geometry {
                    let result = (|| {
                        let ds = geometry
                            .sections
                            .iter()
                            .find(|s| s.id == culvert.downstream_section)
                            .context("downstream approach cross section is absent")?;
                        replay_hydraulics(&culvert, ds, native.free_flow())
                    })();
                    report["hydraulics_replay"] = match result {
                        Ok(result) => {
                            for id in culvert.corrections {
                                applied
                                    .entry(id.id())
                                    .or_default()
                                    .push(request.name.clone());
                            }
                            result
                        }
                        Err(e) => json!({"error": format!("{e:#}")}),
                    };
                }
            }
            Err(error) => report["unsupported_group"] = json!(format!("{error:#}")),
        }
        reports.insert(request.name, report);
    }

    let report = json!({
        "status": "experimental",
        "geometry": args.hdf,
        "structures": reports,
        "corrections": applied.into_iter().map(|(id, structures)| json!({"id": id, "structures": structures})).collect::<Vec<_>>(),
    });
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn replay_hydraulics(culvert: &Culvert, downstream: &Section, rows: &[[f32; 2]]) -> Result<Value> {
    ensure!(
        downstream.unsupported.is_empty(),
        "{}: {}",
        downstream.id,
        downstream.unsupported.join(", ")
    );
    let start = Instant::now();
    let mut matched = 0;
    let mut compared = 0;
    let mut max_error = 0.0f64;
    let mut first_error = None;
    // The zero-flow and extension points are table conventions, not solved
    // hydraulics. The first available downstream boundary is the ordinary
    // cross section, while the culvert's native driver also uses face records.
    for &[q, headwater] in rows.iter().skip(1).take(rows.len().saturating_sub(2)) {
        let outcome = (|| {
            let critical = critical_stage_at(downstream, q, 0.01)?;
            let vh = properties_at(downstream, critical.stage, q)?[3];
            let boundary = Boundary {
                stage: critical.stage,
                energy: critical.energy,
                velocity_head: vh,
                force: ras_commander_fast_preprocess_xs::culvert::DownstreamForce::UNKNOWN,
            };
            Ok::<_, anyhow::Error>(balance(&culvert.groups, q, boundary)?.energy)
        })();
        match outcome {
            Ok(stage) => {
                matched += usize::from(stage.to_bits() == headwater.to_bits());
                compared += 1;
                max_error = max_error.max((f64::from(stage) - f64::from(headwater)).abs());
            }
            Err(error) => {
                first_error.get_or_insert_with(|| format!("Q {q}: {error:#}"));
            }
        }
    }
    Ok(json!({
        "attempted": rows.len().saturating_sub(2), "compared": compared,
        "headwater_bitwise": matched, "max_abs_headwater_error_ft": (compared > 0).then_some(max_error),
        "first_error": first_error, "rust_seconds": start.elapsed().as_secs_f64(),
    }))
}

struct NativeSolve {
    solve: u32,
    phase: String,
    flow: f32,
    tailwater: Option<f32>,
    headwater: f32,
    energy: f32,
    ds_energy: f32,
    ds_stage: f32,
}

fn read_solves(path: &std::path::Path) -> Result<Vec<NativeSolve>> {
    let text = std::fs::read_to_string(path)?;
    let mut lines = text.lines();
    let header: Vec<_> = lines.next().context("empty CSV")?.split(',').collect();
    let col = |name: &str| {
        header
            .iter()
            .position(|h| *h == name)
            .with_context(|| format!("CSV lacks {name}"))
    };
    let [solve, phase, q, tw, mode, hw, e, de, dw] = [
        "solve",
        "phase",
        "discharge_cfs",
        "tailwater_input_ft",
        "downstream_mode",
        "stored_headwater_us_wse_ft",
        "us_energy_ft",
        "ds_energy_ft",
        "ds_wse_ft",
    ]
    .map(col);
    let [solve, phase, q, tw, mode, hw, e, de, dw] =
        [solve?, phase?, q?, tw?, mode?, hw?, e?, de?, dw?];
    lines
        .filter(|l| !l.trim().is_empty())
        .map(|line| {
            let f: Vec<_> = line.split(',').collect();
            let float = |i: usize| {
                f[i].parse::<f32>()
                    .with_context(|| format!("bad number {}", f[i]))
            };
            Ok(NativeSolve {
                solve: f[solve].parse()?,
                phase: f[phase].to_string(),
                flow: float(q)?,
                tailwater: (f[mode] != "free").then(|| float(tw)).transpose()?,
                headwater: float(hw)?,
                energy: float(e)?,
                ds_energy: float(de)?,
                ds_stage: float(dw)?,
            })
        })
        .collect()
}

#[derive(Default)]
struct Tally {
    compared: usize,
    bitwise: usize,
    max_error: f64,
    first_miss: Option<Value>,
    misses: Vec<u32>,
}

impl Tally {
    fn add(&mut self, solve: &NativeSolve, rust: f32, native: f32, detail: impl FnOnce() -> Value) {
        self.compared += 1;
        if rust.to_bits() == native.to_bits() {
            self.bitwise += 1;
        } else {
            self.misses.push(solve.solve);
            if self.first_miss.is_none()
                || std::env::var("C1_DETAIL").is_ok_and(|v| v == solve.solve.to_string())
            {
                self.first_miss = Some(json!({"solve": solve.solve, "phase": solve.phase,
                    "flow": solve.flow, "rust": rust, "native": native, "detail": detail()}));
            }
        }
        self.max_error = self
            .max_error
            .max((f64::from(rust) - f64::from(native)).abs());
    }

    fn report(&self) -> Value {
        json!({"compared": self.compared, "bitwise": self.bitwise,
            "max_abs_error_ft": self.max_error, "first_miss": self.first_miss,
            "missed_solves": self.misses})
    }
}

fn point_solves(
    hdf: &GeometryHdf,
    csv: &std::path::Path,
    corrections: &[Correction],
    args: &Args,
) -> Result<()> {
    let weir_minimum = args.weir_minimum;
    let solves = read_solves(csv)?;
    let geometry = read_geometry(hdf)?;
    let found = culverts(hdf, corrections, &geometry, args)?;
    ensure!(found.len() == 1, "point-solve replay expects one culvert");
    let (name, culvert) = found.into_iter().next().expect("one culvert");
    let culvert = culvert?;
    let find = |id: &str| {
        geometry
            .sections
            .iter()
            .find(|s| s.id == id)
            .with_context(|| format!("{id} is absent"))
    };
    let downstream = SectionHydraulics::new(find(&culvert.downstream_section)?)?;
    let upstream = SectionHydraulics::new(find(&culvert.upstream_section)?)?;
    let start = Instant::now();
    let (mut ds_stage, mut ds_energy) = (Tally::default(), Tally::default());
    let (mut barrel_below, mut barrel_above) = (Tally::default(), Tally::default());
    let mut headwater = Tally::default();
    let mut errors: Vec<Value> = Vec::new();
    for solve in &solves {
        let mut note = |stage: &str, e: anyhow::Error| {
            if errors.len() < 10 {
                errors
                    .push(json!({"solve": solve.solve, "stage": stage, "error": format!("{e:#}")}));
            }
        };
        match downstream_boundary(&downstream, solve.flow, solve.tailwater) {
            Ok(boundary) => {
                ds_stage.add(solve, boundary.stage, solve.ds_stage, || json!(null));
                ds_energy.add(solve, boundary.energy, solve.ds_energy, || json!(null));
            }
            Err(e) => note("downstream", e),
        }
        let barrel = (|| {
            let native_boundary =
                Boundary::from_section(&downstream, solve.ds_stage, solve.ds_energy, solve.flow)?;
            Ok::<_, anyhow::Error>(balance(&culvert.groups, solve.flow, native_boundary)?.energy)
        })();
        match barrel {
            Ok(energy) => {
                let tally = if solve.energy > weir_minimum {
                    &mut barrel_above
                } else {
                    &mut barrel_below
                };
                tally.add(solve, energy, solve.energy, || {
                    let g = &culvert.groups[0];
                    let q = solve.flow / g.barrels as f32;
                    let b = Boundary::from_section(&downstream, solve.ds_stage, solve.ds_energy, solve.flow)
                        .expect("downstream boundary");
                    let outlet = g.run.outlet_head(q, b);
                    let inlet = ras_commander_fast_preprocess_xs::culvert::inlet_head(
                        &g.run.barrel, q, g.run.inlet_slope(), g.run.entrance_loss, g.coefficients);
                    json!({"per_barrel": q,
                        "critical": g.run.barrel.critical_depth(q).ok(),
                        "normal": g.run.normal_depth(q),
                        "inlet": inlet.map(|i| json!({"head": i.head, "energy": i.head + g.run.inlet_invert})).ok(),
                        "outlet": outlet.map(|o| json!({"energy": o.energy, "depths": o.depths,
                            "state": format!("{:?}", o.state), "exit": o.exit_loss,
                            "friction": o.friction_loss, "entrance": o.entrance_loss})).ok()})
                });
            }
            Err(e) => note("barrel", e),
        }
        match upstream_stage(&upstream, solve.energy, solve.flow) {
            Ok((stage, trials)) => headwater.add(solve, stage, solve.headwater, || {
                let res = |z: f32| {
                    upstream
                        .energy(z, solve.flow)
                        .map(|e| e - solve.energy)
                        .ok()
                };
                json!({"trials": trials.iter().map(|&z| (z, res(z))).collect::<Vec<_>>(),
                    "native_residual": res(solve.headwater)})
            }),
            Err(e) => note("headwater", e),
        }
    }
    let report = json!({
        "status": "experimental",
        "structure": name,
        "solves": solves.len(),
        "downstream_stage": ds_stage.report(),
        "downstream_energy": ds_energy.report(),
        "barrel_energy_from_native_boundary": {
            "below_weir_minimum": barrel_below.report(),
            "above_weir_minimum": barrel_above.report(),
        },
        "headwater_from_native_energy": headwater.report(),
        "errors": errors,
        "rust_seconds": start.elapsed().as_secs_f64(),
    });
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn free_flow(hdf: &GeometryHdf, corrections: &[Correction], args: &Args) -> Result<()> {
    let geometry = read_geometry(hdf)?;
    let mut reports = BTreeMap::new();
    let mut totals = [0usize; 4];
    let mut seconds = 0.0;
    for (name, culvert) in culverts(hdf, corrections, &geometry, args)? {
        let result = (|| {
            let culvert = culvert?;
            let native = NativeFamily::read(hdf, &name)?;
            let free = native.free_flow();
            let find = |id: &str| {
                geometry
                    .sections
                    .iter()
                    .find(|s| s.id == id)
                    .with_context(|| format!("{id} is absent"))
            };
            let downstream = SectionHydraulics::new(find(&culvert.downstream_section)?)?;
            let upstream = SectionHydraulics::new(find(&culvert.upstream_section)?)?;
            let start = Instant::now();
            let target = culvert.roadway_minimum.map(|z| z + 0.01);
            let grid = replay_grid(&culvert.request, free)?;
            let low = target.map(|t| lower_range(&culvert.groups, &downstream, &upstream, t, 0.5));
            let (mut barrel, mut barrel_bitwise, mut over, mut errors) = (0, 0, 0, Vec::new());
            let mut max_error = 0.0f64;
            let mut first_miss = None;
            let hw_max = culvert.request.hw_max;
            for (i, &[q, hw]) in free.iter().enumerate().skip(1) {
                if hw.to_bits() == hw_max.to_bits() && i + 1 == free.len() {
                    continue; // extension row
                }
                match solve_point(&culvert.groups, &downstream, &upstream, q, None) {
                    Ok(p) if target.is_none_or(|t| p.energy <= t) => {
                        barrel += 1;
                        if p.headwater.to_bits() == hw.to_bits() {
                            barrel_bitwise += 1;
                        } else {
                            first_miss.get_or_insert_with(|| {
                                let g = &culvert.groups[0];
                                let qb = q / g.barrels as f32;
                                let inlet = ras_commander_fast_preprocess_xs::culvert::inlet_head(
                                    &g.run.barrel,
                                    qb,
                                    g.run.inlet_slope(),
                                    g.run.entrance_loss,
                                    g.coefficients,
                                )
                                .ok();
                                let outlet = g.run.outlet_head(qb, p.boundary).ok();
                                json!({"point": i + 1, "flow": q,
                                "rust": p.headwater, "native": hw, "energy": p.energy,
                                "critical": g.run.barrel.critical_depth(qb).ok(),
                                "normal": g.run.normal_depth(qb),
                                "inlet_energy": inlet.map(|h| h.head + g.run.inlet_invert),
                                "inlet_equation": inlet.map(|h| h.equation_head),
                                "outlet_energy": outlet.map(|o| o.energy),
                                "outlet_state": outlet.map(|o| format!("{:?}", o.state)),
                                "outlet_depths": outlet.map(|o| [o.depths[0], o.depths[15]])})
                            });
                        }
                        max_error = max_error.max((f64::from(p.headwater) - f64::from(hw)).abs());
                    }
                    Ok(_) => over += 1,
                    Err(e) => errors.push(format!("point {}: {e:#}", i + 1)),
                }
            }
            let elapsed = start.elapsed().as_secs_f64();
            Ok::<_, anyhow::Error>((
                json!({
                    "groups": culvert.groups.len(),
                    "roadway_target": target,
                    "stored_free_flow_rows": free.len(),
                    "grid": {"branch": grid.branch, "fitted_qlow": grid.low,
                        "fitted_qmax": grid.maximum, "discharges_bitwise": grid.matched},
                    "rust_qlow": low.as_ref().map(|r| match r {
                        Ok(p) => json!({"flow": p.flow, "bitwise_with_fit": p.flow.to_bits() == grid.low.to_bits(),
                            "headwater": p.headwater, "energy": p.energy}),
                        Err(e) => json!({"error": format!("{e:#}")}),
                    }),
                    "barrel_rows": barrel, "barrel_rows_bitwise": barrel_bitwise,
                    "barrel_max_abs_error_ft": max_error, "first_miss": first_miss,
                    "roadway_rows_not_implemented": over, "errors": errors,
                    "rust_seconds": elapsed,
                }),
                [barrel, barrel_bitwise, over, free.len()],
                elapsed,
            ))
        })();
        match result {
            Ok((report, counts, elapsed)) => {
                for (t, c) in totals.iter_mut().zip(counts) {
                    *t += c;
                }
                seconds += elapsed;
                reports.insert(name, report);
            }
            Err(e) => {
                reports.insert(name, json!({"refused": format!("{e:#}")}));
            }
        }
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "status": "experimental",
            "structures": reports,
            "totals": {"barrel_rows": totals[0], "barrel_rows_bitwise": totals[1],
                "roadway_rows_not_implemented": totals[2], "stored_free_flow_rows": totals[3],
                "rust_seconds": seconds},
        }))?
    );
    Ok(())
}

/// Submerged tailwaters of a family: from the lower
/// reference to TWMax, linear spacing.
fn family_tailwaters(
    request: &ras_commander_fast_preprocess_xs::bridge::HtabRequest,
    free: &[FreeFlowRow],
) -> Vec<f32> {
    let lower = ((free[0].tailwater + free[1].tailwater) / 2.0).max(free[0].headwater);
    let maximum = if request.tw_max.is_finite() && request.tw_max > 0.0 {
        request.tw_max
    } else {
        request.hw_max - 0.5
    };
    ras_commander_fast_preprocess_xs::culvert::submerged_tailwaters(
        lower,
        maximum,
        request.curves,
        false,
    )
    .unwrap_or_default()
}

fn submerged(hdf: &GeometryHdf, corrections: &[Correction], args: &Args) -> Result<()> {
    use ras_commander_fast_preprocess_xs::culvert::{pack, seed_grid, solve_curve};
    let geometry = read_geometry(hdf)?;
    let mut reports = BTreeMap::new();
    let mut totals = [0usize; 6];
    for (name, culvert) in culverts(hdf, corrections, &geometry, args)? {
        let result = (|| {
            let culvert = culvert?;
            let native = NativeFamily::read(hdf, &name)?;
            let find = |id: &str| {
                geometry
                    .sections
                    .iter()
                    .find(|s| s.id == id)
                    .with_context(|| format!("{id} is absent"))
            };
            let downstream = SectionHydraulics::new(find(&culvert.downstream_section)?)?;
            let upstream = SectionHydraulics::new(find(&culvert.upstream_section)?)?;
            let weir = culvert.roadway_minimum.map_or(f32::INFINITY, |z| z + 0.01);
            let request = &culvert.request;
            let stored = native.free_flow();
            let bed = downstream.section().invert();
            let mut free: Vec<FreeFlowRow> = Vec::new();
            for (i, &[flow, headwater]) in stored.iter().enumerate() {
                let tailwater = if i == 0 {
                    bed
                } else if i + 1 == stored.len() && headwater == request.hw_max {
                    free.last().map_or(bed, |r| r.tailwater)
                } else {
                    downstream_boundary(&downstream, flow, None)?.stage
                };
                free.push(FreeFlowRow {
                    flow,
                    headwater,
                    tailwater,
                });
            }
            let start = Instant::now();
            let tailwaters = family_tailwaters(request, &free);
            let native_tw: Vec<f32> = native.info[1..]
                .iter()
                .map(|&[s, _]| native.values[s as usize][1])
                .collect();
            let tw_bitwise = tailwaters
                .iter()
                .zip(&native_tw)
                .filter(|(a, b)| a.to_bits() == b.to_bits())
                .count();
            let mut solved = Vec::new();
            let mut roadway_curves = Vec::new();
            let mut solves = 0;
            for (j, &tw) in native_tw.iter().enumerate() {
                let seed = seed_grid(tw, &free, request.curve_points)?;
                let mut over = false;
                let curve =
                    solve_curve(tw, seed, &free, request.hw_max, request.curve_points, |q| {
                        solves += 1;
                        let p = solve_point(&culvert.groups, &downstream, &upstream, q, Some(tw))?;
                        if p.energy > weir {
                            over = true;
                        }
                        Ok(p.headwater)
                    });
                if over {
                    roadway_curves.push(j + 1);
                }
                solved.push(curve?);
            }
            let packed = pack(
                solved,
                stored,
                request.hw_max,
                request.curve_points as usize + 200,
            );
            let elapsed = start.elapsed().as_secs_f64();
            let same = |a: &[f32; 2], b: &[f32; 2]| {
                a[0].to_bits() == b[0].to_bits() && a[1].to_bits() == b[1].to_bits()
            };
            let (mut curves_bitwise, mut rows_bitwise, mut below_curves, mut below_bitwise) =
                (0, 0, 0, 0);
            let mut first_miss = None;
            for (j, (curve, &[start, count])) in packed.iter().zip(&native.info[1..]).enumerate() {
                let stored = &native.values[start as usize..(start + count) as usize];
                let equal = curve.len() == stored.len()
                    && curve.iter().zip(stored).all(|(a, b)| same(a, b));
                curves_bitwise += usize::from(equal);
                rows_bitwise += curve.iter().zip(stored).filter(|(a, b)| same(a, b)).count();
                if !roadway_curves.contains(&(j + 1)) {
                    below_curves += 1;
                    below_bitwise += usize::from(equal);
                    if !equal && first_miss.is_none() {
                        first_miss = Some(json!({"curve": j + 1, "rust": curve, "native": stored}));
                    }
                }
            }
            let rows_total = native.values.len() - stored.len();
            Ok::<_, anyhow::Error>((
                json!({
                    "tailwaters_bitwise": [tw_bitwise, native_tw.len()],
                    "curves_bitwise": [curves_bitwise, packed.len()],
                    "rows_bitwise": [rows_bitwise, rows_total],
                    "curves_without_roadway_bitwise": [below_bitwise, below_curves],
                    "roadway_curves": roadway_curves.len(),
                    "point_solves": solves,
                    "rust_seconds": elapsed,
                    "first_miss_without_roadway": first_miss,
                }),
                [
                    curves_bitwise,
                    packed.len(),
                    below_bitwise,
                    below_curves,
                    rows_bitwise,
                    rows_total,
                ],
            ))
        })();
        match result {
            Ok((report, counts)) => {
                for (t, c) in totals.iter_mut().zip(counts) {
                    *t += c;
                }
                reports.insert(name, report);
            }
            Err(e) => {
                reports.insert(name, json!({"refused": format!("{e:#}")}));
            }
        }
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "status": "experimental",
            "structures": reports,
            "totals": {"curves_bitwise": [totals[0], totals[1]],
                "curves_without_roadway_bitwise": [totals[2], totals[3]],
                "rows_bitwise": [totals[4], totals[5]]},
        }))?
    );
    Ok(())
}

/// Generate whole families with the Rust engine, compare `Info` and `Values`
/// with the native file, and optionally write a bundle of the bitwise ones.
fn generate(hdf: &GeometryHdf, corrections: &[Correction], args: &Args) -> Result<()> {
    use ras_commander_fast_preprocess_xs::culvert::generate_family;
    let path = &args.hdf;
    let out = args.out.as_deref();
    let geometry = read_geometry(hdf)?;
    // The approach search's last critical depth and reusable criticals, and
    // the group solver's old heads, carry across structures as in native
    // a run starts from a clean state.
    ras_commander_fast_preprocess_xs::culvert::approach::reset_last_depth();
    ras_commander_fast_preprocess_xs::culvert::reset_group_state();
    let mut reports = BTreeMap::new();
    let mut written = Vec::new();
    let mut applied: Vec<&str> = Vec::new();
    let (mut complete, mut total) = (0, 0);
    for (name, culvert) in culverts(hdf, corrections, &geometry, args)? {
        total += 1;
        let result = (|| {
            let culvert = culvert?;
            let native = NativeFamily::read(hdf, &name)?;
            let find = |id: &str| {
                geometry
                    .sections
                    .iter()
                    .find(|s| s.id == id)
                    .with_context(|| format!("{id} is absent"))
            };
            let downstream = SectionHydraulics::new(find(&culvert.downstream_section)?)?;
            let upstream = SectionHydraulics::new(find(&culvert.upstream_section)?)?;
            let start = Instant::now();
            let family = generate_family(&culvert, &downstream, &upstream)?;
            let seconds = start.elapsed().as_secs_f64();
            let info_bitwise = family.info == native.info;
            let values_equal = family.values.len() == native.values.len()
                && family.values.iter().zip(&native.values).all(|(a, b)| {
                    a[0].to_bits() == b[0].to_bits() && a[1].to_bits() == b[1].to_bits()
                });
            let rows_bitwise = family
                .values
                .iter()
                .zip(&native.values)
                .filter(|(a, b)| {
                    a[0].to_bits() == b[0].to_bits() && a[1].to_bits() == b[1].to_bits()
                })
                .count();
            let curves_bitwise = family
                .info
                .iter()
                .zip(&native.info)
                .filter(|(a, b)| {
                    let (fa, fb) = (a[0] as usize, b[0] as usize);
                    a[1] == b[1]
                        && family.values[fa..fa + a[1] as usize]
                            .iter()
                            .zip(&native.values[fb..fb + b[1] as usize])
                            .all(|(x, y)| {
                                x[0].to_bits() == y[0].to_bits() && x[1].to_bits() == y[1].to_bits()
                            })
                })
                .count();
            let first_difference = family
                .values
                .iter()
                .zip(&native.values)
                .position(|(a, b)| {
                    a[0].to_bits() != b[0].to_bits() || a[1].to_bits() != b[1].to_bits()
                })
                .map(|i| json!({"row": i, "rust": family.values[i], "native": native.values[i]}));
            Ok::<_, anyhow::Error>((
                json!({
                    "info_bitwise": info_bitwise,
                    "values_bitwise": values_equal,
                    "curves_bitwise": [curves_bitwise, native.info.len()],
                    "rows_bitwise": [rows_bitwise, native.values.len()],
                    "rust_rows": family.values.len(),
                    "point_solves": family.point_solves,
                    "rust_seconds": seconds,
                    "first_difference": first_difference,
                    "differing_rows": family.values.iter().zip(&native.values).enumerate()
                        .filter(|(_, (a, b))| a[0].to_bits() != b[0].to_bits() || a[1].to_bits() != b[1].to_bits())
                        .map(|(i, (a, b))| json!([i, a, b])).take(40).collect::<Vec<_>>(),
                    "debug_curve": std::env::var("C1_CURVE").ok().and_then(|c| c.parse::<usize>().ok()).map(|c| {
                        let [a, n] = native.info[c];
                        let [ra, rn] = family.info.get(c).copied().unwrap_or([0, 0]);
                        json!({"free_tw": family.free.iter().take(12).map(|r| [r.flow, r.headwater, r.tailwater]).collect::<Vec<_>>(), "solved": family.solved.get(c - 1), "rust": &family.values[ra as usize..(ra + rn) as usize],
                            "native": &native.values[a as usize..(a + n) as usize]})
                    }),
                }),
                (info_bitwise && values_equal).then_some((family, culvert.corrections.clone())),
            ))
        })();
        match result {
            Ok((report, family)) => {
                if let Some((family, ids)) = family {
                    complete += 1;
                    for id in ids {
                        if !applied.contains(&id.id()) {
                            applied.push(id.id());
                        }
                    }
                    written.push((name.clone(), family));
                }
                reports.insert(name, report);
            }
            Err(e) => {
                reports.insert(name, json!({"refused": format!("{e:#}")}));
            }
        }
    }
    let mut bundle = Value::Null;
    if let Some(dir) = out {
        write_bundle(
            dir,
            path,
            written.iter().map(|(name, family)| (name, family)),
            &applied,
        )?;
        bundle = json!({"dir": dir, "structures": written.len()});
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "status": "experimental",
            "geometry": path,
            "structures": reports,
            "complete_bitwise": [complete, total],
            "bundle": bundle,
        }))?
    );
    Ok(())
}

pub struct AuthoredInputs<'a> {
    pub plan: &'a std::path::Path,
    pub plan_sha256: &'a str,
    pub text_geometry: &'a std::path::Path,
    pub text_geometry_sha256: &'a str,
}

pub fn write_bundle<'a>(
    dir: &std::path::Path,
    path: &std::path::Path,
    written: impl IntoIterator<
        Item = (
            &'a String,
            &'a ras_commander_fast_preprocess_xs::culvert::Family,
        ),
    >,
    applied: &[&str],
) -> Result<()> {
    write_bundle_with_authored_inputs(dir, path, written, applied, None)
}

pub fn write_bundle_with_authored_inputs<'a>(
    dir: &std::path::Path,
    path: &std::path::Path,
    written: impl IntoIterator<
        Item = (
            &'a String,
            &'a ras_commander_fast_preprocess_xs::culvert::Family,
        ),
    >,
    applied: &[&str],
    authored_inputs: Option<AuthoredInputs<'a>>,
) -> Result<()> {
    std::fs::create_dir_all(dir)?;
    let mut datasets = Vec::new();
    for (k, (name, family)) in written.into_iter().enumerate() {
        let info: Vec<u8> = family
            .info
            .iter()
            .flatten()
            .flat_map(|v| v.to_le_bytes())
            .collect();
        let values: Vec<u8> = family
            .values
            .iter()
            .flatten()
            .flat_map(|v| v.to_le_bytes())
            .collect();
        std::fs::write(dir.join(format!("{k}.info.i4")), info)?;
        std::fs::write(dir.join(format!("{k}.values.f4")), values)?;
        datasets.push(json!({
            "structure": name,
            "info": {"file": format!("{k}.info.i4"), "dtype": "<i4", "shape": [family.info.len(), 2]},
            "values": {"file": format!("{k}.values.f4"), "dtype": "<f4", "shape": [family.values.len(), 2]},
            "max_submerged_points": family.max_submerged_points(),
        }));
    }
    let mut manifest = json!({
        "kind": "ras-preprocess culvert structure tables",
        "file_version": "HEC-RAS 7.0.2 October 2026",
        "geometry_hdf": path,
        "structures": datasets,
        "corrections": applied.iter().map(|id| json!({"id": id})).collect::<Vec<_>>(),
    });
    if let Some(inputs) = authored_inputs {
        manifest["authored_inputs"] = json!({
            "plan": inputs.plan,
            "plan_sha256": inputs.plan_sha256,
            "text_geometry": inputs.text_geometry,
            "text_geometry_sha256": inputs.text_geometry_sha256,
        });
    }
    std::fs::write(
        dir.join("manifest.json"),
        serde_json::to_string_pretty(&manifest)?,
    )?;
    Ok(())
}
