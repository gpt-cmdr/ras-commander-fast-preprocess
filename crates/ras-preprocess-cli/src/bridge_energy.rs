use std::{path::PathBuf, time::Instant};

use anyhow::{Context, Result, ensure};
use clap::{Parser, ValueEnum};
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{
    Friction, YarnellReading, read_bridges, yarnell_stage,
};
use serde_json::json;

#[derive(Clone, Copy, ValueEnum)]
enum Slope {
    Automatic,
    AverageConveyance,
    AverageSlope,
    GeometricMean,
    HarmonicMean,
}

impl From<Slope> for Friction {
    fn from(slope: Slope) -> Self {
        match slope {
            Slope::Automatic => Self::Automatic,
            Slope::AverageConveyance => Self::AverageConveyance,
            Slope::AverageSlope => Self::AverageSlope,
            Slope::GeometricMean => Self::GeometricMean,
            Slope::HarmonicMean => Self::HarmonicMean,
        }
    }
}

#[derive(Parser)]
pub struct Args {
    /// Native 7.0.2 geometry or plan HDF containing the authored bridge geometry.
    hdf: PathBuf,
    /// Structure group name as shown in the HDF.
    #[arg(long)]
    bridge: String,
    /// Trial discharge in cfs. Repeat for multiple solves.
    #[arg(long, required = true)]
    flow: Vec<f32>,
    /// Downstream water surface in feet. Defaults to a critical energy candidate.
    #[arg(long)]
    tailwater: Option<f32>,
    #[arg(long, value_enum, default_value = "average-conveyance")]
    friction: Slope,
    /// Reevaluate section geometry on every trial.
    #[arg(long)]
    no_cache: bool,
    /// Also report the Yarnell stage under this comma-separated reading
    /// (`alpha`, `hdepth`, `usface`, `sum`, `power`, `ltr`); needs --tailwater.
    #[arg(long)]
    yarnell: Option<String>,
    /// Yarnell pier coefficient (default: the authored K).
    #[arg(long)]
    yarnell_k: Option<f32>,
    /// Native headwater per flow (same order as --flow). Scan downstream
    /// stages within --scan-span of the Rust start and report those whose
    /// native-reading Yarnell stage equals it bit for bit.
    #[arg(long)]
    scan_target: Vec<f32>,
    #[arg(long, default_value_t = 0.05)]
    scan_span: f32,
    /// Serve energies: read `section flow stage` lines (section 0-3, decimal
    /// or 0x-prefixed float32 bits) from stdin and print
    /// `stage_bits energy_bits` per line.
    #[arg(long)]
    serve: bool,
    /// Experiment: add the wetted ground
    /// under the piers to the face channel perimeter.
    #[arg(long)]
    pier_base: bool,
}

pub fn run(args: &Args) -> Result<()> {
    let hdf = GeometryHdf::open(&args.hdf)?;
    ensure!(
        hdf.root_attributes()?.file_version.as_deref() == Some("HEC-RAS 7.0.2 October 2026"),
        "bridge energy diagnostic requires a HEC-RAS 7.0.2 HDF"
    );
    let geometry = read_bridges(&hdf, args.friction.into())?
        .into_iter()
        .find(|(id, _)| id == &args.bridge)
        .with_context(|| format!("unknown bridge {}", args.bridge))?
        .1?;
    if args.serve {
        use std::io::{BufRead, Write};
        let sections = geometry.sections();
        let mut out = std::io::stdout().lock();
        for line in std::io::stdin().lock().lines() {
            let line = line?;
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() != 3 {
                writeln!(out, "error")?;
                out.flush()?;
                continue;
            }
            let parse = |t: &str| -> Result<f32> {
                Ok(match t.strip_prefix("0x") {
                    Some(hex) => f32::from_bits(u32::from_str_radix(hex, 16)?),
                    None => t.parse()?,
                })
            };
            let section: usize = parts[0].parse()?;
            let (flow, stage) = (parse(parts[1])?, parse(parts[2])?);
            match ras_commander_fast_preprocess_xs::bridge::energy_and_flows_at(
                &sections[section],
                stage,
                flow,
            ) {
                Ok((e, _)) => writeln!(out, "{:08x} {:08x}", stage.to_bits(), e.to_bits())?,
                Err(_) => writeln!(out, "{:08x} nan", stage.to_bits())?,
            }
            out.flush()?;
        }
        return Ok(());
    }
    if !args.scan_target.is_empty() {
        let mut solver = geometry.energy_solver(true)?;
        let k = args
            .yarnell_k
            .or(geometry.methods.yarnell_k)
            .context("no Yarnell K")?;
        let mut rows = Vec::new();
        for (&flow, &target) in args.flow.iter().zip(&args.scan_target) {
            let start = solver.start_stage(flow, args.tailwater)?;
            let (mut x, hi) = (start - args.scan_span, start + args.scan_span);
            let mut hits = Vec::new();
            while x <= hi {
                if let Ok(y) = yarnell_stage(&geometry, flow, x, k, YarnellReading::NATIVE)
                    && y.stage.to_bits() == target.to_bits()
                {
                    hits.push(x);
                }
                x = x.next_up();
            }
            rows.push(json!({"flow": flow, "rust_start": start, "target": target,
                "hits": hits.len(), "first": hits.first(), "last": hits.last()}));
        }
        println!("{}", serde_json::to_string_pretty(&rows)?);
        return Ok(());
    }
    let mut solver = geometry.energy_solver(!args.no_cache)?;
    solver.pier_base_perimeter = args.pier_base;
    let start = Instant::now();
    let solves: Vec<_> = args
        .flow
        .iter()
        .map(|&flow| match solver.solve(flow, args.tailwater) {
            Ok(result) => {
                let critical: Vec<_> = (0..4).map(|i| {
                    let c = solver.critical(i, flow);
                    json!({"stage": c.stage, "energy": c.energy, "converged": c.converged})
                }).collect();
                let mut entry = json!({
                "critical": critical,
                "flow": flow,
                "stages": result.stages,
                "stage_bits": result.stages.map(f32::to_bits),
                "trial_residuals": result.residuals,
                "iterations": result.iterations,
                });
                if let (Some(reading), Some(tailwater)) = (&args.yarnell, args.tailwater) {
                    let k = args.yarnell_k.or(geometry.methods.yarnell_k).unwrap_or(f32::NAN);
                    entry["yarnell"] = match YarnellReading::parse(reading)
                        .and_then(|r| yarnell_stage(&geometry, flow, tailwater, k, r))
                    {
                        Ok(y) => json!({"stage": y.stage, "bits": y.stage.to_bits(), "loss": y.loss,
                            "upstream_energy": y.upstream_energy, "downstream_energy": y.downstream_energy}),
                        Err(e) => json!({"error": format!("{e:#}")}),
                    };
                }
                entry
            }
            Err(e) => json!({"flow": flow, "error": format!("{e:#}")}),
        })
        .collect();
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "bridge": geometry.id,
            "status": "experimental-energy-point",
            "seconds": start.elapsed().as_secs_f64(),
            "solves": solves,
        }))?
    );
    Ok(())
}
