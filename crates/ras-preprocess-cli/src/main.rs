//! `ras-preprocess`: HEC-RAS 2D geometry preprocessor command line.
//!
//! - `ras-preprocess inspect <g.hdf> [--area NAME] [--samples N]` prints a JSON summary.
//! - `ras-preprocess stage1|stage4 <g.hdf>...` runs one stage; `ras-preprocess all <g.hdf>...`
//!   runs Stages 1-4 in one process.
//! - `--stages <LIST>` is accepted and reports that stage execution is not implemented yet.
//! - Where HEC-RAS 7.0.1 and 7.0.2 differ (the Stage 1 ground-line `System Name` rule), the
//!   engine always follows 7.0.2's fix; there is no 7.0.1 mode. When the fix changes a
//!   geometry's result, a notice is printed and recorded (`notices` in the JSON report; see
//!   [`notices`]).
//! - The engine follows local-disk HEC-RAS. Opt-ins for W-1, D-4 and the D-5
//!   network-share approximation are recorded in `corrections` when they change
//!   the result (see [`corrections`]). `all
//!   --hecras-workers N --hecras-processors P` state the RAS Mapper worker count and host
//!   processor count whose D-4 result is reproduced, and a notice says when D-4 makes HEC-RAS's
//!   own result depend on them. The former `all --mode
//!   native|corrected` is a hidden alias.
//! - Outside 6.6 (qualified 2D), `HEC-RAS 7.0.1 June 2026` or
//!   `HEC-RAS 7.0.2 October 2026`, newer labels get a warning (`version_warning` in the JSON
//!   report); `--require-supported-version` (hidden alias `--require-701`) makes it an error.
//! - Qualified scope ([`scope::QUALIFIED`]): 2D flow areas and 2D/2D connections; river
//!   reaches, cross sections, junctions, inline weirs and gated spillways, storage areas, lateral structures and SA/SA connections
//!   in a 1D-only HEC-RAS 7.0.2 geometry (`xs-htab`, `all`); pipe networks, conduits, nodes and
//!   their pump stations in a HEC-RAS 7.0.2 pipe geometry (`pipes`). Geometry with any other
//!   component (bridges, culverts outside the solver-verified scope, multiple openings, SA/2D connections, pump
//!   stations outside a pipe geometry, mixed 1D/2D) is refused by `stage1`, `stage4` and `all`
//!   before anything is written: exit code 3, a `refused:` line on stderr and a JSON report with
//!   `"status": "refused"` (see [`scope`]). `inspect` reports the components. `structures`
//!   regenerates and compares 2D-structure tables for validation; it qualifies nothing.

mod all;
mod bridge_energy;
mod bridge_htab;
mod build_hdf;
mod corrections;
mod culvert_htab;
mod inspect;
mod notices;
mod pipes;
mod qualified_bridges;
mod qualified_culverts;
mod scope;
mod stage1;
mod stage4;
mod storage_associations;
mod structures;
mod version;
mod write_back_1d;
mod xs_htab;
mod xs_step;

use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(
    name = "ras-preprocess",
    version,
    about = "HEC-RAS geometry preprocessor and HTAB comparison (Rust/terrio)"
)]
struct Cli {
    /// Preprocessor stages to run (for example `3`, `3,4` or `1,2,3,4`). Not implemented yet.
    #[arg(long, global = true, value_name = "LIST")]
    stages: Option<String>,

    /// Refuse (non-zero exit, nothing written) an input geometry HDF whose root `File Version`
    /// is outside `HEC-RAS 6.6 September 2024` (2D), `HEC-RAS 7.0.1 June 2026` or `HEC-RAS 7.0.2 October 2026`. Without it such
    /// an input gets a warning. HEC-RAS 6.4.x and earlier are always refused.
    #[arg(
        long = "require-supported-version",
        alias = "require-701",
        global = true
    )]
    require_supported_version: bool,

    /// Validation only: process the 2D tables of a geometry that has this unqualified component
    /// (an id such as `cross-sections`, or `all`; repeatable or comma-separated) instead of
    /// refusing it. The engine writes no table for the component; native HEC-RAS must
    /// preprocess it. When the flag is not given, the environment variable
    /// `RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS` (same values) is read instead, for
    /// validation scripts.
    #[arg(long = "allow-unqualified-component", global = true, value_name = "ID")]
    allow_unqualified_component: Vec<String>,

    #[command(subcommand)]
    command: Option<Command>,
}

/// Options shared by every subcommand.
#[derive(Clone)]
pub struct Common {
    pub(crate) storage_association_replay: bool,
    pub require_supported_version: bool,
    /// Unqualified components processed anyway (`--allow-unqualified-component`).
    pub allow_unqualified: Vec<ras_commander_fast_preprocess_hdf::Component>,
    /// True when `allow_unqualified` came from `RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS`.
    pub allow_unqualified_from_env: bool,
}

#[derive(Subcommand)]
enum Command {
    /// Print a JSON summary of a geometry HDF's 2D flow areas.
    Inspect {
        /// Geometry HDF (`.g##.hdf`), opened read-only.
        g_hdf: PathBuf,
        /// 2D flow area name (default: every area).
        #[arg(long)]
        area: Option<String>,
        /// Number of sample rows per dataset.
        #[arg(long, default_value_t = 3)]
        samples: usize,
        /// Skip opening the terrain referenced by the area.
        #[arg(long)]
        no_terrain: bool,
        /// Authored .p## plan for 1D plan-dependent geometry inspection. Defaults to sibling plan
        /// discovery.
        #[arg(long)]
        plan: Option<PathBuf>,
    },
    /// Run native-equivalent Stage 4 (cell elevation-volume tables) and write the results to a
    /// new HDF5 file; the input geometry is opened read-only and never modified.
    Stage4(stage4::Args),
    /// Run native-equivalent Stage 1 (face terrain profiles) and write `Faces Profile Info/Values`
    /// and `FacePoints Elevation` to a new HDF5 file; the input geometry is never modified.
    Stage1(stage1::Args),
    /// Run Stages 1-4 in one process with one geometry read, one terrain open and one shared
    /// tile cache; write a write-back bundle and/or compare every stage with native.
    All(all::Args),
    /// Build a standalone HEC-RAS 7.0.2 geometry from a mesh-only handoff.
    BuildHdf(build_hdf::Args),
    /// Compare candidate pipe-network products with HEC-RAS 7.0.2 geometry.
    Pipes(pipes::Args),
    /// Regenerate HEC-RAS 7.0.2 2D-structure connectivity tables (2D bridges, weir maps) and
    /// compare them with a completed native geometry.
    Structures(structures::Args),
    /// Compare the experimental 1D cross-section HTAB component with native 7.0.2 tables.
    XsHtab(xs_htab::Args),
    /// Regenerate and atomically replace the HTABs in a staged, completed 7.0.2 1D geometry.
    #[command(name = "write-back-1d")]
    WriteBack1d(write_back_1d::Args),
    /// Evaluate experimental open-channel bridge energy points without writing HTABs.
    BridgeEnergy(bridge_energy::Args),
    /// Compare experimental bridge headwater with native 7.0.2 free-flow curves.
    BridgeHtab(bridge_htab::Args),
    /// Inspect experimental culvert free-flow calculations against native 7.0.2.
    CulvertHtab(culvert_htab::Args),
    /// Replay ordinary standard steps and critical stages from a native steady run.
    XsStep(xs_step::Args),
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    if let Some(stages) = &cli.stages {
        let report = serde_json::json!({
            "status": "not_implemented",
            "stages": stages,
            "message": "stage execution is not implemented yet",
        });
        println!("{report}");
        eprintln!("ras-preprocess: --stages {stages}: not implemented");
        return ExitCode::from(2);
    }
    let mut allow_values = cli.allow_unqualified_component.clone();
    let allow_from_env = if allow_values.is_empty()
        && let Ok(v) = std::env::var(scope::ALLOW_ENV)
    {
        allow_values.push(v);
        true
    } else {
        false
    };
    let allow_unqualified = match scope::parse_allowed(&allow_values) {
        Ok(v) => v,
        Err(e) => {
            eprintln!("ras-preprocess: {e:#}");
            return ExitCode::from(2);
        }
    };
    let common = Common {
        storage_association_replay: false,
        require_supported_version: cli.require_supported_version,
        allow_unqualified_from_env: allow_from_env && !allow_unqualified.is_empty(),
        allow_unqualified,
    };
    let result = match cli.command {
        Some(Command::Inspect {
            g_hdf,
            area,
            samples,
            no_terrain,
            plan,
        }) => inspect::run(
            &g_hdf,
            area.as_deref(),
            samples,
            !no_terrain,
            plan.as_deref(),
            &common,
        )
        .and_then(|v| {
            println!("{}", serde_json::to_string_pretty(&v)?);
            Ok(())
        }),
        Some(Command::Stage4(args)) => stage4::run(&args, &common),
        Some(Command::Stage1(args)) => stage1::run(&args, &common),
        Some(Command::All(args)) => all::run(&args, &common),
        Some(Command::BuildHdf(args)) => build_hdf::run(&args, &common),
        Some(Command::Pipes(args)) => pipes::run(&args, &common),
        Some(Command::Structures(args)) => structures::run(&args, &common),
        Some(Command::XsHtab(args)) => xs_htab::run(&args),
        Some(Command::WriteBack1d(args)) => write_back_1d::run(&args),
        Some(Command::BridgeEnergy(args)) => bridge_energy::run(&args),
        Some(Command::BridgeHtab(args)) => bridge_htab::run(&args),
        Some(Command::CulvertHtab(args)) => culvert_htab::run(&args, &common),
        Some(Command::XsStep(args)) => xs_step::run(&args),
        None => {
            eprintln!("ras-preprocess: no command given (try `ras-preprocess inspect --help`)");
            return ExitCode::from(2);
        }
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e)
            if e.downcast_ref::<ras_commander_fast_preprocess_xs::Refused>()
                .is_some() =>
        {
            eprintln!("ras-preprocess: refused: {e:#}");
            ExitCode::from(scope::EXIT_REFUSED)
        }
        Err(e) => match e.downcast_ref::<scope::Refused>() {
            Some(r) => {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&r.report).unwrap_or_default()
                );
                eprintln!("ras-preprocess: {}", r.message);
                ExitCode::from(scope::EXIT_REFUSED)
            }
            None => {
                eprintln!("ras-preprocess: {e:#}");
                ExitCode::FAILURE
            }
        },
    }
}
