//! Command-line behavior of `ras-preprocess`.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;
use std::process::Command;

#[path = "../../../test-support/oracle_root.rs"]
mod oracle_root;

const ETHER_HOLLOW_DEFAULT: &str = r"<fixture root: set the environment variable>";

fn bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
}

#[test]
fn stages_flag_reports_not_implemented() {
    let out = bin().args(["--stages", "3,4"]).output().unwrap();
    assert_eq!(out.status.code(), Some(2));
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(v["status"], "not_implemented");
    assert_eq!(v["stages"], "3,4");
}

#[test]
fn inspect_ether_hollow() {
    let path = std::env::var_os("RAS_PREPROCESS_ETHER_HOLLOW_G01")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(ETHER_HOLLOW_DEFAULT));
    if !path.is_file() {
        fixture_policy::missing(format_args!("{} not found", path.display()));
        return;
    }
    let out = bin()
        .arg("inspect")
        .arg(&path)
        .args(["--area", "DebrisFlowArea"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let a = &v["areas"][0];
    assert_eq!(a["counts"]["faces"], 20_797);
    assert_eq!(a["counts"]["cells_with_volume_curves"], 10_201);
    assert_eq!(
        a["packed"]["faces_area_elevation"]["stats"]["value_rows"],
        433_251
    );
    assert!(
        a["terrain"]["raster"]["width"].as_u64().unwrap() > 0,
        "{}",
        a["terrain"]
    );
}

/// `ras-preprocess all --compare` (Stages 1-4 in one process, each fed by the Rust stage before
/// it) is bitwise against native on the Bald Eagle Mapper fixture: two terrain sources, the
/// stored stitch TIN, land cover and SCS infiltration. Thread counts 1 and 4 give the same
/// result. Fixture: `RAS_PREPROCESS_ALL_FIXTURE` or the workstream H staged copy.
#[test]
fn all_stages_bald_eagle_bitwise() {
    let path = std::env::var_os("RAS_PREPROCESS_ALL_FIXTURE")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    if !path.is_file() {
        fixture_policy::missing(format_args!("{} not found", path.display()));
        return;
    }
    for threads in ["1", "4"] {
        let out = bin()
            .arg("all")
            .arg(&path)
            .args(["--compare", "--sort", "legacy", "--threads", threads])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        for a in v["areas"].as_array().unwrap() {
            let p = &a["parity"];
            let faces = a["faces"].as_u64().unwrap();
            let cells = a["cells"].as_u64().unwrap();
            assert_eq!(
                p["stage1"]["bitwise_faces_all"].as_u64(),
                Some(faces),
                "stage 1: {}",
                p["stage1"]
            );
            assert_eq!(
                p["stage2_cell_n"]["bitwise"].as_u64(),
                Some(cells),
                "stage 2: {}",
                p["stage2_cell_n"]
            );
            assert_eq!(
                p["stage3"]["faces_bitwise"].as_u64(),
                Some(faces),
                "stage 3: {}",
                p["stage3"]
            );
            assert_eq!(
                p["stage4"]["volume_all"]["bitwise_cells"].as_u64(),
                Some(cells),
                "stage 4: {}",
                p["stage4"]
            );
            assert_eq!(p["stage4"]["surface_area"]["bitwise"].as_u64(), Some(cells));
        }
    }
}

/// The one-sweep Stage 1 + Stage 4 schedule of `ras-preprocess all` (workstream I) writes the
/// same bundle, byte for byte, as running the stages one after the other
/// (`RAS_PREPROCESS_ALL_SWEEP=separate`), at 1 and 4 threads. Same fixture as
/// [`all_stages_bald_eagle_bitwise`].
#[test]
fn all_sweep_matches_separate_stages() {
    let path = std::env::var_os("RAS_PREPROCESS_ALL_FIXTURE")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    if !path.is_file() {
        fixture_policy::missing(format_args!("{} not found", path.display()));
        return;
    }
    let root =
        std::env::temp_dir().join(format!("ras-preprocess-sweep-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    let run = |label: &str,
               threads: &str,
               separate: bool|
     -> std::collections::BTreeMap<String, Vec<u8>> {
        let dir = root.join(label);
        let mut cmd = bin();
        cmd.arg("all").arg(&path).arg("--out").arg(&dir).args([
            "--sort",
            "legacy",
            "--threads",
            threads,
        ]);
        if separate {
            cmd.env("RAS_PREPROCESS_ALL_SWEEP", "separate");
        } else {
            cmd.env_remove("RAS_PREPROCESS_ALL_SWEEP");
        }
        let out = cmd.output().unwrap();
        assert!(
            out.status.success(),
            "{label}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        for a in v["areas"].as_array().unwrap() {
            assert_eq!(a["sweep"].is_null(), separate, "{label}: sweep report");
        }
        let mut files = std::collections::BTreeMap::new();
        for e in std::fs::read_dir(&dir).unwrap() {
            let p = e.unwrap().path();
            if p.extension().is_some_and(|x| x == "bin") {
                files.insert(
                    p.file_name().unwrap().to_string_lossy().into_owned(),
                    std::fs::read(&p).unwrap(),
                );
            }
        }
        assert!(!files.is_empty(), "{label}: empty bundle");
        files
    };
    let reference = run("separate-4", "4", true);
    for (label, threads) in [("sweep-1", "1"), ("sweep-4", "4")] {
        let got = run(label, threads, false);
        assert_eq!(
            got.keys().collect::<Vec<_>>(),
            reference.keys().collect::<Vec<_>>(),
            "{label}: dataset list"
        );
        for (name, bytes) in &reference {
            assert!(
                got[name] == *bytes,
                "{label}: {name} differs from the separate stages"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&root);
}

/// Native-compatible mode applies the US conveyance constant (1.486) to SI models, as native
/// HEC-RAS 7.0.1 does (workstream J section 4, workstream K): on SI Cummins 10 m the default is
/// bitwise at Stage 3, and `--units root` (the root `Units System`, also the corrected-mode
/// default) leaves the 56 faces whose tables depend on the constant different.
/// Fixture: `RAS_PREPROCESS_SI_FIXTURE` or the workstream J Mapper oracle under
/// `FAST_PREPROCESS_ORACLE_ROOT`.
#[test]
fn native_mode_defaults_to_us_conveyance_constant() {
    let path = std::env::var_os("RAS_PREPROCESS_SI_FIXTURE")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            oracle_root::oracle_path(r"ble-cummins10m\src\Cummins2D.g01.oracle.hdf")
        });
    if !path.is_file() {
        fixture_policy::missing(format_args!("{} not found", path.display()));
        return;
    }
    let run = |extra: &[&str]| -> serde_json::Value {
        let out = bin()
            .arg("all")
            .arg(&path)
            .args(["--compare", "--threads", "8"])
            .args(extra)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        serde_json::from_slice(&out.stdout).unwrap()
    };
    let default = run(&[]);
    assert_eq!(default["units"], "us");
    let a = &default["areas"][0];
    assert_eq!(a["parity"]["stage3"]["faces_bitwise"], a["faces"]);
    for extra in [&["--units", "root"][..], &["--mode", "corrected"][..]] {
        let r = run(extra);
        assert_eq!(r["units"], "root", "{extra:?}");
        let a = &r["areas"][0];
        let missed =
            a["faces"].as_u64().unwrap() - a["parity"]["stage3"]["faces_bitwise"].as_u64().unwrap();
        if extra[0] == "--units" {
            assert_eq!(missed, 56, "{extra:?}");
        } else {
            assert!(missed >= 56, "{extra:?}");
        }
    }
}

/// A minimal geometry HDF in a fresh temporary directory: the root `File Version` (omitted when
/// `None`) and an empty `Geometry/2D Flow Areas` group. Oracle files are never modified; this
/// is written from scratch.
fn synthetic_geometry(tag: &str, file_version: Option<&str>) -> (PathBuf, PathBuf) {
    use ras_commander_fast_preprocess_stage4::h5write::{Attr, File, encode};
    let dir = std::env::temp_dir().join(format!(
        "ras-preprocess-version-{tag}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut attrs = vec![
        Attr::text("File Type", "HEC-RAS Geometry"),
        Attr::text("Units System", "US Customary"),
    ];
    if let Some(v) = file_version {
        attrs.push(Attr::text("File Version", v));
    }
    let f = File {
        attrs,
        datasets: Vec::new(),
        group_attrs: vec![(
            "Geometry/2D Flow Areas".into(),
            vec![Attr::text("Note", "synthetic")],
        )],
    };
    let path = dir.join("Synthetic.g01.hdf");
    std::fs::write(&path, encode(&f)).unwrap();
    (dir, path)
}

#[test]
fn unsupported_terrain_modification_refuses_without_a_bundle() {
    use ras_commander_fast_preprocess_stage4::h5write::{
        Attr, Dataset, File, H5Type, Storage, encode,
    };

    let dir = tempfile::tempdir().unwrap();
    let geometry = dir.path().join("Synthetic.g01.hdf");
    let terrain = dir.path().join("Terrain.hdf");
    let area = "Geometry/2D Flow Areas/Test";
    let datasets = [
        ("Cells Center Coordinate", H5Type::Float { size: 8 }),
        (
            "Cells Face and Orientation Info",
            H5Type::Int {
                size: 4,
                signed: true,
            },
        ),
        (
            "Cells Face and Orientation Values",
            H5Type::Int {
                size: 4,
                signed: true,
            },
        ),
        (
            "Faces FacePoint Indexes",
            H5Type::Int {
                size: 4,
                signed: true,
            },
        ),
        ("FacePoints Coordinate", H5Type::Float { size: 8 }),
    ]
    .into_iter()
    .map(|(name, dtype)| Dataset {
        name: format!("{area}/{name}"),
        dtype,
        shape: Some(vec![0, 2]),
        max_shape: None,
        data: Vec::new(),
        fill: Vec::new(),
        storage: Storage::default(),
        attrs: Vec::new(),
    })
    .collect();
    std::fs::write(
        &geometry,
        encode(&File {
            attrs: vec![
                Attr::text("File Type", "HEC-RAS Geometry"),
                Attr::text("File Version", "HEC-RAS 7.0.2 October 2026"),
                Attr::text("Units System", "US Customary"),
            ],
            datasets,
            group_attrs: vec![(
                area.into(),
                vec![Attr::text("Terrain Filename", "Terrain.hdf")],
            )],
        }),
    )
    .unwrap();
    std::fs::write(
        &terrain,
        encode(&File {
            attrs: Vec::new(),
            datasets: Vec::new(),
            group_attrs: vec![(
                "Modifications/Piers".into(),
                vec![Attr::text("Type", "Pier")],
            )],
        }),
    )
    .unwrap();

    let bundle = dir.path().join("bundle");
    let report = dir.path().join("refusal.json");
    for command in ["all", "stage1", "stage4"] {
        let out = bin()
            .arg(command)
            .arg(&geometry)
            .args([
                "--out",
                bundle.to_str().unwrap(),
                "--report",
                report.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{command}: {stderr}");
        assert!(stderr.contains("Pier"), "{stderr}");
        assert!(!bundle.exists());
        let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        let saved: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&report).unwrap()).unwrap();
        assert_eq!(saved, value);
        assert_eq!(value["status"], "refused");
        assert_eq!(value["command"], command);
        assert_eq!(value["refused"]["reason"], "terrain-modification-refused");
    }

    // Missing input remains an execution error, outside the scope-refusal contract.
    std::fs::remove_file(terrain).unwrap();
    let out = bin()
        .arg("all")
        .arg(geometry)
        .arg("--out")
        .arg(&bundle)
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    assert!(out.stdout.is_empty());
    assert!(!bundle.exists());
}

const UNSUPPORTED: &str = "HEC-RAS 6.5 February 2024";

/// An unsupported input is processed with one warning naming the file and its label, and the
/// JSON report records `file_version` and `version_warning`. The removed `target_ras_version`
/// and `ground_line_system_rule` fields are absent; this geometry has no terrain modifications,
/// so `notices` is an empty array and no notice is printed.
#[test]
fn unsupported_input_warns() {
    let (dir, path) = synthetic_geometry("warn", Some(UNSUPPORTED));
    let out = bin()
        .arg("inspect")
        .arg(&path)
        .arg("--no-terrain")
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    let warnings: Vec<&str> = stderr.lines().filter(|l| l.contains("warning")).collect();
    assert_eq!(warnings.len(), 1, "{stderr}");
    assert!(
        warnings[0].contains("Synthetic.g01.hdf") && warnings[0].contains(UNSUPPORTED),
        "{stderr}"
    );
    assert!(
        warnings[0].contains("reproduces HEC-RAS 7.0.1 and 7.0.2")
            && warnings[0].contains("may differ"),
        "{stderr}"
    );
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(v["file_version"], UNSUPPORTED);
    assert!(v["version_warning"].as_str().unwrap().contains(UNSUPPORTED));
    assert!(v.get("target_ras_version").is_none() && v.get("ground_line_system_rule").is_none());

    // `all --out` also records it in the bundle manifest.
    let bundle = dir.join("bundle");
    let out = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(&bundle)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(!stderr.contains("notice"), "{stderr}");
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(v["file_version"], UNSUPPORTED);
    assert_eq!(v["notices"], serde_json::json!([]));
    let manifest: serde_json::Value =
        serde_json::from_slice(&std::fs::read(bundle.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(manifest["file_version"], UNSUPPORTED);
    assert!(manifest["version_warning"].is_string());
    assert_eq!(manifest["notices"], serde_json::json!([]));
    assert!(
        manifest.get("target_ras_version").is_none()
            && manifest.get("ground_line_system_rule").is_none()
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// There is no 7.0.1 mode: `--target-ras-version` is not an option.
#[test]
fn target_ras_version_flag_is_gone() {
    let (dir, path) = synthetic_geometry("target", Some("HEC-RAS 7.0.2 October 2026"));
    for t in ["7.0.1", "7.0.2"] {
        let out = bin()
            .args(["--target-ras-version", t, "inspect"])
            .arg(&path)
            .arg("--no-terrain")
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(2), "{t}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("--target-ras-version"),
            "{t}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `--require-supported-version` (and its hidden alias `--require-701`) turns the warning into
/// an error: non-zero exit, no report on stdout and no output written, for every subcommand.
#[test]
fn require_supported_version_refuses_unsupported_input() {
    for (tag, label) in [
        ("refuse", Some(UNSUPPORTED)),
        ("refuse-missing", None),
        ("refuse-641", Some("HEC-RAS 6.4.1 June 2023")),
        ("refuse-63", Some("HEC-RAS 6.3 August 2022")),
        ("refuse-631", Some("HEC-RAS 6.3.1 September 2022")),
        ("refuse-66-unknown", Some("HEC-RAS 6.6 January 2025")),
    ] {
        let (dir, path) = synthetic_geometry(tag, label);
        let bundle = dir.join("bundle");
        let s1 = dir.join("s1.hdf");
        let s4 = dir.join("s4.hdf");
        let runs: Vec<Vec<std::ffi::OsString>> = vec![
            vec!["inspect".into(), path.clone().into(), "--no-terrain".into()],
            vec![
                "all".into(),
                path.clone().into(),
                "--out".into(),
                bundle.clone().into(),
            ],
            vec![
                "stage1".into(),
                path.clone().into(),
                "--out".into(),
                s1.clone().into(),
            ],
            vec![
                "stage4".into(),
                path.clone().into(),
                "--out".into(),
                s4.clone().into(),
            ],
        ];
        for args in runs {
            // The flag is global: before or after the subcommand; the alias behaves the same.
            for (flag, before) in [
                ("--require-supported-version", true),
                ("--require-supported-version", false),
                ("--require-701", true),
            ] {
                let mut cmd = bin();
                if before {
                    cmd.arg(flag).args(&args);
                } else {
                    cmd.args(&args).arg(flag);
                }
                let out = cmd.output().unwrap();
                let stderr = String::from_utf8_lossy(&out.stderr);
                assert_eq!(out.status.code(), Some(1), "{args:?}: {stderr}");
                assert!(out.stdout.is_empty(), "{args:?}");
                assert!(
                    stderr.contains("--require-supported-version")
                        && stderr.contains("Synthetic.g01.hdf"),
                    "{stderr}"
                );
                match label {
                    Some(v) => assert!(stderr.contains(v), "{stderr}"),
                    None => assert!(stderr.contains("missing or empty"), "{stderr}"),
                }
            }
        }
        assert!(
            !bundle.exists() && !s1.exists() && !s4.exists(),
            "{tag}: output written"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// A missing `File Version` is treated as non-7.0.1: a warning without the flag.
#[test]
fn missing_file_version_warns() {
    let (dir, path) = synthetic_geometry("missing", None);
    let out = bin()
        .arg("inspect")
        .arg(&path)
        .arg("--no-terrain")
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(
        stderr.contains("warning") && stderr.contains("missing or empty"),
        "{stderr}"
    );
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!(v["file_version"].is_null());
    assert!(v["version_warning"].is_string());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Qualified 2D labels give no warning and pass `--require-supported-version` (and the
/// hidden `--require-701` alias).
#[test]
fn supported_2d_labels_are_accepted() {
    for (tag, label) in [
        ("66", "HEC-RAS 6.6 September 2024"),
        ("701", "HEC-RAS 7.0.1 June 2026"),
        ("702", "HEC-RAS 7.0.2 October 2026"),
    ] {
        let (dir, path) = synthetic_geometry(tag, Some(label));
        for flag in ["--require-supported-version", "--require-701"] {
            let out = bin()
                .args([flag, "inspect"])
                .arg(&path)
                .arg("--no-terrain")
                .output()
                .unwrap();
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert!(out.status.success(), "{stderr}");
            assert!(!stderr.contains("warning"), "{stderr}");
            let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
            assert_eq!(v["file_version"], label);
            assert!(v["version_warning"].is_null());
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// `--require-701` stays out of `--help`; `--require-supported-version` is listed and
/// `--target-ras-version` no longer exists.
#[test]
fn help_lists_supported_version_flags() {
    let out = bin().arg("--help").output().unwrap();
    let help = String::from_utf8_lossy(&out.stdout);
    assert!(
        help.contains("--require-supported-version") && !help.contains("--target-ras-version"),
        "{help}"
    );
    assert!(!help.contains("--require-701"), "{help}");
}

/// `--stitch-tin-type-id` is listed as a value-taking numeric option on both `stage4 --help` and
/// `all --help`, rejects non-numeric values with a value-parse error naming the option, and
/// rejects a missing value.
#[test]
fn help_lists_stitch_tin_type_id_flag() {
    for sub in ["stage4", "all"] {
        let out = bin().args([sub, "--help"]).output().unwrap();
        assert!(out.status.success(), "{sub}");
        let help = String::from_utf8_lossy(&out.stdout);
        assert!(help.contains("--stitch-tin-type-id"), "{sub}: {help}");

        // Use `=` form so Clap can never mistake the value for a positional argument if the flag
        // regressed to a no-value boolean.
        let bad = bin()
            .args([sub, "dummy.g01.hdf", "--stitch-tin-type-id=not-a-number"])
            .output()
            .unwrap();
        assert_eq!(bad.status.code(), Some(2), "{sub}");
        let stderr = String::from_utf8_lossy(&bad.stderr);
        assert!(
            stderr.contains("--stitch-tin-type-id")
                && stderr.contains("invalid value 'not-a-number'")
                && stderr.contains("invalid digit"),
            "{sub}: unexpected stderr: {stderr}"
        );

        let missing = bin()
            .args([sub, "dummy.g01.hdf", "--stitch-tin-type-id"])
            .output()
            .unwrap();
        assert_eq!(missing.status.code(), Some(2), "{sub}");
        let missing_err = String::from_utf8_lossy(&missing.stderr);
        assert!(
            missing_err.contains("--stitch-tin-type-id")
                && missing_err.contains("a value is required"),
            "{sub}: unexpected stderr for missing value: {missing_err}"
        );
    }
}

#[test]
fn build_hdf_rejects_an_invalid_local_timezone_before_writing()
-> Result<(), Box<dyn std::error::Error>> {
    let temp = tempfile::tempdir()?;
    let result = bin()
        .current_dir(temp.path())
        .args([
            "build-hdf",
            "--prj",
            "Model.prj",
            "--geom",
            "Model.g01",
            "--rasmap",
            "Model.rasmap",
            "--mesh-hdf",
            "mesh.hdf",
            "--out-hdf",
            "Model.g01.hdf",
            "--local-tz",
            "Unknown/Zone",
        ])
        .output()?;
    assert_eq!(result.status.code(), Some(3));
    let receipt: serde_json::Value = serde_json::from_slice(&result.stdout)?;
    assert_eq!(receipt["status"], "refused");
    assert_eq!(receipt["wrote"], false);
    let reason = receipt["refused"]["reason"].as_str().unwrap();
    assert!(reason.contains("invalid --local-tz"), "{reason}");
    assert_eq!(temp.path().read_dir()?.count(), 0);
    Ok(())
}

#[test]
fn pre_65_geometry_is_refused_without_a_flag() {
    for label in [
        "HEC-RAS 6.4.1 June 2023",
        "HEC-RAS 6.3 August 2022",
        "HEC-RAS 5.0.7 March 2019",
    ] {
        let (dir, path) = synthetic_geometry("obsolete", Some(label));
        let bundle = dir.join("bundle");
        let out = bin()
            .arg("all")
            .arg(&path)
            .arg("--out")
            .arg(&bundle)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&out.stderr).contains(label));
        assert!(!bundle.exists());
        std::fs::remove_dir_all(dir).unwrap();
    }
}

/// Optional retained 6.6 reference with terrain. Exercise a nonempty geometry
/// through the production CLI without distributing a native project in CI.
#[test]
fn legacy_66_recomputes_all_stages_without_storing_profiles() {
    let Some(path) = std::env::var_os("RAS_PREPROCESS_LEGACY_66_FIXTURE") else {
        return;
    };
    let dir = tempfile::tempdir().unwrap();
    let bundle = dir.path().join("bundle");
    let out = bin()
        .args(["--require-supported-version", "all"])
        .arg(path)
        .args(["--compare", "--threads", "2", "--out"])
        .arg(&bundle)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let report: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let areas = report["areas"].as_array().unwrap();
    assert!(!areas.is_empty());
    for area in areas {
        let parity = &area["parity"];
        assert_eq!(parity["stage1"]["status"], "not-stored");
        assert!(parity["stage1"]["rust_points"].as_u64().unwrap() > 0);
        assert_eq!(parity["stage2_cell_n"]["bitwise"], area["cells"]);
        assert_eq!(parity["stage3"]["faces_bitwise"], area["faces"]);
        assert_eq!(
            parity["stage4"]["volume_all"]["bitwise_cells"],
            area["cells"]
        );
    }
    let manifest: serde_json::Value =
        serde_json::from_slice(&std::fs::read(bundle.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(manifest["file_version"], "HEC-RAS 6.6 September 2024");
    assert!(manifest["version_warning"].is_null());
    let tables = manifest["datasets"].as_array().unwrap();
    assert!(!tables.is_empty());
    assert!(tables.iter().all(|d| !matches!(
        d["dataset"].as_str(),
        Some("Faces Profile Info" | "Faces Profile Values" | "FacePoints Elevation")
    )));
}
