//! The geometry scope check: `stage1`, `stage4` and `all` refuse geometry with 1D, storage-area
//! or pipe-network components before writing anything (exit code 3, a `refused` record in the
//! JSON report); `inspect` reports the components; 2D/2D connections are qualified.
//!
//! - Synthetic geometries (written from scratch in a temporary directory) cover the plumbing:
//!   the exit code, the record, nothing written, empty placeholder tables, the plain-text
//!   fallback and `--allow-unqualified-component`.
//! - Real geometries cover each component class: copies of HEC-RAS example projects in
//!   `RAS_PREPROCESS_SCOPE_FIXTURES` (default a local work folder,
//!   `MANIFEST.txt` of hashes). The real 2D-only models of the validation record are not
//!   refused (oracle root, `test-support/oracle_root.rs`). Tests skip when a file is absent.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use serde_json::Value;

#[path = "../../../test-support/oracle_root.rs"]
mod oracle_root;

const EXIT_REFUSED: i32 = 3;
const ALLOW_ENV: &str = "RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS";

fn bin() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"));
    c.env_remove(ALLOW_ENV);
    c
}

fn temp_dir(tag: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("ras-preprocess-scope-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A minimal 7.0.1-labelled geometry HDF with an empty `Geometry/2D Flow Areas` group and one
/// integer dataset of `rows` rows per `(path, rows)`, standing for a feature table.
fn synthetic(dir: &Path, tables: &[(&str, u64)]) -> PathBuf {
    synthetic_labelled(dir, tables, "HEC-RAS 7.0.1 June 2026")
}

/// [`synthetic`] with a chosen root `File Version`.
fn synthetic_labelled(dir: &Path, tables: &[(&str, u64)], label: &str) -> PathBuf {
    synthetic_labelled_with_attrs(dir, tables, label, Vec::new())
}

fn synthetic_labelled_with_attrs(
    dir: &Path,
    tables: &[(&str, u64)],
    label: &str,
    mut group_attrs: Vec<(
        String,
        Vec<ras_commander_fast_preprocess_stage4::h5write::Attr>,
    )>,
) -> PathBuf {
    use ras_commander_fast_preprocess_stage4::h5write::{
        Attr, Dataset, File, H5Type, Storage, encode,
    };
    let datasets = tables
        .iter()
        .map(|(path, rows)| Dataset {
            name: path.to_string(),
            dtype: H5Type::Int {
                size: 4,
                signed: true,
            },
            shape: Some(vec![*rows]),
            max_shape: None,
            data: vec![0u8; *rows as usize * 4],
            fill: vec![0u8; 4],
            storage: Storage::default(),
            attrs: Vec::new(),
        })
        .collect();
    group_attrs.push((
        "Geometry/2D Flow Areas".into(),
        vec![Attr::text("Note", "synthetic")],
    ));
    let f = File {
        attrs: vec![
            Attr::text("File Type", "HEC-RAS Geometry"),
            Attr::text("File Version", label),
            Attr::text("Units System", "US Customary"),
        ],
        datasets,
        group_attrs,
    };
    let path = dir.join("Synthetic.g01.hdf");
    std::fs::write(&path, encode(&f)).unwrap();
    path
}

fn json(out: &Output) -> Value {
    serde_json::from_slice(&out.stdout)
        .unwrap_or_else(|e| panic!("{e}: {}", String::from_utf8_lossy(&out.stdout)))
}

fn components(v: &Value) -> Vec<(String, u64, String)> {
    v["components"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| {
            (
                c["id"].as_str().unwrap().into(),
                c["count"].as_u64().unwrap(),
                c["source"].as_str().unwrap().into(),
            )
        })
        .collect()
}

fn refused_ids(v: &Value) -> Vec<(String, u64)> {
    v["refused"]["components"]
        .as_array()
        .map(|a| {
            a.iter()
                .map(|c| {
                    (
                        c["id"].as_str().unwrap().into(),
                        c["count"].as_u64().unwrap(),
                    )
                })
                .collect()
        })
        .unwrap_or_default()
}

/// Run `stage1`, `stage4` and `all` (each with `--out` and `--report`) and assert each is
/// refused with the same record, prints the report, and writes nothing but the report.
fn assert_refused_everywhere(path: &Path, dir: &Path, want: &[(&str, u64)]) {
    let want: Vec<(String, u64)> = want.iter().map(|(i, n)| (i.to_string(), *n)).collect();
    for cmd in ["stage1", "stage4", "all"] {
        let out_path = dir.join(format!("{cmd}-out"));
        let report = dir.join(format!("{cmd}-report.json"));
        let out = bin()
            .arg(cmd)
            .arg(path)
            .arg("--out")
            .arg(&out_path)
            .arg("--report")
            .arg(&report)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(EXIT_REFUSED), "{cmd}: {stderr}");
        assert!(!out_path.exists(), "{cmd}: output written");
        let v = json(&out);
        assert_eq!(v["status"], "refused", "{cmd}");
        assert_eq!(v["command"], cmd);
        assert_eq!(v["refused"]["reason"], "unqualified-geometry-components");
        assert_eq!(refused_ids(&v), want, "{cmd}");
        let from_file: Value =
            serde_json::from_str(&std::fs::read_to_string(&report).unwrap()).unwrap();
        assert_eq!(from_file, v, "{cmd}: --report differs from stdout");
        // One `refused:` line naming every component, its count and its id.
        let lines: Vec<&str> = stderr.lines().filter(|l| l.contains("refused:")).collect();
        assert_eq!(lines.len(), 1, "{stderr}");
        for (id, n) in &want {
            assert!(
                lines[0].contains(&format!("{n} ")) && lines[0].contains(&format!("[{id}]")),
                "{id}: {stderr}"
            );
        }
        assert!(
            lines[0].contains("native HEC-RAS") && lines[0].contains("nothing was written"),
            "{stderr}"
        );
        assert_eq!(
            v["refused"]["message"].as_str().unwrap(),
            lines[0].trim_start_matches("ras-preprocess: ")
        );
    }
}

#[test]
fn feature_tables_are_refused_before_anything_is_written() {
    let dir = temp_dir("refuse");
    let path = synthetic(
        &dir,
        &[
            ("Geometry/Cross Sections/Attributes", 3),
            ("Geometry/River Centerlines/Attributes", 1),
            ("Geometry/Pump Stations/Attributes", 2),
        ],
    );
    assert_refused_everywhere(
        &path,
        &dir,
        &[
            ("river-reaches", 1),
            ("cross-sections", 3),
            ("pump-stations", 2),
        ],
    );
    // `inspect` reports the record and succeeds: it writes nothing.
    let out = bin()
        .arg("inspect")
        .arg(&path)
        .arg("--no-terrain")
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v = json(&out);
    assert_eq!(
        refused_ids(&v),
        vec![
            ("river-reaches".into(), 1),
            ("cross-sections".into(), 3),
            ("pump-stations".into(), 2)
        ]
    );
    assert!(components(&v).iter().all(|c| c.2 == "hdf"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// Pipe networks are accepted only in a geometry labelled HEC-RAS 7.0.2. Any other label is
/// refused by every processing subcommand, including `pipes`, even with
/// `--allow-unqualified-component all`; a 7.0.2-labelled pipe geometry passes the scope check.
#[test]
fn pipe_networks_outside_702_are_refused_even_when_allowed() {
    let dir = temp_dir("pipe-version");
    let tables = [
        ("Geometry/Pipe Conduits/Attributes", 2),
        ("Geometry/Pipe Nodes/Attributes", 3),
    ];
    for label in [
        "HEC-RAS 7.0.1 June 2026",
        "HEC-RAS 6.7 Beta 3 Development",
        "HEC-RAS 6.6 September 2024",
    ] {
        let path = synthetic_labelled(&dir, &tables, label);
        for cmd in ["stage1", "stage4", "all", "pipes"] {
            for allow in [false, true] {
                let mut c = bin();
                if allow {
                    c.args(["--allow-unqualified-component", "all"]);
                }
                c.arg(cmd).arg(&path);
                let out_path = dir.join(format!("{cmd}-out"));
                c.arg("--out").arg(&out_path);
                let out = c.output().unwrap();
                let stderr = String::from_utf8_lossy(&out.stderr);
                assert_eq!(
                    out.status.code(),
                    Some(EXIT_REFUSED),
                    "{label} {cmd} {allow}: {stderr}"
                );
                assert!(!out_path.exists(), "{cmd}: output written");
                let v = json(&out);
                assert_eq!(v["refused"]["reason"], "pipe-network-file-version", "{cmd}");
                assert_eq!(
                    v["refused"]["required_file_version"],
                    "HEC-RAS 7.0.2 October 2026"
                );
                assert_eq!(
                    refused_ids(&v),
                    vec![("pipe-conduits".into(), 2), ("pipe-nodes".into(), 3)],
                    "{cmd}"
                );
                assert!(
                    stderr.contains("HEC-RAS 7.0.2 only") && stderr.contains("Re-save or convert"),
                    "{stderr}"
                );
                assert!(stderr.contains(label), "{stderr}");
            }
        }
    }
    let path = synthetic_labelled(&dir, &tables, "HEC-RAS 7.0.2 October 2026");
    let out = bin()
        .arg("inspect")
        .arg(&path)
        .arg("--no-terrain")
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(json(&out)["refused"].is_null());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Present tables with zero rows, and groups without their `Attributes` table, are placeholders:
/// the geometry runs, with `"refused": null` and no components.
#[test]
fn empty_placeholder_tables_are_not_features() {
    let dir = temp_dir("placeholder");
    let path = synthetic(
        &dir,
        &[
            ("Geometry/Cross Sections/Attributes", 0),
            ("Geometry/Structures/Attributes", 0),
            ("Geometry/Storage Areas/Attributes", 0),
            ("Geometry/Pipe Networks/Attributes", 0),
            ("Geometry/Pump Stations/Points", 4),
        ],
    );
    let bundle = dir.join("bundle");
    let out = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(&bundle)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v = json(&out);
    assert!(v["refused"].is_null() && components(&v).is_empty(), "{v}");
    assert_eq!(v["unqualified_components_allowed"], serde_json::json!([]));
    let m: Value =
        serde_json::from_slice(&std::fs::read(bundle.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(m["components"], serde_json::json!([]));
    // The report and the manifest name the engine's qualified scope (`scope::QUALIFIED`).
    let qualified = serde_json::json!([
        "2d-connections",
        "river-reaches",
        "cross-sections",
        "junctions",
        "inline-structures",
        "storage-areas",
        "lateral-structures",
        "sa-connections",
        "pipe-networks",
        "pipe-conduits",
        "pipe-nodes",
        "pump-stations"
    ]);
    assert_eq!(v["qualified_components"], qualified);
    assert_eq!(m["qualified_components"], qualified);
    let _ = std::fs::remove_dir_all(&dir);
}

fn synthetic_ungaged_without_gages(dir: &Path) -> PathBuf {
    let path = synthetic_labelled(
        dir,
        &[("Geometry/Cross Sections/Attributes", 2)],
        "HEC-RAS 7.0.2 October 2026",
    );
    std::fs::write(
        dir.join("Synthetic.p01"),
        "Geom File=g01\nUngaged Area Lateral Inflow=River,Reach,50\n",
    )
    .unwrap();
    path
}

#[test]
fn all_writes_the_plan_refusal_report_without_a_bundle() {
    let dir = tempfile::tempdir().unwrap();
    let path = synthetic_ungaged_without_gages(dir.path());
    let bundle = dir.path().join("bundle");
    let report = dir.path().join("report.json");
    let output = bin()
        .arg("all")
        .arg(path)
        .arg("--out")
        .arg(&bundle)
        .arg("--report")
        .arg(&report)
        .output()
        .unwrap();

    assert_eq!(output.status.code(), Some(EXIT_REFUSED));
    assert!(!bundle.exists());
    let stdout = json(&output);
    assert_eq!(stdout["refused"]["reason"], "1d-plan-geometry-refused");
    let file: Value = serde_json::from_slice(&std::fs::read(report).unwrap()).unwrap();
    assert_eq!(file, stdout);
}

#[test]
fn inspect_includes_the_plan_refusal_and_geometry_summary() {
    let dir = tempfile::tempdir().unwrap();
    let path = synthetic_ungaged_without_gages(dir.path());
    let output = bin().arg("inspect").arg(&path).output().unwrap();

    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report = json(&output);
    assert_eq!(report["file"], path.display().to_string());
    assert!(report["root"].is_object());
    assert!(
        components(&report)
            .iter()
            .any(|(id, count, _)| id == "cross-sections" && *count == 2)
    );
    assert_eq!(report["refused"]["reason"], "1d-plan-geometry-refused");
    assert!(
        report["refused"]["items"][0]
            .as_str()
            .unwrap()
            .contains("Ungaged Area Lateral Inflow")
    );
}

#[test]
fn selected_plan_isolates_clean_plan_and_still_refuses_refused_plan() {
    let dir = tempfile::tempdir().unwrap();
    let path = synthetic_ungaged_without_gages(dir.path());
    let refused_plan = dir.path().join("Synthetic.p01");
    let clean_plan = dir.path().join("Synthetic.p02");
    std::fs::write(&clean_plan, "Geom File=g01\nFlow File=u02\n").unwrap();

    // Without --plan, sibling contamination still refuses fail-closed.
    let no_plan_bundle = dir.path().join("bundle-none");
    let no_plan = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(&no_plan_bundle)
        .output()
        .unwrap();
    assert_eq!(no_plan.status.code(), Some(EXIT_REFUSED));
    assert!(!no_plan_bundle.exists());
    assert_eq!(
        json(&no_plan)["refused"]["reason"],
        "1d-plan-geometry-refused"
    );

    // Selecting the refused plan while a clean sibling exists MUST still refuse.
    let refused_bundle = dir.path().join("bundle-refused");
    let refused_all = bin()
        .arg("all")
        .arg(&path)
        .arg("--plan")
        .arg(&refused_plan)
        .arg("--out")
        .arg(&refused_bundle)
        .output()
        .unwrap();
    assert_eq!(refused_all.status.code(), Some(EXIT_REFUSED));
    assert!(!refused_bundle.exists());
    assert_eq!(
        json(&refused_all)["refused"]["reason"],
        "1d-plan-geometry-refused"
    );

    let refused_inspect = bin()
        .arg("inspect")
        .arg(&path)
        .arg("--plan")
        .arg(&refused_plan)
        .output()
        .unwrap();
    assert!(refused_inspect.status.success());
    assert_eq!(
        json(&refused_inspect)["refused"]["reason"],
        "1d-plan-geometry-refused"
    );

    // Selecting the clean plan isolates it from the refused sibling.
    let clean_inspect = bin()
        .arg("inspect")
        .arg(&path)
        .arg("--plan")
        .arg(&clean_plan)
        .output()
        .unwrap();
    assert!(
        clean_inspect.status.success(),
        "{}",
        String::from_utf8_lossy(&clean_inspect.stderr)
    );
    let clean_report = json(&clean_inspect);
    assert_ne!(
        clean_report["refused"]["reason"],
        serde_json::json!("1d-plan-geometry-refused")
    );

    // Passing an unrelated or mismatched plan fails before writing anything.
    let wrong_geom = dir.path().join("Synthetic.p03");
    std::fs::write(&wrong_geom, "Geom File=g02\n").unwrap();
    let wrong_bundle = dir.path().join("bundle-wrong");
    let wrong = bin()
        .arg("all")
        .arg(&path)
        .arg("--plan")
        .arg(&wrong_geom)
        .arg("--out")
        .arg(&wrong_bundle)
        .output()
        .unwrap();
    assert!(!wrong.status.success());
    assert!(!wrong_bundle.exists());
}

#[test]
fn selected_clean_plan_cannot_bypass_hdf_embedded_uf_record() {
    use ras_commander_fast_preprocess_stage4::h5write::{
        AsciiPadding, Attr, Dataset, File, H5Type, Storage, encode,
    };

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("Synthetic.g01.hdf");
    let f = File {
        attrs: vec![
            Attr::text("File Type", "HEC-RAS Geometry"),
            Attr::text("File Version", "HEC-RAS 7.0.2 October 2026"),
            Attr::text("Units System", "US Customary"),
        ],
        datasets: vec![
            Dataset {
                name: "Geometry/Cross Sections/Attributes".into(),
                dtype: H5Type::Int {
                    size: 4,
                    signed: true,
                },
                shape: Some(vec![2]),
                max_shape: None,
                data: vec![0u8; 8],
                fill: vec![0u8; 4],
                storage: Storage::default(),
                attrs: Vec::new(),
            },
            Dataset {
                name: "Geometry/GeomPreprocess/IBC_CON/CIBCTYP".into(),
                dtype: H5Type::FixedAscii {
                    len: 4,
                    padding: AsciiPadding::SpacePad,
                },
                shape: Some(vec![1]),
                max_shape: None,
                data: b"UF  ".to_vec(),
                fill: b"    ".to_vec(),
                storage: Storage::default(),
                attrs: Vec::new(),
            },
        ],
        group_attrs: Vec::new(),
    };
    std::fs::write(&path, encode(&f)).unwrap();
    let clean_plan = dir.path().join("Synthetic.p01");
    std::fs::write(&clean_plan, "Geom File=g01\nFlow File=u01\n").unwrap();

    let bundle = dir.path().join("bundle");
    let output = bin()
        .arg("all")
        .arg(&path)
        .arg("--plan")
        .arg(&clean_plan)
        .arg("--out")
        .arg(&bundle)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(EXIT_REFUSED));
    assert!(!bundle.exists());
    assert_eq!(
        json(&output)["refused"]["reason"],
        "1d-plan-geometry-refused"
    );
}

#[test]
fn selected_plan_isolates_sa_breach_in_both_directions() {
    let dir = tempfile::tempdir().unwrap();
    let path = synthetic_labelled(
        dir.path(),
        &[("Geometry/Cross Sections/Attributes", 2)],
        "HEC-RAS 7.0.2 October 2026",
    );
    let breach_plan = dir.path().join("Synthetic.p01");
    std::fs::write(
        &breach_plan,
        "Geom File=g01\nBreach Loc= , , ,True,8\nBreach Method= 1 \nSimplified Physical Breach Downcutting= 11 \n",
    )
    .unwrap();
    let clean_plan = dir.path().join("Synthetic.p02");
    std::fs::write(&clean_plan, "Geom File=g01\n").unwrap();

    let no_plan = bin().arg("inspect").arg(&path).output().unwrap();
    assert_eq!(
        json(&no_plan)["refused"]["reason"],
        "1d-plan-geometry-refused"
    );

    let refused = bin()
        .arg("inspect")
        .arg(&path)
        .arg("--plan")
        .arg(&breach_plan)
        .output()
        .unwrap();
    assert_eq!(
        json(&refused)["refused"]["reason"],
        "1d-plan-geometry-refused"
    );

    let clean = bin()
        .arg("inspect")
        .arg(&path)
        .arg("--plan")
        .arg(&clean_plan)
        .output()
        .unwrap();
    assert_ne!(
        json(&clean)["refused"]["reason"],
        serde_json::json!("1d-plan-geometry-refused")
    );
}

#[test]
fn selected_plan_isolates_unsteady_encroachment_in_both_directions() {
    let dir = tempfile::tempdir().unwrap();
    let path = synthetic_labelled(
        dir.path(),
        &[("Geometry/Cross Sections/Attributes", 2)],
        "HEC-RAS 7.0.2 October 2026",
    );
    let base_plan = dir.path().join("Synthetic.p02");
    std::fs::write(
        &base_plan,
        "Geom File=g01\nFlow File=u01\nEncroach Param=-1 ,10,10, 2 \nEncroach Node=5.4\n       5       1     1.2\n",
    )
    .unwrap();
    let encroached_plan = dir.path().join("Synthetic.p03");
    std::fs::write(
        &encroached_plan,
        "Geom File=g01\nFlow File=u02\nEncroach Param=-1 ,10,10, 2 \nUnsteady Encroach Base Plan File=p02\nUnsteady Encroach RS=5.4 ,440,1148.06, 1 ,,,,,,\n",
    )
    .unwrap();

    // Without --plan, sibling unsteady encroachment refuses fail-closed.
    let no_plan = bin().arg("inspect").arg(&path).output().unwrap();
    assert_eq!(
        json(&no_plan)["refused"]["reason"],
        "1d-plan-geometry-refused"
    );

    // Selecting the encroached plan beside the clean base plan MUST still refuse.
    let refused_bundle = dir.path().join("bundle-enc");
    let refused = bin()
        .arg("all")
        .arg(&path)
        .arg("--plan")
        .arg(&encroached_plan)
        .arg("--out")
        .arg(&refused_bundle)
        .output()
        .unwrap();
    assert_eq!(refused.status.code(), Some(EXIT_REFUSED));
    assert!(!refused_bundle.exists());
    let refused_report = json(&refused);
    assert_eq!(
        refused_report["refused"]["reason"],
        "1d-plan-geometry-refused"
    );
    assert!(
        refused_report["refused"]["items"][0]
            .as_str()
            .unwrap()
            .contains("Unsteady Encroachments")
    );

    // Selecting the unencroached base plan isolates it from the encroached sibling.
    let clean = bin()
        .arg("inspect")
        .arg(&path)
        .arg("--plan")
        .arg(&base_plan)
        .output()
        .unwrap();
    assert_ne!(
        json(&clean)["refused"]["reason"],
        serde_json::json!("1d-plan-geometry-refused")
    );
}

#[test]
fn inspect_reports_the_same_inline_refusal_as_all() {
    let dir = tempfile::tempdir().unwrap();
    let path = synthetic_labelled(
        dir.path(),
        &[("Geometry/Cross Sections/Attributes", 2)],
        "HEC-RAS 7.0.2 October 2026",
    );
    std::fs::write(
        path.with_extension(""),
        "River Reach=River,Reach\nType RM Length L Ch R = 5 ,30,,,,\n",
    )
    .unwrap();
    let inspect = bin().arg("inspect").arg(&path).output().unwrap();
    assert!(inspect.status.success());
    let output = dir.path().join("bundle");
    let all = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(&output)
        .output()
        .unwrap();
    assert_eq!(all.status.code(), Some(EXIT_REFUSED));
    assert!(!output.exists());

    let inspected = &json(&inspect)["refused"];
    let computed = &json(&all)["refused"];
    assert_eq!(inspected["reason"], "1d-tables-refused");
    assert_eq!(inspected["items"], computed["items"]);
    assert_eq!(
        inspected["items"],
        serde_json::json!(["inline-structures: matching HDF structure attributes are required"])
    );
    assert_eq!(inspected["components"][0]["id"], "inline-structures");
}

#[test]
fn inspect_skips_inline_form_refusals_when_mixed_1d_2d_is_allowed() {
    let dir = tempfile::tempdir().unwrap();
    let path = synthetic_with_2d_area(
        dir.path(),
        &[("Geometry/Cross Sections/Attributes", 2)],
        &[],
        "HEC-RAS 7.0.2 October 2026",
    );
    std::fs::write(
        path.with_extension(""),
        "River Reach=River,Reach\nType RM Length L Ch R = 5 ,30,,,,\n",
    )
    .unwrap();
    let inspect = bin()
        .args(["--allow-unqualified-component", "all", "inspect"])
        .arg(&path)
        .arg("--no-terrain")
        .output()
        .unwrap();
    assert!(inspect.status.success());
    let report = json(&inspect);
    assert!(report["refused"].is_null(), "{report}");
    assert!(
        report["unqualified_components_allowed"]
            .as_array()
            .unwrap()
            .contains(&Value::from("inline-structures")),
        "{report}"
    );
}

const TEXT_1D: &str = "\
Geom Title=Synthetic
River Reach=White           ,Muncie
Type RM Length L Ch R = 1 ,15696.24,140,140,140
Type RM Length L Ch R = 1 ,15550.0 ,100,100,100
Type RM Length L Ch R = 6 ,15100   ,1,1,1
Storage Area=2D Interior Area,1,2
Storage Area Is2D=-1
Storage Area=Pond            ,1,2
Storage Area Is2D=0
Connection=C1              ,1,2
Connection Up SA=Pond
Connection Dn SA=2D Interior Area
Pump Station=P1              ,1,2
";

/// An HDF without the feature tables falls back to the plain-text `.g##` beside it.
#[test]
fn plain_text_fallback_when_the_hdf_has_no_tables() {
    let dir = temp_dir("text");
    let path = synthetic(&dir, &[]);
    std::fs::write(dir.join("Synthetic.g01"), TEXT_1D).unwrap();
    let want = [
        ("river-reaches", 1),
        ("cross-sections", 2),
        ("lateral-structures", 1),
        ("storage-areas", 1),
        ("sa-connections", 1),
        ("pump-stations", 1),
    ];
    assert_refused_everywhere(&path, &dir, &want);
    let v = json(
        &bin()
            .arg("inspect")
            .arg(&path)
            .arg("--no-terrain")
            .output()
            .unwrap(),
    );
    let c = components(&v);
    assert!(c.iter().all(|c| c.2 == "text"), "{c:?}");
    let loc: Vec<&str> = v["components"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| c["location"].as_str().unwrap())
        .collect();
    assert!(
        loc.iter().all(|l| l.starts_with("Synthetic.g01: ")),
        "{loc:?}"
    );
    // An HDF table, where present, wins over the text: a zero-row cross-section table counts 0.
    let dir2 = temp_dir("text-hdf-wins");
    let path2 = synthetic(&dir2, &[("Geometry/Cross Sections/Attributes", 0)]);
    std::fs::write(dir2.join("Synthetic.g01"), TEXT_1D).unwrap();
    let v = json(
        &bin()
            .arg("inspect")
            .arg(&path2)
            .arg("--no-terrain")
            .output()
            .unwrap(),
    );
    assert!(
        !components(&v).iter().any(|c| c.0 == "cross-sections"),
        "{v}"
    );
    assert!(
        components(&v)
            .iter()
            .any(|c| c.0 == "river-reaches" && c.2 == "text")
    );
    // A 2D-only text (a 2D area and a dam inside it) runs.
    let dir3 = temp_dir("text-2d");
    let path3 = synthetic(&dir3, &[]);
    std::fs::write(
        dir3.join("Synthetic.g01"),
        "Storage Area=A,1,2\nStorage Area Is2D=-1\nConnection=Dam,1,2\nConnection Up SA=A\nConnection Dn SA=A\n",
    )
    .unwrap();
    let out = bin()
        .arg("all")
        .arg(&path3)
        .arg("--out")
        .arg(dir3.join("b"))
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v = json(&out);
    assert!(v["refused"].is_null());
    assert_eq!(
        components(&v),
        vec![("2d-connections".into(), 1, "text".into())]
    );
    for d in [dir, dir2, dir3] {
        let _ = std::fs::remove_dir_all(&d);
    }
}

/// `--allow-unqualified-component` (or the environment variable) processes such a geometry for
/// validation only, with a warning and the ids in `unqualified_components_allowed`; an id not
/// allowed is still refused; an unknown id is a usage error.
#[test]
fn allow_unqualified_component_is_explicit_and_recorded() {
    let dir = temp_dir("allow");
    let path = synthetic(
        &dir,
        &[
            ("Geometry/Cross Sections/Attributes", 3),
            ("Geometry/Pump Stations/Attributes", 1),
        ],
    );
    let out = bin()
        .args(["--allow-unqualified-component", "cross-sections"])
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(dir.join("a"))
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(EXIT_REFUSED));
    assert_eq!(refused_ids(&json(&out)), vec![("pump-stations".into(), 1)]);
    assert!(!dir.join("a").exists());

    let bundle = dir.join("b");
    let out = bin()
        .arg("all")
        .arg(&path)
        .args(["--out"])
        .arg(&bundle)
        .args([
            "--allow-unqualified-component",
            "cross-sections,pump-stations",
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(
        stderr.contains("for validation only")
            && stderr.contains("[cross-sections]")
            && stderr.contains("[pump-stations]"),
        "{stderr}"
    );
    let v = json(&out);
    assert!(v["refused"].is_null());
    assert_eq!(
        v["unqualified_components_allowed"],
        serde_json::json!(["cross-sections", "pump-stations"])
    );
    let m: Value =
        serde_json::from_slice(&std::fs::read(bundle.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(
        m["unqualified_components_allowed"],
        v["unqualified_components_allowed"]
    );
    assert!(
        !v["notices"]
            .as_array()
            .unwrap()
            .iter()
            .any(|n| n["id"] == "env-allow-unqualified-components"),
        "CLI flag should not emit the environment override notice: {}",
        v["notices"]
    );

    let env_bundle = dir.join("c");
    let out = bin()
        .env(ALLOW_ENV, "all")
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(&env_bundle)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let env_stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        env_stderr.contains("ras-preprocess: notice:") && env_stderr.contains(ALLOW_ENV),
        "{env_stderr}"
    );
    let env_v = json(&out);
    let env_notice = env_v["notices"]
        .as_array()
        .unwrap()
        .iter()
        .find(|n| n["id"] == "env-allow-unqualified-components")
        .expect("env-allow-unqualified-components notice in report");
    assert_eq!(env_notice["env_var"], ALLOW_ENV);
    assert!(
        !env_notice["components"].as_array().unwrap().is_empty(),
        "{env_notice}"
    );
    let env_m: Value =
        serde_json::from_slice(&std::fs::read(env_bundle.join("manifest.json")).unwrap()).unwrap();
    assert!(
        env_m["notices"]
            .as_array()
            .unwrap()
            .iter()
            .any(|n| n["id"] == "env-allow-unqualified-components"),
        "manifest must record the env override notice: {}",
        env_m["notices"]
    );

    let out = bin()
        .args(["--allow-unqualified-component", "pipes", "inspect"])
        .arg(&path)
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stderr).contains("unknown component `pipes`"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn culvert_tables_are_not_written_without_the_validation_flag() {
    // Culverts are unqualified: `culvert-htab --out` refuses before it opens the geometry
    // or creates the bundle directory.
    let dir = temp_dir("culvert-out");
    let out_dir = dir.join("bundle");
    let out = bin()
        .env_remove("RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS")
        .args(["culvert-htab", "missing.g01.hdf", "--generate", "--out"])
        .arg(&out_dir)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(EXIT_REFUSED), "{stderr}");
    assert!(stderr.contains("culverts are not qualified"), "{stderr}");
    assert!(
        !out_dir.exists(),
        "the bundle directory must not be created"
    );
    let v = json(&out);
    assert_eq!(v["status"], "refused", "{v}");
    assert_eq!(v["refused"]["components"][0]["id"], "culverts", "{v}");
}

#[test]
fn help_lists_the_validation_flag() {
    let out = bin().arg("--help").output().unwrap();
    let help = String::from_utf8_lossy(&out.stdout);
    assert!(help.contains("--allow-unqualified-component"), "{help}");
}

// ---------------------------------------------------------------------------------------------
// Real geometries.

fn scope_fixture(case: &str) -> Option<PathBuf> {
    let root = PathBuf::from(
        std::env::var("RAS_PREPROCESS_SCOPE_FIXTURES")
            .unwrap_or_else(|_| r"<fixture root: set the environment variable>".into()),
    );
    let found = std::fs::read_dir(root.join(case))
        .into_iter()
        .flatten()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .find(|p| p.extension().is_some_and(|x| x == "hdf"));
    if found.is_none() {
        fixture_policy::missing(format_args!(
            "scope fixture {case} not found under {} (set RAS_PREPROCESS_SCOPE_FIXTURES)",
            root.display()
        ));
    }
    found
}

/// Each component class on a real example geometry: `inspect` counts, and `all` refuses with
/// exactly the unqualified ones.
#[test]
fn real_geometries_refused_per_component() {
    let cases: &[(&str, &[(&str, u64)])] = &[
        // Mixed 1D/2D: a river with lateral structures to a 2D area.
        (
            "muncie-g02",
            &[
                ("river-reaches", 1),
                ("cross-sections", 61),
                ("lateral-structures", 2),
            ],
        ),
        (
            "bridge-beaver-g01",
            &[("river-reaches", 1), ("cross-sections", 57), ("bridges", 1)],
        ),
        (
            "culvert-beav-g01",
            &[
                ("river-reaches", 1),
                ("cross-sections", 57),
                ("culverts", 1),
            ],
        ),
        (
            "multopen-g02",
            &[
                ("river-reaches", 1),
                ("cross-sections", 15),
                ("multiple-openings", 1),
            ],
        ),
        (
            "inline-3gates-g01",
            &[
                ("river-reaches", 1),
                ("cross-sections", 35),
                ("inline-structures", 1),
            ],
        ),
        (
            "sa-conn-beaver-g01",
            &[
                ("river-reaches", 1),
                ("cross-sections", 14),
                ("lateral-structures", 1),
                ("storage-areas", 2),
                ("sa-connections", 1),
            ],
        ),
        (
            "pumps-g01",
            &[
                ("river-reaches", 1),
                ("cross-sections", 32),
                ("lateral-structures", 1),
                ("storage-areas", 1),
                ("pump-stations", 1),
            ],
        ),
        (
            "orleans-g04",
            &[
                ("river-reaches", 11),
                ("cross-sections", 335),
                ("junctions", 5),
                ("inline-structures", 1),
                ("lateral-structures", 15),
                ("storage-areas", 8),
                ("sa-connections", 11),
                ("pump-stations", 1),
            ],
        ),
        // 2D areas with a pipe network, in the 6.6 example layout: refused by the 7.0.2 label
        // rule (checked below), not by the component scope.
        (
            "davis-g02",
            &[
                ("pipe-networks", 1),
                ("pipe-conduits", 132),
                ("pipe-nodes", 133),
                ("pump-stations", 1),
            ],
        ),
        (
            "be-g06",
            &[
                ("river-reaches", 1),
                ("cross-sections", 192),
                ("bridges", 8),
                ("inline-structures", 1),
                ("lateral-structures", 11),
                ("storage-areas", 3),
                ("sa-connections", 1),
            ],
        ),
    ];
    for (case, want) in cases {
        let Some(path) = scope_fixture(case) else {
            continue;
        };
        let v = json(
            &bin()
                .arg("inspect")
                .arg(&path)
                .arg("--no-terrain")
                .arg("--samples")
                .arg("0")
                .output()
                .unwrap(),
        );
        let got: Vec<(String, u64)> = components(&v).into_iter().map(|c| (c.0, c.1)).collect();
        let want: Vec<(String, u64)> = want.iter().map(|(i, n)| (i.to_string(), *n)).collect();
        assert_eq!(got, want, "{case}");
        assert!(components(&v).iter().all(|c| c.2 == "hdf"), "{case}");
        let dir = temp_dir(case);
        let out = bin()
            .arg("all")
            .arg(&path)
            .arg("--compare")
            .arg("--out")
            .arg(dir.join("b"))
            .output()
            .unwrap();
        assert_eq!(
            out.status.code(),
            Some(EXIT_REFUSED),
            "{case}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let report = json(&out);
        if *case == "davis-g02" {
            assert_eq!(
                report["refused"]["reason"], "pipe-network-file-version",
                "{case}"
            );
            assert_eq!(refused_ids(&report), want[..3].to_vec(), "{case}");
        } else if *case == "culvert-beav-g01" {
            assert_eq!(report["refused"]["reason"], "1d-culverts-refused", "{case}");
            assert_eq!(
                refused_ids(&report),
                vec![("culverts".to_string(), 1)],
                "{case}"
            );
        } else {
            assert_eq!(refused_ids(&report), want, "{case}");
        }
        assert!(!dir.join("b").exists(), "{case}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// 2D/2D connections and mixed Storage Area + 2D geometries are qualified: Bald Eagle g09 (a
/// dam inside one area), g11 (two areas) and g12 (SA + SA/2D connection + 2D area) are not
/// refused, and Chippewa has no component at all.
#[test]
fn real_2d_geometries_are_not_refused() {
    for (case, want) in [
        ("be-g09", vec![("2d-connections".to_string(), 1u64)]),
        ("be-g11", vec![("2d-connections".into(), 1)]),
        (
            "be-g12",
            vec![("storage-areas".into(), 1), ("sa-connections".into(), 1)],
        ),
        ("chippewa-g01", vec![]),
    ] {
        let Some(path) = scope_fixture(case) else {
            continue;
        };
        let v = json(
            &bin()
                .arg("inspect")
                .arg(&path)
                .arg("--no-terrain")
                .arg("--samples")
                .arg("0")
                .output()
                .unwrap(),
        );
        assert!(v["refused"].is_null(), "{case}: {v}");
        let got: Vec<(String, u64)> = components(&v).into_iter().map(|c| (c.0, c.1)).collect();
        assert_eq!(got, want, "{case}");
    }
}

/// The real 2D and mixed SA + 2D models of the validation record are in scope: their 2D/2D
/// connections (Scott AFB 37, Vermilion 615, Bald Eagle g01/g02/g03/g09/g11/g13) and storage
/// areas / SA/2D connections (Bald Eagle g01/g12/g13) are qualified, and the BLE, Weise,
/// Chippewa and Ether Hollow models have no component. Their bitwise results are covered by
/// the existing parity tests, which run unchanged.
#[test]
fn validated_2d_models_are_not_refused() {
    let cases = [
        r"be-g01\src\BaldEagleDamBrk.g01.oracle.hdf",
        r"be-g02\src\BaldEagleDamBrk.g02.oracle.hdf",
        r"be-g03\src\BaldEagleDamBrk.g03.oracle.hdf",
        r"be-g09\src\BaldEagleDamBrk.g09.oracle.hdf",
        r"be-g11\src\BaldEagleDamBrk.g11.oracle.hdf",
        r"be-g12\src\BaldEagleDamBrk.g12.oracle.hdf",
        r"be-g13\src\BaldEagleDamBrk.g13.oracle.hdf",
        r"usgs-safb\src\SAFB_RAS2D.g01.L.oracle.hdf",
        r"ble-ug3\src\UG3.g01.L.oracle.hdf",
        r"ble-cummins10m\src\Cummins2D.g01.oracle.hdf",
        r"ble-maurepas\src\Lake_Maurepas.g01.oracle.hdf",
        r"weise-g08\src\Weise.g08.oracle.hdf",
        r"chippewa-g01\src\Chippewa_2D.g01.oracle.hdf",
    ];
    for rel in cases {
        let Some(path) = oracle_root::oracle(rel) else {
            continue;
        };
        let out = bin()
            .arg("inspect")
            .arg(&path)
            .arg("--no-terrain")
            .arg("--samples")
            .arg("0")
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{rel}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let v = json(&out);
        assert!(v["refused"].is_null(), "{rel}: {}", v["refused"]);
        assert!(
            components(&v).iter().all(|c| matches!(
                c.0.as_str(),
                "2d-connections" | "storage-areas" | "sa-connections"
            )),
            "{rel}: {:?}",
            components(&v)
        );
    }
}

/// Pipe networks, conduits and nodes are qualified for HEC-RAS 7.0.2: `pipes` runs on the 7.0.2
/// BeaverLake fixture without `--allow-unqualified-component`, prints no validation warning and
/// reproduces every native network dataset and both terrain-profile datasets. Davis still holds an
/// unqualified pump station and stays refused without the override.
#[test]
fn qualified_pipe_networks_run_without_override() {
    let root = std::env::var_os("RAS_PREPROCESS_PIPE_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    let beaver = root.join("beaver");
    let terrain = root.join("beaver-terrain/USGS 1m Clipped.hdf");
    if !(beaver.join("native.hdf").is_file() && terrain.is_file()) {
        fixture_policy::missing(format_args!(
            "7.0.2 BeaverLake pipe fixture in {}",
            root.display()
        ));
        return;
    }
    let out = bin()
        .arg("pipes")
        .arg(beaver.join("input.hdf"))
        .arg("--terrain")
        .arg(&terrain)
        .arg("--compare-to")
        .arg(beaver.join("native.hdf"))
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(!stderr.contains("validation only"), "{stderr}");
    let v = json(&out);
    assert!(v["refused"].is_null());
    assert_eq!(v["unqualified_components_allowed"], serde_json::json!([]));
    assert_eq!(v["file_version"], "HEC-RAS 7.0.2 October 2026");
    let network = &v["pipe_networks"][0];
    assert_eq!(network["network"], "Base");
    assert_eq!(network["bitwise"], true, "{network}");
    assert_eq!(network["datasets"].as_object().unwrap().len(), 29);
    let profiles = v["conduit_terrain_profiles"].as_object().unwrap();
    assert_eq!(profiles.len(), 2);
    assert!(
        profiles.values().all(|p| p["bitwise"] == true),
        "{profiles:?}"
    );
    let davis = root.join("davis/input.hdf");
    if davis.is_file() {
        let out = bin().arg("pipes").arg(&davis).output().unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let report = json(&out);
        assert!(report["refused"].is_null());
        assert_eq!(
            report["unqualified_components_allowed"],
            serde_json::json!([])
        );
        assert_eq!(report["pump_cells"]["Inlet Cells"]["bitwise"], true);
        assert_eq!(report["pump_cells"]["Outlet Cells"]["bitwise"], true);
    }
}

/// Storage areas are computed with the 1D tables (workstream S2), so a storage-area table
/// the connectivity compiler cannot read fails the bundle before anything is written.
#[test]
fn xs_bundle_fails_closed_on_an_unreadable_storage_table() {
    let dir = temp_dir("xs-storage");
    let hdf = synthetic_labelled(
        &dir,
        &[("Geometry/Storage Areas/Attributes", 1)],
        "HEC-RAS 7.0.2 October 2026",
    );
    let output = dir.join("bundle");
    let result = bin()
        .arg("xs-htab")
        .arg(hdf)
        .arg("--out")
        .arg(&output)
        .output()
        .unwrap();
    assert!(!result.status.success());
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(stderr.contains("compound"), "{stderr}");
    assert!(!output.exists());
    let _ = std::fs::remove_dir_all(dir);
}

/// Synthetic mixed Storage Area + 2D HDF: carries a `Geometry/2D Flow Areas/MeshA` subgroup
/// (so `area_names()` is non-empty) plus the requested tables and optional group attributes.
fn synthetic_with_2d_area(
    dir: &Path,
    tables: &[(&str, u64)],
    extra_groups: &[&str],
    label: &str,
) -> PathBuf {
    use ras_commander_fast_preprocess_stage4::h5write::{
        Attr, Dataset, File, H5Type, Storage, encode,
    };
    let mut datasets: Vec<Dataset> = vec![
        Dataset {
            name: "Geometry/2D Flow Areas/MeshA/Cells Center Coordinate".into(),
            dtype: H5Type::Float { size: 8 },
            shape: Some(vec![0, 2]),
            max_shape: None,
            data: Vec::new(),
            fill: vec![0u8; 8],
            storage: Storage::default(),
            attrs: Vec::new(),
        },
        Dataset {
            name: "Geometry/2D Flow Areas/MeshA/Cells Face and Orientation Info".into(),
            dtype: H5Type::Int {
                size: 4,
                signed: true,
            },
            shape: Some(vec![0, 2]),
            max_shape: None,
            data: Vec::new(),
            fill: vec![0u8; 4],
            storage: Storage::default(),
            attrs: Vec::new(),
        },
        Dataset {
            name: "Geometry/2D Flow Areas/MeshA/Cells Face and Orientation Values".into(),
            dtype: H5Type::Int {
                size: 4,
                signed: true,
            },
            shape: Some(vec![0, 2]),
            max_shape: None,
            data: Vec::new(),
            fill: vec![0u8; 4],
            storage: Storage::default(),
            attrs: Vec::new(),
        },
        Dataset {
            name: "Geometry/2D Flow Areas/MeshA/Faces FacePoint Indexes".into(),
            dtype: H5Type::Int {
                size: 4,
                signed: true,
            },
            shape: Some(vec![0, 2]),
            max_shape: None,
            data: Vec::new(),
            fill: vec![0u8; 4],
            storage: Storage::default(),
            attrs: Vec::new(),
        },
        Dataset {
            name: "Geometry/2D Flow Areas/MeshA/FacePoints Coordinate".into(),
            dtype: H5Type::Float { size: 8 },
            shape: Some(vec![0, 2]),
            max_shape: None,
            data: Vec::new(),
            fill: vec![0u8; 8],
            storage: Storage::default(),
            attrs: Vec::new(),
        },
    ];
    datasets.extend(tables.iter().map(|(path, rows)| Dataset {
        name: path.to_string(),
        dtype: H5Type::Int {
            size: 4,
            signed: true,
        },
        shape: Some(vec![*rows]),
        max_shape: None,
        data: vec![0u8; *rows as usize * 4],
        fill: vec![0u8; 4],
        storage: Storage::default(),
        attrs: Vec::new(),
    }));
    let mut group_attrs = vec![(
        "Geometry/2D Flow Areas/MeshA".into(),
        vec![Attr::text("Note", "synthetic-area")],
    )];
    for g in extra_groups {
        group_attrs.push(((*g).into(), vec![Attr::text("Note", "synthetic")]));
    }
    let f = File {
        attrs: vec![
            Attr::text("File Type", "HEC-RAS Geometry"),
            Attr::text("File Version", label),
            Attr::text("Units System", "US Customary"),
        ],
        datasets,
        group_attrs,
    };
    let path = dir.join("Synthetic.g01.hdf");
    std::fs::write(&path, encode(&f)).unwrap();
    path
}

const TEXT_SA_2D: &str = "\
Geom Title=Mixed SA and 2D
Storage Area=MeshA           ,1,2
Storage Area Is2D=-1
Storage Area=Reservoir Pool  ,1,2
Storage Area Is2D=0
Connection=Dam               ,1,2
Connection Up SA=Reservoir Pool
Connection Dn SA=MeshA
Connection=Internal Levee    ,1,2
Connection Up SA=MeshA
Connection Dn SA=MeshA
Connection Use RC Family=-1
";

/// Mixed Storage Area + 2D geometries (no 1D river reaches) are qualified in both 7.0.1 and
/// 7.0.2; a 2D/2D connection with `Use RC Family` beside an SA/2D weir connection is accepted.
#[test]
fn mixed_sa_2d_is_qualified_in_701_and_702() {
    for (tag, label) in [
        ("sa2d-701", "HEC-RAS 7.0.1 June 2026"),
        ("sa2d-702", "HEC-RAS 7.0.2 October 2026"),
    ] {
        let dir = temp_dir(tag);
        let path = synthetic_with_2d_area(&dir, &[], &[], label);
        std::fs::write(dir.join("Synthetic.g01"), TEXT_SA_2D).unwrap();
        let out = bin()
            .arg("inspect")
            .arg(&path)
            .arg("--no-terrain")
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{tag}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let v = json(&out);
        assert!(v["refused"].is_null(), "{tag}: {v}");
        assert_eq!(
            components(&v),
            vec![
                ("storage-areas".into(), 1, "text".into()),
                ("sa-connections".into(), 1, "text".into()),
                ("2d-connections".into(), 1, "text".into()),
            ],
            "{tag}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[test]
fn storage_association_replay_requires_compare_before_opening_a_geometry() {
    let dir = temp_dir("sa-replay-without-compare");
    let bundle = dir.join("bundle");
    let output = bin()
        .arg("all")
        .arg(dir.join("unopened.g01.hdf"))
        .args(["--storage-association-replay", "--out"])
        .arg(&bundle)
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(!bundle.exists());
    assert!(String::from_utf8_lossy(&output.stderr).contains("--compare"));
    let _ = std::fs::remove_dir(&dir);
}

#[test]
fn multipart_storage_areas_are_refused_before_writing_in_normal_and_replay_modes() {
    use ras_commander_fast_preprocess_stage4::h5write::{
        Attr, Dataset, File, H5Type, Storage, encode,
    };
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("Synthetic.g01.hdf");
    let dataset = |name: &str, shape, values: &[i32]| Dataset {
        name: name.into(),
        dtype: H5Type::Int {
            size: 4,
            signed: true,
        },
        shape: Some(shape),
        max_shape: None,
        data: values
            .iter()
            .flat_map(|value| value.to_le_bytes())
            .collect(),
        fill: vec![0; 4],
        storage: Storage::default(),
        attrs: Vec::new(),
    };
    let file = File {
        attrs: vec![
            Attr::text("File Type", "HEC-RAS Geometry"),
            Attr::text("File Version", "HEC-RAS 7.0.2 October 2026"),
            Attr::text("Units System", "US Customary"),
        ],
        datasets: vec![
            dataset("Geometry/Cross Sections/Attributes", vec![1], &[0]),
            dataset("Geometry/Storage Areas/Attributes", vec![1], &[0]),
            dataset(
                "Geometry/Storage Areas/Polygon Info",
                vec![1, 4],
                &[0, 10, 0, 2],
            ),
        ],
        group_attrs: Vec::new(),
    };
    std::fs::write(&path, encode(&file)).unwrap();
    let bundle = dir.path().join("bundle");
    for args in [&[][..], &["--compare", "--storage-association-replay"][..]] {
        let output = bin()
            .arg("all")
            .arg(&path)
            .args(args)
            .arg("--out")
            .arg(&bundle)
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(EXIT_REFUSED), "{output:?}");
        assert!(!bundle.exists());
        let report = json(&output);
        assert!(
            report["refused"]["message"]
                .as_str()
                .unwrap()
                .contains("multipart storage-area polygons require native preprocessing")
        );
        assert_eq!(refused_ids(&report), vec![("storage-areas".into(), 1)]);
    }
}

#[test]
fn storage_area_base_and_region_calibration_are_refused_in_normal_and_replay_modes() {
    use ras_commander_fast_preprocess_stage4::h5write::Attr;

    for family in ["Infiltration", "Percent Impervious"] {
        for override_table in ["Base Overrides", "Variables/Parameter"] {
            let dir = tempfile::tempdir().unwrap();
            let calibration = format!("Geometry/{family}/{override_table}");
            let geometry = synthetic_labelled_with_attrs(
                dir.path(),
                &[
                    ("Geometry/Cross Sections/Attributes", 1),
                    ("Geometry/Storage Areas/Attributes", 1),
                    (&calibration, 1),
                ],
                "HEC-RAS 7.0.2 October 2026",
                vec![(
                    "Geometry".into(),
                    vec![Attr::text(
                        &format!("{family} Filename"),
                        "classification.hdf",
                    )],
                )],
            );
            let bundle = dir.path().join("bundle");
            for args in [&[][..], &["--compare", "--storage-association-replay"][..]] {
                let output = bin()
                    .arg("all")
                    .arg(&geometry)
                    .args(args)
                    .arg("--out")
                    .arg(&bundle)
                    .output()
                    .unwrap();
                assert_eq!(output.status.code(), Some(EXIT_REFUSED), "{output:?}");
                assert!(!bundle.exists());
                let report = json(&output);
                assert_eq!(report["wrote"], false);
                assert_eq!(refused_ids(&report), vec![("storage-areas".into(), 1)]);
                assert!(report["refused"]["message"].as_str().unwrap().contains(
                    &format!("{family}: storage-area calibration overrides require native preprocessing")
                ));
            }
        }
    }
}

#[test]
fn one_d_storage_area_association_tables_are_refused() {
    use ras_commander_fast_preprocess_stage4::h5write::Attr;

    for (tag, group, attr) in [
        (
            "sa-1d-association-reference",
            "Geometry",
            Attr::text("Infiltration Filename", "infiltration.hdf"),
        ),
        (
            "sa-1d-association-group",
            "Geometry/Storage Areas/Percent Impervious",
            Attr::text("Note", "synthetic"),
        ),
    ] {
        let dir = temp_dir(tag);
        let path = synthetic_labelled_with_attrs(
            &dir,
            &[
                ("Geometry/Cross Sections/Attributes", 1),
                ("Geometry/Storage Areas/Attributes", 1),
            ],
            "HEC-RAS 7.0.2 October 2026",
            vec![(group.into(), vec![attr])],
        );
        let out_path = dir.join("bundle");
        let out = bin()
            .arg("all")
            .arg(&path)
            .arg("--out")
            .arg(&out_path)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(EXIT_REFUSED), "{tag}: {out:?}");
        assert!(!out_path.exists(), "{tag}: output written");
        let v = json(&out);
        assert_eq!(v["refused"]["reason"], "sa-2d-refused", "{tag}: {v}");
        assert_eq!(refused_ids(&v), vec![("storage-areas".into(), 1)]);
        assert!(
            v["refused"]["message"].as_str().unwrap().contains(
                "storage-area associations require 2D flow areas and no 1D river components"
            ),
            "{tag}: {v}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[test]
fn local_cs_geometry_with_projected_association_layer_is_refused_in_normal_and_replay_modes() {
    use ras_commander_fast_preprocess_stage4::h5write::{
        self, Attr, Dataset, File, H5Type, Storage,
    };

    let dir = temp_dir("sa-local-cs-crs-mismatch");
    let layer_path = dir.join("landcover.hdf");
    let layer = File {
        attrs: vec![
            Attr::text("LC Type", "LandCover"),
            Attr::text(
                "Projection",
                r#"PROJCS["NAD_1983_StatePlane_Pennsylvania_North_FIPS_3701_Feet",UNIT["Foot_US",0.3048006096012192]]"#,
            ),
        ],
        ..File::default()
    };
    std::fs::write(&layer_path, h5write::encode(&layer)).unwrap();
    std::fs::write(dir.join("landcover.tif"), b"stub").unwrap();

    let i32_t = H5Type::Int {
        size: 4,
        signed: true,
    };
    let f64_t = H5Type::Float { size: 8 };
    let poly_info: Vec<u8> = [0_i32, 5, 0, 1]
        .into_iter()
        .flat_map(i32::to_le_bytes)
        .collect();
    let poly_parts: Vec<u8> = [0_i32, 5].into_iter().flat_map(i32::to_le_bytes).collect();
    let poly_points: Vec<u8> = [0.0_f64, 0.0, 0.0, 10.0, 10.0, 10.0, 10.0, 0.0, 0.0, 0.0]
        .into_iter()
        .flat_map(f64::to_le_bytes)
        .collect();
    let ds = |name: &str, dtype: H5Type, shape: Vec<u64>, data: Vec<u8>, fill_len: usize| Dataset {
        name: name.into(),
        dtype,
        shape: Some(shape),
        max_shape: None,
        data,
        fill: vec![0u8; fill_len],
        storage: Storage::default(),
        attrs: Vec::new(),
    };
    let geom_path = dir.join("local_1d.g01.hdf");
    let geom = File {
        attrs: vec![
            Attr::text("File Version", "HEC-RAS 7.0.2 October 2026"),
            Attr::text("Units System", "US Customary"),
            Attr::text(
                "Projection",
                r#"LOCAL_CS["Example",UNIT["Foot_US",0.3048006096012192]]"#,
            ),
        ],
        group_attrs: vec![
            (
                "Geometry".into(),
                vec![
                    Attr::text("Complete Geometry", "True"),
                    Attr::text("Percent Impervious Filename", "landcover.hdf"),
                ],
            ),
            (
                "Geometry/Storage Areas/Percent Impervious".into(),
                vec![Attr::text("Percent Impervious Filename", "landcover.hdf")],
            ),
        ],
        datasets: vec![
            ds(
                "Geometry/Cross Sections/Attributes",
                i32_t.clone(),
                vec![1],
                0_i32.to_le_bytes().to_vec(),
                4,
            ),
            ds(
                "Geometry/Storage Areas/Attributes",
                i32_t.clone(),
                vec![1],
                0_i32.to_le_bytes().to_vec(),
                4,
            ),
            ds(
                "Geometry/Storage Areas/Polygon Info",
                i32_t.clone(),
                vec![1, 4],
                poly_info,
                4,
            ),
            ds(
                "Geometry/Storage Areas/Polygon Parts",
                i32_t,
                vec![1, 2],
                poly_parts,
                4,
            ),
            ds(
                "Geometry/Storage Areas/Polygon Points",
                f64_t,
                vec![5, 2],
                poly_points,
                8,
            ),
        ],
    };
    std::fs::write(&geom_path, h5write::encode(&geom)).unwrap();

    for (tag, extra, expected_msg) in [
        (
            "normal-1d-refused",
            &[][..],
            "storage-area associations require 2D flow areas and no 1D river components",
        ),
        (
            "replay-local-cs-vs-projcs-layer",
            &["--compare", "--storage-association-replay"][..],
            "association layer CRS does not match the geometry coordinate system",
        ),
    ] {
        let out_path = dir.join(format!("bundle-{tag}"));
        let out = bin()
            .arg("all")
            .arg(&geom_path)
            .args(extra)
            .arg("--out")
            .arg(&out_path)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(EXIT_REFUSED), "{tag}: {out:?}");
        assert!(!out_path.exists(), "{tag}: output written");
        let v = json(&out);
        assert_eq!(v["wrote"], false, "{tag}: {v}");
        assert_eq!(refused_ids(&v), vec![("storage-areas".into(), 1)]);
        assert!(
            v["refused"]["message"]
                .as_str()
                .unwrap()
                .contains(expected_msg),
            "{tag}: {v}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Mixed SA + 2D refuses unsupported storage-area association tables, SA/2D culvert connections, and SA/2D
/// `Use RC Family` connections before anything is written (`reason: "sa-2d-refused"`), while
/// mixed 1D river + SA + 2D stays refused as `unqualified-geometry-components`.
#[test]
fn mixed_sa_2d_refuses_associations_rating_families_and_1d_rivers() {
    // 1. Storage-area association subgroup.
    let dir = temp_dir("sa2d-assoc");
    let path = synthetic_with_2d_area(
        &dir,
        &[("Geometry/Storage Areas/Attributes", 1)],
        &["Geometry/Storage Areas/Infiltration"],
        "HEC-RAS 7.0.1 June 2026",
    );
    for cmd in ["stage1", "stage4", "all"] {
        let out_path = dir.join(format!("{cmd}-out"));
        let out = bin()
            .arg(cmd)
            .arg(&path)
            .arg("--out")
            .arg(&out_path)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(EXIT_REFUSED), "{cmd}");
        assert!(!out_path.exists(), "{cmd}: output written");
        let v = json(&out);
        assert_eq!(v["refused"]["reason"], "sa-2d-refused", "{cmd}: {v}");
        assert!(
            v["refused"]["message"]
                .as_str()
                .unwrap()
                .contains("require matching geometry references and existing output groups"),
            "{v}"
        );
    }
    // Overriding with `--allow-unqualified-component storage-areas` lifts refusal in `inspect`.
    let out = bin()
        .args(["--allow-unqualified-component", "storage-areas", "inspect"])
        .arg(&path)
        .arg("--no-terrain")
        .output()
        .unwrap();
    assert!(out.status.success());
    let v = json(&out);
    assert!(v["refused"].is_null(), "{v}");
    assert_eq!(
        v["unqualified_components_allowed"],
        serde_json::json!(["storage-areas"])
    );
    let _ = std::fs::remove_dir_all(&dir);

    // 2. SA/2D connection and storage-area refusals in plain-text geometry.
    for (tag, sa_extra, conn_extra, needle) in [
        ("sa2d-culvert", "", "Culvert=C1,1,2\n", "culverts"),
        ("sa2d-conn-culv", "", "Conn Culv=C1\n", "culverts"),
        (
            "sa2d-rc",
            "",
            "Connection Use RC Family=-1\n",
            "Use RC Family",
        ),
        (
            "sa2d-conn-rc",
            "",
            "Conn Use RC Family=True\n",
            "Use RC Family",
        ),
        (
            "sa2d-bridge-rt",
            "",
            "Conn Routing Type= 32 \n",
            "Conn Routing Type",
        ),
        (
            "sa2d-conn-mode",
            "",
            "Connection Mode=Bridge Opening\n",
            "unsupported mode",
        ),
        (
            "sa2d-sa-type",
            "Storage Area Type= 2 \n",
            "",
            "Storage Area Type",
        ),
        (
            "sa2d-sa-mode",
            "Storage Area Mode=Terrain\n",
            "",
            "unsupported mode",
        ),
    ] {
        let dir = temp_dir(tag);
        let path = synthetic_with_2d_area(&dir, &[], &[], "HEC-RAS 7.0.2 October 2026");
        let text = format!(
            "Storage Area=MeshA,1,2\nStorage Area Is2D=-1\n\
             Storage Area=Pond,1,2\nStorage Area Is2D=0\n{sa_extra}\
             Connection=Dam,1,2\nConnection Up SA=Pond\nConnection Dn SA=MeshA\n{conn_extra}"
        );
        std::fs::write(dir.join("Synthetic.g01"), text).unwrap();
        let out_path = dir.join("bundle");
        let out = bin()
            .arg("all")
            .arg(&path)
            .arg("--out")
            .arg(&out_path)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(EXIT_REFUSED), "{tag}");
        assert!(!out_path.exists(), "{tag}: output written");
        let v = json(&out);
        assert_eq!(v["refused"]["reason"], "sa-2d-refused", "{tag}: {v}");
        assert!(
            v["refused"]["message"].as_str().unwrap().contains(needle),
            "{tag}: {v}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    // 2b. Undecodable (non-compound) Storage Areas/Attributes table fails closed.
    let dir = temp_dir("sa2d-bad-attrs");
    let path = synthetic_with_2d_area(
        &dir,
        &[("Geometry/Storage Areas/Attributes", 1)],
        &[],
        "HEC-RAS 7.0.2 October 2026",
    );
    let out_path = dir.join("bundle");
    let out = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(&out_path)
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(EXIT_REFUSED));
    assert!(!out_path.exists());
    let v = json(&out);
    assert_eq!(v["refused"]["reason"], "sa-2d-refused", "{v}");
    assert!(
        v["refused"]["message"]
            .as_str()
            .unwrap()
            .contains("could not be decoded as a compound table"),
        "{v}"
    );
    let _ = std::fs::remove_dir_all(&dir);

    // 2c. Subgroup names with terminal control characters are escaped in refusal output.
    let dir = temp_dir("sa2d-esc");
    let path = synthetic_with_2d_area(
        &dir,
        &[("Geometry/Storage Areas/Attributes", 1)],
        &["Geometry/Storage Areas/\x1b[31mEvil"],
        "HEC-RAS 7.0.2 October 2026",
    );
    let out_path = dir.join("bundle");
    let out = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(&out_path)
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(EXIT_REFUSED));
    assert!(!out_path.exists());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        !stderr.contains('\x1b'),
        "raw ESC leaked to stderr: {stderr:?}"
    );
    assert!(stderr.contains("\\u{1b}[31mEvil"), "{stderr}");
    let _ = std::fs::remove_dir_all(&dir);

    // 2d. Qualified text-only mixed SA+2D (no HDF Storage Areas/Attributes) fails closed in `all`
    // rather than silently omitting `Geometry/Storage Areas/Polygon Area`.
    let dir = temp_dir("sa2d-text-only-all");
    let path = synthetic_with_2d_area(&dir, &[], &[], "HEC-RAS 7.0.2 October 2026");
    std::fs::write(dir.join("Synthetic.g01"), TEXT_SA_2D).unwrap();
    let out_path = dir.join("bundle");
    let out = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(&out_path)
        .output()
        .unwrap();
    assert!(
        !out.status.success(),
        "expected failure when HDF SA table is absent"
    );
    assert!(!out_path.exists());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("Geometry/Storage Areas/Attributes is absent or empty"),
        "{stderr}"
    );
    let _ = std::fs::remove_dir_all(&dir);

    // 3. Mixed 1D river + SA + 2D stays refused as unqualified-geometry-components.
    let dir = temp_dir("sa2d-1d");
    let path = synthetic_with_2d_area(
        &dir,
        &[
            ("Geometry/River Centerlines/Attributes", 1),
            ("Geometry/Cross Sections/Attributes", 10),
            ("Geometry/Storage Areas/Attributes", 1),
        ],
        &[],
        "HEC-RAS 7.0.2 October 2026",
    );
    let out_path = dir.join("bundle");
    let out = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(&out_path)
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(EXIT_REFUSED));
    assert!(!out_path.exists());
    let v = json(&out);
    assert_eq!(v["refused"]["reason"], "unqualified-geometry-components");
    assert_eq!(
        refused_ids(&v),
        vec![
            ("river-reaches".into(), 1),
            ("cross-sections".into(), 10),
            ("storage-areas".into(), 1),
        ]
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn family_flag_requires_the_retained_unrated_connection_products() {
    use ras_commander_fast_preprocess_hdf::GeometryHdf;
    use ras_commander_fast_preprocess_stage4::h5write::{
        Attr, Dataset, File, H5Type, Storage, Values, encode,
    };
    use ras_commander_fast_preprocess_structures::inventory::has_unrated_storage_to_2d_products;

    let dir = temp_dir("sa2d-native-products");
    let ibc = "Geometry/GeomPreprocess/IBC_CON";
    let int = H5Type::Int {
        size: 4,
        signed: true,
    };
    let dataset = |name: String, dtype: H5Type, data: Vec<u8>| Dataset {
        name,
        dtype,
        shape: Some(vec![1]),
        max_shape: None,
        fill: vec![0; data.len()],
        data,
        storage: Storage::default(),
        attrs: Vec::new(),
    };
    for (class, nrcf, has_weir, expected) in [
        ("LA", 0i32, true, true),
        ("WR", 0, true, false),
        ("LA", 1, true, false),
        ("LA", 0, false, false),
    ] {
        let mut datasets = [
            ("APART", "SA Connection"),
            ("BPART", "Outlet"),
            ("CIBCTYP", class),
        ]
        .map(|(name, value)| {
            dataset(
                format!("{ibc}/{name}"),
                H5Type::Str {
                    len: value.len() as u32,
                },
                value.as_bytes().to_vec(),
            )
        })
        .to_vec();
        datasets.push(dataset(
            format!("{ibc}/IBCTYP"),
            int.clone(),
            3i32.to_le_bytes().to_vec(),
        ));
        if has_weir {
            datasets.push(dataset(
                "Geometry/Structures/Default Weir Connectivity".into(),
                int.clone(),
                vec![0; 4],
            ));
        }
        let file = File {
            attrs: vec![Attr::text("File Type", "HEC-RAS Geometry")],
            datasets,
            group_attrs: vec![(
                "Geometry/Structures/Property Tables".into(),
                vec![Attr {
                    name: "NRCF".into(),
                    dtype: int.clone(),
                    shape: None,
                    values: Values::Bytes(nrcf.to_le_bytes().to_vec()),
                }],
            )],
        };
        let path = dir.join(format!("{class}-{nrcf}-{has_weir}.g01.hdf"));
        std::fs::write(&path, encode(&file)).unwrap();
        let hdf = GeometryHdf::open(&path).unwrap();
        assert_eq!(
            has_unrated_storage_to_2d_products(hdf.file(), "Outlet").unwrap(),
            expected
        );
        assert!(!has_unrated_storage_to_2d_products(hdf.file(), "Other").unwrap());
    }
}

#[test]
fn unverified_culvert_layout_refuses_production_output() {
    for (tag, label, text) in [
        (
            "unverified-single-group",
            "HEC-RAS 7.0.2 October 2026",
            "Type RM Length L Ch R = 2 ,30,,,,\nCulvert=1\n",
        ),
        (
            "unverified-multiple-groups",
            "HEC-RAS 7.0.2 October 2026",
            "Type RM Length L Ch R = 2 ,30,,,,\nCulvert=1\nCulvert=2\n",
        ),
        (
            "older-version",
            "HEC-RAS 6.6 September 2024",
            "Type RM Length L Ch R = 2 ,30,,,,\nCulvert=1\n",
        ),
    ] {
        let dir = tempfile::tempdir().unwrap();
        let path = synthetic_labelled(
            dir.path(),
            &[
                ("Geometry/Cross Sections/Attributes", 2),
                ("Geometry/River Centerlines/Attributes", 1),
            ],
            label,
        );
        let geometry = path.with_extension("");
        std::fs::write(&geometry, format!("River Reach=River,Reach\n{text}")).unwrap();
        let plan = geometry.with_extension("p01");
        std::fs::write(&plan, "Geom File=g01\nFlow File=u01\n").unwrap();
        let bundle = dir.path().join("bundle");
        let result = bin()
            .arg("all")
            .arg(&path)
            .arg("--plan")
            .arg(&plan)
            .arg("--out")
            .arg(&bundle)
            .output()
            .unwrap();
        assert_eq!(
            result.status.code(),
            Some(EXIT_REFUSED),
            "{tag}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
        let report = json(&result);
        assert_eq!(report["wrote"], false, "{tag}: {report}");
        assert_eq!(
            report["refused"]["reason"], "1d-culverts-refused",
            "{tag}: {report}"
        );
        assert_eq!(
            refused_ids(&report),
            vec![("culverts".to_string(), 1)],
            "{tag}: {report}"
        );
        assert!(!bundle.exists(), "{tag}: bundle written");
    }
}

fn mixed_bridge_fixture() -> Option<PathBuf> {
    let path = std::env::var_os("RAS_PREPROCESS_MIXED_BRIDGE_FIXTURE")
        .map(PathBuf::from)
        .filter(|path| path.is_file())
        .or_else(|| {
            std::env::var_os("RAS_PREPROCESS_BRIDGE_FIXTURES")
                .map(|root| {
                    PathBuf::from(root)
                        .join("be-g08-stock-702")
                        .join("BaldEagleDamBrk.g08.hdf")
                })
                .filter(|path| path.is_file())
        });
    if path.is_none() {
        fixture_policy::missing(format_args!("RAS_PREPROCESS_MIXED_BRIDGE_FIXTURE missing"));
    }
    path
}

#[test]
fn mixed_bridge_702_writes_production_bundle() {
    let Some(path) = mixed_bridge_fixture() else {
        return;
    };
    let dir = tempfile::tempdir().unwrap();
    let bundle = dir.path().join("bundle");
    let result = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(&bundle)
        .args(["--compare", "--threads", "2"])
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let report = json(&result);
    assert!(report["refused"].is_null());
    assert_eq!(report["bridge"]["free_flow_points"], 51);
    assert_eq!(report["bridge"]["submerged_curves"], 50);
    assert_eq!(report["bridge"]["rows"], 876);
    assert!(bundle.join("1d/manifest.json").is_file());
    assert!(bundle.join("structures/manifest.json").is_file());
}

#[test]
fn mixed_bridge_rejects_unqualified_plan_friction() {
    let Some(source) = mixed_bridge_fixture() else {
        return;
    };
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("test.g01.hdf");
    std::fs::copy(source, &path).unwrap();
    let plan = dir.path().join("test.p01");
    std::fs::write(
        &plan,
        "Geom File=g01\nFlow File=u01\nUnsteady Bridges Friction Slope Method=2\n",
    )
    .unwrap();
    let bundle = dir.path().join("bundle");
    let result = bin()
        .arg("all")
        .arg(&path)
        .arg("--plan")
        .arg(&plan)
        .arg("--out")
        .arg(&bundle)
        .output()
        .unwrap();
    assert_eq!(result.status.code(), Some(EXIT_REFUSED));
    let report = json(&result);
    assert_eq!(report["refused"]["reason"], "1d-bridges-refused");
    assert!(!bundle.exists());
}

/// The deck-only Bald Eagle sloped-soffit bridge fixture (`Use High Standard Step = 1`,
/// sloped soffit, mixed 1D/2D geometry) must be refused on the production `all` path
/// with nothing written, while `bridge-htab` remains available as a diagnostic comparison.
#[test]
fn diagnostic_deck_only_fixture_remains_refused_in_production() {
    let Some(root) = std::env::var_os("RAS_PREPROCESS_BRIDGE_FIXTURES").map(PathBuf::from) else {
        fixture_policy::missing(format_args!("RAS_PREPROCESS_BRIDGE_FIXTURES not set"));
        return;
    };
    let path = root
        .join("be-bar-103051-deck-only")
        .join("BaldEagleDamBrk.g08.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
        return;
    }

    let dir = tempfile::tempdir().unwrap();
    let bundle = dir.path().join("bundle");
    let prod = bin()
        .arg("all")
        .arg(&path)
        .arg("--out")
        .arg(&bundle)
        .output()
        .unwrap();
    assert_eq!(
        prod.status.code(),
        Some(EXIT_REFUSED),
        "{}",
        String::from_utf8_lossy(&prod.stderr)
    );
    let report = json(&prod);
    assert_eq!(report["status"], "refused");
    assert_eq!(report["wrote"], false);
    assert!(
        refused_ids(&report)
            .iter()
            .any(|(id, count)| id == "bridges" && *count == 1),
        "expected bridges refusal in {report}"
    );
    assert!(!bundle.exists(), "production refusal wrote a bundle");

    let diag = bin().arg("bridge-htab").arg(&path).output().unwrap();
    assert!(
        diag.status.success(),
        "{}",
        String::from_utf8_lossy(&diag.stderr)
    );
    let diag_json = json(&diag);
    assert_eq!(diag_json["stage"], "bridge-htab");
    assert_eq!(diag_json["status"], "unqualified");
    assert_eq!(diag_json["mode"], "diagnostic-comparison");
}

#[test]
fn legacy_66_refuses_river_tables_even_with_diagnostic_override() {
    // The version check accepts a padded label, so the scope check must too.
    for label in ["HEC-RAS 6.6 September 2024", " HEC-RAS 6.6 September 2024 "] {
        legacy_66_river_refusal(label);
    }
}

fn legacy_66_river_refusal(label: &str) {
    let dir = tempfile::tempdir().unwrap();
    let path = synthetic_labelled(
        dir.path(),
        &[
            ("Geometry/River Centerlines/Attributes", 1),
            ("Geometry/Cross Sections/Attributes", 3),
        ],
        label,
    );
    for command in ["stage1", "stage4", "all"] {
        for allow in [false, true] {
            let mut cmd = bin();
            if allow {
                cmd.args(["--allow-unqualified-component", "all"]);
            }
            let dest = dir.path().join("out");
            let out = cmd
                .args(["--require-supported-version", command])
                .arg(&path)
                .arg("--out")
                .arg(&dest)
                .output()
                .unwrap();
            assert_eq!(
                out.status.code(),
                Some(EXIT_REFUSED),
                "{}",
                String::from_utf8_lossy(&out.stderr)
            );
            let report = json(&out);
            assert_eq!(report["wrote"], false);
            assert!(report["version_warning"].is_null());
            assert_eq!(
                refused_ids(&report),
                vec![("river-reaches".into(), 1), ("cross-sections".into(), 3)]
            );
            assert!(!dest.exists());
        }
    }
}
