//! Terrain modifications (workstreams K, L, O, V, W): native HEC-RAS 7.0.1 and 7.0.2 oracles on
//! controlled cases.
//!
//! Fixtures: `RAS_PREPROCESS_TERRAIN_MODS_FIXTURES` (default a local work folder),
//! copies of the workstream K cases with their native Mapper oracles (`*.oracle.hdf`) and a
//! `MANIFEST.txt` of hashes. The modifications were written with RAS Commander's
//! `RasTerrainModWriter`.
//! - `i_multi2`: Muncie g02 with constant polygons (SetValue, SetIfHigher, SetIfLower), ellipses
//!   (all three types, one circle), straight channels and levees (clamped and scaled profiles),
//!   and overlapping layers, every feature strictly inside one cell.
//! - `be_multi`: Bald Eagle g09 (two sources, stitch TIN) with seven features inside cells,
//!   one in a stitch-TIN cell.
//! - `p1`: a polygon that crosses faces (Stage 1 obstruction, workstream L).
//! - `i_chan`: a bent channel (ribbon TIN, workstream L).
//!
//! The tests skip when the fixtures are absent.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;
use std::process::Command;

/// The Muncie g02 base of the K, L, O, V and W cases is a mixed 1D/2D model (a 1D reach with
/// lateral structures to the 2D area), which the scope check refuses. These cases validate the
/// 2D tables only, so they allow those components explicitly (validation only).
const MUNCIE_1D: &str = "river-reaches,cross-sections,lateral-structures";

fn bin() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"));
    c.args(["--allow-unqualified-component", MUNCIE_1D]);
    c
}

fn oracle(case: &str) -> Option<PathBuf> {
    let root = PathBuf::from(
        std::env::var("RAS_PREPROCESS_TERRAIN_MODS_FIXTURES")
            .unwrap_or_else(|_| r"<fixture root: set the environment variable>".into()),
    );
    let src = root.join(case).join("src");
    let found = std::fs::read_dir(&src)
        .into_iter()
        .flatten()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .find(|p| p.to_string_lossy().ends_with(".oracle.hdf"));
    if found.is_none() {
        fixture_policy::missing(format_args!("{case} not found under {}", root.display()));
    }
    found
}

fn assert_all_bitwise(case: &str, threads: &str) {
    let Some(path) = oracle(case) else { return };
    let out = bin()
        .arg("all")
        .arg(&path)
        .args(["--compare", "--threads", threads])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{case}: {}",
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
            "{case} stage 1: {}",
            p["stage1"]
        );
        assert_eq!(
            p["stage1"]["facepoints_elevation_bitwise"], p["stage1"]["facepoints_elevation_total"],
            "{case} face points"
        );
        assert_eq!(
            p["stage2_cell_n"]["bitwise"].as_u64(),
            Some(cells),
            "{case} stage 2: {}",
            p["stage2_cell_n"]
        );
        assert_eq!(
            p["stage3"]["faces_bitwise"].as_u64(),
            Some(faces),
            "{case} stage 3: {}",
            p["stage3"]
        );
        assert_eq!(
            p["stage4"]["volume_all"]["bitwise_cells"].as_u64(),
            Some(cells),
            "{case} stage 4: {}",
            p["stage4"]
        );
        assert_eq!(
            p["stage4"]["minimum_elevation_all"]["bitwise"].as_u64(),
            Some(cells),
            "{case} stage 4 minima"
        );
        assert_eq!(p["stage4"]["surface_area"]["bitwise"].as_u64(), Some(cells));
    }
}

#[test]
fn supported_modifications_muncie_bitwise() {
    assert_all_bitwise("i_multi2", "1");
    assert_all_bitwise("i_multi2", "4");
}

#[test]
fn supported_modifications_bald_eagle_bitwise() {
    assert_all_bitwise("be_multi", "4");
}

#[test]
fn polygon_crossing_faces_bitwise() {
    assert_all_bitwise("p1", "4");
}

#[test]
fn bent_ground_line_bitwise() {
    assert_all_bitwise("i_chan", "4");
}

// ---------------------------------------------------------------------------------------------
// Workstream L: modifications crossing faces. Fixtures `RAS_PREPROCESS_TERRAIN_MODS_L_FIXTURES`
// (default a local work folder, with a `MANIFEST.txt` of hashes): native
// 7.0.1 oracles of controlled Muncie g02 cases:
// - `l1bt`: every polygon, ellipse and ground-line form crossing faces, face profile tolerance 0;
// - `l3t`: ground-line layers mixing unnamed, lone-named and joined (system) features;
//   (both are affected by the 7.0.1 ground-line system defect: their bitwise tests use the
//   native 7.0.2 oracles of workstream V below);
// - `p7t`: a slope-2 parallelogram (the Clipper buffer of the polygon footprint);
// - `t_safb_r0t`, `t_ug_r0t`, `t_ve_r0t`: Scott AFB, Upper Guadalupe and regional-watershed
//   Vermilion layers transplanted onto Muncie (tolerance 0); `t_elc`: regional-watershed ELC
//   layers (default tolerance).

fn oracle_l(case: &str) -> Option<PathBuf> {
    oracle_in(
        "RAS_PREPROCESS_TERRAIN_MODS_L_FIXTURES",
        r"<fixture root: set the environment variable>",
        case,
    )
}

fn oracle_in(var: &str, default: &str, case: &str) -> Option<PathBuf> {
    let root = PathBuf::from(std::env::var(var).unwrap_or_else(|_| default.into()));
    let p = root
        .join(fixture_policy::stored_path(case))
        .join("src")
        .join("Muncie.g02.oracle.hdf");
    if !p.exists() {
        fixture_policy::missing(format_args!("{case} not found under {}", root.display()));
        return None;
    }
    Some(p)
}

fn assert_l_bitwise(case: &str, threads: &str) {
    let Some(path) = oracle_l(case) else { return };
    assert_path_bitwise(case, &path, threads);
}

fn assert_path_bitwise(case: &str, path: &std::path::Path, threads: &str) {
    let (v, _) = run_compare(case, path, threads);
    for a in v["areas"].as_array().unwrap() {
        let p = &a["parity"];
        let faces = a["faces"].as_u64().unwrap();
        let cells = a["cells"].as_u64().unwrap();
        assert_eq!(
            p["stage1"]["bitwise_faces_all"].as_u64(),
            Some(faces),
            "{case} stage 1: {}",
            p["stage1"]
        );
        assert_eq!(
            p["stage3"]["faces_bitwise"].as_u64(),
            Some(faces),
            "{case} stage 3"
        );
        assert_eq!(
            p["stage4"]["volume_all"]["bitwise_cells"].as_u64(),
            Some(cells),
            "{case} stage 4"
        );
        assert_eq!(
            p["stage4"]["minimum_elevation_all"]["bitwise"].as_u64(),
            Some(cells),
            "{case} minima"
        );
        assert_eq!(
            p["stage4"]["facepoints_elevation"]["bitwise"],
            p["stage4"]["facepoints_elevation"]["compared"]
        );
    }
}

#[test]
fn legacy_levee_without_companion_bitwise() {
    let Some(root) = std::env::var_os("RAS_PREPROCESS_LEVEE1_FIXTURE") else {
        fixture_policy::missing(format_args!("RAS_PREPROCESS_LEVEE1_FIXTURE is unset"));
        return;
    };
    let root = PathBuf::from(root);
    assert!(!root.join("Terrain/USGSTerrain.hdf.levee1.json").exists());
    let geometry = root.join("Example2DFloodway.g01.hdf");
    // Run the normal CLI path on a fresh native 7.0.2 geometry containing the
    // stored property tables. The authored terrain has no companion JSON.
    let (report, _) = run_compare("legacy Levee1", &geometry, "4");
    let area = &report["areas"][0];
    assert_eq!(area["stage1"]["obstructed_faces"].as_u64(), Some(18));
    let p = &area["parity"];
    assert_eq!(p["stage1"]["bitwise_faces_all"].as_u64(), Some(26_654));
    assert_eq!(p["stage2_cell_n"]["bitwise"].as_u64(), Some(13_093));
    assert_eq!(p["stage3"]["faces_bitwise"].as_u64(), Some(26_654));
    assert_eq!(
        p["stage4"]["volume_all"]["bitwise_cells"].as_u64(),
        Some(13_093)
    );
    assert_eq!(
        p["stage4"]["minimum_elevation_all"]["bitwise"].as_u64(),
        Some(13_093)
    );
    assert_eq!(
        p["stage4"]["facepoints_elevation"]["bitwise"].as_u64(),
        Some(14_378)
    );
}

/// `all --compare`; returns the report and stderr.
fn run_compare(case: &str, path: &std::path::Path, threads: &str) -> (serde_json::Value, String) {
    let out = bin()
        .arg("all")
        .arg(path)
        .args(["--compare", "--threads", threads, "--sort", "introsort"])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(out.status.success(), "{case}: {stderr}");
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!(
        v.get("target_ras_version").is_none() && v.get("ground_line_system_rule").is_none(),
        "{case}"
    );
    (v, stderr)
}

// Workstream V: the engine always follows HEC-RAS 7.0.2, which fixed the 7.0.1 defect "Line
// Terrain Modifications Not Applying Profile In Multiple Systems" (`docs/native-defects.md`
// V-1): every ground-line feature obstructs the face profiles, including those after the first
// multi-member `System Name` system that 7.0.1 skipped. The cases affected by the defect
// (`l1bt`, `l3t`) are therefore compared with native 7.0.2 oracles. Fixtures
// `RAS_PREPROCESS_TERRAIN_MODS_V_FIXTURES` (default a local work folder,
// with a `MANIFEST.txt` of hashes): workstream U's `q702-r1` recomputes.

fn oracle_v(case: &str) -> Option<PathBuf> {
    oracle_in(
        "RAS_PREPROCESS_TERRAIN_MODS_V_FIXTURES",
        r"<fixture root: set the environment variable>",
        case,
    )
}

fn assert_v_bitwise(case: &str, threads: &str) {
    let Some(path) = oracle_v(case) else { return };
    assert_path_bitwise(case, &path, threads);
}

#[test]
fn l_every_form_crossing_faces_bitwise() {
    assert_v_bitwise("l1bt", "1");
    assert_v_bitwise("l1bt", "8");
}

#[test]
fn l_ground_line_systems_bitwise() {
    assert_v_bitwise("l3t", "4");
}

/// Faces whose Stage 1 profile is not bitwise with the stored native one.
fn stage1_faces_differing(v: &serde_json::Value) -> u64 {
    v["areas"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| {
            a["faces"].as_u64().unwrap()
                - a["parity"]["stage1"]["bitwise_faces_all"].as_u64().unwrap()
        })
        .sum()
}

/// History: on the affected cases the engine differs from native 7.0.1 exactly by the faces
/// workstream U located, the faces the 7.0.1 defect left on the unmodified terrain.
#[test]
fn v_differs_from_native_701_by_the_defect_faces() {
    for (case, faces) in [("l3t", 206), ("l1bt", 22)] {
        let Some(p701) = oracle_l(case) else { continue };
        let (v, _) = run_compare(case, &p701, "4");
        assert_eq!(
            stage1_faces_differing(&v),
            faces,
            "{case}: engine against native 7.0.1"
        );
    }
}

const NOTICE_ID: &str = "hecras-7.0.1-groundline-system-name";
const NOTICE_URL: &str =
    "https://www.hec.usace.army.mil/confluence/rasdocs/rasrn/7.0.2/resolved-issues";

/// The notices of a report and the notice lines of its stderr.
fn notices(v: &serde_json::Value, stderr: &str) -> (Vec<serde_json::Value>, usize) {
    let n = v["notices"]
        .as_array()
        .expect("notices is always an array")
        .clone();
    (n, stderr.lines().filter(|l| l.contains("notice:")).count())
}

/// The notice fires on the cases where the 7.0.2 fix changes the result, naming the affected
/// ground-line layers, once on stderr and once in the report; `stage1` gives it too.
#[test]
fn v_notice_fires_on_affected_cases() {
    for (case, layers) in [("l1bt", &["Sys"][..]), ("l3t", &["P4", "P2", "P1"][..])] {
        let Some(path) = oracle_v(case) else { continue };
        let (v, stderr) = run_compare(case, &path, "4");
        let (n, lines) = notices(&v, &stderr);
        assert_eq!(n.len(), 1, "{case}: {}", v["notices"]);
        assert_eq!(n[0]["id"], NOTICE_ID);
        assert_eq!(n[0]["url"], NOTICE_URL);
        assert_eq!(n[0]["layers"], serde_json::json!(layers), "{case}");
        let m = n[0]["message"].as_str().unwrap();
        assert!(
            m.contains("Line Terrain Modifications Not Applying Profile In Multiple Systems")
                && m.contains(NOTICE_URL),
            "{m}"
        );
        assert_eq!(lines, 1, "{case}: {stderr}");
        let line = stderr.lines().find(|l| l.contains("notice:")).unwrap();
        assert!(
            layers.iter().all(|l| line.contains(l)) && line.contains(NOTICE_URL),
            "{line}"
        );

        let out = bin()
            .arg("stage1")
            .arg(&path)
            .arg("--compare")
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{case}: {stderr}");
        let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        let (n, lines) = notices(&v, &stderr);
        assert_eq!((n.len(), lines), (1, 1), "{case} stage1: {stderr}");
        assert_eq!(n[0]["layers"], serde_json::json!(layers), "{case} stage1");
    }
}

/// No notice on geometry whose ground lines have no multi-member `System Name` system.
#[test]
fn v_notice_absent_without_system_name_groups() {
    for c in ["p7t", "t_safb_r0t", "t_ug_r0t", "t_ve_r0t", "t_elc"] {
        let Some(path) = oracle_l(c) else { continue };
        let (v, stderr) = run_compare(c, &path, "8");
        assert_eq!(notices(&v, &stderr), (vec![], 0), "{c}: {stderr}");
    }
}

#[test]
fn l_polygon_buffer_bitwise() {
    assert_l_bitwise("p7t", "4");
}

#[test]
fn l_transplanted_real_layers_bitwise() {
    // The real models' layers have no `System Name` systems: the 7.0.2 fix changes nothing and
    // the native 7.0.1 oracles still hold.
    for c in ["t_safb_r0t", "t_ug_r0t", "t_ve_r0t", "t_elc"] {
        assert_l_bitwise(c, "8");
    }
}

// Workstream O: polygon layers of 48 or more polygons whose boxes overlap, drawn in spatial-index
// order. Fixtures `RAS_PREPROCESS_TERRAIN_MODS_O_FIXTURES` (default
// a local work folder, with a `MANIFEST.txt` of hashes): native 7.0.1 oracles
// of Muncie g02 (tolerance 0), with groups whose lower ID lies in a later bin than a higher one
// - `o_c2t`: 64 polygons, 1 x 2 bins;
// - `o_r2t`: 96 polygons, 2 x 1 bins (row 0 the top row);
// - `o_g4t2`: 160 polygons, 2 x 2 bins (row-major, not column-major).

#[test]
fn o_indexed_overlapping_polygons_bitwise() {
    for (c, t) in [
        ("o_c2t", "1"),
        ("o_c2t", "8"),
        ("o_r2t", "8"),
        ("o_g4t2", "8"),
    ] {
        let Some(p) = oracle_in(
            "RAS_PREPROCESS_TERRAIN_MODS_O_FIXTURES",
            r"<fixture root: set the environment variable>",
            c,
        ) else {
            continue;
        };
        assert_path_bitwise(c, &p, t);
    }
}

// ---------------------------------------------------------------------------------------------
// Workstream W: rotated non-circular ellipses crossing faces. HEC-RAS 7.0.1 and 7.0.2 rotate the
// face segment into the ellipse frame with GDI+'s round-toward-negative binary32 arithmetic and
// project the rotated-frame root onto the unrotated face (defect W-1, `docs/native-defects.md`,
// unfixed). The default copies it; `--correct-rotated-ellipse-crossings` uses the true crossings.
// Fixtures `RAS_PREPROCESS_TERRAIN_MODS_ELLIPSE_FIXTURES` (default
// a local work folder, `MANIFEST.txt` of hashes): native 7.0.2 recomputes
// of `w_rot`, `w_edge`, `w_multi` (scripts/ellipse_w) and of workstream L's `l1`, `l1t`.

const ELLIPSE_CASES: [&str; 5] = ["w_rot", "w_edge", "w_multi", "l1", "l1t"];
const CORRECTION_ID: &str = "hecras-rotated-ellipse-face-crossings";
const CORRECTION_FLAG: &str = "--correct-rotated-ellipse-crossings";

fn oracle_w(case: &str) -> Option<PathBuf> {
    oracle_in(
        "RAS_PREPROCESS_TERRAIN_MODS_ELLIPSE_FIXTURES",
        r"<fixture root: set the environment variable>",
        case,
    )
}

/// `all --compare` with extra arguments; returns the report and stderr.
fn run_all(case: &str, path: &std::path::Path, extra: &[&str]) -> (serde_json::Value, String) {
    let out = bin()
        .arg("all")
        .arg(path)
        .args(["--compare", "--threads", "4", "--sort", "introsort"])
        .args(extra)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(out.status.success(), "{case}: {stderr}");
    (serde_json::from_slice(&out.stdout).unwrap(), stderr)
}

#[test]
fn w_rotated_ellipses_native_bitwise() {
    for case in ELLIPSE_CASES {
        let Some(path) = oracle_w(case) else { continue };
        let (v, stderr) = run_all(case, &path, &[]);
        assert_eq!(v["corrections"], serde_json::json!([]), "{case}");
        assert!(!stderr.contains(CORRECTION_ID), "{case}: {stderr}");
        for a in v["areas"].as_array().unwrap() {
            let p = &a["parity"];
            let faces = a["faces"].as_u64().unwrap();
            let cells = a["cells"].as_u64().unwrap();
            assert_eq!(
                p["stage1"]["bitwise_faces_all"].as_u64(),
                Some(faces),
                "{case} stage 1: {}",
                p["stage1"]
            );
            assert_eq!(
                p["stage1"]["facepoints_elevation_bitwise"],
                p["stage1"]["facepoints_elevation_total"],
                "{case}"
            );
            assert_eq!(
                p["stage2_cell_n"]["bitwise"].as_u64(),
                Some(cells),
                "{case} stage 2"
            );
            assert_eq!(
                p["stage3"]["faces_bitwise"].as_u64(),
                Some(faces),
                "{case} stage 3"
            );
            assert_eq!(
                p["stage4"]["volume_all"]["bitwise_cells"].as_u64(),
                Some(cells),
                "{case} stage 4"
            );
            assert_eq!(
                p["stage4"]["minimum_elevation_all"]["bitwise"].as_u64(),
                Some(cells),
                "{case} minima"
            );
            assert_eq!(
                p["stage4"]["surface_area"]["bitwise"].as_u64(),
                Some(cells),
                "{case} areas"
            );
            assert_eq!(a["stage1"]["corrected_faces"].as_u64(), Some(0), "{case}");
        }
    }
}

/// Per case: faces whose contained intervals the correction changes, faces whose Stage 1
/// profile then differs from native 7.0.2 (an interval change can splice to the same profile:
/// l1 has one such face), and the layers listed.
#[test]
fn w_correction_flag_changes_and_records() {
    let expect: [(&str, u64, u64, &[&str]); 5] = [
        ("w_rot", 161, 161, &["ERot"]),
        ("w_edge", 118, 118, &["EEdge"]),
        ("w_multi", 120, 120, &["EBig", "EOver"]),
        ("l1", 37, 36, &["Ell"]),
        ("l1t", 37, 37, &["Ell"]),
    ];
    for (case, faces_changed, profiles_changed, layers) in expect {
        let Some(path) = oracle_w(case) else { continue };
        let (v, stderr) = run_all(case, &path, &[CORRECTION_FLAG]);
        let c = &v["corrections"];
        assert_eq!(c.as_array().unwrap().len(), 1, "{case}: {c}");
        assert_eq!(c[0]["id"], CORRECTION_ID);
        assert_eq!(c[0]["name"], "rotated-ellipse face crossings");
        assert_eq!(c[0]["layers"], serde_json::json!(layers), "{case}");
        assert_eq!(
            stderr.lines().filter(|l| l.contains(CORRECTION_ID)).count(),
            1,
            "{case}: {stderr}"
        );
        let a = &v["areas"][0];
        assert_eq!(
            a["stage1"]["corrected_faces"].as_u64(),
            Some(faces_changed),
            "{case}"
        );
        assert_eq!(stage1_faces_differing(&v), profiles_changed, "{case}");
    }
}

/// The flag on geometry without rotated ellipses changes nothing and records nothing.
#[test]
fn w_correction_flag_without_rotated_ellipses_is_native() {
    let Some(path) = oracle_v("l1bt") else { return };
    let (v, stderr) = run_all("l1bt", &path, &[CORRECTION_FLAG]);
    assert_eq!(v["corrections"], serde_json::json!([]));
    assert!(stderr.contains("changed nothing"), "{stderr}");
    assert_eq!(stage1_faces_differing(&v), 0);
}

/// `all --out` records `corrections` in `manifest.json`; `stage1 --out` marks the written HDF
/// with `ras-commander Corrections` only when a correction changed it.
#[test]
fn w_correction_recorded_in_manifest_and_hdf() {
    let Some(path) = oracle_w("w_rot") else {
        return;
    };
    let tmp = std::env::temp_dir().join(format!("ras-preprocess-w-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();
    for (flag, tag) in [(true, "on"), (false, "off")] {
        let bundle = tmp.join(format!("bundle-{tag}"));
        let mut cmd = bin();
        cmd.arg("all")
            .arg(&path)
            .args(["--threads", "4", "--out"])
            .arg(&bundle);
        if flag {
            cmd.arg(CORRECTION_FLAG);
        }
        let out = cmd.output().unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let m: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(bundle.join("manifest.json")).unwrap())
                .unwrap();
        if flag {
            assert_eq!(
                m["corrections"][0]["id"], CORRECTION_ID,
                "{}",
                m["corrections"]
            );
            assert_eq!(m["corrections"][0]["layers"], serde_json::json!(["ERot"]));
        } else {
            assert_eq!(m["corrections"], serde_json::json!([]));
        }

        let s1 = tmp.join(format!("s1-{tag}.hdf"));
        let mut cmd = bin();
        cmd.arg("stage1")
            .arg(&path)
            .args(["--threads", "4", "--out"])
            .arg(&s1);
        if flag {
            cmd.arg(CORRECTION_FLAG);
        }
        let out = cmd.output().unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        let root = ras_commander_fast_preprocess_hdf::GeometryHdf::open(&s1)
            .unwrap()
            .root_attributes()
            .unwrap();
        if flag {
            assert_eq!(v["corrections"][0]["id"], CORRECTION_ID);
            assert_eq!(
                root.ras_commander_corrections.as_deref(),
                Some(CORRECTION_ID)
            );
        } else {
            assert_eq!(v["corrections"], serde_json::json!([]));
            assert_eq!(root.ras_commander_corrections, None);
        }
    }
    let _ = std::fs::remove_dir_all(&tmp);
}

fn chippewa_public_fixture() -> PathBuf {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/chippewa_terrain_mods/Chippewa_2D.g01.hdf");
    assert!(
        p.is_file(),
        "committed public CI fixture missing at {}",
        p.display()
    );
    p
}

/// Public CI fixture (Chippewa_2D + 6 face-crossing modification layers authored via
/// RasTerrainModWriter / RAS Mapper layout, native HEC-RAS 7.0.2 oracle verified bitwise
/// identical to 7.0.1 across all 28 2D datasets). Runs unconditionally in CI with no scope
/// override and no external fixture environment variables.
#[test]
fn ci_public_chippewa_terrain_mods_bitwise() {
    let path = chippewa_public_fixture();
    let mut hashes = Vec::new();
    for threads in ["1", "4"] {
        let out = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
            .arg("all")
            .arg(&path)
            .args([
                "--compare",
                "--require-supported-version",
                "--threads",
                threads,
            ])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "chippewa threads={threads}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(v["file_version"], "HEC-RAS 7.0.2 October 2026");
        assert_eq!(v["refused"], serde_json::Value::Null);
        assert_eq!(v["corrections"], serde_json::json!([]));
        let areas = v["areas"].as_array().unwrap();
        assert_eq!(areas.len(), 1);
        let a = &areas[0];
        let p = &a["parity"];
        assert_eq!(a["faces"].as_u64(), Some(814));
        assert_eq!(a["cells"].as_u64(), Some(433));
        assert_eq!(a["stage1"]["obstructed_faces"].as_u64(), Some(241));
        assert_eq!(a["stage1"]["corrected_faces"].as_u64(), Some(0));
        assert_eq!(
            p["stage1"]["bitwise_faces_all"].as_u64(),
            Some(814),
            "stage1: {}",
            p["stage1"]
        );
        assert_eq!(
            p["stage1"]["facepoints_elevation_bitwise"].as_u64(),
            Some(461)
        );
        assert_eq!(p["stage2_cell_n"]["bitwise"].as_u64(), Some(433));
        assert_eq!(
            p["stage2_families"]["Sediment Bed Material"]["Cell Center Classifications"]["equal"]
                .as_u64(),
            Some(354)
        );
        assert_eq!(
            p["stage2_families"]["Sediment Bed Material"]["Face Center Classifications"]["equal"]
                .as_u64(),
            Some(814)
        );
        assert_eq!(p["stage3"]["faces_bitwise"].as_u64(), Some(814));
        assert_eq!(
            p["stage3"]["faces_minimum_elevation"]["bitwise"].as_u64(),
            Some(814)
        );
        assert_eq!(
            p["stage3"]["faces_low_elevation_centroid"]["bitwise"].as_u64(),
            Some(814)
        );
        assert_eq!(
            p["stage4"]["volume_all"]["bitwise_cells"].as_u64(),
            Some(433)
        );
        assert_eq!(
            p["stage4"]["volume_all"]["values_bitwise"].as_u64(),
            Some(12706)
        );
        assert_eq!(
            p["stage4"]["minimum_elevation_all"]["bitwise"].as_u64(),
            Some(433)
        );
        assert_eq!(p["stage4"]["surface_area"]["bitwise"].as_u64(), Some(433));
        hashes.push(a["stage1"]["output_hash"].as_str().unwrap().to_string());
    }
    assert_eq!(
        hashes[0], hashes[1],
        "1-thread and 4-thread Stage 1 hashes must match"
    );
}

/// Public CI fixture W-1 check: `--correct-rotated-ellipse-crossings` alters the 7 faces crossed
/// by the rotated non-circular ellipse, records the correction in JSON, `manifest.json`, and
/// `stage1 --out` root attributes, while default mode stays native-equivalent and unflagged.
#[test]
fn ci_public_chippewa_w1_correction_opt_in_and_markers() {
    let path = chippewa_public_fixture();
    let out = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
        .arg("all")
        .arg(&path)
        .args([
            "--compare",
            "--require-supported-version",
            "--threads",
            "4",
            CORRECTION_FLAG,
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(v["corrections"][0]["id"], CORRECTION_ID);
    assert_eq!(
        v["corrections"][0]["layers"],
        serde_json::json!(["Ellipses_FaceCross"])
    );
    let a = &v["areas"][0];
    let p = &a["parity"];
    assert_eq!(a["stage1"]["corrected_faces"].as_u64(), Some(7));
    assert_eq!(
        a["stage1"]["corrected_layers"],
        serde_json::json!(["Ellipses_FaceCross"])
    );
    assert_eq!(p["stage1"]["bitwise_faces_all"].as_u64(), Some(807));
    assert_eq!(p["stage3"]["faces_bitwise"].as_u64(), Some(807));
    assert_eq!(
        p["stage1"]["facepoints_elevation_bitwise"].as_u64(),
        Some(461)
    );
    assert_eq!(p["stage2_cell_n"]["bitwise"].as_u64(), Some(433));
    assert_eq!(
        p["stage4"]["volume_all"]["bitwise_cells"].as_u64(),
        Some(433)
    );

    let tmp = std::env::temp_dir().join(format!(
        "ras-preprocess-ci-chippewa-w1-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();
    for (flag, tag) in [(false, "off"), (true, "on")] {
        let bundle = tmp.join(format!("bundle-{tag}"));
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"));
        cmd.arg("all")
            .arg(&path)
            .args(["--threads", "4", "--out"])
            .arg(&bundle);
        if flag {
            cmd.arg(CORRECTION_FLAG);
        }
        let out = cmd.output().unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let m: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(bundle.join("manifest.json")).unwrap())
                .unwrap();
        let s1 = tmp.join(format!("s1-{tag}.hdf"));
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"));
        cmd.arg("stage1")
            .arg(&path)
            .args(["--threads", "4", "--out"])
            .arg(&s1);
        if flag {
            cmd.arg(CORRECTION_FLAG);
        }
        let out = cmd.output().unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let root = ras_commander_fast_preprocess_hdf::GeometryHdf::open(&s1)
            .unwrap()
            .root_attributes()
            .unwrap();
        if flag {
            assert_eq!(m["corrections"][0]["id"], CORRECTION_ID);
            assert_eq!(
                m["corrections"][0]["layers"],
                serde_json::json!(["Ellipses_FaceCross"])
            );
            assert_eq!(
                root.ras_commander_corrections.as_deref(),
                Some(CORRECTION_ID)
            );
        } else {
            assert_eq!(m["corrections"], serde_json::json!([]));
            assert_eq!(root.ras_commander_corrections, None);
        }
    }
    let _ = std::fs::remove_dir_all(&tmp);
}
