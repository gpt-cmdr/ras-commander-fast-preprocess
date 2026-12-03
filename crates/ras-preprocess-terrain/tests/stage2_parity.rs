//! Stage 2 parity against native HEC-RAS 7.0.1 Bald Eagle replays (`scripts/stage2_fixtures.py`).
//!
//! Each fixture variant is a native `RasMap.recompute_property_tables` run kept under
//! `be701-<variant>\run1` under the NAS fixture roots in `ROOTS` (override with a `;`-separated
//! `RAS_PREPROCESS_STAGE2_FIXTURES`). The test is skipped for variants that are absent.
//!
//! For every Stage 2 dataset the report gives the bitwise match rate and the maximum ulp
//! distance. `Multiple Face Mann n` profiles have no dataset of their own: they are fed with
//! the native `Faces Profile Info/Values` into the Stage 3 kernel and compared against the
//! native `Faces Area Elevation Info/Values`, `Faces Minimum Elevation` and
//! `Faces Low Elevation Centroid`, next to a single-n control run of the same kernel.
//!
//! A JSON report per variant is written to `RAS_PREPROCESS_STAGE2_REPORT` (default
//! `evidence/stage2-parity/` in the repository).

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use ras_commander_fast_preprocess_core::roughness::pack_profiles;
use ras_commander_fast_preprocess_core::{
    FaceRoughness, FaceTableParams, NATIVE_PARALLEL_PROFILE_POINTS, Units, compute_face_tables,
};
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_terrain::stage2::{Stage2Options, compute_stage2};

/// NAS roots, searched in order. `fixtures-i` and `fixtures-d` are the former
/// a local work folder and a local work folder, moved on 2026-11-28.
const ROOTS: &[&str] = &[
    r"<fixture root: set the environment variable>",
    r"<fixture root: set the environment variable>",
    r"<fixture root: set the environment variable>",
    r"<fixture root: set the environment variable>",
];
const VARIANTS: &[&str] = &[
    "base",
    "clc",
    "mfn",
    "both-local-701",
    "both-local-702",
    "dc",
    "ga-full",
    "ga-full-clc",
    "weise-701",
];
/// Other native 7.0.1 geometry HDFs: the archived Weise oracle carries sediment bed material
/// (a polygon-only classification layer). Override with `RAS_PREPROCESS_STAGE2_WEISE`.
const WEISE_701: &str = r"<fixture root: set the environment variable>";

fn ulp(a: f32, b: f32) -> u64 {
    if a.to_bits() == b.to_bits() {
        return 0;
    }
    if a.is_nan() || b.is_nan() {
        return u64::MAX;
    }
    let ord = |x: f32| {
        let b = x.to_bits();
        if b & 0x8000_0000 != 0 {
            -((b & 0x7fff_ffff) as i64)
        } else {
            b as i64
        }
    };
    ord(a).abs_diff(ord(b))
}

#[derive(Default, Debug)]
struct Cmp {
    n: usize,
    bitwise: usize,
    max_ulp: u64,
    first_bad: Vec<(usize, f32, f32)>,
}

impl Cmp {
    fn f32s(ours: &[f32], native: &[f32]) -> Self {
        let mut c = Cmp {
            n: native.len(),
            ..Default::default()
        };
        assert_eq!(ours.len(), native.len(), "length");
        for (i, (a, b)) in ours.iter().zip(native).enumerate() {
            let u = ulp(*a, *b);
            if u == 0 {
                c.bitwise += 1;
            } else if c.first_bad.len() < 5 {
                c.first_bad.push((i, *a, *b));
            }
            c.max_ulp = c.max_ulp.max(u);
        }
        c
    }

    fn i32s(ours: &[i32], native: &[i32]) -> Self {
        let mut c = Cmp {
            n: native.len(),
            ..Default::default()
        };
        assert_eq!(ours.len(), native.len(), "length");
        for (i, (a, b)) in ours.iter().zip(native).enumerate() {
            if a == b {
                c.bitwise += 1;
            } else {
                c.max_ulp = u64::MAX;
                if c.first_bad.len() < 5 {
                    c.first_bad.push((i, *a as f32, *b as f32));
                }
            }
        }
        c
    }

    fn rate(&self) -> f64 {
        if self.n == 0 {
            1.0
        } else {
            self.bitwise as f64 / self.n as f64
        }
    }

    fn json(&self) -> String {
        format!(
            "{{\"n\": {}, \"bitwise\": {}, \"rate\": {:.6}, \"max_ulp\": {}, \"first_mismatches\": {:?}}}",
            self.n,
            self.bitwise,
            self.rate(),
            if self.max_ulp == u64::MAX {
                "null".to_string()
            } else {
                self.max_ulp.to_string()
            },
            self.first_bad
                .iter()
                .map(|(i, a, b)| format!("{i}: {a} vs {b}"))
                .collect::<Vec<_>>()
        )
    }
}

/// Face-level comparison of Stage 3 outputs.
#[derive(Default, Debug)]
struct FaceCmp {
    faces: usize,
    long_faces: usize,
    identical: usize,
    within_1ulp: usize,
    row_count_diff: usize,
    max_ulp: u64,
    bad_faces: Vec<usize>,
}

fn compare_faces(
    native_info: &[[i32; 2]],
    native_vals: &[[f32; 4]],
    native_min: &[f32],
    native_cent: &[f32],
    profile_info: &[[i32; 2]],
    ours: &ras_commander_fast_preprocess_core::PackedFaceTables,
) -> FaceCmp {
    let mut c = FaceCmp::default();
    for f in 0..native_info.len() {
        if profile_info[f][1] as usize > NATIVE_PARALLEL_PROFILE_POINTS {
            c.long_faces += 1;
            continue;
        }
        c.faces += 1;
        let [ns, nc] = native_info[f];
        let [os, oc] = ours.info[f];
        if nc != oc {
            c.row_count_diff += 1;
            if c.bad_faces.len() < 10 {
                c.bad_faces.push(f);
            }
            continue;
        }
        let mut worst = ulp(native_min[f], ours.minimum_elevation[f])
            .max(ulp(native_cent[f], ours.low_elevation_centroid[f]));
        for k in 0..nc as usize {
            let a = native_vals[ns as usize + k];
            let b = ours.values[os as usize + k];
            for j in 0..4 {
                worst = worst.max(ulp(a[j], b[j]));
            }
        }
        if worst == 0 {
            c.identical += 1;
        }
        if worst <= 1 {
            c.within_1ulp += 1;
        } else if c.bad_faces.len() < 10 {
            c.bad_faces.push(f);
        }
        c.max_ulp = c.max_ulp.max(worst);
    }
    c
}

impl FaceCmp {
    fn json(&self) -> String {
        format!(
            "{{\"compared_faces\": {}, \"excluded_long_faces\": {}, \"bitwise_faces\": {}, \"bitwise_rate\": {:.6}, \"within_1ulp_faces\": {}, \"row_count_differences\": {}, \"max_ulp\": {}, \"first_bad_faces\": {:?}}}",
            self.faces,
            self.long_faces,
            self.identical,
            self.identical as f64 / self.faces.max(1) as f64,
            self.within_1ulp,
            self.row_count_diff,
            self.max_ulp,
            self.bad_faces
        )
    }
}

fn roots() -> Vec<PathBuf> {
    match std::env::var("RAS_PREPROCESS_STAGE2_FIXTURES") {
        Ok(v) => v.split(';').map(PathBuf::from).collect(),
        Err(_) => ROOTS.iter().map(PathBuf::from).collect(),
    }
}

fn report_dir() -> PathBuf {
    std::env::var_os("RAS_PREPROCESS_STAGE2_REPORT")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../evidence/stage2-parity")
        })
}

fn run_variant(variant: &str, hdf: &Path) -> (bool, String) {
    // Bitwise parity is checked against the native-compatible profile (defects D-4/D-5 reproduced).
    let products = compute_stage2(hdf, None, &Stage2Options::native_compatible())
        .unwrap_or_else(|e| panic!("{variant}: {e}"));
    let g = GeometryHdf::open(hdf).unwrap();
    let a = g.read_area(None).unwrap();
    let group = a.group_path.clone();
    let mut datasets: BTreeMap<String, Cmp> = BTreeMap::new();
    let mut exact = true;

    datasets.insert(
        "Cells Center Manning's n".into(),
        Cmp::f32s(
            &products.cell_n,
            a.cells_center_mannings_n.as_ref().unwrap(),
        ),
    );
    // Face single-n as written in the Stage 3 n column (single-n variants only).
    let fae = a.faces_area_elevation.as_ref().unwrap();
    if !products.multiple_face_mann_n {
        let native_face_n: Vec<f32> = (0..fae.info.len())
            .map(|f| {
                fae.row(f)
                    .and_then(|r| r.first())
                    .map_or(f32::NAN, |r| r[3])
            })
            .collect();
        let has: Vec<usize> = (0..fae.info.len())
            .filter(|f| fae.info[*f][1] > 0)
            .collect();
        datasets.insert(
            "face single-n (Faces Area Elevation Values[:,3])".into(),
            Cmp::f32s(
                &has.iter().map(|f| products.face_n[*f]).collect::<Vec<_>>(),
                &has.iter().map(|f| native_face_n[*f]).collect::<Vec<_>>(),
            ),
        );
    }
    for fam in &products.families {
        let sub = format!("{group}/{}", fam.family.association_name());
        for (name, values) in &fam.output.parameters {
            let native = g
                .read_f32s(&format!("{sub}/{name}"))
                .unwrap()
                .unwrap_or_else(|| panic!("{sub}/{name} missing"));
            datasets.insert(
                format!("{}/{name}", fam.family.association_name()),
                Cmp::f32s(values, &native),
            );
        }
        let native_cc = g
            .read_i32s(&format!("{sub}/Cell Center Classifications"))
            .unwrap()
            .unwrap();
        datasets.insert(
            format!(
                "{}/Cell Center Classifications",
                fam.family.association_name()
            ),
            Cmp::i32s(&fam.output.cell_classifications, &native_cc),
        );
        let native_fc = g
            .read_i32s(&format!("{sub}/Face Center Classifications"))
            .unwrap()
            .unwrap();
        datasets.insert(
            format!(
                "{}/Face Center Classifications",
                fam.family.association_name()
            ),
            Cmp::i32s(&fam.output.face_classifications, &native_fc),
        );
        // Every native parameter dataset must be produced.
        for n in g.dataset_names(&sub) {
            if n.ends_with("Classifications") || n == "Properties" {
                continue;
            }
            assert!(
                fam.output.parameters.iter().any(|(p, _)| *p == n),
                "{variant}: native {sub}/{n} not produced"
            );
        }
    }
    for (k, c) in &datasets {
        if c.bitwise != c.n {
            exact = false;
        }
        eprintln!(
            "{variant:5} {k:60} {:>6}/{:<6} bitwise {:8.4}%  max ulp {}",
            c.bitwise,
            c.n,
            100.0 * c.rate(),
            if c.max_ulp == u64::MAX {
                "class".into()
            } else {
                c.max_ulp.to_string()
            }
        );
        for b in &c.first_bad {
            eprintln!("        mismatch {b:?}");
        }
    }

    // Stage 3 with the Stage 2 face roughness.
    let tol = a.tolerances();
    let params = FaceTableParams {
        elev_tol: tol.face_area_elevation.unwrap(),
        conveyance_ratio_tol: tol.face_conveyance_ratio.unwrap(),
        laminar_depth: tol.laminar_depth.unwrap(),
        units: if a.root.is_us_customary().unwrap_or(true) {
            Units::UsCustomary
        } else {
            Units::Si
        },
    };
    let prof = a.faces_profile.as_ref().unwrap();
    let native_min = a.faces_minimum_elevation.as_ref().unwrap();
    let native_cent = a.faces_low_elevation_centroid.as_ref().unwrap();
    let single = compute_face_tables(
        &prof.info,
        &prof.values,
        FaceRoughness::Single {
            face_n: &products.face_n,
        },
        &params,
    );
    let mut stage3 = format!(
        "\"stage3_single_n\": {}",
        match &single {
            Ok(t) => compare_faces(
                &fae.info,
                &fae.values,
                native_min,
                native_cent,
                &prof.info,
                t
            )
            .json(),
            Err(e) => format!("\"error: {e}\""),
        }
    );
    if let Some(profiles) = &products.mfn_profiles {
        let (mi, mv) = pack_profiles(profiles);
        let multi = compute_face_tables(
            &prof.info,
            &prof.values,
            FaceRoughness::Multi {
                face_n: &products.face_n,
                mesh_n: products.n0,
                mann_info: &mi,
                mann_values: &mv,
            },
            &params,
        );
        let c = match &multi {
            Ok(t) => compare_faces(
                &fae.info,
                &fae.values,
                native_min,
                native_cent,
                &prof.info,
                t,
            ),
            Err(e) => panic!("{variant}: stage 3 multi-n failed: {e}"),
        };
        eprintln!("{variant:5} MFN -> Stage 3: {}", c.json());
        for f in &c.bad_faces {
            eprintln!("        face {f}: profile {:?}", profiles[*f]);
            if let Ok(t) = &multi {
                let [s, n] = t.info[*f];
                for r in &t.values[s as usize..(s + n) as usize] {
                    eprintln!("          ours {r:?}");
                }
            }
        }
        if c.identical != c.faces || c.row_count_diff != 0 {
            exact = false;
        }
        let multi_faces = profiles.iter().filter(|p| p.len() > 1).count();
        stage3.push_str(&format!(
            ", \"stage3_multi_n\": {}, \"faces_with_multiple_breakpoints\": {multi_faces}",
            c.json()
        ));
    }
    if let Ok(t) = &single {
        eprintln!(
            "{variant:5} single-n -> Stage 3: {}",
            compare_faces(
                &fae.info,
                &fae.values,
                native_min,
                native_cent,
                &prof.info,
                t
            )
            .json()
        );
    }
    // Compare the D-4 fresh-mask correction with the native outputs.
    if products.composite_lc {
        let p2 = compute_stage2(hdf, None, &Stage2Options::corrected())
            .unwrap_or_else(|e| panic!("{variant} (corrected): {e}"));
        let mut parts = vec![format!(
            "\"Cells Center Manning's n\": {}",
            Cmp::f32s(&p2.cell_n, a.cells_center_mannings_n.as_ref().unwrap()).json()
        )];
        for fam in &p2.families {
            let sub = format!("{group}/{}", fam.family.association_name());
            for (name, values) in &fam.output.parameters {
                let native = g.read_f32s(&format!("{sub}/{name}")).unwrap().unwrap();
                parts.push(format!(
                    "\"{}/{name}\": {}",
                    fam.family.association_name(),
                    Cmp::f32s(values, &native).json()
                ));
            }
            let native_cc = g
                .read_i32s(&format!("{sub}/Cell Center Classifications"))
                .unwrap()
                .unwrap();
            parts.push(format!(
                "\"{}/Cell Center Classifications\": {}",
                fam.family.association_name(),
                Cmp::i32s(&fam.output.cell_classifications, &native_cc).json()
            ));
        }
        eprintln!(
            "{variant:5} corrected profile vs native: {}",
            parts.join(", ")
        );
        stage3.push_str(&format!(
            ", \"corrected_vs_native\": {{{}}}",
            parts.join(", ")
        ));
    }
    let json = format!(
        "{{\"variant\": \"{variant}\", \"hdf\": {:?}, \"multiple_face_mann_n\": {}, \"composite_lc\": {}, \"timings_s\": {{\"load\": {:.3}, \"points\": {:.3}, \"polylines\": {:.3}, \"composite\": {:.3}}}, \"datasets\": {{{}}}, {stage3}}}\n",
        hdf.display().to_string(),
        products.multiple_face_mann_n,
        products.composite_lc,
        products.timings.load_s,
        products.timings.points_s,
        products.timings.polylines_s,
        products.timings.composite_s,
        datasets
            .iter()
            .map(|(k, c)| format!("{k:?}: {}", c.json()))
            .collect::<Vec<_>>()
            .join(", "),
    );
    (exact, json)
}

#[test]
fn stage2_bald_eagle_parity() {
    let roots = roots();
    let out = report_dir();
    let mut ran = 0;
    let mut summary = Vec::new();
    let wanted: Vec<String> = std::env::var("RAS_PREPROCESS_STAGE2_VARIANTS")
        .map(|v| v.split(',').map(|s| s.trim().to_string()).collect())
        .unwrap_or_else(|_| VARIANTS.iter().map(|s| s.to_string()).collect());
    for v in &wanted {
        let weise = std::env::var_os("RAS_PREPROCESS_STAGE2_WEISE")
            .map(PathBuf::from)
            .unwrap_or_else(|| PathBuf::from(WEISE_701));
        let found = if v == "weise-701" {
            Some(weise).filter(|p| p.is_file())
        } else {
            None
        };
        let Some(hdf) = found.or_else(|| {
            roots
                .iter()
                .map(|r| {
                    r.join(format!("be701-{v}"))
                        .join("run1")
                        .join("BaldEagleDamBrk.g09.hdf")
                })
                .find(|p| p.is_file())
        }) else {
            fixture_policy::missing(format_args!(
                "{v}: native geometry fixture not found under {roots:?} (Weise: RAS_PREPROCESS_STAGE2_WEISE)"
            ));
            continue;
        };
        let (exact, json) = run_variant(v, &hdf);
        ran += 1;
        if std::fs::create_dir_all(&out).is_ok() {
            let _ = std::fs::write(out.join(format!("{v}.json")), &json);
        }
        summary.push((v.to_string(), exact));
    }
    eprintln!("variants run: {ran}; all datasets bitwise: {summary:?}");
    let failed: Vec<_> = summary
        .iter()
        .filter(|(_, ok)| !ok)
        .map(|(v, _)| v.clone())
        .collect();
    assert!(
        failed.is_empty(),
        "variants with non-bitwise Stage 2 datasets: {failed:?}"
    );
}
