//! Parity against native HEC-RAS 7.0.1 Stage 3 outputs.
//!
//! Inputs/outputs are raw little-endian dumps produced (read-only) from a native geometry
//! HDF by `scripts/dump_stage3_fixture.py`. The dumps are not committed; the test is
//! skipped when they are absent. Override the fixture directory with
//! `RAS_PREPROCESS_STAGE3_FIXTURE` (a directory containing `manifest.json`).
//!
//! Per dataset the report gives the bitwise face match rate and, separately, the ulp
//! distance between Rust and native for every compared value (f32 bit patterns mapped to
//! ordered integers). Pass criterion (decision 2026-11-23):
//!
//! - default build (Rust `powf`): every value within 1 ulp and no row-count difference;
//! - `--features clr-pow` (.NET Framework `pow`): 100% bitwise.
//!
//! Long faces (more than [`NATIVE_PARALLEL_PROFILE_POINTS`] profile points) are excluded
//! from native parity because native integrates them in a racy parallel loop; they are
//! listed in the report and checked against an independent f64 serial reference in
//! `tests/long_faces.rs`.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use ras_commander_fast_preprocess_core::dotnet::{PowBackend, pow_backend};
use ras_commander_fast_preprocess_core::{
    FaceRoughness, FaceTableParams, NATIVE_PARALLEL_PROFILE_POINTS, Units, compute_face_tables,
    is_long_face,
};

fn fixture_dirs() -> Vec<PathBuf> {
    if let Ok(p) = std::env::var("RAS_PREPROCESS_STAGE3_FIXTURE") {
        let path = PathBuf::from(p);
        return path
            .join("manifest.json")
            .is_file()
            .then_some(path)
            .into_iter()
            .collect();
    }
    let root =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../working/stage3-face-table-fixture");
    let Ok(rd) = std::fs::read_dir(&root) else {
        return vec![];
    };
    let mut v: Vec<PathBuf> = rd
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.join("manifest.json").exists())
        .collect();
    v.sort();
    v
}

fn read_bin<T: Copy, const N: usize>(path: &Path, elem: fn([u8; 4]) -> T) -> Vec<[T; N]> {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    bytes
        .chunks_exact(4 * N)
        .map(|c| std::array::from_fn(|i| elem(c[4 * i..4 * i + 4].try_into().unwrap())))
        .collect()
}

/// Tiny extractor for the flat manifest we write ourselves (avoids a JSON dependency).
fn json_field<'a>(obj: &'a str, key: &str) -> Option<&'a str> {
    let k = format!("\"{key}\":");
    let start = obj.find(&k)? + k.len();
    let rest = obj[start..].trim_start();
    let end = rest.find([',', '\n', '}']).unwrap();
    Some(rest[..end].trim().trim_matches('"'))
}

/// Distance in units in the last place: f32 bit patterns as monotonically ordered
/// integers (`-0.0` and `+0.0` coincide). Identical NaN bit patterns are 0 apart; any
/// other NaN pairing is `u64::MAX`.
fn ulp_distance(a: f32, b: f32) -> u64 {
    if a.to_bits() == b.to_bits() {
        return 0;
    }
    if a.is_nan() || b.is_nan() {
        return u64::MAX;
    }
    let ord = |x: f32| {
        let bits = x.to_bits();
        if bits & 0x8000_0000 != 0 {
            -((bits & 0x7fff_ffff) as i64)
        } else {
            bits as i64
        }
    };
    ord(a).abs_diff(ord(b))
}

/// Bitwise and ulp statistics for one output dataset.
#[derive(Default)]
struct DatasetStats {
    /// Faces compared (row counts equal for the packed table).
    faces: usize,
    /// Faces whose values in this dataset are all bitwise equal.
    faces_exact: usize,
    values: usize,
    values_exact: usize,
    /// Value count by ulp distance.
    by_ulp: BTreeMap<u64, usize>,
}

impl DatasetStats {
    fn add_face(&mut self, pairs: impl Iterator<Item = (f32, f32)>) {
        let mut exact = true;
        for (g, e) in pairs {
            let d = ulp_distance(g, e);
            self.values += 1;
            if d == 0 {
                self.values_exact += 1;
            } else {
                exact = false;
            }
            *self.by_ulp.entry(d).or_default() += 1;
        }
        self.faces += 1;
        self.faces_exact += exact as usize;
    }

    fn max_ulp(&self) -> u64 {
        self.by_ulp.keys().next_back().copied().unwrap_or(0)
    }

    fn line(&self, name: &str) -> String {
        format!(
            "    {name:<30} bitwise faces {}/{} ({:.4}%), values {}/{} ({:.5}%), max ulp {}, values by ulp {:?}",
            self.faces_exact,
            self.faces,
            pct(self.faces_exact, self.faces),
            self.values_exact,
            self.values,
            pct(self.values_exact, self.values),
            self.max_ulp(),
            self.by_ulp
        )
    }
}

fn pct(a: usize, b: usize) -> f64 {
    if b == 0 {
        100.0
    } else {
        100.0 * a as f64 / b as f64
    }
}

#[test]
fn stage3_parity_against_native_701() {
    let dirs = fixture_dirs();
    if dirs.is_empty() {
        fixture_policy::missing(format_args!(
            "no Stage 3 native fixture dumps found (set RAS_PREPROCESS_STAGE3_FIXTURE)"
        ));
        return;
    }
    let backend = pow_backend();
    let strict = backend == PowBackend::ClrFramework;
    let mut failures = Vec::new();
    for dir in dirs {
        let manifest = std::fs::read_to_string(dir.join("manifest.json")).unwrap();
        let file_units = json_field(&manifest, "units").unwrap();
        // The constant native used depends on the producing path (see `Units`); the dumper
        // records it. `RAS_PREPROCESS_STAGE3_UNITS=usc|si` overrides it for diagnostics.
        let units = match std::env::var("RAS_PREPROCESS_STAGE3_UNITS").as_deref() {
            Ok("usc") => Units::UsCustomary,
            Ok("si") => Units::Si,
            _ => match json_field(&manifest, "conveyance_units") {
                Some("Si") => Units::Si,
                _ => Units::UsCustomary,
            },
        };
        let producer = json_field(&manifest, "producer").unwrap_or("unrecorded");
        for area in manifest.split("\"name\":").skip(1) {
            let area_name = area.trim_start().split('"').nth(1).unwrap();
            let field = |k: &str| json_field(area, k).unwrap_or_else(|| panic!("missing {k}"));
            let prefix = field("file_prefix");
            assert_eq!(
                field("multiple_face_mann_n"),
                "0",
                "multi-n fixtures need the n profile dump"
            );
            let bits = |k: &str| f32::from_bits(field(k).parse().unwrap());
            let params = FaceTableParams {
                elev_tol: bits("elev_tol_bits"),
                conveyance_ratio_tol: bits("conveyance_ratio_tol_bits"),
                laminar_depth: bits("laminar_depth_bits"),
                units,
            };
            let f = |ds: &str| dir.join(format!("{prefix}.{ds}.bin"));
            let pinfo: Vec<[i32; 2]> = read_bin(&f("Faces_Profile_Info"), i32::from_le_bytes);
            let pvals: Vec<[f32; 2]> = read_bin(&f("Faces_Profile_Values"), f32::from_le_bytes);
            let einfo: Vec<[i32; 2]> =
                read_bin(&f("Faces_Area_Elevation_Info"), i32::from_le_bytes);
            let evals: Vec<[f32; 4]> =
                read_bin(&f("Faces_Area_Elevation_Values"), f32::from_le_bytes);
            let emin: Vec<[f32; 1]> = read_bin(&f("Faces_Minimum_Elevation"), f32::from_le_bytes);
            let ecen: Vec<[f32; 1]> =
                read_bin(&f("Faces_Low_Elevation_Centroid"), f32::from_le_bytes);

            // Single-n faces: the face's n is what the native writer put in column 4.
            let face_n: Vec<f32> = einfo.iter().map(|[s, _]| evals[*s as usize][3]).collect();

            let t0 = std::time::Instant::now();
            let got = compute_face_tables(
                &pinfo,
                &pvals,
                FaceRoughness::Single { face_n: &face_n },
                &params,
            )
            .unwrap();
            let elapsed = t0.elapsed();
            assert_eq!(
                got.values.len(),
                got.info.iter().map(|r| r[1] as usize).sum::<usize>()
            );

            let mut values = DatasetStats::default();
            let mut info_exact = 0usize;
            let mut min_elev = DatasetStats::default();
            let mut centroid = DatasetStats::default();
            let mut row_count_mismatch = Vec::new();
            let mut long_faces = Vec::new();
            let mut all_exact = 0usize;
            for face in 0..pinfo.len() {
                if is_long_face(pinfo[face][1].max(0) as usize) {
                    long_faces.push(face);
                    continue;
                }
                let [gs, gc] = got.info[face];
                let [es, ec] = einfo[face];
                let mut exact = true;
                if gc != ec {
                    row_count_mismatch.push(face);
                    exact = false;
                } else {
                    let g = &got.values[gs as usize..(gs + gc) as usize];
                    let e = &evals[es as usize..(es + ec) as usize];
                    let before = values.faces_exact;
                    values.add_face(
                        g.iter()
                            .zip(e)
                            .flat_map(|(gr, er)| (0..4).map(move |c| (gr[c], er[c]))),
                    );
                    exact &= values.faces_exact > before;
                    info_exact += (gs == es) as usize;
                }
                let before = (min_elev.faces_exact, centroid.faces_exact);
                min_elev.add_face(std::iter::once((
                    got.minimum_elevation[face],
                    emin[face][0],
                )));
                centroid.add_face(std::iter::once((
                    got.low_elevation_centroid[face],
                    ecen[face][0],
                )));
                exact &=
                    (min_elev.faces_exact, centroid.faces_exact) == (before.0 + 1, before.1 + 1);
                all_exact += exact as usize;
            }
            let compared = pinfo.len() - long_faces.len();
            let max_ulp = values
                .max_ulp()
                .max(min_elev.max_ulp())
                .max(centroid.max_ulp());
            eprintln!(
                "{} / {area_name}: file units {file_units:?}, producer {producer}, conveyance {units:?}, pow {backend:?}",
                dir.display()
            );
            eprintln!(
                "    faces {} (long faces excluded: {} {:?}); all four datasets bitwise on {}/{} ({:.4}%); max ulp {}; serial compute {:.2?}",
                pinfo.len(),
                long_faces.len(),
                &long_faces[..long_faces.len().min(20)],
                all_exact,
                compared,
                pct(all_exact, compared),
                max_ulp,
                elapsed
            );
            eprintln!(
                "    {:<30} row counts differ on {} faces {:?}; packed offsets equal on {}/{}",
                "Faces Area Elevation Info",
                row_count_mismatch.len(),
                &row_count_mismatch[..row_count_mismatch.len().min(10)],
                info_exact,
                compared - row_count_mismatch.len()
            );
            eprintln!("{}", values.line("Faces Area Elevation Values"));
            eprintln!("{}", min_elev.line("Faces Minimum Elevation"));
            eprintln!("{}", centroid.line("Faces Low Elevation Centroid"));
            let pass = if strict {
                all_exact == compared
            } else {
                row_count_mismatch.is_empty() && max_ulp <= 1
            };
            if !pass {
                failures.push(format!(
                    "{} / {area_name}: {} ({} row-count differences, max ulp {max_ulp})",
                    dir.display(),
                    if strict {
                        "clr-pow build is not 100% bitwise"
                    } else {
                        "default build exceeds 1 ulp"
                    },
                    row_count_mismatch.len()
                ));
            }
        }
    }
    eprintln!("long-face threshold: > {NATIVE_PARALLEL_PROFILE_POINTS} profile points");
    assert!(
        failures.is_empty(),
        "parity failures:\n{}",
        failures.join("\n")
    );
}
