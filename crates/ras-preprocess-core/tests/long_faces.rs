//! Long faces (more than `NATIVE_PARALLEL_PROFILE_POINTS` profile points).
//!
//! Native 7.0.1 integrates these profiles in a parallel loop whose chunks add into shared
//! rows without synchronization, so its output can lose additions and is not repeatable.
//! The Rust engine integrates them serially on purpose (decision 2026-11-23), so they are
//! excluded from native bitwise parity and qualified here instead:
//!
//! 1. the integrated rows (`geom_prop`: area, top width, wetted perimeter at every sample
//!    elevation) agree with an independent binary64 serial reference within a rigorous
//!    f32 summation bound; and
//! 2. the full packed output is bit-identical for the serial path and Rayon pools of 1, 2,
//!    4 and 8 threads.
//!
//! None of the four 7.0.1 fixtures has a long face (largest: 196 points), so the faces are
//! synthetic: seeded random-walk terrain, plus real fixture profiles concatenated end to
//! end when the Stage 3 dumps are present.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::Path;

use ras_commander_fast_preprocess_core::{
    FaceTableParams, NATIVE_PARALLEL_PROFILE_POINTS, Point, Units, compute_face_table, is_long_face,
};

const PARAMS: FaceTableParams = FaceTableParams {
    elev_tol: 0.01,
    conveyance_ratio_tol: 0.02,
    laminar_depth: 0.2,
    units: Units::UsCustomary,
};

/// Deterministic 64-bit LCG (Knuth MMIX constants) yielding uniform `[0, 1)`.
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Random-walk terrain with a channel notch: `points` vertices, stations 0.5–3.0 apart.
fn synthetic_profile(points: usize, seed: u64) -> Vec<Point> {
    let mut rng = Lcg(seed);
    let mut x = 0.0f64;
    let mut y = 100.0f64;
    let mid = points / 2;
    (0..points)
        .map(|i| {
            let p = Point::new(x as f32, y as f32);
            x += 0.5 + 2.5 * rng.next();
            y += (rng.next() - 0.5) * 1.6;
            if i == mid {
                y -= 6.0;
            } else if i == mid + 20 {
                y += 6.0;
            }
            p
        })
        .collect()
}

/// Real face profiles concatenated end to end (stations shifted to stay increasing).
fn concatenated_fixture_profile(min_points: usize) -> Option<Vec<Point>> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../working/stage3-face-table-fixture/ether_hollow_701");
    let info = std::fs::read(dir.join("DebrisFlowArea.Faces_Profile_Info.bin")).ok()?;
    let vals = std::fs::read(dir.join("DebrisFlowArea.Faces_Profile_Values.bin")).ok()?;
    let i32s: Vec<i32> = info
        .chunks_exact(4)
        .map(|c| i32::from_le_bytes(c.try_into().unwrap()))
        .collect();
    let f32s: Vec<f32> = vals
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes(c.try_into().unwrap()))
        .collect();
    let mut out: Vec<Point> = Vec::new();
    let mut offset = 0.0f32;
    for face in i32s.chunks_exact(2) {
        let (start, count) = (face[0] as usize, face[1] as usize);
        if count < 2 {
            continue;
        }
        let base = out.last().map_or(0.0, |p| p.x + 1.0);
        offset = base - f32s[2 * start];
        for k in start..start + count {
            out.push(Point::new(f32s[2 * k] + offset, f32s[2 * k + 1]));
        }
        if out.len() >= min_points {
            return Some(out);
        }
    }
    let _ = offset;
    None
}

/// Independent binary64 serial integration of one profile at `elev`: area, top width,
/// wetted perimeter, and the number of contributing segments. Same wetting rules as the
/// native loop (a horizontal segment exactly at the surface counts its width only at the
/// invert row), different arithmetic (closed-form clipped trapezoids in f64).
fn reference(profile: &[Point], elev: f32, invert_row: bool) -> (f64, f64, f64, usize) {
    let e = elev as f64;
    let (mut area, mut tw, mut wp, mut n) = (0.0, 0.0, 0.0, 0usize);
    for s in profile.windows(2) {
        let (x1, y1, x2, y2) = (s[0].x as f64, s[0].y as f64, s[1].x as f64, s[1].y as f64);
        if y1.is_nan() || y2.is_nan() {
            continue;
        }
        let dx = x2 - x1;
        let len = (dx * dx + (y2 - y1) * (y2 - y1)).sqrt();
        let (lo, hi) = (y1.min(y2), y1.max(y2));
        if y1 == y2 {
            if e > lo || (e == lo && invert_row) {
                area += (e - lo) * dx;
                tw += dx;
                wp += dx;
                n += 1;
            }
        } else if e > lo {
            n += 1;
            if e >= hi {
                area += dx * (e - (y1 + y2) * 0.5);
                tw += dx;
                wp += len;
            } else {
                let frac = (e - lo) / (hi - lo);
                area += dx * frac * (e - lo) * 0.5;
                tw += dx * frac;
                wp += len * frac;
            }
        }
    }
    (area, tw, wp, n)
}

struct Check {
    rows: usize,
    max_rel: [f64; 3],
}

fn check_against_reference(name: &str, profile: &[Point]) -> Check {
    assert!(is_long_face(profile.len()), "{name}: not a long face");
    let table = compute_face_table(profile, 0.05, &PARAMS).unwrap();
    let mut check = Check {
        rows: table.geom_prop.len(),
        max_rel: [0.0; 3],
    };
    for (k, row) in table.geom_prop.iter().enumerate() {
        let (area, tw, wp, n) = reference(profile, row.elevation, k == 0);
        // f32 accumulation of n positive terms, each itself a few f32 operations: the
        // error is at most (n + 4) * eps * total (with eps = 2^-23 to be generous).
        let bound = |total: f64| (n as f64 + 4.0) * f32::EPSILON as f64 * total.abs() + 1e-6;
        for (c, (got, want)) in [
            (row.area as f64, area),
            (row.top_width as f64, tw),
            (row.wetted_perimeter as f64, wp),
        ]
        .into_iter()
        .enumerate()
        {
            let err = (got - want).abs();
            assert!(
                err <= bound(want),
                "{name}: row {k} (z={}) column {c}: rust {got} vs f64 {want} (err {err}, bound {})",
                row.elevation,
                bound(want)
            );
            if want.abs() > 0.0 {
                check.max_rel[c] = check.max_rel[c].max(err / want.abs());
            }
        }
    }
    eprintln!(
        "{name}: {} points, {} integrated rows, {} final rows; max relative error vs f64 \
         reference: area {:.2e}, top width {:.2e}, wetted perimeter {:.2e}",
        profile.len(),
        check.rows,
        table.hydr_prop.len(),
        check.max_rel[0],
        check.max_rel[1],
        check.max_rel[2]
    );
    check
}

fn long_profiles() -> Vec<(String, Vec<Point>)> {
    let mut v = vec![
        ("synthetic-1001".to_string(), synthetic_profile(1001, 1)),
        ("synthetic-4000".to_string(), synthetic_profile(4000, 2)),
        ("synthetic-25000".to_string(), synthetic_profile(25_000, 3)),
    ];
    match concatenated_fixture_profile(3000) {
        Some(p) => v.push(("ether-hollow-concatenated".to_string(), p)),
        None => fixture_policy::missing(format_args!(
            "Ether Hollow Stage 3 dump absent for the real-profile check"
        )),
    }
    v
}

#[test]
fn threshold_matches_native_smart_for() {
    // the native routine runs serially iff ceil(count / 1000) == 1.
    assert_eq!(NATIVE_PARALLEL_PROFILE_POINTS, 1000);
    assert!(!is_long_face(1000));
    assert!(is_long_face(1001));
}

#[test]
fn long_faces_match_independent_f64_serial_reference() {
    for (name, profile) in long_profiles() {
        let c = check_against_reference(&name, &profile);
        assert!(c.rows > 2);
    }
}

#[cfg(feature = "rayon")]
#[test]
fn long_faces_are_identical_across_thread_counts() {
    use ras_commander_fast_preprocess_core::{
        FaceRoughness, compute_face_tables, compute_face_tables_par,
    };
    let profiles = long_profiles();
    let mut info = Vec::new();
    let mut values = Vec::new();
    for (_, p) in &profiles {
        info.push([values.len() as i32, p.len() as i32]);
        values.extend(p.iter().map(|q| [q.x, q.y]));
    }
    let face_n = vec![0.05f32; info.len()];
    let rough = FaceRoughness::Single { face_n: &face_n };
    let serial = compute_face_tables(&info, &values, rough, &PARAMS).unwrap();
    for threads in [1, 2, 4, 8] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let par = pool
            .install(|| compute_face_tables_par(&info, &values, rough, &PARAMS))
            .unwrap();
        let bits = |t: &ras_commander_fast_preprocess_core::PackedFaceTables| {
            (
                t.info.clone(),
                t.values
                    .iter()
                    .flatten()
                    .map(|v| v.to_bits())
                    .collect::<Vec<_>>(),
                t.minimum_elevation
                    .iter()
                    .map(|v| v.to_bits())
                    .collect::<Vec<_>>(),
                t.low_elevation_centroid
                    .iter()
                    .map(|v| v.to_bits())
                    .collect::<Vec<_>>(),
            )
        };
        assert!(
            bits(&par) == bits(&serial),
            "{threads} threads differ from serial"
        );
    }
    eprintln!(
        "{} long faces bit-identical: serial and Rayon 1/2/4/8 threads",
        profiles.len()
    );
}
