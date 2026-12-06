//! Analytic and determinism checks for the Stage 3 face table port.

use ras_commander_fast_preprocess_core::{
    FaceRoughness, FaceTable, FaceTableParams, HydraulicProperties, Point, Units,
    compute_face_table, compute_face_table_multi_n, compute_face_tables,
};

fn params(laminar: f32, k_tol: f32) -> FaceTableParams {
    FaceTableParams {
        elev_tol: 0.01,
        conveyance_ratio_tol: k_tol,
        laminar_depth: laminar,
        units: Units::UsCustomary,
    }
}

fn pts(v: &[(f32, f32)]) -> Vec<Point> {
    v.iter().map(|&(x, y)| Point::new(x, y)).collect()
}

fn close(a: f32, b: f64, rel: f64) -> bool {
    ((a as f64) - b).abs() <= rel * b.abs().max(1.0)
}

#[test]
fn flat_profile_without_laminar_depth_is_one_dry_row() {
    let p = pts(&[(0.0, 5.0), (10.0, 5.0), (40.0, 5.0)]);
    let t = compute_face_table(&p, 0.05, &params(0.0, 0.02)).unwrap();
    assert_eq!(t.hydr_prop.len(), 1);
    let r = t.hydr_prop[0];
    assert_eq!(
        (
            r.elevation,
            r.area,
            r.top_width,
            r.wetted_perimeter,
            r.mann_n
        ),
        (5.0, 0.0, 40.0, 40.0, 0.05)
    );
    assert_eq!(t.minimum_elevation(), 5.0);
    assert_eq!(t.low_elevation_centroid().unwrap(), 20.0);
}

#[test]
fn flat_profile_with_laminar_depth_adds_rectangle_row() {
    let p = pts(&[(0.0, 5.0), (40.0, 5.0)]);
    let t = compute_face_table(&p, 0.05, &params(0.2, 0.02)).unwrap();
    assert_eq!(t.hydr_prop.len(), 2);
    let r = t.hydr_prop[1];
    assert_eq!(r.elevation, 5.0 + 0.2f32);
    assert_eq!(r.area, 40.0 * 0.2f32);
    assert_eq!(t.low_elevation_centroid().unwrap(), 20.0);
}

#[test]
fn low_elevation_centroid_uses_the_integrated_maximum_area() {
    let row = |area, centroid_x| HydraulicProperties {
        area,
        centroid_x,
        ..Default::default()
    };
    let mut table = FaceTable {
        geom_prop: Vec::new(),
        hydr_prop: vec![
            row(0.0, 0.0),
            row(4.0, 8.0),
            row(12.0, 24.0),
            row(160.0, 24.0),
        ],
    };
    assert_eq!(table.low_elevation_centroid().unwrap(), 16.0);
    // Lost contributions to the deepest row move the 5% lookup between the same lower rows.
    table.hydr_prop.last_mut().unwrap().area = 120.0;
    assert_eq!(table.low_elevation_centroid().unwrap(), 12.0);
}

#[test]
fn laminar_depth_inserts_knot_above_invert() {
    let p = pts(&[(0.0, 10.0), (10.0, 0.0), (20.0, 10.0)]);
    let off = compute_face_table(&p, 0.05, &params(0.0, 0.0)).unwrap();
    let on = compute_face_table(&p, 0.05, &params(0.2, 0.0)).unwrap();
    let z_off: Vec<f32> = off.geom_prop.iter().map(|r| r.elevation).collect();
    let z_on: Vec<f32> = on.geom_prop.iter().map(|r| r.elevation).collect();
    assert_eq!(z_off, vec![0.0, 10.0, 10.001]);
    assert_eq!(z_on, vec![0.0, 0.2, 10.0, 10.2]);
    // V-notch with unit side slopes: A = d^2 at depth d.
    assert!(close(on.geom_prop[1].area, 0.04, 1e-5));
}

#[test]
fn v_notch_geometry_matches_analytic() {
    let p = pts(&[(0.0, 10.0), (10.0, 0.0), (20.0, 10.0)]);
    let t = compute_face_table(&p, 0.05, &params(0.0, 0.0)).unwrap();
    let r = t.geom_prop[1];
    assert_eq!(r.elevation, 10.0);
    assert!(close(r.area, 100.0, 1e-6));
    assert!(close(r.top_width, 20.0, 1e-6));
    assert!(close(r.wetted_perimeter, 20.0 * 2f64.sqrt(), 1e-6));
    assert!(close(r.centroid_x, 10.0, 1e-6));
    assert_eq!(r.gr_intersects, 2);
}

#[test]
fn trapezoid_geometry_and_refined_table_are_consistent() {
    let p = pts(&[(0.0, 10.0), (5.0, 0.0), (15.0, 0.0), (20.0, 10.0)]);
    let t = compute_face_table(&p, 0.035, &params(0.0, 0.02)).unwrap();
    let top = t.geom_prop.iter().find(|r| r.elevation == 10.0).unwrap();
    assert!(close(top.area, 150.0, 1e-6));
    assert!(close(
        top.wetted_perimeter,
        10.0 + 2.0 * 125f64.sqrt(),
        1e-6
    ));

    // Every refined row must match the analytic trapezoid (top width 10 + d): A = 10 d + d^2 / 2.
    for r in &t.hydr_prop {
        let d = r.elevation as f64;
        if d > 0.0 && d <= 10.0 {
            assert!(
                close(r.area, d * (10.0 + 0.5 * d), 1e-4),
                "area at {d}: {}",
                r.area
            );
        }
    }
    let z: Vec<f32> = t.hydr_prop.iter().map(|r| r.elevation).collect();
    assert!(
        z.windows(2).all(|w| w[0] < w[1]),
        "elevations strictly increase: {z:?}"
    );
    assert_eq!(t.minimum_elevation(), 0.0);
    assert!(close(t.low_elevation_centroid().unwrap(), 10.0, 1e-6));
}

#[test]
fn multi_n_with_uniform_breakpoints_matches_single_n_geometry() {
    let p = pts(&[(0.0, 10.0), (5.0, 0.0), (15.0, 0.0), (20.0, 10.0)]);
    let mann = pts(&[(0.0, 0.04), (10.0, 0.04)]);
    let t = compute_face_table_multi_n(&p, &mann, 0.06, &params(0.0, 0.0)).unwrap();
    let s = compute_face_table(&p, 0.04, &params(0.0, 0.0)).unwrap();
    assert_eq!(t.geom_prop.len(), s.geom_prop.len());
    for (a, b) in t.geom_prop.iter().zip(&s.geom_prop) {
        assert_eq!(a.elevation, b.elevation);
        assert!(close(a.area, b.area as f64, 1e-6));
        assert!(close(a.wetted_perimeter, b.wetted_perimeter as f64, 1e-6));
        if a.area > 0.0 {
            assert!(close(a.mann_n, 0.04, 1e-6));
        }
    }
}

#[test]
fn multi_n_composite_lies_between_breakpoints() {
    let p = pts(&[(0.0, 10.0), (5.0, 0.0), (15.0, 0.0), (20.0, 10.0)]);
    let mann = pts(&[(0.0, 0.03), (10.0, 0.10)]);
    let t = compute_face_table_multi_n(&p, &mann, 0.06, &params(0.2, 0.02)).unwrap();
    for r in &t.hydr_prop {
        assert!(
            r.mann_n == 0.0 || (0.03..=0.10).contains(&r.mann_n),
            "n = {}",
            r.mann_n
        );
    }
}

/// Deterministic pseudo-random face profiles, including >1,000-point faces that take the
/// native parallel (racy) integration path.
fn synthetic_area(faces: usize) -> (Vec<[i32; 2]>, Vec<[f32; 2]>, Vec<f32>) {
    let mut state = 0x2545_F491_4F6C_DD1Du64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 40) as f32 / (1u64 << 24) as f32
    };
    let (mut info, mut values, mut n) = (Vec::new(), Vec::new(), Vec::new());
    for f in 0..faces {
        let count = if f % 97 == 0 {
            1500 + f % 700
        } else {
            2 + (next() * 60.0) as usize
        };
        info.push([values.len() as i32, count as i32]);
        let mut x = 0.0f32;
        for i in 0..count {
            let y = 100.0 + 5.0 * next() + if i == 0 || i == count - 1 { 3.0 } else { 0.0 };
            values.push([x, y]);
            x += 0.5 + 10.0 * next();
        }
        n.push(0.03 + 0.05 * next());
    }
    (info, values, n)
}

#[test]
fn batch_output_is_packed_in_face_order() {
    let (info, values, n) = synthetic_area(300);
    let p = params(0.2, 0.02);
    let packed =
        compute_face_tables(&info, &values, FaceRoughness::Single { face_n: &n }, &p).unwrap();
    assert_eq!(packed.info.len(), 300);
    let mut expect_start = 0;
    for (f, [start, count]) in packed.info.iter().copied().enumerate() {
        assert_eq!(start, expect_start, "face {f}");
        expect_start += count;
        let r = &packed.values[start as usize];
        assert_eq!(r[0].to_bits(), packed.minimum_elevation[f].to_bits());
        assert_eq!(r[3], n[f]);
    }
    assert_eq!(expect_start as usize, packed.values.len());
}

#[cfg(feature = "rayon")]
#[test]
fn batch_is_bit_identical_across_thread_counts() {
    use ras_commander_fast_preprocess_core::compute_face_tables_par;
    let (info, values, n) = synthetic_area(2000);
    let p = params(0.2, 0.02);
    let serial =
        compute_face_tables(&info, &values, FaceRoughness::Single { face_n: &n }, &p).unwrap();
    let bits = |t: &ras_commander_fast_preprocess_core::PackedFaceTables| -> Vec<u32> {
        let mut b: Vec<u32> = t.values.iter().flatten().map(|v| v.to_bits()).collect();
        b.extend(t.minimum_elevation.iter().map(|v| v.to_bits()));
        b.extend(t.low_elevation_centroid.iter().map(|v| v.to_bits()));
        b.extend(t.info.iter().flatten().map(|v| *v as u32));
        b
    };
    let reference = bits(&serial);
    for threads in [1, 2, 4, 8] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let par = pool
            .install(|| {
                compute_face_tables_par(&info, &values, FaceRoughness::Single { face_n: &n }, &p)
            })
            .unwrap();
        assert_eq!(bits(&par), reference, "{threads} threads");
    }
}
