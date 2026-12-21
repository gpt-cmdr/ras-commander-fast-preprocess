//! B1 regression guards for the bridge family of curves against native 7.0.2.
//! The free-flow checks solve headwater on the native free-flow discharges
//! with the HTAB property tables and the first-trial carry, then pin the
//! bitwise points and bound the residual of the rest. The cache must change
//! no bit.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{BridgeSolver, Friction, read_bridges};

const TABLES: &str = "Geometry/Structures/Property Tables";

fn root() -> PathBuf {
    std::env::var_os("RAS_PREPROCESS_BRIDGE_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
}

/// Free-flow headwater on the native discharges: the per-point bitwise
/// pattern and the maximum absolute residual.
fn free_flow(
    path: &PathBuf,
    name: &str,
    friction: Friction,
    seed: Option<[f32; 4]>,
) -> Result<(String, f64)> {
    let hdf = GeometryHdf::open(path)?;
    let mut bridge = read_bridges(&hdf, friction)?
        .into_iter()
        .find(|(id, _)| id == name)
        .expect("bridge present")
        .1?;
    bridge.set_friction(friction);
    let (info, values) = table(path, name)?;
    let count = usize::try_from(info[1])?;
    let native: Vec<[f32; 2]> = values[2..2 * (count - 1)]
        .chunks_exact(2)
        .map(|p| [p[0], p[1]])
        .collect();
    let mut cached = BridgeSolver::new(&bridge, true)?;
    let mut uncached = BridgeSolver::new(&bridge, false)?;
    cached.seed_previous(seed);
    uncached.seed_previous(seed);
    let mut pattern = String::new();
    let mut maximum = 0.0f64;
    // Free flow to the low chord: the low-flow methods alone.
    let low_chord = bridge.chords[1].0;
    for [flow, headwater] in native {
        if headwater >= low_chord {
            break;
        }
        let Ok(a) = cached.solve(flow, None) else {
            break;
        };
        let b = uncached.solve(flow, None)?;
        assert_eq!(
            a.stage.to_bits(),
            b.stage.to_bits(),
            "{name}: cache changed Q {flow}"
        );
        pattern.push(if a.stage.to_bits() == headwater.to_bits() {
            '1'
        } else {
            '0'
        });
        maximum = maximum.max((f64::from(a.stage) - f64::from(headwater)).abs());
    }
    Ok((pattern, maximum))
}

/// Checks the pattern exactly, so a change in either direction is reported.
#[allow(clippy::too_many_arguments)]
fn check(
    case: &str,
    file: &str,
    name: &str,
    friction: Friction,
    seed: Option<[f32; 4]>,
    expected: &str,
    bound: f64,
) -> Result<()> {
    let path = root().join(case).join(file);
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
        return Ok(());
    }
    let (pattern, maximum) = free_flow(&path, name, friction, seed)?;
    eprintln!("B1 {case} {name}: {pattern} max {maximum}");
    if std::env::var_os("B1_PRINT_ONLY").is_some() {
        return Ok(());
    }
    assert_eq!(pattern, expected, "{case} {name}: bitwise pattern");
    assert!(
        maximum <= bound,
        "{case} {name}: residual {maximum} ft exceeds {bound} ft"
    );
    Ok(())
}

const KENTWOOD: &str = "Beaver Creek, Kentwood (5.4)";

#[test]
fn bald_eagle_lock_haven_deck_only() -> Result<()> {
    use ras_commander_fast_preprocess_xs::bridge::{cleanup_headwater, htab_requests};

    let name = "Bald Eagle Cr., Lock Haven (103051)";
    let path = root()
        .join("be-bar-103051-deck-only")
        .join("BaldEagleDamBrk.g08.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&path)?;
    let bridge = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id == name)
        .expect("bridge present")
        .1?;
    let request = htab_requests(&hdf)?
        .into_iter()
        .find(|request| request.name == name)
        .expect("bridge HTAB request present");
    let (info, values) = table(&path, name)?;
    let (native_info, info_remainder) = info.as_chunks::<2>();
    let (native_values, values_remainder) = values.as_chunks::<2>();
    assert!(info_remainder.is_empty() && values_remainder.is_empty());
    assert_eq!(native_info.len(), 51);
    assert_eq!(native_values.len(), 884);
    let [0, 51] = native_info[0] else {
        panic!("expected a 51-row native free-flow curve")
    };
    let native_free = &native_values[..51];

    let mut cached = BridgeSolver::new(&bridge, true)?;
    let mut cold = BridgeSolver::new(&bridge, false)?;
    let mut replay = Vec::new();
    for &[q, _] in &native_free[1..50] {
        let stage = cold.solve(q, None)?.stage;
        assert_eq!(cached.solve(q, None)?.stage.to_bits(), stage.to_bits());
        replay.push(stage);
    }
    let pattern = |stages: &[f32], native: &[[f32; 2]]| -> String {
        assert_eq!(stages.len(), native.len());
        stages
            .iter()
            .zip(native)
            .map(|(stage, row)| {
                if stage.to_bits() == row[1].to_bits() {
                    '1'
                } else {
                    '0'
                }
            })
            .collect()
    };
    assert_eq!(
        pattern(&replay, &native_free[1..50]),
        "0011111111111111111111111111111111111110001110011"
    );
    assert!(replay[46] < replay[45]);
    cleanup_headwater(&mut replay);
    assert_eq!(replay[46].to_bits(), replay[45].to_bits());
    assert_eq!(
        pattern(&replay, &native_free[1..50]).matches('1').count(),
        42
    );
    let max_cleaned_error = replay
        .iter()
        .zip(&native_free[1..50])
        .map(|(stage, row)| (stage - row[1]).abs())
        .fold(0.0f32, f32::max);
    assert_eq!(max_cleaned_error, 0.003_112_793);

    let mut solver = BridgeSolver::new(&bridge, false)?;
    let free = solver.free_flow(request.free_flow_points)?;
    assert_eq!(free.range.maximum.to_bits(), 700_000.0f32.to_bits());
    assert_eq!(free.range.low.to_bits(), native_free[24][0].to_bits());
    assert_eq!(
        free.range.transition.map(f32::to_bits),
        Some(native_free[29][0].to_bits())
    );
    assert!(
        free.flow
            .iter()
            .map(|q| q.to_bits())
            .eq(native_free.iter().map(|row| row[0].to_bits()))
    );
    assert_eq!(
        pattern(&free.headwater, native_free),
        "111111111111111111111111111111111111111100011100111"
    );

    let curves = solver.submerged(&free, request.curves, request.curve_points, request.tw_max)?;
    let stored = solver.stored_curves(&free, &curves, request.curve_points as usize + 200);
    let mut packed_info = vec![[0, i32::try_from(free.flow.len())?]];
    let mut packed_values = free
        .flow
        .iter()
        .zip(&free.headwater)
        .map(|(&q, &h)| [q, h].map(f32::to_bits))
        .collect::<Vec<_>>();
    let mut submerged_pattern = String::new();
    for (curve, &[offset, count]) in stored.iter().zip(&native_info[1..]) {
        assert_eq!(curve.q.len(), curve.h.len());
        packed_info.push([
            i32::try_from(packed_values.len())?,
            i32::try_from(curve.q.len())?,
        ]);
        let start = usize::try_from(offset)?;
        let count = usize::try_from(count)?;
        let bits = curve
            .q
            .iter()
            .zip(&curve.h)
            .map(|(&q, &h)| [q, h].map(f32::to_bits));
        submerged_pattern.push(if curve.q.len() != count {
            '0'
        } else if bits.clone().eq(native_values[start..start + count]
            .iter()
            .map(|row| row.map(f32::to_bits)))
        {
            '1'
        } else {
            'v'
        });
        packed_values.extend(bits);
    }
    assert_eq!(stored.len(), 50);
    assert_eq!(
        submerged_pattern,
        "111111111111111111111v1111vvvv1vvvvvvv1vv11v111111"
    );
    assert_eq!(packed_info, native_info);
    assert_eq!(packed_values.len(), native_values.len());
    Ok(())
}

/// The deck-only Bald Eagle sloped-soffit fixture uses `Use High Standard Step`
/// and a sloped deck soffit, so production admission must refuse it explicitly
/// while diagnostic comparison (`bald_eagle_lock_haven_deck_only`) remains available.
#[test]
fn bald_eagle_lock_haven_deck_only_is_refused_by_production_admission() -> Result<()> {
    use ras_commander_fast_preprocess_xs::bridge::{
        validate_flat_bridge, validate_flat_bridge_structure,
    };

    let name = "Bald Eagle Cr., Lock Haven (103051)";
    let path = root()
        .join("be-bar-103051-deck-only")
        .join("BaldEagleDamBrk.g08.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&path)?;
    let whole_err = validate_flat_bridge(&hdf).unwrap_err();
    assert!(
        whole_err.to_string().contains("expected one bridge"),
        "unexpected whole-geometry refusal: {whole_err:#}"
    );
    let bridge_err = validate_flat_bridge_structure(&hdf, name).unwrap_err();
    let msg = bridge_err.to_string();
    assert!(
        msg.contains("Use High Standard Step") && msg.contains("sloped soffit"),
        "unexpected bridge-record refusal: {msg}"
    );
    Ok(())
}

/// Every point of the free-flow table is bitwise: 23 Yarnell answers, then
/// six energy answers (Yarnell invalid above the low chord).
#[test]
fn beaver_yarnell_free_flow() -> Result<()> {
    check(
        "beaver-yarnell",
        "beaver.g01.hdf",
        KENTWOOD,
        Friction::AverageConveyance,
        None,
        "11111111111111111111111111111",
        0.0,
    )
}

#[test]
fn bald_eagle_rectangular_openings() -> Result<()> {
    let file = "BaldEagle.g01.hdf";
    let mode = Friction::AverageConveyance;
    check(
        "bald-eagle",
        file,
        "Bald Eagle, Loc Hav (36713)",
        mode,
        None,
        "00111111111111111111111101111",
        0.0037,
    )?;
    check(
        "bald-eagle",
        file,
        "Bald Eagle, Loc Hav (58780)",
        mode,
        None,
        "000011111111111111111111111111111",
        0.0017,
    )
}

/// The NaN-start weir probes of Junction 9.55:
/// W7, W1 and W0 at HW max + 7, + 1 and + 0 on the upstream face with the
/// receiving energy 77.0172882 left by Butte Cr. and stage 84. W1 and W0
/// need the wetted part of the sloped end spans.
#[test]
fn junction_nan_start_weir_probes() -> Result<()> {
    let path = std::env::var_os("RAS_PREPROCESS_XS_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
        .join("junction")
        .join("JunctionHydraulics.g01.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&path)?;
    let bridge = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id == "Fall River, Lower Reach (9.55)")
        .expect("bridge present")
        .1?;
    let road = &bridge.high_flow.roadways[0];
    for (e, native) in [
        (95.0f32, 25_833.9219f32),
        (89.0, 7_829.38965),
        (88.0, 5_585.11768),
    ] {
        let w = road.flow(e, 77.017_288_2, 84.0).total;
        assert_eq!(w.to_bits(), native.to_bits(), "W at {e}: {w}");
    }
    Ok(())
}

fn table(path: &PathBuf, name: &str) -> Result<(Vec<i32>, Vec<f32>)> {
    let hdf = GeometryHdf::open(path)?;
    let file = hdf.file();
    let info = file
        .dataset(&format!("{TABLES}/{name}/Info"))?
        .read_array::<i32>()?
        .into_raw_vec_and_offset()
        .0;
    let values = file
        .dataset(&format!("{TABLES}/{name}/Values"))?
        .read_array::<f32>()?
        .into_raw_vec_and_offset()
        .0;
    Ok((info, values))
}

/// The free-flow grid from the native low-flow and transition discharges,
/// bitwise on every Beaver variant. Slope-2 and WSPRO have no transition
/// cluster: 32 equal divisions of point 34.
#[test]
fn beaver_free_flow_grid() -> Result<()> {
    use ras_commander_fast_preprocess_xs::bridge::free_flow_discharges;
    for (case, cluster) in [
        ("beaver-slope-1", true),
        ("beaver-slope-2", false),
        ("beaver-slope-3", true),
        ("beaver-slope-4", true),
        ("beaver-momentum", true),
        ("beaver-yarnell", true),
        ("beaver-pressure-weir", true),
        ("beaver-wspro", false),
    ] {
        let path = root().join(case).join("beaver.g01.hdf");
        if !path.is_file() {
            fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
            continue;
        }
        let (info, values) = table(&path, KENTWOOD)?;
        let native: Vec<f32> = (0..info[1] as usize).map(|i| values[2 * i]).collect();
        let (low, transition) = if cluster {
            (native[24], Some(native[29]))
        } else {
            (native[34], None)
        };
        let rust = free_flow_discharges(low, transition, 50_000.0, 50)?;
        assert_eq!(
            rust.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            native.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            "{case}: free-flow discharges"
        );
    }
    Ok(())
}

/// Yarnell from the exact native downstream stage of a Bald Eagle steady run
/// with bridge 58780 set to Yarnell (K 1.05): bitwise at every low-flow
/// profile. Tuples are (Q, native section-1 stage bits, native section-4
/// stage bits) from `bald-eagle-steady-yarnell/BaldEagle.p02.hdf`.
#[test]
fn bald_eagle_steady_yarnell() -> Result<()> {
    use ras_commander_fast_preprocess_xs::bridge::{YarnellReading, yarnell_stage};
    let path = root()
        .join("bald-eagle-steady-yarnell")
        .join("BaldEagle.g01.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge steady {}", path.display()));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&path)?;
    let name = "Bald Eagle, Loc Hav (58780)";
    let bridge = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id == name)
        .expect("bridge present")
        .1?;
    let k = bridge.methods.yarnell_k.expect("Yarnell K");
    for (flow, downstream, upstream) in [
        (2000.0f32, 0x440e_4156u32, 0x440e_41aau32),
        (3000.0, 0x440e_97ad, 0x440e_9817),
        (5000.0, 0x440f_18aa, 0x440f_1941),
        (10000.0, 0x440f_c492, 0x440f_c5f0),
        (15000.0, 0x4410_2cef, 0x4410_2f37),
        (20000.0, 0x4410_7bc2, 0x4410_7f29),
    ] {
        let y = yarnell_stage(
            &bridge,
            flow,
            f32::from_bits(downstream),
            k,
            YarnellReading::NATIVE,
        )?;
        assert_eq!(y.stage.to_bits(), upstream, "Q {flow}: Yarnell stage");
    }
    Ok(())
}

fn xs_root() -> PathBuf {
    std::env::var_os("RAS_PREPROCESS_XS_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
}

/// The range-search Qmax solve of Bridge Hydraulics (Q 50,000) by pressure
/// plus weir: every input and the method-4
/// headwater are bitwise. Rust's roadway crossing station is 1813.8993
/// against native 1813.89905, so some weir totals differ in the last bit,
/// but the converged common energy and the headwater are native's.
#[test]
fn beaver_pressure_weir_qmax() -> Result<()> {
    let path = root().join("beaver-slope-1").join("beaver.g01.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&path)?;
    let bridge = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id == KENTWOOD)
        .expect("bridge present")
        .1?;
    let stations: Vec<f32> = bridge.high_flow.roadways[1]
        .spans
        .iter()
        .map(|s| s.left)
        .collect();
    assert_eq!(stations[..6], [0.0, 89.0, 450.0, 647.0, 824.0, 1309.0]);
    let mut solver = BridgeSolver::new(&bridge, false)?;
    let p = solver.pressure(50_000.0, None, None)?;
    let bits = |v: f32| v.to_bits();
    assert_eq!(bits(p.tailwater), bits(217.328_003), "downstream stage");
    assert_eq!(
        bits(p.downstream_energy),
        bits(220.011_23),
        "downstream energy"
    );
    assert_eq!(bits(p.opening_area), bits(1_600.361_57), "opening area");
    assert_eq!(bits(p.pressure_energy), bits(248.285_995), "orifice energy");
    assert_eq!(p.face, 3, "downstream face only");
    let split = p.split.expect("combined");
    assert_eq!(split.trials.len(), 11);
    assert_eq!(bits(split.energy), bits(220.626_74), "common energy");
    assert_eq!(bits(p.stage), bits(218.771_622), "method-4 headwater");
    assert_eq!(bits(p.energy), bits(220.619_034), "headwater energy");
    Ok(())
}

/// Free-flow points 30 to 37 of `beaver-slope-1` (sluice plus weir: the
/// tailwater is below the downstream low chord), solved in order from the
/// native state before point 30 (call 40's carry stages and call 10's saved
/// split): all eight headwaters bitwise.
#[test]
fn beaver_sluice_weir_points() -> Result<()> {
    let path = root().join("beaver-slope-1").join("beaver.g01.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&path)?;
    let bridge = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id == KENTWOOD)
        .expect("bridge present")
        .1?;
    let (_, values) = table(&path, KENTWOOD)?;
    let mut solver = BridgeSolver::new(&bridge, false)?;
    solver.seed_previous(Some([212.255_951, 213.782_211, 214.992_844, 215.634_918]));
    solver.saved_split = Some((11_008.543, 3_453.478_52));
    for i in 30..=37 {
        let (q, native) = (values[2 * i], values[2 * i + 1]);
        let call = solver.call(q, None)?;
        assert_eq!(call.method as i32, 4, "point {i}");
        assert_eq!(
            call.headwater.to_bits(),
            native.to_bits(),
            "point {i}: {} vs {native}",
            call.headwater
        );
    }
    Ok(())
}

/// Compare each stored submerged curve generated by Rust from the geometry
/// with the native table. Each character summarizes one curve: '1' means
/// bitwise equal, 'v' means the values differ with the same row count, and
/// '0' means the row count differs.
#[test]
fn generated_stored_curves() -> Result<()> {
    let mut failures = Vec::new();
    for (case, friction, expected, packed_bitwise) in [
        (
            "beaver-slope-1",
            Friction::AverageConveyance,
            "11111111111111111111111111111111111111111111111111",
            true,
        ),
        (
            "beaver-slope-2",
            Friction::AverageSlope,
            "11111111111111111111111111111111111111111111111111",
            true,
        ),
        (
            "beaver-slope-3",
            Friction::GeometricMean,
            "11111111111111111111111111111111111111v11111111111",
            false,
        ),
        (
            "beaver-slope-4",
            Friction::HarmonicMean,
            "11111111111111111111111111111111111111111111111111",
            false,
        ),
        (
            "beaver-pressure-weir",
            Friction::AverageConveyance,
            "11111111111111111111111111111111111111111111111111",
            true,
        ),
        (
            "beaver-momentum",
            Friction::AverageConveyance,
            "11111111111111111111111111111111111111111111111111",
            false,
        ),
    ] {
        let path = root().join(case).join("beaver.g01.hdf");
        if !path.is_file() {
            fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
            continue;
        }
        let hdf = GeometryHdf::open(&path)?;
        let mut bridge = read_bridges(&hdf, friction)?
            .into_iter()
            .find(|(id, _)| id == KENTWOOD)
            .expect("bridge present")
            .1?;
        bridge.set_friction(friction);
        let (info, values) = table(&path, KENTWOOD)?;
        let mut solver = BridgeSolver::new(&bridge, false)?;
        let free = solver.free_flow(50)?;
        let curves = solver.submerged(&free, 50, 20, 220.0)?;
        let stored = solver.stored_curves(&free, &curves, 220);
        let pattern: String = stored
            .iter()
            .enumerate()
            .map(|(i, c)| {
                let (s0, n) = (info[2 * (i + 1)] as usize, info[2 * (i + 1) + 1] as usize);
                if c.q.len() != n {
                    '0'
                } else if (0..n).all(|k| {
                    values[2 * (s0 + k)].to_bits() == c.q[k].to_bits()
                        && values[2 * (s0 + k) + 1].to_bits() == c.h[k].to_bits()
                }) {
                    '1'
                } else {
                    'v'
                }
            })
            .collect();
        eprintln!("B1 stored {case}: {pattern}");
        if pattern != expected {
            failures.push(format!("{case}: {pattern} (expected {expected})"));
        }
        if packed_bitwise {
            let mut packed_info = Vec::with_capacity(2 * (stored.len() + 1));
            let mut packed_values = Vec::with_capacity(values.len());
            let mut offset = 0i32;
            packed_info.push(offset);
            packed_info.push(i32::try_from(free.flow.len())?);
            offset += i32::try_from(free.flow.len())?;
            for (&q, &h) in free.flow.iter().zip(&free.headwater) {
                packed_values.push(q.to_bits());
                packed_values.push(h.to_bits());
            }
            for curve in &stored {
                packed_info.push(offset);
                packed_info.push(i32::try_from(curve.q.len())?);
                offset += i32::try_from(curve.q.len())?;
                for (&q, &h) in curve.q.iter().zip(&curve.h) {
                    packed_values.push(q.to_bits());
                    packed_values.push(h.to_bits());
                }
            }
            assert_eq!(packed_info, info, "{case}: packed Info");
            assert_eq!(
                packed_values,
                values.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                "{case}: packed Values"
            );
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
    Ok(())
}

/// The fast-unsteady fixtures built this round from `RasExamples`
/// (JunctionHydraulics p01 and p02, 3ReachUnsteady p01; native 7.0.2, two
/// identical runs each): every bridge's status and refusal reason. Their
/// structure property tables are byte-identical to the `junction` 1D
/// fixture's, so they add no new bridge case. UnsteadyEncroachment p02 does
/// not preprocess natively (it asks for a base plan's results).
#[test]
fn fast_unsteady_fixture_bridges() -> Result<()> {
    let reference = xs_root()
        .join("junction")
        .join("JunctionHydraulics.g01.hdf");
    for (case, file) in [
        ("junctionhyd-p01", "JunctionHydraulics.g01.hdf"),
        ("junctionhyd-p02", "JunctionHydraulics.g02.hdf"),
        ("3reach-p01", "3ReachUnsteady.g01.hdf"),
    ] {
        let path = root().join(case).join(file);
        if !path.is_file() || !reference.is_file() {
            fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
            continue;
        }
        let hdf = GeometryHdf::open(&path)?;
        let status: Vec<(String, Option<String>)> =
            read_bridges(&hdf, Friction::AverageConveyance)?
                .into_iter()
                .map(|(id, b)| (id, b.err().map(|e| format!("{e:#}"))))
                .collect();
        assert_eq!(status.len(), 3, "{case}");
        let reason = |name: &str| {
            status
                .iter()
                .find(|(id, _)| id == name)
                .expect("structure")
                .1
                .clone()
        };
        assert!(
            reason("Butte Cr., Butte Cr. (0.22)").is_none(),
            "{case}: {status:?}"
        );
        assert!(
            reason("Fall River, Lower Reach (9.55)").is_none(),
            "{case}: {status:?}"
        );
        assert!(
            reason("Fall River, Upper Reach (10.1)").is_some_and(|r| r.contains("Culvert")),
            "{case}: {status:?}"
        );
        for name in [
            "Butte Cr., Butte Cr. (0.22)",
            "Fall River, Lower Reach (9.55)",
            "Fall River, Upper Reach (10.1)",
        ] {
            assert_eq!(
                table(&path, name)?,
                table(&reference, name)?,
                "{case} {name}"
            );
        }
    }
    Ok(())
}

#[test]
fn butte_creek_automatic_maximum_discharge() -> Result<()> {
    let path = root()
        .join("junctionhyd-p01")
        .join("JunctionHydraulics.g01.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
        return Ok(());
    }
    let name = "Butte Cr., Butte Cr. (0.22)";
    let hdf = GeometryHdf::open(&path)?;
    let bridge = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id == name)
        .expect("Butte Creek bridge")
        .1?;
    let range = BridgeSolver::new(&bridge, false)?.range()?;
    for (i, flow, stage, energy) in [
        (0, 15_074.023_f32, 94.662_62_f32, 97.210_815_f32),
        (6, 7_824.962_f32, 90.140_366_f32, 91.833_984_f32),
    ] {
        let call = &range.calls[i];
        assert_eq!(call.flow.to_bits(), flow.to_bits());
        assert_eq!(call.headwater.to_bits(), stage.to_bits());
        assert_eq!(call.energy.to_bits(), energy.to_bits());
    }
    let control_flow = range.maximum / 100.0;
    let control = range
        .calls
        .iter()
        .find(|call| call.flow == control_flow)
        .expect("low-flow range trial");
    assert_eq!(
        control.method,
        ras_commander_fast_preprocess_xs::bridge::MethodCode::Momentum
    );
    assert!((control.headwater - 74.773_8).abs() <= 0.002);
    assert!((range.transition.expect("pressure transition") - 622.961_7).abs() <= 0.32);
    assert!((range.low - 302.799_07).abs() <= 0.02);
    let (info, values) = table(&path, name)?;
    let last_free_flow_row = usize::try_from(info[0] + info[1] - 1)?;
    assert_eq!(
        range.maximum.to_bits(),
        values[2 * last_free_flow_row].to_bits()
    );
    Ok(())
}

/// The blank inlet coefficient uses the native depth-ratio curve. Compare
/// both columns of the generated free-flow and submerged blocks, including
/// the range and tailwater grids.
#[test]
fn fall_river_automatic_sluice_coefficient() -> Result<()> {
    use ras_commander_fast_preprocess_xs::bridge::htab_requests;

    let path = root()
        .join("junctionhyd-p01")
        .join("JunctionHydraulics.g01.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&path)?;
    let name = "Fall River, Lower Reach (9.55)";
    let req = htab_requests(&hdf)?
        .into_iter()
        .find(|request| request.name == name)
        .expect("Fall River HTAB request");
    let bridge = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id == name)
        .expect("Fall River bridge")
        .1?;
    assert!(bridge.high_flow.cd_sluice.is_nan());
    let mut solver = BridgeSolver::new(&bridge, false)?;
    let free = solver.free_flow(req.free_flow_points)?;
    let (index, packed) = table(&path, name)?;
    let native = |curve: usize| {
        let offset = index[2 * curve] as usize;
        let rows = index[2 * curve + 1] as usize;
        &packed[2 * offset..2 * (offset + rows)]
    };
    let bits = |flow: &[f32], stage: &[f32]| {
        flow.iter()
            .zip(stage)
            .flat_map(|(&q, &w)| [q.to_bits(), w.to_bits()])
            .collect::<Vec<_>>()
    };
    assert_eq!(
        bits(&free.flow, &free.headwater),
        native(0).iter().map(|q| q.to_bits()).collect::<Vec<_>>()
    );

    let curves = solver.submerged(&free, req.curves, req.curve_points, req.tw_max)?;
    let stored = solver.stored_curves(&free, &curves, req.curve_points as usize + 200);
    assert_eq!(stored.len() + 1, index.len() / 2);
    for (i, curve) in stored.iter().enumerate() {
        assert_eq!(
            bits(&curve.q, &curve.h),
            native(i + 1)
                .iter()
                .map(|q| q.to_bits())
                .collect::<Vec<_>>(),
            "submerged curve {}",
            i + 1
        );
    }
    Ok(())
}

/// Native defect B-1 (`docs/native-defects.md`) under the end rule: the correction stores
/// the end-rule solve's own code. On every Beaver variant the inherited
/// and the solved codes are both pressure codes, so the stored curves are
/// bit-identical with and without `--correct-transition-method-code`.
#[test]
fn transition_method_code_correction_is_neutral_on_beaver() -> Result<()> {
    for (case, friction) in [
        ("beaver-slope-1", Friction::AverageConveyance),
        ("beaver-slope-2", Friction::AverageSlope),
        ("beaver-slope-3", Friction::GeometricMean),
        ("beaver-slope-4", Friction::HarmonicMean),
        ("beaver-pressure-weir", Friction::AverageConveyance),
        ("beaver-momentum", Friction::AverageConveyance),
    ] {
        let path = root().join(case).join("beaver.g01.hdf");
        if !path.is_file() {
            fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
            continue;
        }
        let hdf = GeometryHdf::open(&path)?;
        let mut bridge = read_bridges(&hdf, friction)?
            .into_iter()
            .find(|(id, _)| id == KENTWOOD)
            .expect("bridge present")
            .1?;
        bridge.set_friction(friction);
        let run = |correct: bool| -> Result<(Vec<Vec<u8>>, Vec<(Vec<u32>, Vec<u32>)>)> {
            let mut solver = BridgeSolver::new(&bridge, false)?;
            solver.correct_transition_codes = correct;
            let free = solver.free_flow(50)?;
            let curves = solver.submerged(&free, 50, 20, 220.0)?;
            let codes = curves.iter().map(|c| c.methods.clone()).collect();
            let stored = solver
                .stored_curves(&free, &curves, 220)
                .iter()
                .map(|c| {
                    (
                        c.q.iter().map(|v| v.to_bits()).collect(),
                        c.h.iter().map(|v| v.to_bits()).collect(),
                    )
                })
                .collect();
            Ok((codes, stored))
        };
        let (native_codes, native) = run(false)?;
        let (corrected_codes, corrected) = run(true)?;
        let changed = native_codes
            .iter()
            .zip(&corrected_codes)
            .filter(|(a, b)| a != b)
            .count();
        eprintln!("B1 B-1 {case}: {changed} curves with a different method code");
        assert_eq!(native, corrected, "{case}: stored curves");
    }
    Ok(())
}

/// `beaver-momentum` call 421: the momentum target
/// is the native routine field A in table mode at the downstream section (210.938843),
/// Q'^2 beta / (g A) plus the interpolated hydrostatic-moment column over
/// the panels that count toward the top width: 2,507.39795 (moment
/// 2,483.53076). The downstream face's table-mode base term at the step-1
/// start (210.941406) is 2,348.64258. Both bitwise.
#[test]
fn beaver_momentum_table_target() -> Result<()> {
    let path = root().join("beaver-momentum").join("beaver.g01.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&path)?;
    let bridge = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id == KENTWOOD)
        .expect("bridge present")
        .1?;
    let specs = bridge.table_specs();
    let flow = f32::from_bits(0x4444_ebd5);
    let section = ras_commander_fast_preprocess_xs::bridge::MomentumTable::build(
        &bridge.sections()[0],
        &specs[0],
    )?;
    let target = section
        .base(f32::from_bits(0x4352_f058), flow)
        .expect("above row 0");
    eprintln!("B1 momentum target {target:?}");
    assert_eq!(target.force.to_bits(), 0x451c_b65e, "target");
    assert_eq!(target.moment.to_bits(), 0x451b_387e, "moment");
    let face = ras_commander_fast_preprocess_xs::bridge::MomentumTable::build(
        &bridge.sections()[1],
        &specs[1],
    )?;
    let base = face
        .base(f32::from_bits(0x4352_f100), flow)
        .expect("above row 0");
    assert_eq!(base.force.to_bits(), 0x4512_ca48, "face base");
    Ok(())
}

#[test]
fn beaver_wspro_generates_bridge_curves() -> Result<()> {
    let path = root().join("beaver-wspro").join("beaver.g01.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("bridge HTAB {}", path.display()));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&path)?;
    let bridge = read_bridges(&hdf, Friction::AverageConveyance)?
        .into_iter()
        .find(|(id, _)| id == KENTWOOD)
        .expect("Beaver Creek bridge present")
        .1?;
    assert!(bridge.methods.wspro);
    assert_eq!(bridge.methods.selected, 3);
    let mut solver = BridgeSolver::new(&bridge, false)?;
    let free = solver.free_flow(50)?;
    let curves = solver.submerged(&free, 50, 20, 220.0)?;
    let (native_info, native_values) = table(&path, KENTWOOD)?;
    assert_eq!(free.flow.len(), usize::try_from(native_info[1])?);
    assert_eq!(curves.len() + 1, native_info.len() / 2);
    assert_eq!(free.headwater[0].to_bits(), native_values[1].to_bits());
    assert!(free.calls.iter().any(|call| call.method as i32 == 3));
    assert!(free.headwater.iter().all(|stage| stage.is_finite()));
    Ok(())
}
