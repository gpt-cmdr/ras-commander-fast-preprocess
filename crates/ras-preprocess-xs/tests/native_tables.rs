//! Whole-geometry 1D tables for write-back against native HEC-RAS 7.0.2.
//!
//! [`tables`] must produce every native cross-section dataset of a geometry,
//! with the native shape and every stored element bit for bit, including the
//! flow-distribution padding and trailing row. A geometry with any refused
//! item is refused as a whole. The fixtures come from an AVX2/FMA host, so
//! the tests select the `l9` power body.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, Refused, Values, compare_topology, compile_topology, compile_topology_unchecked,
    junction_layouts, read_geometry, read_topology_input, set_power_body, tables,
};

fn fixtures() -> PathBuf {
    std::env::var_os("RAS_PREPROCESS_XS_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
}

/// The S2 fixtures (inline structures, lids, pilots, end walls).
fn s2() -> PathBuf {
    std::env::var_os("RAS_PREPROCESS_S2_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
}

/// Native 1D datasets of a fixture: every dataset of the three groups.
fn native_paths(hdf: &GeometryHdf) -> Result<Vec<String>> {
    let mut out = Vec::new();
    for group in [
        "Geometry/Cross Sections/Property Tables",
        "Geometry/Cross Sections/Flow Distribution",
        "Geometry/GeomPreprocess/XSEC Properties",
    ] {
        let (_, datasets) = hdf.file().group(group)?.member_names()?;
        out.extend(datasets.into_iter().map(|d| format!("{group}/{d}")));
    }
    out.sort();
    Ok(out)
}

fn run_in(
    dir: PathBuf,
    geometry: &str,
    text: Option<&str>,
) -> Result<Option<Result<ras_commander_fast_preprocess_xs::Tables>>> {
    set_power_body(PowerBody::L9);
    let path = dir.join(geometry);
    if !path.is_file() {
        fixture_policy::missing(format_args!("1D tables {}", path.display()));
        return Ok(None);
    }
    let hdf = GeometryHdf::open(&path)?;
    let g = read_geometry(&hdf)?;
    let layouts = text
        .filter(|_| !g.junctions.is_empty())
        .map(|t| std::fs::read_to_string(dir.join(t)).map_err(anyhow::Error::from))
        .transpose()?
        .map(|t| junction_layouts(&t))
        .transpose()?;
    Ok(Some(tables(&g, layouts.as_deref())))
}

fn assert_native(case: &str, geometry: &str, text: Option<&str>) -> Result<()> {
    assert_native_in(fixtures().join(case), geometry, text)
}

fn assert_native_in(dir: PathBuf, geometry: &str, text: Option<&str>) -> Result<()> {
    let case = dir.display().to_string();
    let Some(result) = run_in(dir.clone(), geometry, text)? else {
        return Ok(());
    };
    let hdf = GeometryHdf::open(dir.join(geometry))?;
    assert_native_tables(&case, &hdf, &result?)
}

fn assert_native_tables(
    case: &str,
    hdf: &GeometryHdf,
    t: &ras_commander_fast_preprocess_xs::Tables,
) -> Result<()> {
    let mut ours: Vec<String> = t.datasets.iter().map(|d| d.path.clone()).collect();
    ours.sort();
    assert_eq!(ours, native_paths(hdf)?, "{case}: dataset inventory");
    for table in &t.datasets {
        let ds = hdf.file().dataset(&table.path)?;
        let shape: Vec<usize> = ds.shape().iter().map(|&n| n as usize).collect();
        assert_eq!(table.shape, shape, "{case}: {} shape", table.path);
        match &table.values {
            Values::F32(v) => {
                let native = ds.read_array::<f32>()?.into_raw_vec_and_offset().0;
                let bad = v
                    .iter()
                    .zip(&native)
                    .filter(|(a, b)| a.to_bits() != b.to_bits())
                    .count();
                assert_eq!(bad, 0, "{case}: {} has {bad} unequal elements", table.path);
            }
            Values::I32(v) => {
                let native = ds.read_array::<i32>()?.into_raw_vec_and_offset().0;
                assert_eq!(v, &native, "{case}: {}", table.path);
            }
        }
    }
    Ok(())
}

fn assert_refused(case: &str, geometry: &str, text: Option<&str>, reasons: usize) -> Result<()> {
    assert_refused_in(fixtures().join(case), geometry, text, reasons)
}

fn assert_refused_in(
    dir: PathBuf,
    geometry: &str,
    text: Option<&str>,
    reasons: usize,
) -> Result<()> {
    let case = dir.display().to_string();
    let Some(result) = run_in(dir, geometry, text)? else {
        return Ok(());
    };
    let error = result.expect_err("geometry with refused items must be refused");
    let refused = error.downcast_ref::<Refused>().expect("a Refused error");
    assert_eq!(refused.reasons.len(), reasons, "{case}: {refused}");
    Ok(())
}

#[test]
fn bald_eagle_writes_every_native_table() -> Result<()> {
    assert_native("eagle", "BaldEagle.g01.hdf", None)
}

#[test]
fn junction_writes_every_native_table() -> Result<()> {
    assert_native(
        "junction",
        "JunctionHydraulics.g01.hdf",
        Some("JunctionHydraulics.g01"),
    )
}

#[test]
fn junction_without_text_geometry_is_refused() -> Result<()> {
    assert_refused("junction", "JunctionHydraulics.g01.hdf", None, 1)
}

#[test]
fn beaver_creek_writes_every_native_table() -> Result<()> {
    // River station 5.13 combines a permanent ineffective block with a levee.
    assert_native("bridge", "beaver.g01.hdf", None)
}

fn multiple_opening_fixture(filename: &str) -> Option<PathBuf> {
    let dir = std::env::var_os("RAS_PREPROCESS_MULTIPLE_OPENING_FIXTURE")
        .map(PathBuf::from)
        .unwrap_or_else(|| fixtures().join("multiple-openings"));
    let path = dir.join(filename);
    if !path.is_file() {
        fixture_policy::missing(format_args!("multiple-opening fixture {}", path.display()));
        return None;
    }
    Some(path)
}

// The line arguments identify point-count records in the frozen native
// beaver.x02 that RAS wrote for the modified (multiple-opening) geometry.
fn native_profile_at(lines: &[&str], count_line: usize) -> Result<Vec<[f32; 2]>> {
    let count = lines[count_line - 1].trim().parse::<usize>()?;
    let words = lines[count_line..count_line + count.div_ceil(5)]
        .iter()
        .flat_map(|line| line.as_bytes().as_chunks::<8>().0)
        .take(2 * count)
        .map(|word| Ok(std::str::from_utf8(word)?.trim().parse::<f32>()?))
        .collect::<Result<Vec<_>>>()?;
    assert_eq!(words.len(), 2 * count);
    Ok(words.as_chunks::<2>().0.to_vec())
}

#[test]
fn multiple_opening_bridge_faces_match_native() -> Result<()> {
    use ras_commander_fast_preprocess_xs::bridge::Friction;
    use ras_commander_fast_preprocess_xs::multiple_openings::{
        bridge_candidates, bridge_face_profiles,
    };

    let Some(path) = multiple_opening_fixture("beaver.g02.hdf") else {
        return Ok(());
    };
    let run_path = path.with_file_name("beaver.x02");
    if !run_path.is_file() {
        fixture_policy::missing(format_args!(
            "multiple-opening run file {}",
            run_path.display()
        ));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&path)?;
    let crossings = bridge_face_profiles(&hdf)?;
    let [(crossing, faces)] = crossings.as_slice() else {
        panic!("expected one multiple-opening crossing");
    };
    assert_eq!(crossing, "Beaver Creek, Kentwood (5.4)");
    let [main, relief] = faces.as_slice() else {
        panic!("expected two bridge openings");
    };
    assert_eq!([main.opening_index, relief.opening_index], [1, 2]);

    let candidates = bridge_candidates(&hdf, Friction::AverageConveyance)?;
    let [(candidate_name, candidates)] = candidates.as_slice() else {
        panic!("expected one crossing with bridge candidates");
    };
    assert_eq!(candidate_name, crossing);
    assert_eq!(candidates.len(), 2);
    for ((index, candidate), face) in candidates.iter().zip(faces) {
        assert_eq!(*index, face.opening_index);
        for (source, expected) in candidate.open_faces().iter().zip(face.open.iter().rev()) {
            assert_eq!(&source.points, expected);
        }
        for (source, expected) in candidate.sections()[1..3]
            .iter()
            .zip(face.with_piers.iter().rev())
        {
            assert_eq!(&source.points, expected);
        }
    }
    assert_eq!(candidates[0].1.methods.momentum_cd, Some(2.0));
    assert_eq!(candidates[0].1.methods.yarnell_k, Some(1.25));
    assert!(!candidates[0].1.methods.high_energy);
    assert_eq!(candidates[1].1.methods.momentum_cd, None);
    assert!(candidates[1].1.methods.high_energy);

    let run = std::fs::read_to_string(run_path)?;
    let lines: Vec<_> = run.lines().collect();
    for (actual, counts) in [
        (&main.open, [245, 289]),
        (&main.with_piers, [267, 311]),
        (&relief.open, [374, 408]),
        (&relief.with_piers, [388, 423]),
    ] {
        for (points, line) in actual.iter().zip(counts) {
            let native = native_profile_at(&lines, line)?;
            assert_eq!(points.len(), native.len(), "native record at line {line}");
            for (i, (a, b)) in points.iter().zip(native).enumerate() {
                assert_eq!(
                    a.map(f32::to_bits),
                    b.map(f32::to_bits),
                    "native record at line {line}, point {i}",
                );
            }
        }
    }
    Ok(())
}

#[test]
fn multiple_opening_rating_grids_match_native() -> Result<()> {
    use ras_commander_fast_preprocess_xs::{
        bridge::SectionHydraulics,
        multiple_openings::{default_submerged_tailwaters, free_flow_discharges},
    };

    let Some(path) = multiple_opening_fixture("beaver.g02.hdf") else {
        return Ok(());
    };
    set_power_body(PowerBody::L9);
    let hdf = GeometryHdf::open(&path)?;
    let family = "Geometry/Structures/Property Tables/Beaver Creek, Kentwood (5.4)";
    let values = hdf
        .file()
        .dataset(&format!("{family}/Values"))?
        .read_array::<f32>()?;
    let info = hdf
        .file()
        .dataset(&format!("{family}/Info"))?
        .read_array::<i32>()?;
    assert_eq!(info.shape(), [51, 2]);
    assert_eq!(values.shape(), [1137, 2]);
    // Range endpoints observed in the native free-flow curve, at rows 35 and 50.
    let flow = free_flow_discharges(
        50,
        Some(f32::from_bits(0x46938a0d)),
        f32::from_bits(0x4786c4cc),
    )?;
    for (i, q) in flow.iter().enumerate() {
        assert_eq!(q.to_bits(), values[[i, 0]].to_bits(), "flow row {}", i + 1);
    }

    let geometry = read_geometry(&hdf)?;
    let downstream = geometry
        .sections
        .iter()
        .find(|s| s.rs.trim() == "5.39")
        .expect("Kentwood downstream approach section");
    let downstream = SectionHydraulics::new(downstream)?;
    let stages = default_submerged_tailwaters(&downstream, flow[1], values[[49, 1]], 50)?;
    for (i, stage) in stages.iter().enumerate() {
        let start = usize::try_from(info[[i + 1, 0]])?;
        assert_eq!(0, values[[start, 0]].to_bits());
        assert_eq!(
            stage.to_bits(),
            values[[start, 1]].to_bits(),
            "tailwater row {}",
            i + 1
        );
    }
    Ok(())
}

#[test]
fn multiple_opening_single_segment_rating_grid_matches_native() -> Result<()> {
    use ras_commander_fast_preprocess_xs::multiple_openings::free_flow_discharges;

    let Some(path) = multiple_opening_fixture("beaver-hw215.g02.hdf") else {
        return Ok(());
    };
    let hdf = GeometryHdf::open(&path)?;
    let family = "Geometry/Structures/Property Tables/Beaver Creek, Kentwood (5.4)";
    let values = hdf
        .file()
        .dataset(&format!("{family}/Values"))?
        .read_array::<f32>()?;
    assert_eq!(values.shape(), [800, 2]);
    let discharges = free_flow_discharges(50, None, f32::from_bits(0x466e146a))?;
    for (i, discharge) in discharges.iter().enumerate() {
        assert_eq!(
            discharge.to_bits(),
            values[[i, 0]].to_bits(),
            "flow row {}",
            i + 1,
        );
    }
    Ok(())
}

#[test]
fn multiple_opening_connectivity_matches_native() -> Result<()> {
    let Some(path) = multiple_opening_fixture("beaver.g02.hdf") else {
        return Ok(());
    };
    let hdf = GeometryHdf::open(&path)?;
    let input = read_topology_input(&hdf, None)?;
    let topology = compile_topology_unchecked(&input, &[])?;
    let compared = compare_topology(&hdf, &topology)?;
    assert!(!compared.is_empty());
    let unequal: Vec<_> = compared
        .iter()
        .filter(|(_, status)| status != "bitwise")
        .collect();
    assert!(
        unequal.is_empty(),
        "multiple-opening connectivity: {unequal:?}"
    );

    // The connectivity diagnostic cannot authorize a write while the crossing's
    // combined rating family is still unqualified.
    assert!(compile_topology(&input, &[]).is_err());
    let geometry = read_geometry(&hdf)?;
    assert!(
        tables(&geometry, None)
            .err()
            .is_some_and(|e| e.is::<Refused>())
    );
    Ok(())
}

#[test]
fn multiple_opening_wetted_areas_supply_initial_flows() -> Result<()> {
    use ras_commander_fast_preprocess_xs::multiple_openings::initial_flow_distribution;

    let Some(path) = multiple_opening_fixture("beaver.g02.hdf") else {
        return Ok(());
    };
    set_power_body(PowerBody::L9);
    let hdf = GeometryHdf::open(path)?;
    let low = initial_flow_distribution(&hdf, 207.0, 1000.0)?;
    assert_eq!(
        low,
        [(
            "Beaver Creek, Kentwood (5.4)".into(),
            vec![0.0, 1000.0, 0.0]
        )]
    );

    let wet = initial_flow_distribution(&hdf, 214.0, 5000.0)?;
    let flows = &wet[0].1;
    assert_eq!(flows.len(), 3);
    assert!(flows.iter().all(|&flow| flow > 0.0), "{flows:?}");
    assert!((flows.iter().sum::<f32>() - 5000.0).abs() < 0.001);
    assert!(flows[1] > flows[0] && flows[1] > flows[2], "{flows:?}");
    Ok(())
}

#[test]
fn multiple_opening_weighted_headwater_inverts_the_unsteady_approach_energy() -> Result<()> {
    use ras_commander_fast_preprocess_xs::bridge::SectionHydraulics;
    use ras_commander_fast_preprocess_xs::multiple_openings::flow_weighted_headwater;

    let Some(path) = multiple_opening_fixture("beaver.g02.hdf") else {
        return Ok(());
    };
    set_power_body(PowerBody::L9);
    let hdf = GeometryHdf::open(path)?;
    let values = hdf
        .file()
        .dataset("Geometry/Structures/Property Tables/Beaver Creek, Kentwood (5.4)/Values")?
        .read_array::<f32>()?;
    let (flow, stage) = (values[[7, 0]], values[[7, 1]]);
    let geometry = read_geometry(&hdf)?;
    let upstream = geometry
        .sections
        .iter()
        .find(|s| s.rs.trim() == "5.41")
        .expect("Kentwood upstream approach section");
    let upstream = SectionHydraulics::new(upstream)?;
    let energy = upstream.energy(stage, flow)?;
    // Equal flows at two synthetic energies give the energy of the
    // selected unsteady point. The dry opening must add no energy.
    let half = flow * 0.5;
    let opening = [
        (half, energy - 0.05),
        (half, energy + 0.05),
        (0.0, energy + 2.0),
    ];
    let computed = flow_weighted_headwater(&upstream, &opening)?;
    assert!(
        (computed - stage).abs() < 0.01,
        "headwater {computed}, reference {stage}"
    );
    Ok(())
}

#[test]
fn multiple_opening_cross_section_tables_match_native() -> Result<()> {
    let Some(path) = multiple_opening_fixture("beaver.g02.hdf") else {
        return Ok(());
    };
    set_power_body(PowerBody::L9);
    let hdf = GeometryHdf::open(path)?;
    let mut geometry = read_geometry(&hdf)?;
    // Compare only the cross-section datasets while the structure family
    // and the production entry points remain subject to qualification.
    geometry
        .unsupported
        .retain(|reason| *reason != "structure type not established for the 1D tables");
    assert_native_tables("MULTOPEN.g02", &hdf, &tables(&geometry, None)?)
}

#[test]
fn multiple_opening_authored_crossing_balances_real_openings() -> Result<()> {
    use ras_commander_fast_preprocess_xs::bridge::Friction;
    use ras_commander_fast_preprocess_xs::multiple_openings::{
        ApproachFace, AuthoredOpening, CrossingSettings, read_authored_crossing,
    };

    // Authored geometry only: runs on the 7.0.2 oracle and on the retained
    // 7.0.1 authored-scope copy. Not a native comparison.
    let Some(path) = multiple_opening_fixture("beaver.g02.hdf") else {
        return Ok(());
    };
    set_power_body(PowerBody::L9);
    let hdf = GeometryHdf::open(path)?;
    let authored = read_authored_crossing(&hdf, 0, Friction::AverageConveyance)?;
    assert_eq!(authored.crossing.name, "Beaver Creek, Kentwood (5.4)");
    assert_eq!(authored.approaches[0].rs.trim(), "5.41");
    assert_eq!(authored.approaches[1].rs.trim(), "5.39");
    assert!(matches!(
        authored.openings.as_slice(),
        [
            AuthoredOpening::Culvert(_),
            AuthoredOpening::Bridge(_),
            AuthoredOpening::Bridge(_)
        ]
    ));
    let ranges = [ApproachFace::Upstream, ApproachFace::Downstream]
        .map(|face| authored.crossing.stagnation_ranges(face));
    let ranges = [ranges[0].as_ref().unwrap(), ranges[1].as_ref().unwrap()];

    let mut evaluator = authored.evaluator(CrossingSettings::default())?;
    let mut previous = f32::NEG_INFINITY;
    for discharge in [1000.0f32, 5000.0, 12000.0, 30000.0] {
        let point = evaluator.solve(discharge, None)?;
        let total: f32 = point.discharges.iter().sum();
        assert!((total - discharge).abs() <= 1.0e-3 * discharge, "{point:?}");
        let flowing: Vec<f32> = point.energies.iter().flatten().copied().collect();
        let spread = flowing.iter().copied().fold(f32::MIN, f32::max)
            - flowing.iter().copied().fold(f32::MAX, f32::min);
        assert!(point.balance_converged && spread <= 0.05, "{point:?}");
        assert!(point.point.headwater > previous, "{point:?}");
        previous = point.point.headwater;
        for (stations, ranges) in [&point.stagnation.upstream, &point.stagnation.downstream]
            .into_iter()
            .zip(ranges)
        {
            for (station, range) in stations.iter().zip(ranges) {
                assert!((range.left..=range.right).contains(station), "{point:?}");
            }
        }
        // The authored ineffective areas at 5.41 (216.4 ft) cover both
        // upstream overlaps. Below them the stagnation points sit at a
        // limit; once the headwater overtops them the main/relief point
        // floats inside its overlap.
        let [_, relief] = point.stagnation.upstream[..] else {
            panic!("expected two upstream stagnation points");
        };
        if point.point.headwater < 216.4 {
            assert!(relief == 700.0 || relief == 880.0, "{point:?}");
        } else {
            assert!(relief > 700.0 && relief < 880.0, "{point:?}");
        }
    }
    assert!(previous > 216.4, "the last point must overtop the blocks");
    Ok(())
}

/// Bitwise comparison of the whole-crossing evaluator with one native 7.0.2
/// multiple-opening rating family. Discharge coordinates of the free-flow
/// grid are generated from the native range endpoints. The submerged curves
/// use the generated tailwater requests and the native positive-discharge
/// grids, because the per-tailwater range search is not implemented.
#[derive(Debug, PartialEq)]
struct RatingParity {
    zero_flow_bitwise: bool,
    free_rows: usize,
    free_bitwise: usize,
    free_max_error: f32,
    submerged_labels_bitwise: usize,
    submerged_rows: usize,
    submerged_bitwise: usize,
    submerged_curves_bitwise: usize,
    submerged_max_error: f32,
}

fn multiple_opening_rating_parity(
    path: &std::path::Path,
    lower: Option<f32>,
    maximum: f32,
    curves: usize,
) -> Result<RatingParity> {
    use ras_commander_fast_preprocess_xs::bridge::{Friction, SectionHydraulics};
    use ras_commander_fast_preprocess_xs::multiple_openings::{
        CrossingSettings, default_submerged_tailwaters, free_flow_discharges,
        read_authored_crossing,
    };

    set_power_body(PowerBody::L9);
    let hdf = GeometryHdf::open(path)?;
    let family = "Geometry/Structures/Property Tables/Beaver Creek, Kentwood (5.4)";
    let values = hdf
        .file()
        .dataset(&format!("{family}/Values"))?
        .read_array::<f32>()?;
    let info = hdf
        .file()
        .dataset(&format!("{family}/Info"))?
        .read_array::<i32>()?;
    assert_eq!(info.shape(), [51, 2]);
    let free_count = usize::try_from(info[[0, 1]])?;
    assert_eq!((info[[0, 0]], free_count), (0, 50));

    let authored = read_authored_crossing(&hdf, 0, Friction::AverageConveyance)?;
    let mut evaluator = authored.evaluator(CrossingSettings::default())?;
    let downstream = SectionHydraulics::new(&authored.approaches[1])?;
    let upstream_invert = SectionHydraulics::new(&authored.approaches[0])?
        .section()
        .invert();
    let flows = free_flow_discharges(50, lower, maximum)?;

    let mut parity = RatingParity {
        zero_flow_bitwise: values[[0, 0]].to_bits() == 0
            && values[[0, 1]].to_bits() == (upstream_invert + 0.01).to_bits(),
        free_rows: free_count - 1,
        free_bitwise: 0,
        free_max_error: 0.0,
        submerged_labels_bitwise: 0,
        submerged_rows: 0,
        submerged_bitwise: 0,
        submerged_curves_bitwise: 0,
        submerged_max_error: 0.0,
    };
    for row in 1..free_count {
        assert_eq!(flows[row].to_bits(), values[[row, 0]].to_bits());
        let headwater = evaluator.solve(flows[row], None)?.point.headwater;
        let native = values[[row, 1]];
        parity.free_bitwise += usize::from(headwater.to_bits() == native.to_bits());
        parity.free_max_error = parity.free_max_error.max((headwater - native).abs());
    }

    let last_headwater = values[[free_count - 1, 1]];
    let requests = default_submerged_tailwaters(&downstream, flows[1], last_headwater, 50)?;
    for (curve, &request) in requests
        .iter()
        .enumerate()
        .map(|(i, r)| (i + 1, r))
        .take(curves)
    {
        let start = usize::try_from(info[[curve, 0]])?;
        let count = usize::try_from(info[[curve, 1]])?;
        let label = values[[start, 1]];
        assert_eq!(values[[start, 0]].to_bits(), 0);
        parity.submerged_labels_bitwise += usize::from(request.to_bits() == label.to_bits());
        let discharges: Vec<f32> = (1..count).map(|k| values[[start + k, 0]]).collect();
        let sampled = evaluator.submerged_curve(request, label, &discharges)?;
        assert_eq!(sampled.len(), count);
        let mut curve_bitwise = true;
        for (k, point) in sampled.iter().enumerate().skip(1) {
            let native = values[[start + k, 1]];
            let same = point[1].to_bits() == native.to_bits();
            curve_bitwise &= same;
            parity.submerged_rows += 1;
            parity.submerged_bitwise += usize::from(same);
            parity.submerged_max_error = parity.submerged_max_error.max((point[1] - native).abs());
        }
        parity.submerged_curves_bitwise += usize::from(curve_bitwise);
    }
    Ok(parity)
}

const BEAVER_LOWER: u32 = 0x46938a0d;
const BEAVER_MAXIMUM: u32 = 0x4786c4cc;
const HW215_MAXIMUM: u32 = 0x466e146a;

// The evaluator is not yet bitwise with the native rating family. These
// tests pin what it reproduces today so that a change in either direction
// is visible. The retained submerged curves 1 to 3 are the cheap subset; the
// whole family is pinned by the ignored tests below (about ten minutes in a
// debug build: `cargo test --test native_tables -- --ignored`).
#[test]
fn multiple_opening_free_flow_parity_is_pinned() -> Result<()> {
    for (file, lower, maximum, bitwise, bound) in [
        (
            "beaver.g02.hdf",
            Some(f32::from_bits(BEAVER_LOWER)),
            f32::from_bits(BEAVER_MAXIMUM),
            0,
            2.04,
        ),
        (
            "beaver-hw215.g02.hdf",
            None,
            f32::from_bits(HW215_MAXIMUM),
            2,
            0.36,
        ),
    ] {
        let Some(path) = multiple_opening_fixture(file) else {
            return Ok(());
        };
        let parity = multiple_opening_rating_parity(&path, lower, maximum, 0)?;
        assert!(parity.zero_flow_bitwise, "{file}");
        assert_eq!(parity.free_rows, 49, "{file}");
        assert_eq!(parity.free_bitwise, bitwise, "{file}: {parity:?}");
        assert!(parity.free_max_error < bound, "{file}: {parity:?}");
    }
    Ok(())
}

#[test]
fn multiple_opening_submerged_parity_is_pinned_for_the_first_curves() -> Result<()> {
    let Some(path) = multiple_opening_fixture("beaver.g02.hdf") else {
        return Ok(());
    };
    let parity = multiple_opening_rating_parity(
        &path,
        Some(f32::from_bits(BEAVER_LOWER)),
        f32::from_bits(BEAVER_MAXIMUM),
        3,
    )?;
    assert_eq!(parity.submerged_labels_bitwise, 3, "{parity:?}");
    assert_eq!(
        (
            parity.submerged_rows,
            parity.submerged_bitwise,
            parity.submerged_curves_bitwise
        ),
        (44, 4, 0),
        "{parity:?}"
    );
    assert!(parity.submerged_max_error < 0.08, "{parity:?}");
    Ok(())
}

#[test]
#[ignore = "about ten minutes in a debug build"]
fn multiple_opening_beaver_rating_family_parity_is_pinned() -> Result<()> {
    let Some(path) = multiple_opening_fixture("beaver.g02.hdf") else {
        return Ok(());
    };
    let parity = multiple_opening_rating_parity(
        &path,
        Some(f32::from_bits(BEAVER_LOWER)),
        f32::from_bits(BEAVER_MAXIMUM),
        50,
    )?;
    assert!(parity.zero_flow_bitwise, "{parity:?}");
    assert_eq!(
        (parity.free_rows, parity.free_bitwise),
        (49, 0),
        "{parity:?}"
    );
    assert_eq!(parity.submerged_labels_bitwise, 50, "{parity:?}");
    assert_eq!(
        (
            parity.submerged_rows,
            parity.submerged_bitwise,
            parity.submerged_curves_bitwise
        ),
        (1037, 23, 0),
        "{parity:?}"
    );
    assert!(parity.free_max_error < 2.04, "{parity:?}");
    assert!(parity.submerged_max_error < 1.93, "{parity:?}");
    Ok(())
}

#[test]
#[ignore = "about five minutes in a debug build"]
fn multiple_opening_hw215_rating_family_parity_is_pinned() -> Result<()> {
    let Some(path) = multiple_opening_fixture("beaver-hw215.g02.hdf") else {
        return Ok(());
    };
    let parity = multiple_opening_rating_parity(&path, None, f32::from_bits(HW215_MAXIMUM), 50)?;
    assert!(parity.zero_flow_bitwise, "{parity:?}");
    assert_eq!(
        (parity.free_rows, parity.free_bitwise),
        (49, 2),
        "{parity:?}"
    );
    assert_eq!(parity.submerged_labels_bitwise, 50, "{parity:?}");
    assert_eq!(
        (
            parity.submerged_rows,
            parity.submerged_bitwise,
            parity.submerged_curves_bitwise
        ),
        (700, 34, 0),
        "{parity:?}"
    );
    assert!(parity.free_max_error < 0.36, "{parity:?}");
    assert!(parity.submerged_max_error < 0.27, "{parity:?}");
    Ok(())
}

#[test]
fn beaver_creek_obstruction_writes_every_native_table() -> Result<()> {
    assert_native("obstruction", "beaver.g01.hdf", None)
}

#[test]
fn west_fork_writes_every_native_table() -> Result<()> {
    // All 1,808 sections, 24 reaches and 10 junctions, including reach cell
    // 172, whose second wet run starts at the walker's retried start.
    assert_native(
        "westfork",
        "WF_WestForkCalcasieu.g01.hdf",
        Some("WF_WestForkCalcasieu.g01"),
    )
}

#[test]
fn round3_constructed_writes_every_native_table() -> Result<()> {
    // Two junctions (`DS Cell` -2) and the slice chunks of 14 sections.
    assert_native(
        "xs-round3-constructed",
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
    )
}

#[test]
fn round4_constructed_writes_every_native_table() -> Result<()> {
    assert_native(
        "xs-round4-constructed",
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
    )
}

#[test]
fn round5_constructed_writes_every_native_table() -> Result<()> {
    for run in ["proj5", "proj5c"] {
        assert_native_in(
            fixtures().join("xs-round5-constructed").join(run),
            "JunctionHydraulics.g03.hdf",
            Some("JunctionHydraulics.g03"),
        )?;
    }
    Ok(())
}

#[test]
fn inline_structures_write_every_native_table() -> Result<()> {
    // One auxiliary `XSEC Info` row per inline structure after the cross
    // sections, and the split reach cells in place.
    for (case, geometry) in [
        ("overflow-g01", "Overflow.g01.hdf"),
        ("overflow-g02", "Overflow.g02.hdf"),
        ("inline", "Inline_3Gates.g01.hdf"),
        ("rulepoolandlat", "RulePoolAndLat.g01.hdf"),
        ("ruletimeofday", "RuleTimeofDay.g01.hdf"),
    ] {
        assert_native_in(s2().join(case), geometry, None)?;
    }
    Ok(())
}

#[test]
fn end_walled_sections_write_every_native_table() -> Result<()> {
    // HagerLatWeir g02: banks on vertical end walls.
    assert_native_in(s2().join("hager-g02"), "HagerLatWeir.g02.hdf", None)
}

#[test]
fn pilot_channels_write_every_native_table() -> Result<()> {
    // Canal g01: 66 pilot sections, two inline weirs
    // and the 23 sections that start left of station 0.
    assert_native_in(s2().join("canal"), "Canal.g01.hdf", Some("Canal.g01"))
}

#[test]
fn round6_zmn_constructed_writes_every_native_table() -> Result<()> {
    assert_native_in(
        fixtures().join("xs-round6-constructed").join("zmn6"),
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
    )
}

#[test]
fn lidded_and_storage_geometries_write_every_native_table() -> Result<()> {
    // Orleans: every lidded section, cell and junction is computed
    // and its storage areas by the connectivity compiler (S2).
    assert_native_in(
        s2().join("orleans"),
        "OrleansEx.g04.hdf",
        Some("OrleansEx.g04"),
    )
}

#[test]
fn partial_lid_geometries_are_refused() -> Result<()> {
    // Round 6 `lid6`: two partial lids and a soffit touching the ground,
    // with the three reach cells and two junctions that touch them.
    assert_refused_in(
        fixtures().join("xs-round6-constructed").join("lid6"),
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
        8,
    )
}

#[test]
fn storage_area_geometries_write_every_native_table() -> Result<()> {
    // Storage areas only, refused before the S2 merge: every 1D table is now
    // computed and equal to native.
    assert_native_in(
        s2().join("ruleandtimeseries"),
        "RuleAndTimeSeries.g01.hdf",
        None,
    )?;
    assert_native_in(
        s2().join("mannings"),
        "Manning'snCalibra.g01.hdf",
        Some("Manning'snCalibra.g01"),
    )?;
    assert_native_in(s2().join("dam-g03"), "BaldEagleDamBrk.g03.hdf", None)
}
