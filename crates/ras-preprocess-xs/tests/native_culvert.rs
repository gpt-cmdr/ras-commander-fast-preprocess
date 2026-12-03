#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    bridge::htab_requests,
    culvert::{NativeFamily, replay_grid},
};

/// The culverts of a fixture, with the plan's run file `.x##`
/// the one beside the HDF, or for the shared H: fixtures, which carry
/// none, a copy in `RAS_PREPROCESS_C1_RUN_FILES` (default
/// a local work folder, see its README).
fn culverts(
    hdf: &GeometryHdf,
    geometry: &ras_commander_fast_preprocess_xs::Geometry,
) -> Result<
    Vec<(
        String,
        Result<ras_commander_fast_preprocess_xs::culvert::Culvert>,
    )>,
> {
    use ras_commander_fast_preprocess_xs::culvert::{read_culverts_run, runfile};
    let path = match runfile::sibling(hdf.path())? {
        Some(path) => path,
        None => {
            let name = hdf
                .path()
                .file_name()
                .and_then(|n| n.to_str())
                .unwrap_or_default();
            let stem = name.split('.').next().unwrap_or_default();
            let root = std::env::var_os("RAS_PREPROCESS_C1_RUN_FILES")
                .map(PathBuf::from)
                .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
            let path = root.join(format!("{stem}.x01"));
            if !path.is_file() {
                fixture_policy::missing(format_args!("C1 run file {}", path.display()));
            }
            path
        }
    };
    let run = runfile::RunFile::read(&path)?;
    read_culverts_run(hdf, &[], Some(geometry), Ok(Some(&run)))
}

#[test]
fn documented_west_fork_discharge_grids() -> Result<()> {
    let root = std::env::var_os("RAS_PREPROCESS_XS_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    let fixture = root.join("westfork/WF_WestForkCalcasieu.g01.hdf");
    if !fixture.is_file() {
        fixture_policy::missing(format_args!(
            "West Fork culvert fixture {}",
            fixture.display()
        ));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&fixture)?;
    let requests = htab_requests(&hdf)?;
    let cases = [
        ("BrshyBr, 3.2 (32533)", "linear", 101),
        ("CowpnCr1, 13.7 (62824)", "geometric", 100),
        ("CowpnCr1, 13.7 (85900)", "geometric", 100),
        ("CowpnCr1, 13.7 (76690)", "logarithmic", 101),
    ];
    for (name, branch, count) in cases {
        let request = requests.iter().find(|r| r.name == name).expect(name);
        let family = NativeFamily::read(&hdf, name)?;
        let result = replay_grid(request, family.free_flow())?;
        assert_eq!(
            (result.branch, result.matched, result.points),
            (branch, count, count),
            "{name}"
        );
    }
    Ok(())
}

fn culvert_fixture(case: &str, file: &str) -> Option<PathBuf> {
    let root = std::env::var_os("RAS_PREPROCESS_C1_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    let path = root.join(case).join("a").join(file);
    if path.is_file() {
        Some(path)
    } else {
        fixture_policy::missing(format_args!("C1 culvert fixture {}", path.display()));
        None
    }
}

/// Whole family from geometry alone on the authored-QMax fixtures (HW Max
/// 215.5, Max Flow below it). The free-flow curve of each is bitwise; the
/// tuples are the current bitwise (curves, rows) of the whole family, or
/// `None` where a solve still reaches the roadway (C1 status note).
#[test]
fn qmax_whole_families() -> Result<()> {
    use ras_commander_fast_preprocess_xs::{
        PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
    };
    set_power_body(PowerBody::L9);
    let cases: [(&str, Option<(usize, usize)>, usize, usize); 6] = [
        ("qmax-beaver", Some((51, 777)), 51, 777),
        ("qmax-box", Some((51, 609)), 51, 609),
        ("qmax-circular", Some((51, 563)), 51, 563),
        ("qmax-ellipse", Some((51, 625)), 51, 625),
        ("qmax-semicircle", Some((51, 622)), 51, 622),
        ("qmax-arch", Some((45, 663)), 51, 671),
    ];
    for (case, expected, info_len, values_len) in cases {
        let Some(fixture) = culvert_fixture(case, "Beav_Culvert.g01.hdf") else {
            continue;
        };
        let hdf = GeometryHdf::open(&fixture)?;
        let geometry = read_geometry(&hdf)?;
        let (name, culvert) = culverts(&hdf, &geometry)?.pop().expect("one culvert");
        let culvert = culvert?;
        let section = |id: &str| geometry.sections.iter().find(|s| s.id == id).expect(id);
        let ds = SectionHydraulics::new(section(&culvert.downstream_section))?;
        let us = SectionHydraulics::new(section(&culvert.upstream_section))?;
        let native = NativeFamily::read(&hdf, &name)?;
        assert_eq!(
            (native.info.len(), native.values.len()),
            (info_len, values_len),
            "{case}"
        );
        let family = match generate_family(&culvert, &ds, &us) {
            Ok(f) => f,
            Err(e) => {
                assert!(expected.is_none(), "{case}: {e:#}");
                continue;
            }
        };
        let same = |a: &[f32; 2], b: &[f32; 2]| {
            a[0].to_bits() == b[0].to_bits() && a[1].to_bits() == b[1].to_bits()
        };
        let free = native.free_flow();
        assert_eq!(family.info[0], native.info[0], "{case}");
        assert!(
            family.values[..free.len()]
                .iter()
                .zip(free)
                .all(|(a, b)| same(a, b)),
            "{case}"
        );
        let curves = family
            .info
            .iter()
            .zip(&native.info)
            .filter(|(a, b)| {
                a[1] == b[1]
                    && family.values[a[0] as usize..(a[0] + a[1]) as usize]
                        .iter()
                        .zip(&native.values[b[0] as usize..(b[0] + b[1]) as usize])
                        .all(|(x, y)| same(x, y))
            })
            .count();
        let rows = family
            .values
            .iter()
            .zip(&native.values)
            .filter(|(a, b)| same(a, b))
            .count();
        assert_eq!(Some((curves, rows)), expected, "{case}");
    }
    Ok(())
}

/// Whole families of the real-project fixtures, generated from geometry:
/// Culvert Hydraulics p01 (one group, roadway overtopping), JunctionHydraulics
/// p01 and Multiple Culverts. The tuples are the
/// current bitwise (curves, rows); none is complete yet (C1 status note,
/// round 5).
#[test]
fn real_fixture_families() -> Result<()> {
    use ras_commander_fast_preprocess_xs::{
        PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
    };
    set_power_body(PowerBody::L9);
    let junction = std::env::var_os("RAS_PREPROCESS_XS_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
        .join("junction")
        .join("JunctionHydraulics.g01.hdf");
    let cases = [
        (culvert_fixture("beaver", "Beav_Culvert.g01.hdf"), (51, 811)),
        (
            junction.is_file().then_some(junction.clone()).or_else(|| {
                fixture_policy::missing(format_args!("D1 fixture {}", junction.display()));
                None
            }),
            // The plan's UNET WFX = 1 and the
            // supercritical check.
            // Round 10: the outlet-depth guess keeps y_t as a depth and the
            // iteration (row 12 bitwise; first miss free row 35).
            (14, 332),
        ),
        (culvert_fixture("multiple", "MULTCULV.g01.hdf"), (1, 60)),
    ];
    let mut got = Vec::new();
    for (fixture, expected) in cases {
        let Some(fixture) = fixture else { continue };
        approach::reset_last_depth();
        reset_group_state();
        let hdf = GeometryHdf::open(&fixture)?;
        let geometry = read_geometry(&hdf)?;
        let (name, culvert) = culverts(&hdf, &geometry)?.pop().expect("one culvert");
        let culvert = culvert?;
        let section = |id: &str| geometry.sections.iter().find(|s| s.id == id).expect(id);
        let ds = SectionHydraulics::new(section(&culvert.downstream_section))?;
        let us = SectionHydraulics::new(section(&culvert.upstream_section))?;
        let native = NativeFamily::read(&hdf, &name)?;
        let family = generate_family(&culvert, &ds, &us)?;
        let same = |a: &[f32; 2], b: &[f32; 2]| {
            a[0].to_bits() == b[0].to_bits() && a[1].to_bits() == b[1].to_bits()
        };
        let curves = family
            .info
            .iter()
            .zip(&native.info)
            .filter(|(a, b)| {
                a[1] == b[1]
                    && family.values[a[0] as usize..(a[0] + a[1]) as usize]
                        .iter()
                        .zip(&native.values[b[0] as usize..(b[0] + b[1]) as usize])
                        .all(|(x, y)| same(x, y))
            })
            .count();
        let rows = family
            .values
            .iter()
            .zip(&native.values)
            .filter(|(a, b)| same(a, b))
            .count();
        got.push(((curves, rows), expected, fixture.display().to_string()));
    }
    for (actual, expected, name) in &got {
        assert_eq!(actual, expected, "{name}; all: {got:?}");
    }
    Ok(())
}

/// the full-flow test at Culvert Hydraulics points 2 and
/// 46 (plain regula falsi on F/T - 1 from y_c and y_c/2, first iterate within
/// 0.01): native's 4.20461798 and 3.98132467.
#[test]
fn culvert_hydraulics_full_flow_roots() -> Result<()> {
    use ras_commander_fast_preprocess_xs::{
        PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
    };
    set_power_body(PowerBody::L9);
    let Some(fixture) = culvert_fixture("beaver", "Beav_Culvert.g01.hdf") else {
        return Ok(());
    };
    let hdf = GeometryHdf::open(&fixture)?;
    let geometry = read_geometry(&hdf)?;
    let (_, culvert) = culverts(&hdf, &geometry)?.pop().expect("one culvert");
    let culvert = culvert?;
    let ds = geometry
        .sections
        .iter()
        .find(|s| s.id == culvert.downstream_section)
        .expect("ds");
    let ds = SectionHydraulics::new(ds)?;
    let g = &culvert.groups[0];
    let mut roots = Vec::new();
    for (q, total, energy, stage) in [
        (
            1627.33533f32,
            9764.01172f32,
            213.20826721191406f32,
            210.8719482421875f32,
        ),
        (1327.7113, 9821.9873, 213.23602294921875, 210.8911590576172),
    ] {
        let boundary = Boundary::from_section(&ds, stage, energy, total)?;
        let inlet = g
            .run
            .evaluate(q, boundary, g.coefficients, Some(Control::Inlet))?
            .inlet;
        let critical = g.run.barrel.critical_depth(q)?;
        roots.push(g.run.full_flow_root(q, inlet, critical).map(f32::to_bits));
    }
    assert_eq!(roots, [Some(0x40868c3b), Some(0x407ece06)]);
    Ok(())
}

/// the three published group outlet solves (Multiple Culverts row
/// 18, JunctionHydraulics row 12 groups 1 and 2) are bitwise once the outlet
/// depth y_t is kept as a depth.
#[test]
fn group_row_outlet_energies() -> Result<()> {
    use ras_commander_fast_preprocess_xs::{PowerBody, culvert::*, read_geometry, set_power_body};
    set_power_body(PowerBody::L9);
    let root = std::env::var_os("RAS_PREPROCESS_XS_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    let junction = root.join("junction").join("JunctionHydraulics.g01.hdf");
    if !junction.is_file() {
        fixture_policy::missing(format_args!("D1 fixture {}", junction.display()));
        return Ok(());
    }
    let Some(multiple) = culvert_fixture("multiple", "MULTCULV.g01.hdf") else {
        return Ok(());
    };
    let mut got = Vec::new();
    for (fixture, group, q, e, ws, hv) in [
        (
            &multiple,
            1usize,
            129.574966f32,
            27.9279594f32,
            26.9815502f32,
            0.946409166f32,
        ),
        (
            &junction,
            0,
            201.473465,
            73.0796509,
            72.1304016,
            0.949250758,
        ),
        (
            &junction,
            1,
            130.947708,
            73.0796509,
            72.1304016,
            0.949250758,
        ),
    ] {
        let hdf = GeometryHdf::open(fixture)?;
        let geometry = read_geometry(&hdf)?;
        let (_, culvert) = culverts(&hdf, &geometry)?.pop().expect("one culvert");
        let culvert = culvert?;
        let g = &culvert.groups[group];
        let boundary = Boundary {
            stage: ws,
            energy: e,
            velocity_head: hv,
            force: DownstreamForce::UNKNOWN,
        };
        let head = g.run.outlet_head(q, boundary)?;
        got.push((
            head.depths[0].to_bits(),
            head.depths[15].to_bits(),
            head.energy.to_bits(),
        ));
    }
    assert_eq!(
        got,
        [
            (0x40453b9e, 0x4056b164, 0x41ef7acf),
            (0x40636791, 0x406d1312, 0x42980f12),
            (0x401d25f0, 0x402cbeb5, 0x42957173),
        ]
    );
    Ok(())
}

/// the downstream specific force M_d.
/// Culvert Hydraulics point 2 (flagged intervals leave A and m):
/// 6,145.71387. West Fork 33764 at native's downstream stage 1,176.71 with
/// both permanent blocks overtopped (the bed floored at each crest):
/// 3.16614758e9.
#[test]
fn downstream_specific_force() -> Result<()> {
    use ras_commander_fast_preprocess_xs::{
        PowerBody, bridge::SectionHydraulics, read_geometry, set_power_body,
    };
    set_power_body(PowerBody::L9);
    let Some(beaver) = culvert_fixture("beaver", "Beav_Culvert.g01.hdf") else {
        return Ok(());
    };
    let root = std::env::var_os("RAS_PREPROCESS_XS_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    let west_fork = root.join("westfork/WF_WestForkCalcasieu.g01.hdf");
    if !west_fork.is_file() {
        fixture_policy::missing(format_args!(
            "West Fork culvert fixture {}",
            west_fork.display()
        ));
        return Ok(());
    }
    let mut got = Vec::new();
    for (fixture, name, q, stage) in [
        (&beaver, "", 9764.01172f32, 210.8719482421875f32),
        (&west_fork, "33764", 379606560.0, 1176.71),
        // one block overtopped (131.84), one not (135.18).
        (&west_fork, "(8501)", 2529.73389, 132.179993),
    ] {
        let hdf = GeometryHdf::open(fixture)?;
        let geometry = read_geometry(&hdf)?;
        let (_, culvert) = culverts(&hdf, &geometry)?
            .into_iter()
            .find(|(n, _)| n.contains(name))
            .expect("culvert");
        let culvert = culvert?;
        let ds = geometry
            .sections
            .iter()
            .find(|s| s.id == culvert.downstream_section)
            .expect("ds");
        let (m, exact) = SectionHydraulics::new(ds)?.specific_force(stage, q);
        got.push((m.to_bits(), exact));
    }
    assert_eq!(
        got,
        [(0x45c00db6, true), (0x4f3cb794, true), (0x471b1fa8, true)]
    );
    Ok(())
}
