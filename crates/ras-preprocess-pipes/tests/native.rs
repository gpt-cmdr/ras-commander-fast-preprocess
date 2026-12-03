//! Independent native pipe contracts. RAS_PREPROCESS_PIPE_FIXTURES points to the retained
//! HEC-RAS 7.0.2 oracles (default a local work folder). Every input
//! there was converted to a native 7.0.2 project through RAS Commander before the native runs.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_pipes::{
    input::{CONDUITS, Input},
    mesh::{Hydraulics, Mesh},
    output, pumps, surface, tables,
};

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

fn fixtures() -> Option<PathBuf> {
    let root = std::env::var_os("RAS_PREPROCESS_PIPE_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    if root.is_dir() {
        Some(root)
    } else {
        fixture_policy::missing(format_args!("P1 pipe oracle root: {}", root.display()));
        None
    }
}

/// Native 7.0.2 gap oracles built by `scripts/pipe_networks/build_gap_fixtures.py` (RasProcess
/// `CompleteGeometry`) and `build_connection_fixtures.py` (`Ras.exe` geometry preprocess), each
/// run twice from fresh copies of the converted projects. Root: RAS_PREPROCESS_PIPE_GAP_FIXTURES
/// (default a local work folder).
fn gap_fixture(case: &str) -> Option<PathBuf> {
    let path = std::env::var_os("RAS_PREPROCESS_PIPE_GAP_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"))
        .join(case);
    if path.join("native.hdf").is_file() {
        Some(path)
    } else {
        fixture_policy::missing(format_args!("P1 pipe gap fixture: {}", path.display()));
        None
    }
}

/// The input of a gap fixture: the stage-C fixtures keep only the native geometry.
fn gap_input(path: &Path) -> PathBuf {
    let input = path.join("input.hdf");
    if input.is_file() {
        input
    } else {
        path.join("native.hdf")
    }
}

fn native_receipt(path: &Path) -> Result<serde_json::Value> {
    Ok(serde_json::from_str(&std::fs::read_to_string(
        path.join("receipt.json"),
    )?)?)
}

/// Davis or BeaverLake terrain for a gap fixture: its own modified copy when it has one.
fn gap_terrain(path: &Path, network: &str) -> Option<PathBuf> {
    let own = path.join("terrain/Terrain (1).hdf");
    if own.is_file() {
        return Some(own);
    }
    let root = fixtures()?;
    let shared = if network == "Base" {
        root.join("beaver-terrain/USGS 1m Clipped.hdf")
    } else {
        root.join("terrain/Terrain (1).hdf")
    };
    if shared.is_file() {
        Some(shared)
    } else {
        fixture_policy::missing(format_args!("pipe terrain {}", shared.display()));
        None
    }
}

/// Regenerate a network the way `ras-preprocess pipes` does, with the node elevations resampled
/// from `terrain`. Returns the products, the profiles and the resample counts.
fn resampled_products(
    input_path: &Path,
    network: &str,
    terrain: &Path,
    modified_mesh: bool,
) -> Result<(output::Products, output::Products, [usize; 2])> {
    let geom = GeometryHdf::open(input_path)?;
    assert_eq!(
        geom.root_attributes()?.file_version.as_deref(),
        Some("HEC-RAS 7.0.2 October 2026")
    );
    let terrain = ras_commander_fast_preprocess_stage4::terrain::Terrain::open(terrain, 64 << 20)?;
    let mut input = Input::read(geom.file())?.context("missing pipe networks")?;
    let counts = input.resample_terrain(&terrain)?;
    let locations = surface::locate(&geom, &input)?;
    let on_surface = locations.iter().map(Option::is_some).collect::<Vec<_>>();
    let hydro = Hydraulics::with_terrain_mods(&input, &on_surface, modified_mesh);
    let mesh = Mesh::build(&input, network, &hydro)?;
    let tables = tables::build(
        &input,
        &mesh,
        &hydro,
        32.174,
        tables::Corrections::default(),
    )?;
    let products = output::pack(&mesh, &tables, &locations)?;
    let profiles = output::terrain_profiles(&input, &terrain)?;
    Ok((products, profiles, counts))
}

/// Every pump cell dataset is rebuilt from the authored centerlines: stale rows seeded into
/// the inputs, a three-cell inlet (BeaverLake, width 80), both sides in 2D areas, and two
/// stations with two groups (stage-C fixture).
#[test]
fn pump_cell_datasets_match_native() -> Result<()> {
    for (case, sides, stale) in [
        ("davis-pump-stale", &["Outlet Cells"][..], true),
        ("davis-pump-2d", &["Inlet Cells", "Outlet Cells"][..], true),
        ("beaver-pump-stale", &["Inlet Cells"][..], true),
        ("beaver-pump-wide", &["Inlet Cells"][..], true),
        ("c-davis", &["Outlet Cells"][..], false),
        (
            "c-davis-2d-inlet",
            &["Inlet Cells", "Outlet Cells"][..],
            false,
        ),
        (
            "c-davis-two-pumps",
            &["Inlet Cells", "Outlet Cells"][..],
            false,
        ),
        ("c-beaver-pump", &["Inlet Cells"][..], false),
    ] {
        let Some(path) = gap_fixture(case) else {
            continue;
        };
        let geom = GeometryHdf::open(gap_input(&path))?;
        let oracle = GeometryHdf::open(path.join("native.hdf"))?;
        assert_eq!(
            geom.root_attributes()?.file_version.as_deref(),
            Some("HEC-RAS 7.0.2 October 2026")
        );
        let products = pumps::build(&geom)?.context("missing pump station")?;
        assert_eq!(
            products.keys().copied().collect::<Vec<_>>(),
            sides,
            "{case}"
        );
        assert_bitwise(
            case,
            &output::compare_group(oracle.file(), pumps::PUMPS, &products)?,
        );
        if stale {
            let authored = output::compare_group(geom.file(), pumps::PUMPS, &products)?;
            assert!(
                sides.iter().any(|side| authored[side]["bitwise"] == false),
                "{case}"
            );
        }
    }
    if let Some(path) = gap_fixture("beaver-pump-wide") {
        let oracle = GeometryHdf::open(path.join("native.hdf"))?;
        let rows = oracle
            .file()
            .dataset(&format!("{}/Inlet Cells", pumps::PUMPS))?
            .shape()[0];
        assert!(
            rows >= 3,
            "the wide inlet must span several cells, found {rows}"
        );
    }
    Ok(())
}

/// The pump records of the stage-C tables (`Node Info`, `NODE2ICS`, `IBC_CON`) from four
/// `Ras.exe` 7.0.2 geometry preprocesses: pipe-node and 2D-area inlets, 2D-area and pipe-node
/// outlets, and two stations.
#[test]
fn pump_connection_tables_match_native_stage_c() -> Result<()> {
    for (case, inlets, outlets) in [
        ("c-davis", &[0][..], &[-2][..]),
        ("c-davis-2d-inlet", &[-1][..], &[-2][..]),
        ("c-davis-two-pumps", &[0, -2][..], &[-2, -1][..]),
        ("c-beaver-pump", &[-1][..], &[0][..]),
    ] {
        let Some(path) = gap_fixture(case) else {
            continue;
        };
        let geom = GeometryHdf::open(path.join("native.hdf"))?;
        let tables = pumps::connection_tables(&geom)?.context("missing pump station")?;
        let parity = pumps::compare_connection_tables(geom.file(), &tables)?;
        assert_eq!(parity.as_object().unwrap().len(), 22, "{case}: {parity}");
        assert_bitwise(case, &parity);
        let ints = |name: &str| -> Vec<i32> {
            tables.datasets[name]
                .bytes
                .chunks_exact(4)
                .map(|b| i32::from_le_bytes(b.try_into().unwrap()))
                .collect()
        };
        assert_eq!(ints("IBC_CON/I1IBC"), inlets, "{case}");
        assert_eq!(ints("IBC_CON/NLSCON"), outlets, "{case}");
    }
    Ok(())
}

/// A downstream `Weir / Orifice` gate changes no stored 7.0.2 pipe product: one face with 1 ft
/// offsets (Davis conduit 0), several faces without offsets (Davis conduit 5), and BeaverLake.
/// The conduit attributes, including the gate, are copied unchanged.
#[test]
fn weir_orifice_gates_match_native() -> Result<()> {
    for (case, network) in [
        ("weir-orifice", "Davis"),
        ("weir-orifice-multi", "Davis"),
        ("beaver-weir-orifice", "Base"),
    ] {
        let Some(path) = gap_fixture(case) else {
            continue;
        };
        let oracle = GeometryHdf::open(path.join("native.hdf"))?;
        let geom = GeometryHdf::open(path.join("input.hdf"))?;
        let attrs = format!("{CONDUITS}/Attributes");
        assert_eq!(
            geom.file().dataset(&attrs)?.read_raw_bytes()?,
            oracle.file().dataset(&attrs)?.read_raw_bytes()?
        );
        let input = Input::read(geom.file())?.context("missing pipe networks")?;
        assert!(input.links.len() > 5);
        let parity = output::compare(oracle.file(), network, &network_products(&path, network)?)?;
        assert_eq!(parity.as_object().unwrap().len(), 29);
        assert_bitwise(case, &parity);
    }
    Ok(())
}

/// Node elevations: the mesh is built from the stored `Node Type` and samples no terrain; the
/// volume tables use node attributes refreshed in memory from the terrain with its
/// modifications (rounded to 0.01, ties to even), which native never writes back.
/// `node-modified-terrain` raises a junction 4.125 ft; `node-modified-outfall` lowers a
/// single-conduit node under its crown, so the stored type (`Start`) and the refreshed one
/// (`Culvert Opening`) disagree there; `node-terrain-stale` and `node-depth-stale` corrupt the
/// stored attributes on an unmodified terrain.
#[test]
fn node_elevations_follow_native_terrain_sampling() -> Result<()> {
    for (case, counts) in [
        ("node-modified-terrain", [1, 1]),
        ("node-modified-outfall", [1, 1]),
        ("node-terrain-stale", [1, 0]),
        ("node-depth-stale", [0, 0]),
    ] {
        let Some(path) = gap_fixture(case) else {
            continue;
        };
        let Some(terrain) = gap_terrain(&path, "Davis") else {
            continue;
        };
        let oracle = GeometryHdf::open(path.join("native.hdf"))?;
        let (products, profiles, found) =
            resampled_products(&path.join("input.hdf"), "Davis", &terrain, false)?;
        assert_eq!(found, counts, "{case}");
        if case == "node-modified-outfall" {
            // Node 46: stored `Start`, refreshed `Culvert Opening` (crown 43.48, terrain 43.00).
            let geom = GeometryHdf::open(path.join("input.hdf"))?;
            let mut input = Input::read(geom.file())?.context("missing pipe networks")?;
            input.resample_terrain(
                &ras_commander_fast_preprocess_stage4::terrain::Terrain::open(&terrain, 64 << 20)?,
            )?;
            let on_surface = surface::locate(&geom, &input)?
                .iter()
                .map(Option::is_some)
                .collect::<Vec<_>>();
            let hydro = Hydraulics::new(&input, &on_surface);
            assert!(!input.nodes[46].stored_horizontal);
            assert!(!hydro.horizontal[46], "the mesh uses the stored Node Type");
            assert!(
                hydro.volume_horizontal[46],
                "the tables use the refreshed type"
            );
        }
        let parity = output::compare(oracle.file(), "Davis", &products)?;
        assert_eq!(parity.as_object().unwrap().len(), 29);
        assert_bitwise(case, &parity);
        assert_bitwise(
            case,
            &output::compare_group(oracle.file(), CONDUITS, &profiles)?,
        );
        // Native keeps the authored node attributes.
        let nodes = "Geometry/Pipe Nodes/Attributes";
        let input = GeometryHdf::open(path.join("input.hdf"))?;
        assert_eq!(
            input.file().dataset(nodes)?.read_raw_bytes()?,
            oracle.file().dataset(nodes)?.read_raw_bytes()?
        );
    }
    // The opt-in correction builds the mesh from the refreshed node type too.
    if let Some(path) = gap_fixture("node-modified-outfall")
        && let Some(terrain) = gap_terrain(&path, "Davis")
    {
        let oracle = GeometryHdf::open(path.join("native.hdf"))?;
        let (products, ..) = resampled_products(&path.join("input.hdf"), "Davis", &terrain, true)?;
        let parity = output::compare(oracle.file(), "Davis", &products)?;
        assert_eq!(parity["Faces Conduit ID and Stations"]["bitwise"], false);
    }
    Ok(())
}

/// Both native gap fixtures leave the co-linear offset (its trimmed sides lose monotonic M)
/// and build the plain offset: `sharp-turn` (conduit 110, a 1.5 ft reversal: 27 faces, 26 cells)
/// and `offset-crossing` (conduit 95, an offset side that crosses itself: 75 faces, 74 cells,
/// 35 stations placed by side-length fraction). All 29 network datasets, the terrain profiles
/// and the pump cells are bitwise.
#[test]
fn offset_trimming_and_sharp_turn_fallback_match_native() -> Result<()> {
    for case in ["offset-crossing", "sharp-turn"] {
        let Some(path) = gap_fixture(case) else {
            continue;
        };
        let Some(terrain) = gap_terrain(&path, "Davis") else {
            continue;
        };
        assert_eq!(
            native_receipt(&path)?["native_success"],
            serde_json::json!([true, true])
        );
        let oracle = GeometryHdf::open(path.join("native.hdf"))?;
        let (products, profiles, _) =
            resampled_products(&path.join("input.hdf"), "Davis", &terrain, false)?;
        let parity = output::compare(oracle.file(), "Davis", &products)?;
        assert_eq!(parity.as_object().unwrap().len(), 29, "{case}");
        assert_bitwise(case, &parity);
        assert_bitwise(
            case,
            &output::compare_group(oracle.file(), CONDUITS, &profiles)?,
        );
    }
    Ok(())
}

fn products(path: &Path) -> Result<output::Products> {
    network_products(path, "Davis")
}

fn network_products(path: &Path, network: &str) -> Result<output::Products> {
    let geom = GeometryHdf::open(path.join("input.hdf"))?;
    assert_eq!(
        geom.root_attributes()?.file_version.as_deref(),
        Some("HEC-RAS 7.0.2 October 2026"),
        "{}",
        path.display()
    );
    let input = Input::read(geom.file())?.context("missing pipe networks")?;
    let locations = surface::locate(&geom, &input)?;
    let on_surface = locations.iter().map(Option::is_some).collect::<Vec<_>>();
    let hydro = Hydraulics::new(&input, &on_surface);
    let mesh = Mesh::build(&input, network, &hydro)?;
    let tables = tables::build(
        &input,
        &mesh,
        &hydro,
        32.174,
        tables::Corrections::default(),
    )?;
    output::pack(&mesh, &tables, &locations)
}

#[test]
fn davis_topology_and_hydraulic_tables() -> Result<()> {
    let Some(root) = fixtures() else {
        eprintln!("set RAS_PREPROCESS_PIPE_FIXTURES to exercise the Davis oracle");
        return Ok(());
    };
    let path = root.join("davis");
    let oracle = GeometryHdf::open(path.join("native.hdf"))?;
    let products = products(&path)?;
    let parity = output::compare(oracle.file(), "Davis", &products)?;
    for dataset in [
        "Conduit Indices",
        "Node Indices",
        "Faces Conduit ID and Stations",
        "Face Property Table Info",
        "Face Property Table Values",
        "Face Shape Points Info",
        "Face Shape Points Values",
        "Cell Polygons Info",
        "Cell Polygons Parts",
        "Cell Property Table Info",
        "Node Connectivity Info",
        "Node Connectivity Values",
        "Node Surface Connectivity",
        "Cells Face Indices Info",
        "Cells Face Indices Values",
    ] {
        assert_eq!(
            parity[dataset]["bitwise"], true,
            "{dataset}: {}",
            parity[dataset]
        );
    }
    // The first 198 tables belong to link cells, with ten rows of two binary32 values each.
    let n = 198 * 10 * 8;
    let table = oracle
        .file()
        .dataset("Geometry/Pipe Networks/Davis/Cell Property Table Values")?;
    let native = table.read_raw_bytes()?;
    assert_eq!(
        &products["Cell Property Table Values"].bytes[..n],
        &native[..n]
    );
    Ok(())
}

#[test]
fn shape_matrix_face_hydraulics() -> Result<()> {
    let Some(root) = fixtures() else {
        eprintln!("set RAS_PREPROCESS_PIPE_FIXTURES to exercise the shape matrix");
        return Ok(());
    };
    let path = root.join("shape-matrix");
    let oracle = GeometryHdf::open(path.join("native.hdf"))?;
    let products = products(&path)?;
    let parity = output::compare(oracle.file(), "Davis", &products)?;
    for name in [
        "Face Property Table Info",
        "Face Property Table Values",
        "Face Shape Points Info",
    ] {
        assert_eq!(parity[name]["bitwise"], true, "{name}: {}", parity[name]);
    }
    Ok(())
}

#[test]
fn regenerated_pipe_datasets_match_every_native_fixture() -> Result<()> {
    let Some(root) = fixtures() else {
        return Ok(());
    };
    let terrain = std::env::var_os("RAS_PREPROCESS_PIPE_TERRAIN")
        .map(PathBuf::from)
        .map(|path| ras_commander_fast_preprocess_stage4::terrain::Terrain::open(&path, 64 << 20))
        .transpose()?;
    for name in [
        "davis",
        "shape-matrix",
        "junction-shift",
        "link-reuse",
        "culvert-opening",
    ] {
        let path = root.join(name);
        let oracle = GeometryHdf::open(path.join("native.hdf"))?;
        let parity = output::compare(oracle.file(), "Davis", &products(&path)?)?;
        assert_bitwise(name, &parity);
        if let Some(terrain) = &terrain {
            let geom = GeometryHdf::open(path.join("input.hdf"))?;
            let input = Input::read(geom.file())?.context("missing pipe features")?;
            let profiles = output::terrain_profiles(&input, terrain)?;
            let parity = output::compare_group(oracle.file(), CONDUITS, &profiles)?;
            assert_bitwise(name, &parity);
        }
    }
    Ok(())
}

/// Every interior conduit vertex moved by (2.5, -1.5) ft. The terrain profiles, hydraulic
/// tables and volumes are bitwise. One open residual remains in the display rings: at one bend of
/// conduit 23 the native mitre station is 1 ULP below the engine's, and three
/// `Cell Polygons Points` M values in cell 438 differ by 5.7e-14 ft. This test pins that
/// residual so a fix or a regression is visible.
#[test]
fn conduit_reroute_residual_is_pinned() -> Result<()> {
    let Some(root) = fixtures() else {
        return Ok(());
    };
    let path = root.join("conduit-reroute");
    if !path.join("native.hdf").is_file() {
        fixture_policy::missing(format_args!("conduit-reroute fixture: {}", path.display()));
        return Ok(());
    }
    let oracle = GeometryHdf::open(path.join("native.hdf"))?;
    let products = products(&path)?;
    let parity = output::compare(oracle.file(), "Davis", &products)?;
    for (dataset, result) in parity.as_object().unwrap() {
        if dataset == "Cell Polygons Points" {
            assert_eq!(result["shape_matches"], true, "{dataset}: {result}");
            assert_eq!(result["differing_rows"], 3, "{dataset}: {result}");
        } else {
            assert_eq!(
                result["bitwise"], true,
                "conduit-reroute/{dataset}: {result}"
            );
        }
    }
    let name = "Cell Polygons Points";
    let native = oracle
        .file()
        .dataset(&format!("Geometry/Pipe Networks/Davis/{name}"))?;
    let native = native.read_raw_bytes()?;
    for row in [2302, 2303, 2309] {
        let xy = row * 24;
        let m = xy + 16;
        assert_eq!(products[name].bytes[xy..m], native[xy..m]);
        let rust_bits = u64::from_le_bytes(products[name].bytes[m..m + 8].try_into()?);
        let native_bits = u64::from_le_bytes(native[m..m + 8].try_into()?);
        assert_eq!(rust_bits, native_bits + 1);
        assert!((f64::from_bits(rust_bits) - f64::from_bits(native_bits)).abs() < 1e-6);
    }
    Ok(())
}

/// BeaverLake (16 conduits, 17 nodes, three Instantaneous conduits into one node) converted to a
/// native 7.0.2 project. Stock and the shape variant: all 29 network datasets, both conduit
/// terrain-profile datasets and all 17 node terrain elevations reproduce native 7.0.2.
#[test]
fn beaverlake_702_matches_native() -> Result<()> {
    let Some(root) = fixtures() else {
        return Ok(());
    };
    let terrain = root.join("beaver-terrain/USGS 1m Clipped.hdf");
    for case in ["beaver", "beaver-shapes"] {
        let path = root.join(case);
        if !(path.join("native.hdf").is_file() && terrain.is_file()) {
            fixture_policy::missing(format_args!("BeaverLake 7.0.2 fixture {}", path.display()));
            return Ok(());
        }
        let geom = GeometryHdf::open(path.join("input.hdf"))?;
        let oracle = GeometryHdf::open(path.join("native.hdf"))?;
        let mut input = Input::read(geom.file())?.context("missing BeaverLake pipe networks")?;
        let instantaneous: Vec<_> = input
            .links
            .iter()
            .enumerate()
            .filter_map(|(index, link)| link.instantaneous.then_some(index))
            .collect();
        assert_eq!(instantaneous, [4, 5, 6]);
        let terrain =
            ras_commander_fast_preprocess_stage4::terrain::Terrain::open(&terrain, 64 << 20)?;
        assert_eq!(input.resample_terrain(&terrain)?, [0, 0]);
        let parity = output::compare(oracle.file(), "Base", &network_products(&path, "Base")?)?;
        assert_eq!(parity.as_object().unwrap().len(), 29);
        assert_bitwise(case, &parity);
        let profiles = output::terrain_profiles(&input, &terrain)?;
        let parity = output::compare_group(oracle.file(), CONDUITS, &profiles)?;
        assert_eq!(parity.as_object().unwrap().len(), 2);
        assert_bitwise(case, &parity);
    }
    Ok(())
}

/// A 6.x pipe layout (legacy drop-inlet and `DS Flap Gate` columns) is refused: HEC-RAS 7.0.2
/// migrates it when it writes the geometry, and the engine does not reproduce that migration.
/// The input is the retained pre-conversion BeaverLake fixture
/// (`RAS_PREPROCESS_PIPE_LEGACY_INPUT`, default under `fixtures-pipes/beaver`).
#[test]
fn pre_702_pipe_layout_is_refused() -> Result<()> {
    let path = std::env::var_os("RAS_PREPROCESS_PIPE_LEGACY_INPUT")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(r"<fixture root: set the environment variable>"));
    if !path.is_file() {
        fixture_policy::missing(format_args!("legacy BeaverLake input {}", path.display()));
        return Ok(());
    }
    let geom = GeometryHdf::open(&path)?;
    let error = Input::read(geom.file()).unwrap_err();
    assert!(
        format!("{error:#}").contains("pre-7.0.2 layout"),
        "{error:#}"
    );
    Ok(())
}

fn assert_bitwise(fixture: &str, parity: &serde_json::Value) {
    for (dataset, result) in parity.as_object().unwrap() {
        assert_eq!(result["bitwise"], true, "{fixture}/{dataset}: {result}");
    }
}

#[test]
fn rejects_native_writer_failure_shapes() -> Result<()> {
    let Some(root) = fixtures() else {
        eprintln!("set RAS_PREPROCESS_PIPE_FIXTURES to exercise native writer failure cases");
        return Ok(());
    };
    let geom = GeometryHdf::open(root.join("pipe-arch/input.hdf"))?;
    let failure = Input::read(geom.file()).unwrap_err();
    assert!(format!("{failure:#}").contains("rejects Pipe Arch"));
    for case in ["conspan-13", "conspan-15", "conspan-17", "conspan-20"] {
        let geom = GeometryHdf::open(root.join(case).join("input.hdf"))?;
        let input = Input::read(geom.file())?.context("missing conduit in failure fixture")?;
        let link = &input.links[0];
        let error = ras_commander_fast_preprocess_pipes::shape::section(
            link.open_shape,
            link.rise,
            link.span,
            link.roughness,
            32.174,
            false,
        )
        .unwrap_err();
        assert!(
            error.to_string().contains("Conspan Arch span"),
            "{case}: {error:#}"
        );
    }
    Ok(())
}
