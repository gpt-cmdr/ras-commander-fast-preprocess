use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

use ras_commander_fast_preprocess_hdf::{GeometryHdf, one_d_writeback};
use ras_commander_fast_preprocess_stage4::h5write::{self, Attr, Dataset, File, H5Type};
use serde_json::Value;

fn cli() -> Command {
    Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
}

struct Inputs {
    _dir: tempfile::TempDir,
    project: PathBuf,
    geometry: PathBuf,
    output: PathBuf,
}

impl Inputs {
    fn new(geometry_text: &str) -> Self {
        let dir = tempfile::tempdir().unwrap();
        let project = dir.path().join("Test.prj");
        let geometry = dir.path().join("Test.g01");
        let output = dir.path().join("Test.g01.hdf");
        fs::write(&project, "Proj Title=Test\nEnglish Units\nGeom File=g01\n").unwrap();
        fs::write(&geometry, geometry_text).unwrap();
        Self {
            _dir: dir,
            project,
            geometry,
            output,
        }
    }

    fn build(&self) -> Command {
        let mut command = cli();
        command
            .arg("build-hdf")
            .arg("--prj")
            .arg(&self.project)
            .arg("--geom")
            .arg(&self.geometry)
            .arg("--out-hdf")
            .arg(&self.output)
            .args(["--local-tz", "UTC"]);
        command
    }

    fn assert_refused(&self, result: Output, reason: &str) {
        let output = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
        assert_eq!(result.status.code(), Some(3), "{}", output(&result.stderr));
        let data: Value = serde_json::from_slice(&result.stdout).unwrap();
        assert_eq!(data["wrote"], false);
        assert!(
            data["refused"]["reason"].as_str().unwrap().contains(reason),
            "{data}"
        );
        assert!(!self.output.exists());
        assert!(
            fs::read_dir(self.output.parent().unwrap())
                .unwrap()
                .all(|p| {
                    !p.unwrap()
                        .file_name()
                        .to_string_lossy()
                        .starts_with(".ras-preprocess-")
                })
        );
    }
}

fn authored_reach() -> String {
    let mut geometry = String::from(
        "Geom Title=Test reach\nProgram Version=4.20\nViewing Rectangle=-100,2200,2200,-100\n\
         River Reach=River,Reach\nReach XY=2\n",
    );
    geometry.push_str(&format!("{:>16}{:>16}{:>16}{:>16}\n", 1000, 2100, 1000, 0));
    for (station, y, length) in [(2000, 2000, 1900), (100, 100, 0)] {
        geometry.push_str(&format!(
            "Type RM Length L Ch R =1,{station},{length},{length},{length}\nXS GIS Cut Line=2\n{:>16}{:>16}{:>16}{:>16}\nNode Last Edited Time=Jan/01/2000 00:00:00\n#Sta/Elev=4\n",
            0, y, 2000, y,
        ));
        for value in [0, 10, 400, 0, 1600, 0, 2000, 10] {
            geometry.push_str(&format!("{value:>8}"));
        }
        geometry.push_str("\n#Mann=3,0,0\n");
        for value in ["0", "0.035", "0", "400", "0.03", "0", "1600", "0.035", "0"] {
            geometry.push_str(&format!("{value:>8}"));
        }
        geometry.push_str(
            "\nBank Sta=400,1600\nXS Rating Curve=0,0\nXS HTab Starting El and Incr=0.1,1,18\nExp/Cntr=0.3,0.1\n",
        );
    }
    geometry
}

#[test]
fn pure_1d_builds_without_mesh_or_mapper_and_round_trips() {
    let input = Inputs::new(&authored_reach());
    let built = input.build().output().unwrap();
    assert!(
        built.status.success(),
        "{}",
        String::from_utf8_lossy(&built.stderr)
    );
    let receipt: Value = serde_json::from_slice(&built.stdout).unwrap();
    assert_eq!(receipt["wrote"], true);
    assert!(input.output.is_file());
    let root = GeometryHdf::open(&input.output)
        .unwrap()
        .root_attributes()
        .unwrap();
    assert_eq!(
        root.ras_commander_producer.as_deref(),
        Some(one_d_writeback::BUILD_HDF_PRODUCER_VALUE)
    );
    let write_back = cli()
        .args(["write-back-1d"])
        .arg(&input.output)
        .args(["--hdf5-library", "nonexistent-hdf5-library"])
        .output()
        .unwrap();
    assert!(
        !write_back.status.success(),
        "write-back-1d must refuse build-hdf output"
    );
    assert!(
        String::from_utf8_lossy(&write_back.stderr)
            .contains(one_d_writeback::BUILD_HDF_PRODUCER_ATTR),
        "{}",
        String::from_utf8_lossy(&write_back.stderr)
    );
    for args in [
        &[Path::new("inspect"), &input.output][..],
        &[Path::new("all"), &input.output, Path::new("--compare")][..],
    ] {
        let ran = cli().args(args).output().unwrap();
        assert!(
            ran.status.success(),
            "{}",
            String::from_utf8_lossy(&ran.stderr)
        );
    }
}

#[test]
fn two_d_requires_mesh_and_mapper() {
    let input = Inputs::new("Storage Area=Floodplain\nStorage Area Is2D=-1\n");
    let result = input
        .build()
        .args(["--rasmap", "unopened.rasmap"])
        .output()
        .unwrap();
    input.assert_refused(result, "requires --mesh-hdf");
    let result = input
        .build()
        .args(["--mesh-hdf", "unopened.mesh.hdf"])
        .output()
        .unwrap();
    input.assert_refused(result, "requires --rasmap");
}

#[test]
fn one_d_structure_and_mixed_geometry_refuse_before_write() {
    let reach = authored_reach();
    for (extra, reason) in [
        ("Type RM Length L Ch R =5,50,0,0,0\n", "missing IW"),
        ("Type RM Length L Ch R =2,50,0,0,0\n", "Culverts"),
        ("Type RM Length L Ch R =3,50,0,0,0\n", "Bridges"),
        ("Type RM Length L Ch R =4,50,0,0,0\n", "MultipleOpenings"),
        (
            "Storage Area=Floodplain\nStorage Area Is2D=-1\n",
            "mixed 1D river and 2D",
        ),
    ] {
        let input = Inputs::new(&format!("{reach}{extra}"));
        let result = input.build().output().unwrap();
        input.assert_refused(result, reason);
    }
}

fn authored_mixed_layout() -> String {
    let reach = authored_reach().replace(
        "Exp/Cntr=",
        "XS HTab Horizontal Distribution=5,5,5\nExp/Cntr=",
    );
    let downstream = reach.find("Type RM Length L Ch R =1,100,").unwrap();
    format!(
        "{}Type RM Length L Ch R =6,1000,,,\nNode Last Edited Time=Jan/01/2000 00:00:00\n\
         Lateral Weir End=,,,Floodplain\nLateral Weir Type=0\nLateral Weir Flap Gates=0\n\
         Lateral Weir TW Multiple XS=0\nLW OverFlow Method 2D=0\nLW OverFlow Use Velocity Into 2D=0\n\
         Lateral Weir Hagers EQN=0,,,,,\nLW Div RC=0,,,\nLateral Weir Pos=0\n\
         Lateral Weir Connection Pos and Dist=0,\nLateral Weir SS=0.05,0.05,\n\
         Lateral Weir WD=5\nLateral Weir Coef=2\nLateral Weir Distance=10\n\
         Lateral Weir SE=2\n{:>8}{:>8}{:>8}{:>8}\nLateral Weir Centerline=2\n{:>16}{:>16}{:>16}{:>16}\n\
         {}Storage Area=Floodplain\nStorage Area Is2D=-1\n",
        &reach[..downstream],
        0,
        10,
        100,
        10,
        100,
        1900,
        100,
        1800,
        &reach[downstream..]
    )
}

#[test]
fn mixed_admission_requires_explicit_mesh_and_mapper() {
    let input = Inputs::new(&authored_mixed_layout());
    input.assert_refused(input.build().output().unwrap(), "requires --mesh-hdf");
    let outcome = input
        .build()
        .args(["--mesh-hdf", "unopened.mesh.hdf"])
        .output()
        .unwrap();
    input.assert_refused(outcome, "requires --rasmap");
}

#[test]
fn mixed_geometry_refuses_unserialized_cross_section_cards_before_write() {
    let geometry = authored_mixed_layout();
    for (key, value) in [
        ("Exp/Cntr(USF)", "0.7,0.2"),
        ("Minor Loss Coefficient", "0.5"),
    ] {
        let text = geometry.replacen(
            "Exp/Cntr=0.3,0.1",
            &format!("Exp/Cntr=0.3,0.1\n{key}={value}"),
            1,
        );
        let input = Inputs::new(&text);
        input.assert_refused(
            input.build().output().unwrap(),
            &format!("mixed river cross sections do not support {key}"),
        );
    }
}

#[test]
fn mixed_geometry_refuses_unqualified_components_before_write() {
    let geometry = authored_mixed_layout();
    for (text, units, reason) in [
        (geometry.clone(), "SI Units", "requires English units"),
        (
            geometry.replacen("XS GIS Cut Line=2", "Unrecognized Geometry=2", 1),
            "English Units",
            "XS GIS Cut Line",
        ),
        (
            geometry.replacen("Lateral Weir Type=0", "Lateral Gate Group=Gate", 1),
            "English Units",
            "unqualified lateral record",
        ),
        (
            geometry.replacen(
                "Lateral Weir Type=0",
                "Lateral Weir Type=0\nLateral Weir Type=1",
                1,
            ),
            "English Units",
            "duplicate authored lateral record",
        ),
        (
            geometry.replacen(
                "Lateral Weir Connection Pos and Dist=0,",
                "Lateral Weir Connection Pos and Dist=1,10",
                1,
            ),
            "English Units",
            "unqualified lateral tailwater position",
        ),
    ] {
        let input = Inputs::new(&text);
        fs::write(
            &input.project,
            format!("Proj Title=Test\n{units}\nGeom File=g01\n"),
        )
        .unwrap();
        input.assert_refused(input.build().output().unwrap(), reason);
    }
    for extra in [
        "Junct Name=Confluence\n",
        "River Reach=River,Second Reach\n",
        "Storage Area=Second Area\nStorage Area Is2D=-1\n",
        "Type RM Length L Ch R =2,900,0,0,0\n",
        "Type RM Length L Ch R =3,900,0,0,0\n",
        "Type RM Length L Ch R =4,900,0,0,0\n",
        "Type RM Length L Ch R =5,900,0,0,0\n",
        "Connection=Extra\nConnection Up SA=Floodplain\nConnection Dn SA=Floodplain\n",
    ] {
        let input = Inputs::new(&format!("{geometry}{extra}"));
        input.assert_refused(
            input.build().output().unwrap(),
            "mixed 1D river and 2D geometry requires",
        );
    }
}

#[test]
fn missing_authored_cut_line_refuses_before_write() {
    let geometry = authored_reach().replace("XS GIS Cut Line=2", "Unrecognized Geometry=2");
    let input = Inputs::new(&geometry);
    let result = input.build().output().unwrap();
    input.assert_refused(result, "XS GIS Cut Line");
}

#[test]
fn raster_free_mapper_declaration_is_optional_for_one_d() {
    let input = Inputs::new(&authored_reach());
    let mapper = input.project.with_extension("rasmap");
    fs::write(&mapper, r#"<RASMapper><Geometries><Layer Type="RASGeometry" Filename="Test.g01.hdf"/></Geometries></RASMapper>"#).unwrap();
    let result = input.build().arg("--rasmap").arg(&mapper).output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
}

#[test]
fn authored_mapper_bank_layer_is_refused_for_one_d() {
    let input = Inputs::new(&authored_reach());
    let mapper = input.project.with_extension("rasmap");
    fs::write(&mapper, r#"<RASMapper><Geometries><Layer Type="RASGeometry" Filename="Test.g01.hdf"><Layer Type="RASBankLines" Filename="banks.shp"/></Layer></Geometries></RASMapper>"#).unwrap();
    let result = input.build().output().unwrap();
    input.assert_refused(result, "generated from the authored cuts");
}

#[test]
fn hydraulic_tables_refuse_excessive_elevations_before_write() {
    let original = authored_reach();
    for geometry in [
        original.replacen("0.1,1,18", "0.1,1,16000000", 1),
        original.replace("0.1,1,18", "0.1,1,150000"),
    ] {
        let input = Inputs::new(&geometry);
        let result = input.build().output().unwrap();
        input.assert_refused(result, "hydraulic-table row budget");
    }
}

fn free_lateral_reach() -> String {
    let original = authored_reach()
        .replace("Bank Sta=400,1600", "Bank Sta=0,2000")
        .replace("XS HTab Starting El and Incr=0.1,1,18\n", "");
    let mut geometry = original.lines().map(str::to_owned).collect::<Vec<_>>();
    for y in [2000, 100] {
        let i = geometry
            .iter()
            .position(|line| *line == format!("{:>16}{y:>16}{:>16}{y:>16}", 0, 2000))
            .unwrap();
        geometry[i - 1] = "XS GIS Cut Line=3".to_owned();
        geometry[i] = format!("{:>16}{y:>16}{:>16}{y:>16}{:>16}{y:>16}", 0, 1000, 2000);
    }
    let insert = geometry
        .iter()
        .position(|line| line.starts_with("Type RM Length L Ch R =1,100,"))
        .unwrap();
    let lateral = format!(
        "Type RM Length L Ch R =6,1000,,,\n\
         Node Last Edited Time=Jan/01/2000 00:00:00\n\
         Lateral Weir Pos=2\n\
         Lateral Weir End=,,,\n\
         Lateral Weir Distance=0\n\
         Lateral Weir TW Multiple XS=0\n\
         Lateral Weir WD=10\n\
         Lateral Weir Coef=2\n\
         Lateral Weir Is Sharp=-1\n\
         Lateral Weir WSCriteria=-1\n\
         Lateral Weir Flap Gates=0\n\
         Lateral Weir Hagers EQN=1,2.2,10,0.00189,,\n\
         Lateral Weir SS=0.05,0.05,\n\
         Lateral Weir Type=0\n\
         Lateral Weir Connection Pos and Dist=0,\n\
         Lateral Weir SE=2\n{:>8}{:>8}{:>8}{:>8}\n\
         Lateral Weir Centerline=0\n\
         LW Div RC=0,False,",
        0, 10, 100, 11,
    );
    geometry.insert(insert, lateral);
    geometry.join("\n") + "\n"
}

#[test]
fn free_outflow_lateral_builds_and_round_trips() {
    let source = Inputs::new(&free_lateral_reach());
    let outcome = source.build().output().unwrap();
    assert!(
        outcome.status.success(),
        "{}",
        String::from_utf8_lossy(&outcome.stderr)
    );
    let receipt: Value = serde_json::from_slice(&outcome.stdout).unwrap();
    assert_eq!(receipt["wrote"], true);
    let compared = cli()
        .arg("all")
        .arg(&source.output)
        .arg("--compare")
        .output()
        .unwrap();
    assert!(
        compared.status.success(),
        "{}",
        String::from_utf8_lossy(&compared.stderr)
    );
}

#[test]
fn free_outflow_lateral_refuses_unqualified_options() {
    let geometry = free_lateral_reach();
    for (needle, value, reason) in [
        (
            "Lateral Weir End=,,,",
            "Lateral Weir End=,,,Pool",
            "tailwater",
        ),
        (
            "Lateral Weir Is Sharp=-1",
            "Lateral Weir Is Sharp=0",
            "sharp crest",
        ),
        (
            "XS GIS Cut Line=3",
            "Unrecognized Geometry=3",
            "XS GIS Cut Line",
        ),
        (
            "Lateral Weir Flap Gates=0",
            "Lateral Weir Flap Gates=-1",
            "Flap Gates",
        ),
    ] {
        let input = Inputs::new(&geometry.replace(needle, value));
        let result = input.build().output().unwrap();
        input.assert_refused(result, reason);
    }
}

#[test]
fn free_outflow_lateral_refuses_unserialized_cross_section_cards() {
    let geometry = free_lateral_reach();
    for (key, card) in [
        ("Minor Loss Coefficient", "Minor Loss Coefficient=0.5"),
        ("Exp/Cntr(USF)", "Exp/Cntr(USF)=0.7,0.2"),
    ] {
        let input = Inputs::new(&geometry.replacen(
            "Exp/Cntr=0.3,0.1",
            &format!("Exp/Cntr=0.3,0.1\n{card}"),
            1,
        ));
        input.assert_refused(input.build().output().unwrap(), key);
    }
}

#[test]
fn straight_strip_refuses_banks_on_the_same_side_of_the_center_crossing() {
    let original = authored_reach();
    let base_se = "#Sta/Elev=4\n       0      10     400       0    1600       0    2000      10";
    let roughness = |left, right| {
        format!(
            "#Mann=3,0,0\n{:>8}{:>8}{:>8}{left:>8}{:>8}{:>8}{right:>8}{:>8}{:>8}",
            0, "0.035", 0, "0.03", 0, "0.035", 0,
        )
    };
    for (left, right, se) in [
        (
            1250,
            1500,
            "#Sta/Elev=6\n       0      10     400       0    1250       0    1500       0    1600       0    2000      10",
        ),
        (
            500,
            750,
            "#Sta/Elev=6\n       0      10     400       0     500       0     750       0    1600       0    2000      10",
        ),
    ] {
        // Keep roughness aligned with the authored banks so the strip check runs.
        let geometry = original
            .replace(base_se, se)
            .replace(&roughness(400, 1600), &roughness(left, right))
            .replace("Bank Sta=400,1600", &format!("Bank Sta={left},{right}"));
        let input = Inputs::new(&geometry);
        let result = input.build().output().unwrap();
        input.assert_refused(result, "ordered left bank, center crossing, and right bank");
    }
}

fn authored_inline_weir() -> String {
    let mut geometry = authored_reach()
        .lines()
        .map(str::to_owned)
        .collect::<Vec<_>>();
    let line = geometry
        .iter()
        .position(|row| row == "XS GIS Cut Line=2")
        .unwrap();
    geometry[line] = "XS GIS Cut Line=3".to_owned();
    geometry[line + 1] = [0, 2000, 1000, 2000, 2000, 2000]
        .into_iter()
        .map(|v| format!("{v:>16}"))
        .collect();
    let downstream = geometry
        .iter()
        .position(|row| row.starts_with("Type RM Length L Ch R =1,100,"))
        .unwrap();
    let crest: String = [0, 12, 2000, 12]
        .into_iter()
        .map(|v| format!("{v:>8}"))
        .collect();
    let gate_stations: String = [800, 1200].into_iter().map(|v| format!("{v:>8}")).collect();
    geometry.insert(
        downstream,
        format!(
            "Type RM Length L Ch R =5,1000,,,\n\
         Node Last Edited Time=Jan/01/2000 00:00:00\n\
         IW Pilot Flow=0\n\
         #Inline Weir SE=2\n{crest}\n\
         IW Dist,WD,Coef,Skew,MaxSub,Min_El,Is_Ogee,SpillHt,DesHd\n\
         900,25,3.82,0,0.95,3,0,12,20,3,3,\n\
         IW Gate Name Wd,H,Inv,GCoef,Exp_T,Exp_O,Exp_H,Type,WCoef,Is_Ogee,SpillHt,DesHd,#Openings\n\
         Gate A,7,15,5,0.65,0,1,0.5,0,3,0,,,2,0,0.8,0,0.65,,0,0,0,0\n{gate_stations}"
        ),
    );
    geometry.join("\n") + "\n"
}

#[test]
fn gated_inline_weir_builds_and_round_trips() {
    let source = Inputs::new(&authored_inline_weir());
    let result = source.build().output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stdout)
    );
    let result = cli()
        .args(["all", "--compare"])
        .arg(&source.output)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
}

#[test]
fn gated_inline_weir_refuses_unsupported_control_cards() {
    let geometry = authored_inline_weir();
    for (before, after, reason) in [
        ("900,25,3.82,0,", "900,25,3.82,45,", "zero skew"),
        (
            "Gate A,7,15,5,0.65,0,1,0.5,0,",
            "Gate A,7,15,5,0.65,0,1,0.5,1,",
            "gate controls",
        ),
        (
            "IW Pilot Flow=0",
            "IW Unqualified Option=1\nIW Pilot Flow=0",
            "unqualified inline weir option",
        ),
    ] {
        let source = Inputs::new(&geometry.replacen(before, after, 1));
        source.assert_refused(source.build().output().unwrap(), reason);
    }
}

fn synthetic_cell_target(
    dir: &Path,
    name: &str,
    mark_build_hdf: bool,
    cell_info: &[[i32; 2]],
    cell_value: &[[f32; 3]],
) -> PathBuf {
    let mut attrs = vec![
        Attr::text("File Type", "HEC-RAS Results"),
        Attr::text("File Version", one_d_writeback::FILE_VERSION),
        Attr::text("Units System", "US Customary"),
    ];
    if mark_build_hdf {
        attrs.push(Attr::text(
            one_d_writeback::BUILD_HDF_PRODUCER_ATTR,
            one_d_writeback::BUILD_HDF_PRODUCER_VALUE,
        ));
    }
    let info_bytes: Vec<u8> = cell_info
        .iter()
        .flat_map(|row| row.iter().flat_map(|v| v.to_le_bytes()))
        .collect();
    let value_bytes: Vec<u8> = cell_value
        .iter()
        .flat_map(|row| row.iter().flat_map(|v| v.to_le_bytes()))
        .collect();
    let file = File {
        attrs,
        group_attrs: vec![(
            "Geometry".to_owned(),
            vec![Attr::text("Complete Geometry", "True")],
        )],
        datasets: vec![
            Dataset {
                name: "Geometry/Cross Sections/Property Tables/Cell Info".to_owned(),
                dtype: H5Type::Int {
                    size: 4,
                    signed: true,
                },
                shape: Some(vec![cell_info.len() as u64, 2]),
                max_shape: None,
                data: info_bytes,
                fill: Vec::new(),
                attrs: Vec::new(),
                storage: Default::default(),
            },
            Dataset {
                name: "Geometry/Cross Sections/Property Tables/Cell Value".to_owned(),
                dtype: H5Type::Float { size: 4 },
                shape: Some(vec![cell_value.len() as u64, 3]),
                max_shape: None,
                data: value_bytes,
                fill: Vec::new(),
                attrs: Vec::new(),
                storage: Default::default(),
            },
        ],
    };
    let path = dir.join(name);
    fs::write(&path, h5write::encode(&file)).unwrap();
    path
}

#[test]
fn write_back_refuses_stale_posinf_on_build_hdf_and_non_terminal_rows() {
    let dir = tempfile::tempdir().unwrap();
    let cell_table = |rows: &[[f32; 3]]| one_d_writeback::Table {
        path: "Geometry/Cross Sections/Property Tables/Cell Value".to_owned(),
        dtype: "<f4",
        shape: vec![rows.len() as u64, 3],
        bytes: rows
            .iter()
            .flat_map(|row| row.iter().flat_map(|v| v.to_le_bytes()))
            .collect(),
    };
    let info_table = |rows: &[[i32; 2]]| one_d_writeback::Table {
        path: "Geometry/Cross Sections/Property Tables/Cell Info".to_owned(),
        dtype: "<i4",
        shape: vec![rows.len() as u64, 2],
        bytes: rows
            .iter()
            .flat_map(|row| row.iter().flat_map(|v| v.to_le_bytes()))
            .collect(),
    };

    // 1. A build-hdf-produced target carrying a stale terminal +inf must be refused on provenance.
    let stale_cells = [[0.0f32, 0.0, 1.0], [1.0, 1.0, f32::INFINITY]];
    let build_hdf_target =
        synthetic_cell_target(dir.path(), "stale.g01.hdf", true, &[[0, 2]], &stale_cells);
    let build_hdf = GeometryHdf::open(&build_hdf_target).unwrap();
    let err =
        one_d_writeback::validate_write_back(&build_hdf, &[cell_table(&stale_cells)]).unwrap_err();
    assert!(
        err.to_string()
            .contains(one_d_writeback::BUILD_HDF_PRODUCER_ATTR),
        "{err:#}"
    );

    // 2. An unmarked (native) target with +inf on a non-terminal row (row 0 of [0, 2]) is refused.
    let non_terminal_cells = [[0.0f32, 0.0, f32::INFINITY], [1.0, 1.0, 2.0]];
    let non_terminal_target = synthetic_cell_target(
        dir.path(),
        "non_terminal.g01.hdf",
        false,
        &[[0, 2]],
        &non_terminal_cells,
    );
    let non_terminal_hdf = GeometryHdf::open(&non_terminal_target).unwrap();
    let err =
        one_d_writeback::validate_write_back(&non_terminal_hdf, &[cell_table(&non_terminal_cells)])
            .unwrap_err();
    assert!(
        err.to_string().contains("unexpected non-finite values"),
        "{err:#}"
    );

    // 3. Written Cell Info changing row 1 from terminal to interior refuses +inf at row 1.
    let multi_cells = [
        [0.0f32, 0.0, 1.0],
        [1.0, 1.0, f32::INFINITY],
        [2.0, 2.0, 3.0],
        [3.0, 3.0, 4.0],
    ];
    let native_target = synthetic_cell_target(
        dir.path(),
        "native_terminal.g01.hdf",
        false,
        &[[0, 2], [2, 2]],
        &multi_cells,
    );
    let native_hdf = GeometryHdf::open(&native_target).unwrap();
    let err = one_d_writeback::validate_write_back(
        &native_hdf,
        &[info_table(&[[0, 3], [3, 1]]), cell_table(&multi_cells)],
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("unexpected non-finite values"),
        "{err:#}"
    );

    // 4. Matching terminal +inf on an unmarked native target passes validation.
    one_d_writeback::validate_write_back(
        &native_hdf,
        &[info_table(&[[0, 2], [2, 2]]), cell_table(&multi_cells)],
    )
    .unwrap();
}
