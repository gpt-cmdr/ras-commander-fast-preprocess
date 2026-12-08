use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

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
        ("Type RM Length L Ch R =5,1000,0,0,0\n", "InlineStructures"),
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

#[test]
fn straight_strip_refuses_banks_on_the_same_side_of_the_center_crossing() {
    let original = authored_reach();
    for banks in ["1250,1500", "500,750"] {
        let geometry = original.replace("Bank Sta=400,1600", &format!("Bank Sta={banks}"));
        let input = Inputs::new(&geometry);
        let result = input.build().output().unwrap();
        input.assert_refused(result, "ordered left bank, center crossing, and right bank");
    }
}
