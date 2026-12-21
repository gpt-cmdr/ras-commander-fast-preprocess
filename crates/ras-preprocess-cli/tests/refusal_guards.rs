use std::path::{Path, PathBuf};
use std::process::Command;

use ras_commander_fast_preprocess_stage4::h5write::{Attr, Dataset, File, H5Type, Storage, encode};
use serde_json::{Value, json};

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

const XS: &str = "Geometry/Cross Sections";
const STRUCTURES: &str = "Geometry/Structures";
const MARKER_LEN: usize = 1024;

enum Column<'a> {
    Text(&'a [&'a str]),
    Int(&'a [i32]),
    Float(&'a [f32]),
}
use Column::{Float, Int, Text};

impl Column<'_> {
    fn len(&self) -> usize {
        match self {
            Text(v) => v.len(),
            Int(v) => v.len(),
            Float(v) => v.len(),
        }
    }

    fn width(&self) -> usize {
        match self {
            Text(v) => v.iter().map(|s| s.len() + 1).max().unwrap(),
            Int(_) | Float(_) => 4,
        }
    }

    fn datatype(&self, out: &mut Vec<u8>) {
        match self {
            Text(_) => {
                out.extend([0x13, 0, 0, 0]);
                out.extend((self.width() as u32).to_le_bytes());
            }
            Int(_) => out.extend([0x10, 8, 0, 0, 4, 0, 0, 0, 0, 0, 32, 0]),
            Float(_) => {
                out.extend([0x11, 0x20, 31, 0, 4, 0, 0, 0, 0, 0, 32, 0, 23, 8, 0, 23]);
                out.extend(127u32.to_le_bytes());
            }
        }
    }

    fn append(&self, i: usize, out: &mut Vec<u8>) {
        match self {
            Text(v) => {
                let start = out.len();
                out.extend(v[i].as_bytes());
                out.resize(start + self.width(), 0);
            }
            Int(v) => out.extend(v[i].to_le_bytes()),
            Float(v) => out.extend(v[i].to_le_bytes()),
        }
    }
}

#[derive(Default)]
struct Synthetic {
    units: Option<&'static str>,
    group_attrs: Vec<(String, Vec<Attr>)>,
    datasets: Vec<Dataset>,
    compounds: Vec<(u8, Vec<u8>)>,
}

impl Synthetic {
    fn dataset(
        &mut self,
        name: &str,
        dtype: H5Type,
        shape: Vec<u64>,
        data: Vec<u8>,
        fill: Vec<u8>,
    ) {
        self.datasets.push(Dataset {
            name: name.into(),
            dtype,
            shape: Some(shape),
            max_shape: None,
            data,
            fill,
            storage: Storage::default(),
            attrs: Vec::new(),
        });
    }

    fn compound(&mut self, name: &str, columns: &[(&str, Column<'_>)]) {
        let rows = columns[0].1.len();
        let width = columns.iter().map(|(_, c)| c.width()).sum::<usize>();
        assert!(width < 256 && columns.iter().all(|(_, c)| c.len() == rows));
        let mut datatype = vec![0x36, columns.len().try_into().unwrap(), 0, 0];
        datatype.extend((width as u32).to_le_bytes());
        let mut offset = 0;
        for (name, c) in columns {
            datatype.extend(name.as_bytes());
            datatype.extend([0, offset as u8]);
            c.datatype(&mut datatype);
            offset += c.width();
        }
        let mut data = Vec::with_capacity(rows * width);
        for i in 0..rows {
            for (_, c) in columns {
                c.append(i, &mut data);
            }
        }
        // The HDF writer supports fixed strings. Reserve space in its header
        // for the compound type by marking an oversized fill value.
        let marker = 0x90 + self.compounds.len() as u8;
        self.compounds.push((marker, datatype));
        self.dataset(
            name,
            H5Type::Str { len: width as u32 },
            vec![rows as u64],
            data,
            vec![marker; MARKER_LEN],
        );
    }

    fn integer_pairs(&mut self, name: &str, rows: &[[i32; 2]]) {
        self.dataset(
            name,
            H5Type::Int {
                size: 4,
                signed: true,
            },
            vec![rows.len() as u64, 2],
            rows.iter()
                .flatten()
                .flat_map(|v| v.to_le_bytes())
                .collect(),
            vec![0; 4],
        );
    }

    fn float_pairs(&mut self, name: &str, rows: &[[f32; 2]]) {
        self.dataset(
            name,
            H5Type::Float { size: 4 },
            vec![rows.len() as u64, 2],
            rows.iter()
                .flatten()
                .flat_map(|v| v.to_le_bytes())
                .collect(),
            vec![0; 4],
        );
    }

    fn write(mut self, path: &Path) {
        self.group_attrs.push((
            "Geometry/2D Flow Areas".into(),
            vec![Attr::text("Note", "empty")],
        ));
        let mut bytes = encode(&File {
            attrs: vec![
                Attr::text("File Type", "HEC-RAS Geometry"),
                Attr::text("File Version", "HEC-RAS 7.0.2 October 2026"),
                Attr::text("Units System", self.units.unwrap_or("US Customary")),
            ],
            datasets: self.datasets,
            group_attrs: self.group_attrs,
        });
        for (marker, datatype) in self.compounds {
            replace_header(&mut bytes, marker, &datatype);
        }
        std::fs::write(path, bytes).unwrap();
    }
}

/// Replace the reserved v2 header with a v1 header containing the compound
/// type. Retain the writer's dataspace and layout at the original address.
fn replace_header(bytes: &mut [u8], marker: u8, datatype: &[u8]) {
    let fill = bytes
        .windows(MARKER_LEN)
        .position(|s| s.iter().all(|b| *b == marker))
        .unwrap();
    let start = bytes[..fill]
        .windows(4)
        .rposition(|b| b == b"OHDR")
        .unwrap();
    assert_eq!(bytes[start + 4..start + 6], [2, 0x16]);
    let chunk = start + 14;
    let end = chunk + u32::from_le_bytes(bytes[start + 10..chunk].try_into().unwrap()) as usize;
    let mut body = Vec::new();
    let mut pos = chunk;
    let mut retained = 0u16;
    while pos < end {
        let kind = bytes[pos];
        let len = u16::from_le_bytes(bytes[pos + 1..pos + 3].try_into().unwrap()) as usize;
        let payload = pos + 6;
        pos = payload + len;
        let data = match kind {
            1 | 8 => &bytes[payload..pos],
            3 => datatype,
            _ => continue,
        };
        let padded = data.len().next_multiple_of(8);
        body.extend(u16::from(kind).to_le_bytes());
        body.extend((padded as u16).to_le_bytes());
        body.extend([0; 4]);
        body.extend(data);
        body.resize(body.len() + padded - data.len(), 0);
        retained += 1;
    }
    assert_eq!(retained, 3);
    let mut header = vec![1, 0];
    header.extend(retained.to_le_bytes());
    header.extend(1u32.to_le_bytes());
    header.extend((body.len() as u32).to_le_bytes());
    header.extend([0; 4]);
    header.extend(body);
    assert!(start + header.len() < end);
    bytes[start..end + 4].fill(0);
    bytes[start..start + header.len()].copy_from_slice(&header);
}

fn assert_refusal(geometry: Synthetic, item: &str) {
    let temp = tempfile::tempdir().unwrap();
    let input = temp.path().join("Synthetic.g01.hdf");
    let bundle = temp.path().join("bundle");
    let report = temp.path().join("report.json");
    geometry.write(&input);
    let out = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
        .env_remove("RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS")
        .arg("all")
        .arg(input)
        .arg("--out")
        .arg(&bundle)
        .arg("--report")
        .arg(&report)
        .output()
        .unwrap();
    assert_eq!(
        out.status.code(),
        Some(3),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let cli_report: Value = serde_json::from_slice(&std::fs::read(report).unwrap()).unwrap();
    assert_eq!(
        serde_json::from_slice::<Value>(&out.stdout).unwrap(),
        cli_report
    );
    assert_eq!(cli_report["status"], "refused");
    assert_eq!(cli_report["refused"]["reason"], "1d-tables-refused");
    assert!(
        cli_report["refused"]["items"]
            .as_array()
            .unwrap()
            .iter()
            .any(|reason| reason.as_str().unwrap().contains(item)),
        "{cli_report}"
    );
    assert_eq!(cli_report["wrote"], Value::Bool(false));
    assert!(!bundle.exists());
    println!(
        "{}",
        json!({"exit": out.status.code(), "wrote": cli_report["wrote"], "report": cli_report})
    );
    assert_eq!(std::fs::read_dir(temp.path()).unwrap().count(), 2);
}

#[test]
fn inspect_reports_an_unqualified_mixed_lateral_rating_family() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("Mixed.g01.hdf");
    let mut g = Synthetic::default();
    g.group_attrs.push((
        "Geometry".into(),
        vec![Attr::text("Complete Geometry", "True")],
    ));
    // One area record selects mixed scope without loading mesh arrays.
    g.compound(
        "Geometry/2D Flow Areas/Attributes",
        &[("Name", Text(&["Floodplain"]))],
    );
    g.compound(
        "Geometry/River Centerlines/Attributes",
        &[("River Name", Text(&["River"]))],
    );
    g.compound(&format!("{XS}/Attributes"), &[("RS", Text(&["30", "10"]))]);
    g.compound(
        &format!("{STRUCTURES}/Attributes"),
        &[
            ("Type", Text(&["Lateral"])),
            ("Mode", Text(&["Weir/Gate/Culverts"])),
            ("RS", Text(&["20"])),
            ("US Type", Text(&["XS"])),
            ("DS Type", Text(&["2D"])),
            ("Culvert Groups", Int(&[0])),
            ("Gate Groups", Int(&[0])),
            ("Use RC Family", Int(&[1])),
        ],
    );
    g.write(&path);

    let out = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
        .env_remove("RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS")
        .arg("inspect")
        .arg(&path)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let report: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(
        report["refused"]["reason"], "mixed-river-refused",
        "{report}"
    );
    assert!(
        report["refused"]["message"]
            .as_str()
            .unwrap()
            .contains("mixed lateral 20: qualification covers weir-only links"),
        "{report}"
    );
}

#[test]
fn interior_vertical_ground_faces_crossing_an_inline_crest_refuse_without_a_bundle() {
    let mut g = Synthetic::default();
    g.compound(
        "Geometry/River Centerlines/Attributes",
        &[
            ("River Name", Text(&["Synthetic"])),
            ("Reach Name", Text(&["Reach"])),
            ("US Type", Text(&["External"])),
            ("US Name", Text(&[""])),
            ("DS Type", Text(&["External"])),
            ("DS Name", Text(&[""])),
            ("Junction to US XS", Float(&[0.])),
            ("DS XS to Junction", Float(&[0.])),
        ],
    );
    g.compound(
        &format!("{XS}/Attributes"),
        &[
            ("River", Text(&["Synthetic"; 2])),
            ("Reach", Text(&["Reach"; 2])),
            ("RS", Text(&["3", "2"])),
            ("Name", Text(&["Upstream", "Downstream"])),
            ("Left Bank", Float(&[0.; 2])),
            ("Right Bank", Float(&[50.; 2])),
            ("HP LOB Slices", Int(&[1; 2])),
            ("HP Chan Slices", Int(&[3; 2])),
            ("HP ROB Slices", Int(&[1; 2])),
            ("HP Start Elev", Float(&[10.5; 2])),
            ("HP Vert Incr", Float(&[1.; 2])),
            ("HP Count", Int(&[30; 2])),
            ("Friction Mode", Text(&["Basic Mann n"; 2])),
            ("Obstr Block Mode", Int(&[0; 2])),
            ("Ineff Block Mode", Int(&[0; 2])),
            ("Len Left", Float(&[100.; 2])),
            ("Len Channel", Float(&[100.; 2])),
            ("Len Right", Float(&[100.; 2])),
        ],
    );
    g.integer_pairs(&format!("{XS}/Station Elevation Info"), &[[0, 5], [5, 5]]);
    let ground = [[0., 30.], [10., 30.], [10., 10.], [50., 10.], [50., 32.]];
    g.float_pairs(
        &format!("{XS}/Station Elevation Values"),
        &[ground, ground].concat(),
    );
    g.integer_pairs(&format!("{XS}/Manning's n Info"), &[[0, 2], [2, 2]]);
    g.float_pairs(
        &format!("{XS}/Manning's n Values"),
        &[[0., 0.03], [50., 0.03], [0., 0.03], [50., 0.03]],
    );
    g.compound(
        &format!("{STRUCTURES}/Attributes"),
        &[
            ("Type", Text(&["Inline"])),
            ("Mode", Text(&[""])),
            ("River", Text(&["Synthetic"])),
            ("Reach", Text(&["Reach"])),
            ("RS", Text(&["2.5"])),
            ("Connection", Text(&[""])),
            ("US Type", Text(&["XS"])),
            ("US River", Text(&["Synthetic"])),
            ("US Reach", Text(&["Reach"])),
            ("US RS", Text(&["3"])),
            ("US SA/2D", Text(&[""])),
            ("DS Type", Text(&["XS"])),
            ("DS River", Text(&["Synthetic"])),
            ("DS Reach", Text(&["Reach"])),
            ("DS RS", Text(&["2"])),
            ("DS SA/2D", Text(&[""])),
            ("Node Name", Text(&[""])),
            ("Use RC Family", Int(&[0])),
            ("Culvert Groups", Int(&[0])),
            ("Use Override HTabIBCurves", Int(&[0])),
            ("HTAB RC Count", Int(&[0])),
        ],
    );
    g.compound(
        &format!("{STRUCTURES}/Table Info"),
        &[
            ("Centerline Profile (Index)", Int(&[0])),
            ("Centerline Profile (Count)", Int(&[2])),
        ],
    );
    g.float_pairs(
        &format!("{STRUCTURES}/Profile Data"),
        &[[0., 25.], [50., 27.]],
    );
    assert_refusal(
        g,
        "inline structure: a vertical face straddles the other profile",
    );
}

#[test]
fn storage_connection_with_a_51_curve_culvert_family_refuses_without_a_bundle() {
    let mut g = Synthetic::default();
    // One cross section selects the 1D bundle. The connection guard is
    // evaluated before the engine reads the cross-section tables.
    g.compound(&format!("{XS}/Attributes"), &[("Name", Text(&["Section"]))]);
    g.compound(
        "Geometry/Storage Areas/Attributes",
        &[("Name", Text(&["Pool A", "Pool B"]))],
    );
    g.compound(
        &format!("{STRUCTURES}/Attributes"),
        &[
            ("Type", Text(&["Connection"])),
            ("Mode", Text(&["Weir/Gate/Culverts"])),
            ("Connection", Text(&["Pool crossing"])),
            ("US Type", Text(&["SA"])),
            ("US SA/2D", Text(&["Pool A"])),
            ("DS Type", Text(&["SA"])),
            ("DS SA/2D", Text(&["Pool B"])),
            ("Culvert Groups", Int(&[1])),
            ("Use RC Family", Int(&[1])),
            ("HTAB RC Count", Int(&[50])),
        ],
    );
    let path = format!("{STRUCTURES}/Property Tables/Pool crossing");
    let info: Vec<_> = (0..51).map(|curve| [14 * curve, 14]).collect();
    let values: Vec<_> = (0..51)
        .flat_map(|curve| {
            (0..14).map(move |row| [row as f32, 200.0 + curve as f32 + (row as f32) * 0.1])
        })
        .collect();
    g.integer_pairs(&format!("{path}/Info"), &info);
    g.float_pairs(&format!("{path}/Values"), &values);
    assert_refusal(
        g,
        "sa-connections: connection Pool crossing is evaluated through a rating family",
    );
}

fn storage_culvert(shape: i32, barrels: i32, units: &'static str) -> Synthetic {
    let mut g = Synthetic {
        units: Some(units),
        ..Synthetic::default()
    };
    g.compound(&format!("{XS}/Attributes"), &[("Name", Text(&["Section"]))]);
    g.compound(
        "Geometry/Storage Areas/Attributes",
        &[("Name", Text(&["Pool A", "Pool B"]))],
    );
    g.compound(
        &format!("{STRUCTURES}/Attributes"),
        &[
            ("Type", Text(&["Connection"])),
            ("Mode", Text(&["Weir/Gate/Culverts"])),
            ("Connection", Text(&["Pool crossing"])),
            ("US Type", Text(&["SA"])),
            ("US SA/2D", Text(&["Pool A"])),
            ("DS Type", Text(&["SA"])),
            ("DS SA/2D", Text(&["Pool B"])),
            ("Use RC Family", Int(&[1])),
            ("Culvert Groups", Int(&[1])),
            ("Weir Shape", Text(&["Broad Crested"])),
            ("Weir Max Submergence", Float(&[0.98])),
            ("Use WS for Weir Reference", Int(&[1])),
            ("Weir Skew", Float(&[0.])),
            ("Gate Groups", Int(&[0])),
            ("Culverts Flap Gates", Int(&[0])),
            ("Use 2D for Overflow", Int(&[0])),
            ("Use Velocity into 2D", Int(&[0])),
            ("Use Override HW Connectivity", Int(&[0])),
            ("Use Override TW Connectivity", Int(&[0])),
            ("Use Override HTabIBCurves", Int(&[0])),
            ("HTAB FF Points", Int(&[50])),
            ("HTAB RC Count", Int(&[50])),
            ("HTAB RC Points", Int(&[20])),
            ("HTAB HW Max", Float(&[35.])),
            ("HTAB TW Max", Float(&[35.])),
            ("Weir Coef", Float(&[3.])),
            ("Last Edited", Text(&["01Jan2026 00:00:00"])),
            ("SNN ID", Int(&[1])),
        ],
    );
    g.compound(
        &format!("{STRUCTURES}/Culvert Groups/Attributes"),
        &[
            ("Structure ID", Int(&[0])),
            ("Shape", Int(&[shape])),
            ("Chart", Int(&[8])),
            ("Scale", Int(&[1])),
            ("Barrels", Int(&[barrels])),
            ("Use Momentum", Int(&[0])),
            ("Depth Blocked", Float(&[0.])),
            ("Depth for Bottom Mann", Float(&[0.])),
            ("Mann Bottom", Float(&[0.02])),
            ("Mann Top", Float(&[0.02])),
            ("Rise", Float(&[3.])),
            ("Span", Float(&[3.])),
            ("US Invert", Float(&[10.])),
            ("DS Invert", Float(&[10.])),
            ("Length", Float(&[25.])),
            ("Entrance Loss", Float(&[0.5])),
            ("Exit Loss", Float(&[1.])),
        ],
    );
    g.compound(
        &format!("{STRUCTURES}/Table Info"),
        &[
            ("Centerline Profile (Index)", Int(&[0])),
            ("Centerline Profile (Count)", Int(&[2])),
        ],
    );
    g.float_pairs(
        &format!("{STRUCTURES}/Profile Data"),
        &[[0., 25.], [50., 25.]],
    );
    g
}

#[test]
fn storage_culvert_scope_accepts_a_level_single_box_in_us_customary_geometry() {
    use ras_commander_fast_preprocess_hdf::GeometryHdf;
    use ras_commander_fast_preprocess_xs::culvert::StorageRatingRequest;

    let temp = tempfile::tempdir().unwrap();
    let input = temp.path().join("Synthetic.g01.hdf");
    storage_culvert(2, 1, "US Customary").write(&input);
    let hdf = GeometryHdf::open(&input).unwrap();
    assert!(StorageRatingRequest::read(&hdf, 0).is_ok());
}

#[test]
fn storage_culvert_with_two_barrels_refuses_without_a_bundle() {
    assert_refusal(
        storage_culvert(2, 2, "US Customary"),
        "sa-connections: connection Pool crossing",
    );
}

#[test]
fn storage_culvert_with_a_non_box_barrel_refuses_without_a_bundle() {
    assert_refusal(
        storage_culvert(1, 1, "US Customary"),
        "sa-connections: connection Pool crossing",
    );
}

#[test]
fn storage_culvert_in_si_geometry_refuses_without_a_bundle() {
    assert_refusal(
        storage_culvert(2, 1, "SI Metric"),
        "sa-connections: connection Pool crossing",
    );
}

fn explicit_barrel_geometry(
    upstream_type: &str,
    rc_count: i32,
    mode: &str,
    group_barrels: i32,
    default_centerline: i32,
    upstream_x: f64,
    with_native_cells: bool,
) -> Synthetic {
    let mut geom = Synthetic::default();
    geom.compound(
        "Geometry/Structures/Attributes",
        &[
            ("Type", Text(&["Connection"])),
            ("Mode", Text(&[mode])),
            ("Connection", Text(&["crossing"])),
            ("US Type", Text(&[upstream_type])),
            ("US SA/2D", Text(&["area"])),
            ("DS Type", Text(&["2D"])),
            ("DS SA/2D", Text(&["area"])),
            ("Weir Width", Float(&[3.0])),
            ("Upstream Distance", Float(&[0.0])),
            ("Weir Skew", Float(&[0.0])),
            ("Use Override HW Connectivity", Int(&[0])),
            ("Use Override TW Connectivity", Int(&[0])),
            ("Culvert Groups", Int(&[1])),
            ("Gate Groups", Int(&[0])),
            ("Use RC Family", Int(&[0])),
        ],
    );
    let profile_names = [
        "Centerline Profile",
        "US XS Profile",
        "US BR Profile",
        "US BR Weir Profile",
        "US BR Lid Profile",
        "DS XS Profile",
        "DS BR Profile",
        "DS BR Weir Profile",
        "DS BR Lid Profile",
    ];
    let profile_fields =
        profile_names.map(|name| [format!("{name} (Index)"), format!("{name} (Count)")]);
    let mut table: Vec<_> = profile_fields
        .iter()
        .flatten()
        .map(|field| (field.as_str(), Int(&[0])))
        .collect();
    let rc = [rc_count];
    table.push(("RC (Count)", Int(&rc)));
    geom.compound("Geometry/Structures/Table Info", &table);
    geom.float_pairs("Geometry/Structures/Profile Data", &[[0.0, 0.0]]);

    let write_xy = |geom: &mut Synthetic, name: &str, coords: &[[f64; 2]]| {
        geom.dataset(
            name,
            H5Type::Float { size: 8 },
            vec![coords.len() as u64, 2],
            coords
                .iter()
                .flatten()
                .flat_map(|v| v.to_le_bytes())
                .collect(),
            vec![0; 8],
        );
    };
    let write_line = |geom: &mut Synthetic, base: &str, coords: &[[f64; 2]; 2]| {
        geom.dataset(
            &format!("{base} Info"),
            H5Type::Int {
                size: 4,
                signed: true,
            },
            vec![1, 4],
            [0_i32, 2, 0, 1]
                .iter()
                .flat_map(|v| v.to_le_bytes())
                .collect(),
            vec![0; 4],
        );
        geom.integer_pairs(&format!("{base} Parts"), &[[0, 2]]);
        write_xy(geom, &format!("{base} Points"), coords);
    };
    write_line(
        &mut geom,
        "Geometry/Structures/Centerline",
        &[[2.0, 0.0], [2.0, 2.0]],
    );

    let culverts = "Geometry/Structures/Culvert Groups";
    geom.compound(
        &format!("{culverts}/Attributes"),
        &[
            ("Structure ID", Int(&[0])),
            ("Shape", Int(&[1])),
            ("Barrels", Int(&[group_barrels])),
            ("Use Momentum", Int(&[0])),
            ("Span", Float(&[1.25])),
        ],
    );
    let barrels = format!("{culverts}/Barrels");
    geom.compound(
        &format!("{barrels}/Attributes"),
        &[
            ("Structure ID", Int(&[0])),
            ("Culvert Group ID", Int(&[0])),
            ("Default Centerline", Int(&[default_centerline])),
        ],
    );
    write_line(
        &mut geom,
        &format!("{barrels}/Centerline"),
        &[[upstream_x, 1.0], [3.0, 1.0]],
    );
    if with_native_cells {
        for (side, cell) in [("Upstream", 0), ("Downstream", 1)] {
            geom.compound(
                &format!("{barrels}/{side} Cells"),
                &[
                    ("Structure ID", Int(&[0])),
                    ("Culv Group ID", Int(&[0])),
                    ("Barrel ID", Int(&[0])),
                    ("Cell Index", Int(&[cell])),
                    ("Station Start", Float(&[0.0])),
                    ("Station End", Float(&[1.25])),
                ],
            );
        }
    }

    geom.compound(
        "Geometry/2D Flow Areas/Attributes",
        &[("Name", Text(&["area"])), ("Cell Count", Int(&[2]))],
    );
    let path = |name| format!("Geometry/2D Flow Areas/area/{name}");
    write_xy(
        &mut geom,
        &path("FacePoints Coordinate"),
        &[
            [0.0, 0.0],
            [2.0, 0.0],
            [4.0, 0.0],
            [4.0, 2.0],
            [2.0, 2.0],
            [0.0, 2.0],
        ],
    );
    write_xy(
        &mut geom,
        &path("Cells Center Coordinate"),
        &[[1.0, 1.0], [3.0, 1.0]],
    );
    geom.dataset(
        &path("FacePoints Is Perimeter"),
        H5Type::Int {
            size: 4,
            signed: true,
        },
        vec![6],
        vec![0; 24],
        vec![0; 4],
    );
    geom.integer_pairs(&path("FacePoints Face and Orientation Info"), &[[0, 0]; 6]);
    geom.integer_pairs(&path("FacePoints Face and Orientation Values"), &[[0, 0]]);
    geom.integer_pairs(
        &path("Faces FacePoint Indexes"),
        &[[0, 1], [1, 4], [4, 5], [5, 0], [1, 2], [2, 3], [3, 4]],
    );
    geom.integer_pairs(
        &path("Faces Cell Indexes"),
        &[[0, -1], [0, 1], [0, -1], [0, -1], [1, -1], [1, -1], [1, -1]],
    );
    geom.integer_pairs(&path("Faces Perimeter Info"), &[[0, 0]; 7]);
    write_xy(&mut geom, &path("Faces Perimeter Values"), &[]);
    geom.integer_pairs(&path("Cells Face and Orientation Info"), &[[0, 4], [4, 4]]);
    geom.integer_pairs(
        &path("Cells Face and Orientation Values"),
        &[
            [0, 1],
            [1, 1],
            [2, 1],
            [3, 1],
            [4, 1],
            [5, 1],
            [6, 1],
            [1, -1],
        ],
    );
    geom
}

fn run_culvert_cells(
    input: &Path,
    bundle: &Path,
    reference: Option<&Path>,
) -> std::process::Output {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"));
    cmd.args(["structures", "--culvert-cells"])
        .arg(input)
        .arg("--out")
        .arg(bundle);
    if let Some(reference) = reference {
        cmd.arg("--compare-to").arg(reference);
    }
    cmd.output().unwrap()
}

#[test]
fn explicit_barrel_cells_match_native_layout_and_write_a_separate_bundle() {
    let temp = tempfile::tempdir().unwrap();
    let input = temp.path().join("source.g01.hdf");
    let reference = temp.path().join("reference.g01.hdf");
    let bundle = temp.path().join("bundle");
    explicit_barrel_geometry("2D", 0, "Weir/Gate/Culverts", 1, 0, 1.0, false).write(&input);
    explicit_barrel_geometry("2D", 0, "Weir/Gate/Culverts", 1, 0, 1.0, true).write(&reference);
    let original = std::fs::read(&input).unwrap();
    let out = run_culvert_cells(&input, &bundle, Some(&reference));
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let report: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(report["wrote"], true);
    let comparisons = &report["structures"]["culvert_barrel_cells"];
    for side in ["upstream", "downstream"] {
        assert_eq!(comparisons[side]["bitwise"], true);
    }
    let manifest: Value =
        serde_json::from_slice(&std::fs::read(bundle.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(
        manifest["group"],
        "Geometry/Structures/Culvert Groups/Barrels"
    );
    let datasets = manifest["datasets"].as_array().unwrap();
    assert_eq!(datasets.len(), 2);
    for dataset in datasets {
        let cell: i32 = match dataset["name"].as_str().unwrap() {
            "Upstream Cells" => 0,
            "Downstream Cells" => 1,
            other => panic!("unexpected dataset: {other}"),
        };
        let blob = std::fs::read(bundle.join(dataset["file"].as_str().unwrap())).unwrap();
        assert_eq!(blob.len(), 24);
        assert_eq!(blob[12..16], cell.to_le_bytes());
        assert_eq!(blob[16..20], 0.0_f32.to_le_bytes());
        assert_eq!(blob[20..24], 1.25_f32.to_le_bytes());
    }
    assert_eq!(std::fs::read(input).unwrap(), original);
}

#[test]
fn explicit_barrel_cell_scope_refuses_without_mutating_input_or_writing_bundle() {
    let temp = tempfile::tempdir().unwrap();
    let input = temp.path().join("source.g01.hdf");
    let bundle = temp.path().join("bundle");
    let cases = [
        (
            "2D",
            0,
            "Weir/Gate/Culverts",
            1,
            0,
            -1.0,
            "outside the real cells",
        ),
        ("2D", 0, "Weir/Gate/Culverts", 1, 0, 2.0, "cell boundary"),
        ("SA", 0, "Weir/Gate/Culverts", 1, 0, 1.0, "SA/2D"),
        ("2D", 1, "Weir/Gate/Culverts", 1, 0, 1.0, "rating-curve"),
        (
            "2D",
            0,
            "Bridge Opening",
            1,
            0,
            1.0,
            "unqualified culvert connection layout",
        ),
        (
            "2D",
            0,
            "Weir/Gate/Culverts",
            2,
            0,
            1.0,
            "not single-barrel",
        ),
        (
            "2D",
            0,
            "Weir/Gate/Culverts",
            1,
            1,
            1.0,
            "requires a generated centerline",
        ),
    ];
    for (us, rc, mode, barrels, default_line, x, reason) in cases {
        explicit_barrel_geometry(us, rc, mode, barrels, default_line, x, false).write(&input);
        let original = std::fs::read(&input).unwrap();
        let out = run_culvert_cells(&input, &bundle, None);
        assert_eq!(
            out.status.code(),
            Some(3),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let report: Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(report["status"], "refused");
        assert_eq!(report["wrote"], false);
        assert!(
            report["structures"]["culvert_barrel_cells"]["reason"]
                .as_str()
                .unwrap()
                .contains(reason),
            "{report}"
        );
        assert!(!bundle.exists());
        assert_eq!(std::fs::read(&input).unwrap(), original);
    }
}

/// A two-section reach with a valley ground profile, the given bank stations
/// and one Manning's n table shared by both sections.
fn two_section_reach(banks: [f32; 2], manning: &[[f32; 2]]) -> Synthetic {
    two_section_reach_with_mode(banks, manning, "Horiz Mann n")
}

fn two_section_reach_with_mode(banks: [f32; 2], manning: &[[f32; 2]], mode: &str) -> Synthetic {
    let mut g = Synthetic::default();
    g.compound(
        "Geometry/River Centerlines/Attributes",
        &[
            ("River Name", Text(&["Synthetic"])),
            ("Reach Name", Text(&["Reach"])),
            ("US Type", Text(&["External"])),
            ("US Name", Text(&[""])),
            ("DS Type", Text(&["External"])),
            ("DS Name", Text(&[""])),
            ("Junction to US XS", Float(&[0.])),
            ("DS XS to Junction", Float(&[0.])),
        ],
    );
    g.compound(
        &format!("{XS}/Attributes"),
        &[
            ("River", Text(&["Synthetic"; 2])),
            ("Reach", Text(&["Reach"; 2])),
            ("RS", Text(&["3", "2"])),
            ("Name", Text(&["Upstream", "Downstream"])),
            ("Left Bank", Float(&[banks[0]; 2])),
            ("Right Bank", Float(&[banks[1]; 2])),
            ("HP LOB Slices", Int(&[1; 2])),
            ("HP Chan Slices", Int(&[3; 2])),
            ("HP ROB Slices", Int(&[1; 2])),
            ("HP Start Elev", Float(&[10.5; 2])),
            ("HP Vert Incr", Float(&[1.; 2])),
            ("HP Count", Int(&[30; 2])),
            ("Friction Mode", Text(&[mode; 2])),
            ("Obstr Block Mode", Int(&[0; 2])),
            ("Ineff Block Mode", Int(&[0; 2])),
            ("Len Left", Float(&[100.; 2])),
            ("Len Channel", Float(&[100.; 2])),
            ("Len Right", Float(&[100.; 2])),
        ],
    );
    g.integer_pairs(&format!("{XS}/Station Elevation Info"), &[[0, 4], [4, 4]]);
    let ground = [[0., 30.], [20., 10.], [40., 10.], [60., 30.]];
    g.float_pairs(
        &format!("{XS}/Station Elevation Values"),
        &[ground, ground].concat(),
    );
    let count = manning.len() as i32;
    g.integer_pairs(
        &format!("{XS}/Manning's n Info"),
        &[[0, count], [count, count]],
    );
    g.float_pairs(
        &format!("{XS}/Manning's n Values"),
        &[manning, manning].concat(),
    );
    g
}

/// Run `all --out` and return the exit code, the parsed report and whether the bundle exists.
fn run_all(geometry: Synthetic) -> (Option<i32>, Value, bool) {
    let temp = tempfile::tempdir().unwrap();
    let input = temp.path().join("Synthetic.g01.hdf");
    let bundle = temp.path().join("bundle");
    geometry.write(&input);
    let original = std::fs::read(&input).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
        .env_remove("RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS")
        .arg("all")
        .arg(&input)
        .arg("--out")
        .arg(&bundle)
        .output()
        .unwrap();
    let report = serde_json::from_slice(&out.stdout)
        .unwrap_or_else(|_| panic!("no JSON report: {}", String::from_utf8_lossy(&out.stderr)));
    assert_eq!(std::fs::read(&input).unwrap(), original);
    (out.status.code(), report, bundle.exists())
}

/// An interior Manning's n breakpoint that repeats the neighbouring roughness
/// inside a channel with overbanks is admitted and written (composite-channel
/// roughness reproduces HEC-RAS 7.0.2 bitwise).
#[test]
fn equal_roughness_channel_break_with_overbanks_is_written() {
    // Banks 20..40 inside the 0..60 ground; the break at 30 repeats 0.065.
    let manning = [[0., 0.075], [20., 0.065], [30., 0.065], [40., 0.074]];
    let (code, report, bundle) = run_all(two_section_reach([20., 40.], &manning));
    assert_eq!(code, Some(0), "{report}");
    assert!(bundle, "{report}");
    assert_ne!(report["status"], "refused", "{report}");
}

/// The retained bitwise layouts of a repeated-roughness channel break are admitted:
/// a full-width channel, and a different roughness across the break.
#[test]
fn qualified_channel_roughness_layouts_are_written() {
    let full_width = two_section_reach([0., 60.], &[[0., 0.04], [30., 0.04]]);
    let distinct = two_section_reach(
        [20., 40.],
        &[[0., 0.075], [20., 0.065], [30., 0.055], [40., 0.074]],
    );
    for geometry in [full_width, distinct] {
        let (code, report, bundle) = run_all(geometry);
        assert_eq!(code, Some(0), "{report}");
        assert!(bundle, "{report}");
        assert_ne!(report["status"], "refused", "{report}");
    }
}

/// The ScienceBase Rio Toro Negro upper reach geometry: set
/// `RAS_PREPROCESS_TU05_FIXTURE` to its `.g01.hdf`.
fn tu05() -> Option<PathBuf> {
    let Some(path) = std::env::var_os("RAS_PREPROCESS_TU05_FIXTURE").map(PathBuf::from) else {
        fixture_policy::missing(format_args!("RAS_PREPROCESS_TU05_FIXTURE is not set"));
        return None;
    };
    if !path.is_file() {
        fixture_policy::missing(format_args!("TU05 fixture {}", path.display()));
        return None;
    }
    Some(path)
}

/// Native 7.0.2 applies composite channel roughness (5H:1V sub-interval side
/// slope) on 23 of Rio Toro Negro's 295 sections. `all` now admits the
/// geometry and `xs-htab --compare` matches every section bitwise.
#[test]
fn rio_toro_negro_composite_channel_sections_match_native_bitwise() {
    let Some(input) = tu05() else {
        return;
    };
    let temp = tempfile::tempdir().unwrap();
    let bundle = temp.path().join("bundle");
    let out = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
        .env_remove("RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS")
        .args(["all", "--compare", "--power-body", "l9", "--out"])
        .arg(&bundle)
        .arg(&input)
        .output()
        .unwrap();
    assert_eq!(
        out.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let report: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_ne!(report["status"], "refused", "{report}");
    assert!(bundle.join("1d").is_dir());

    let out = Command::new(env!("CARGO_BIN_EXE_ras-preprocess"))
        .args(["xs-htab", "--compare", "--power-body", "l9"])
        .arg(&input)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let compare: Value = serde_json::from_slice(&out.stdout).unwrap();
    let sections = compare["sections"].as_array().unwrap();
    assert_eq!(
        sections
            .iter()
            .filter(|section| !section["production_refusal"].is_null())
            .count(),
        0
    );
    assert_eq!(
        sections
            .iter()
            .filter(|section| section["hydraulic_values"]["unequal"].as_u64() != Some(0))
            .count(),
        0
    );
}

fn write_plan_case(geometry: Synthetic, plan: &str) -> (tempfile::TempDir, PathBuf, PathBuf) {
    let temp = tempfile::tempdir().unwrap();
    let input = temp.path().join("Synthetic.g01.hdf");
    let selected = temp.path().join("Synthetic.p01");
    geometry.write(&input);
    std::fs::write(&selected, format!("Geom File=g01\n{plan}")).unwrap();
    (temp, input, selected)
}

fn plan_case_refusals(geometry: Synthetic, plan: &str) -> Vec<&'static str> {
    use ras_commander_fast_preprocess_hdf::GeometryHdf;
    use ras_commander_fast_preprocess_xs::plan_geometry_for_plan;
    let (_temp, input, selected) = write_plan_case(geometry, plan);
    let hdf = GeometryHdf::open(&input).unwrap();
    plan_geometry_for_plan(&hdf, Some(&selected))
        .unwrap()
        .refusals
}

#[test]
fn horizontal_manning_cap_ignores_unused_terminal_placeholders() {
    let mut rows = (0..20).map(|i| [3. * i as f32, 0.04]).collect::<Vec<_>>();
    let (code, report, bundle) = run_all(two_section_reach([20., 40.], &rows));
    assert_eq!(code, Some(0), "{report}");
    assert!(bundle);
    rows.push([60., 0.]);
    for placeholder in [0., -1.] {
        rows[20][1] = placeholder;
        let (code, report, bundle) = run_all(two_section_reach([20., 40.], &rows));
        assert_eq!(code, Some(0), "{report}");
        assert!(bundle);
    }
    rows[20][1] = 0.04;
    let (code, report, bundle) = run_all(two_section_reach([20., 40.], &rows));
    assert_eq!(code, Some(3), "{report}");
    assert!(!bundle);
    assert!(
        report
            .to_string()
            .contains("more than 20 authored horizontal Manning"),
        "{report}"
    );
}

#[test]
fn absent_manning_table_is_a_no_write_authored_error() {
    for removed in [false, true] {
        let mut input = two_section_reach([20., 40.], &[]);
        if removed {
            input.datasets.retain(|ds| !ds.name.contains("Manning's n"));
        }
        let (code, report, bundle) = run_all(input);
        assert_eq!(code, Some(3), "{report}");
        assert!(!bundle);
        assert!(
            report
                .to_string()
                .contains("missing Manning's n and friction-height data"),
            "{report}"
        );
    }
}

#[test]
fn blank_basic_manning_slots_are_relevant_only_with_active_width() {
    let manning = [[0., 0.05], [20., 0.035], [40., 0.06]];
    for (slot, region) in ["left overbank", "channel", "right overbank"]
        .into_iter()
        .enumerate()
    {
        let absent: Vec<_> = manning
            .iter()
            .enumerate()
            .filter_map(|(index, &row)| (index != slot).then_some(row))
            .collect();
        for rows in [absent, {
            let mut blank = manning;
            blank[slot][1] = f32::MAX;
            blank.to_vec()
        }] {
            let (code, report, bundle) = run_all(two_section_reach_with_mode(
                [20., 40.],
                &rows,
                "Basic Mann n",
            ));
            assert_eq!(code, Some(3), "{report}");
            assert!(!bundle);
            assert!(
                report
                    .to_string()
                    .contains(&format!("missing Basic Manning's n for the {region}")),
                "{report}"
            );
        }
    }
    for (banks, rows) in [
        ([0., 40.], [[0., f32::NAN], [0., 0.035], [40., 0.06]]),
        ([20., 60.], [[0., 0.05], [20., 0.035], [60., f32::NAN]]),
    ] {
        let (code, report, bundle) =
            run_all(two_section_reach_with_mode(banks, &rows, "Basic Mann n"));
        assert_eq!(code, Some(0), "{report}");
        assert!(bundle);
    }
}

#[test]
fn friction_height_mode_validates_the_stored_authored_ranges() {
    for mode in ["Roughness Height K", "fRICTION hEIGHT"] {
        for (start, rows, terminal, reason) in [
            (0., 20, true, None),
            (
                1.,
                20,
                false,
                Some("friction-height table must start at the first ground station"),
            ),
            (
                0.,
                21,
                false,
                Some("more than 20 authored friction-height rows"),
            ),
        ] {
            let mut heights = (0..rows)
                .map(|i| [start + 3. * i as f32, 0.2])
                .collect::<Vec<_>>();
            if terminal {
                heights.push([60., 0.]);
            }
            let geometry = if mode == "Roughness Height K" {
                two_section_reach_with_mode([20., 40.], &heights, mode)
            } else {
                let mut g = two_section_reach_with_mode([20., 40.], &[], mode);
                let count = heights.len() as i32;
                g.integer_pairs(
                    &format!("{XS}/Friction Height Info"),
                    &[[0, count], [0, count]],
                );
                g.float_pairs(&format!("{XS}/Friction Height Values"), &heights);
                g
            };
            let (code, report, bundle) = run_all(geometry);
            assert_eq!(code, Some(3), "{report}");
            assert!(!bundle);
            let msg = report.to_string();
            assert!(msg.contains("Manning's n friction mode"), "{report}");
            if let Some(reason) = reason {
                assert!(msg.contains(reason), "{report}");
            } else {
                assert!(
                    !msg.contains("friction-height table must")
                        && !msg.contains("friction-height rows"),
                    "{report}"
                );
            }
        }
    }
}

fn vertical_reach(
    mode: &str,
    native: bool,
    flow: bool,
    stations: &[f32],
    levels: &[f32],
    coefficients: &[f32],
) -> Synthetic {
    let mut g = two_section_reach_with_mode([20., 40.], &[], mode);
    let dtype = H5Type::Float { size: 4 };
    let bytes = |v: &[f32]| v.iter().flat_map(|f| f.to_le_bytes()).collect();
    if native {
        let prefix = format!("{XS}/Vertical Mannings Data");
        let names = ["Synthetic, Reach (2)", "Synthetic, Reach (3)"];
        g.compound(
            &format!("{prefix}/Attributes"),
            &[("Dataset Name", Text(&names))],
        );
        for name in names {
            g.dataset(
                &format!("{prefix}/{name}"),
                dtype.clone(),
                vec![levels.len() as u64, stations.len() as u64],
                bytes(coefficients),
                vec![0; 4],
            );
            g.datasets.last_mut().unwrap().attrs = vec![
                Attr::numbers("Stations", dtype.clone(), stations.len(), bytes(stations)),
                Attr::numbers(
                    if flow { "Flows" } else { "Elevations" },
                    dtype.clone(),
                    levels.len(),
                    bytes(levels),
                ),
            ];
        }
    } else {
        let level = if flow { "Flow" } else { "Elevation" };
        for (name, values) in [
            ("Stations", stations),
            (level, levels),
            ("Manning's n", coefficients),
        ] {
            let count = values.len() as i32;
            g.integer_pairs(
                &format!("{XS}/Vertical Variation {name} Info"),
                &[[0, count], [0, count]],
            );
            g.dataset(
                &format!("{XS}/Vertical Variation {name} Values"),
                dtype.clone(),
                vec![count as u64],
                bytes(values),
                vec![0; 4],
            );
        }
    }
    g
}

#[test]
fn vertical_roughness_reads_named_datasets_and_flat_fallbacks() {
    for (mode, native, flow) in [
        ("Mann n by Elev", true, false),
        ("Mann n by Flow", true, true),
        ("vERTICAL variation by elevation", false, false),
        ("vERTICAL variation by flow", false, true),
    ] {
        for (start, mismatch) in [(0., false), (1., true)] {
            let (code, report, bundle) = run_all(vertical_reach(
                mode,
                native,
                flow,
                &[start, 20., 60.],
                &[2., 5.],
                &[0.04; 6],
            ));
            assert_eq!(code, Some(3), "{report}");
            assert!(!bundle);
            let msg = report.to_string();
            assert!(msg.contains("Manning's n friction mode"), "{msg}");
            assert!(!msg.contains("missing vertical-variation"), "{msg}");
            assert!(
                !msg.contains("missing or mismatched vertical-variation"),
                "{msg}"
            );
            assert_eq!(
                msg.contains("vertical-variation table must start"),
                mismatch,
                "{msg}"
            );
        }
    }
}

#[test]
fn vertical_roughness_reports_blank_cells_in_complete_tables() {
    for (mode, native, flow) in [
        ("Mann n by Elev", true, false),
        ("Mann n by Flow", true, true),
        ("Vertical Variation by Elevation", false, false),
        ("Vertical Variation by Flow", false, true),
    ] {
        let missing_level = if flow {
            "missing vertical-variation flow table"
        } else {
            "missing vertical-variation elevation table"
        };
        let missing_station = "missing vertical-variation station table";
        let missing_coefficient = "missing or mismatched vertical-variation Manning's n table";
        for blank in [f32::MAX, f32::NAN, f32::INFINITY] {
            for (stations, levels, coefficients, expected) in [
                ([0., 20., 60.], [2., blank], [0.04; 6], missing_level),
                ([0., blank, 60.], [2., 5.], [0.04; 6], missing_station),
                ([blank, 20., 60.], [2., 5.], [0.04; 6], missing_station),
                (
                    [0., 20., 60.],
                    [2., 5.],
                    [0.04, 0.04, 0.04, 0.04, 0.04, blank],
                    missing_coefficient,
                ),
            ] {
                let (code, report, bundle) = run_all(vertical_reach(
                    mode,
                    native,
                    flow,
                    &stations,
                    &levels,
                    &coefficients,
                ));
                assert_eq!(code, Some(3), "{report}");
                assert!(!bundle);
                let msg = report.to_string();
                for reason in [missing_level, missing_station, missing_coefficient] {
                    assert_eq!(msg.contains(reason), reason == expected, "{msg}");
                }
                assert!(
                    !msg.contains("vertical-variation table must start"),
                    "{msg}"
                );
            }
        }
    }
}

#[test]
fn plan_context_reports_only_flow_axis_vertical_roughness_under_unsteady_flow() {
    for (mode, native, flow) in [
        ("Mann n by Flow", true, true),
        ("Mann n by Elev", true, false),
        ("Vertical Variation by Flow", false, true),
        ("Vertical Variation by Elevation", false, false),
    ] {
        let geometry =
            || vertical_reach(mode, native, flow, &[0., 20., 60.], &[2., 5.], &[0.04; 6]);
        assert!(plan_case_refusals(geometry(), "Flow File=f01\n").is_empty());
        let expected = if flow {
            &["vertical-variation Manning's n under an unsteady plan"][..]
        } else {
            &[]
        };
        assert_eq!(plan_case_refusals(geometry(), "Flow File=u01\n"), expected);
    }
    assert!(
        plan_case_refusals(
            two_section_reach([20., 40.], &[[0., 0.04]]),
            "Flow File=u01\n"
        )
        .is_empty()
    );
}

#[test]
fn plan_encroachment_reports_bad_cards_and_unresolved_targets() {
    let guard = "Unsteady Encroachments need native 1D preprocessing";
    let check = |river, reach, section| {
        plan_case_refusals(
            two_section_reach([20., 40.], &[[0., 0.04]]),
            &format!(
                "Flow File=u01\nUnsteady Encroach River={river}\nUnsteady Encroach Reach={reach}\nUnsteady Encroach RS={section}\n"
            ),
        )
    };
    assert_eq!(check("Synthetic", "Reach", "3.0*,10,50,1"), [guard]);
    assert_eq!(
        check("Missing", "Reach", "3,10,50,1"),
        [guard, "unsteady encroachment river could not be resolved"]
    );
    assert_eq!(
        check("Synthetic", "Missing", "3,10,50,1"),
        [guard, "unsteady encroachment reach could not be resolved"]
    );
    assert_eq!(
        check("Synthetic", "Reach", "4,10,50,1"),
        [
            guard,
            "unsteady encroachment section station could not be resolved"
        ]
    );
    for card in ["3", "3,bad,50,1", "3,10,50", "3,10,50,"] {
        assert_eq!(
            check("Synthetic", "Reach", card),
            [
                guard,
                "malformed or incomplete unsteady encroachment section card"
            ]
        );
    }
    for card in [
        "3,,50,1",
        "3,10,,1",
        "3,30,30,1",
        "3,50,10,1",
        "3,NaN,50,1",
        "3,10,inf,1",
    ] {
        assert_eq!(
            check("Synthetic", "Reach", card),
            [guard, "invalid fixed unsteady encroachment limits"]
        );
    }
    assert_eq!(check("Synthetic", "Reach", "3,10,50,5"), [guard]);
    for card in [
        "Unsteady Encroach Base Plan File= \n",
        "Unsteady Encroach RS= \n",
        "Unsteady Encroach Base Plan File= \nUnsteady Encroach RS= \n",
    ] {
        assert!(plan_case_refusals(two_section_reach([20., 40.], &[[0., 0.04]]), card).is_empty());
    }
}

#[test]
fn saved_encroachment_requires_1d_sections_and_is_refused_by_presence() {
    let guard = "Unsteady Encroachments need native 1D preprocessing";
    let plan = "Unsteady Encroach Base Plan File=p02\n";
    assert!(plan_case_refusals(Synthetic::default(), plan).is_empty());
    let mut empty = Synthetic::default();
    empty.compound(&format!("{XS}/Attributes"), &[("RS", Int(&[]))]);
    assert!(plan_case_refusals(empty, plan).is_empty());
    let existing = || two_section_reach([20., 40.], &[[0., 0.04]]);
    assert_eq!(plan_case_refusals(existing(), plan), [guard]);
    assert!(plan_case_refusals(existing(), "").is_empty());
    for rows in [&[][..], &[[f32::MAX; 2]; 2], &[[10., 50.], [f32::MAX; 2]]] {
        let mut g = existing();
        g.float_pairs(&format!("{XS}/Encroachment_L_R"), rows);
        assert_eq!(plan_case_refusals(g, ""), [guard]);
    }
}

#[test]
fn census_ungaged_plan_and_saved_routing_hints_require_matching_gages() {
    let geometry = || two_section_reach([20., 40.], &[[0., 0.04]]);
    const GUARD: &str = "Ungaged Area Lateral Inflow needs native 1D preprocessing";
    assert!(plan_case_refusals(geometry(), "").is_empty());
    for text in [
        "Ungaged Area Lateral Inflow=Synthetic,Reach,3\n",
        "Ungaged Area Lateral Inflow=Synthetic,Reach,3\nUngaged Area Gage Location=A,Synthetic,Reach,9\n",
        "Ungaged Area Lateral Inflow=Synthetic,Reach,3\nUngaged Area Gage Location=A,Synthetic,Reach,\n",
    ] {
        assert_eq!(plan_case_refusals(geometry(), text), [GUARD]);
    }
    let mut g = geometry();
    g.dataset(
        "Geometry/GeomPreprocess/IBC_CON/CIBCTYP",
        H5Type::Str { len: 2 },
        vec![1],
        b"UF".to_vec(),
        vec![0; 2],
    );
    assert_eq!(plan_case_refusals(g, ""), [GUARD]);
}

#[test]
fn census_physical_breach_requires_shared_headwater_storage() {
    let plan =
        "Breach Loc=,,,True,Storage\nBreach Method=1\nSimplified Physical Breach Downcutting=11\n";
    let ordinary = || two_section_reach([20., 40.], &[[0., 0.04]]);
    let reason =
        "Simplified Physical Breach at a storage-area connection needs native 1D preprocessing";
    assert_eq!(plan_case_refusals(ordinary(), plan), [reason]);
    assert!(
        plan_case_refusals(ordinary(), &format!("{plan}Disregard all Breaches=-1\n")).is_empty()
    );
}

#[test]
fn census_metric_cross_sections_keep_the_units_refusal() {
    use ras_commander_fast_preprocess_hdf::GeometryHdf;
    use ras_commander_fast_preprocess_xs::read_geometry;

    let temp = tempfile::tempdir().unwrap();
    let input = temp.path().join("Synthetic.g01.hdf");
    two_section_reach([20., 40.], &[[0., 0.04]]).write(&input);
    let hdf = GeometryHdf::open(&input).unwrap();
    assert!(read_geometry(&hdf).unwrap().unsupported.is_empty());
    drop(hdf);

    let mut g = two_section_reach([6.096, 12.192], &[[0., 0.04]]);
    g.units = Some("SI");
    let ground = [
        [0., 9.144],
        [6.096, 3.048],
        [12.192, 3.048],
        [18.288, 9.144],
    ];
    let stations = format!("{XS}/Station Elevation Values");
    g.datasets.retain(|d| d.name != stations);
    g.float_pairs(&stations, &[ground, ground].concat());
    g.write(&input);
    let hdf = GeometryHdf::open(&input).unwrap();
    assert!(
        read_geometry(&hdf)
            .unwrap()
            .unsupported
            .contains(&"units other than US Customary")
    );
}

#[test]
fn census_combined_blocks_fail_after_authored_checks_and_write_no_bundle() {
    let make = |ineffective| {
        let mut g = two_section_reach([20., 40.], &[[0., 0.04]]);
        g.integer_pairs(&format!("{XS}/Obstruction Info"), &[[0, 1], [0, 0]]);
        g.compound(
            &format!("{XS}/Obstruction Blocks"),
            &[
                ("Left Sta", Float(&[22.])),
                ("Right Sta", Float(&[24.])),
                ("Elevation", Float(&[12.])),
            ],
        );
        if ineffective {
            g.integer_pairs(&format!("{XS}/Ineffective Info"), &[[0, 1], [0, 0]]);
            g.compound(
                &format!("{XS}/Ineffective Blocks"),
                &[
                    ("Left Sta", Float(&[48.])),
                    ("Right Sta", Float(&[60.])),
                    ("Elevation", Float(&[15.])),
                    ("Permanent", Int(&[0])),
                ],
            );
        }
        g
    };
    let (code, report, bundle) = run_all(make(false));
    assert_eq!(code, Some(0), "{report}");
    assert!(bundle);
    let (code, report, bundle) = run_all(make(true));
    assert_eq!(code, Some(3), "{report}");
    assert!(!bundle);
    assert!(
        report
            .to_string()
            .contains("blocked obstructions combined with other flow limits"),
        "{report}"
    );
}
