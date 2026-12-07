use std::path::Path;
use std::process::Command;

use ras_commander_fast_preprocess_stage4::h5write::{Attr, Dataset, File, H5Type, Storage, encode};
use serde_json::{Value, json};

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

    fn write(self, path: &Path) {
        let mut bytes = encode(&File {
            attrs: vec![
                Attr::text("File Type", "HEC-RAS Geometry"),
                Attr::text("File Version", "HEC-RAS 7.0.2 October 2026"),
                Attr::text("Units System", self.units.unwrap_or("US Customary")),
            ],
            datasets: self.datasets,
            group_attrs: vec![(
                "Geometry/2D Flow Areas".into(),
                vec![Attr::text("Note", "empty")],
            )],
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
