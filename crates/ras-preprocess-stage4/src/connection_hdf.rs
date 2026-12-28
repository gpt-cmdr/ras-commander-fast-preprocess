//! Serialize qualified weir and gated weir connections.
use crate::h5write::{Dataset, Field, File, H5Type};
use crate::scaffold::{dataset, invalid, lines, text_field};
use ras_commander_fast_preprocess_hdf::authored_geometry::{Connection, GateGroup};
use std::io;

const PATH: &str = "Geometry/Structures";
const F32: H5Type = H5Type::Float { size: 4 };
const I32: H5Type = H5Type::Int {
    size: 4,
    signed: true,
};
const U8: H5Type = H5Type::Int {
    size: 1,
    signed: false,
};
const NAN: f32 = f32::from_bits(0xffc0_0000);

pub(crate) enum Value<'a> {
    Text(&'a str, u32),
    Float(f32),
    Int(i32),
    Flag(bool),
}
use Value::{Flag as B, Float as F, Int as I, Text as S};

/// Append a single 2D connection.
pub fn append(file: &mut File, conn: &Connection, snet_id: i32) -> io::Result<()> {
    append_many(file, std::slice::from_ref(conn), snet_id, None)
}

/// Append a single connection from a storage area to a 2D area.
pub fn append_storage_connection(
    file: &mut File,
    conn: &Connection,
    snet_id: i32,
) -> io::Result<()> {
    append_many(
        file,
        std::slice::from_ref(conn),
        snet_id,
        Some(&conn.upstream),
    )
}

/// Append the authored connection rows and their shared packed geometry tables.
pub fn append_many(
    file: &mut File,
    connections: &[Connection],
    first_node: i32,
    storage: Option<&str>,
) -> io::Result<()> {
    if connections
        .iter()
        .filter(|conn| conn.gate.is_some())
        .count()
        > 1
    {
        return Err(invalid("multiple gated connection groups are unqualified"));
    }
    let mut next_profile = 0i32;
    for (index, conn) in connections.iter().enumerate() {
        let id = i32::try_from(index).map_err(invalid)?;
        let node = first_node
            .checked_add(id)
            .ok_or_else(|| invalid("connection node overflow"))?;
        let upstream = if storage == Some(conn.upstream.as_str()) {
            "SA"
        } else {
            "2D"
        };
        let count = i32::try_from(conn.crest.len()).map_err(invalid)?;
        let profile_end = next_profile
            .checked_add(count)
            .ok_or_else(|| invalid("connection profile overflow"))?;
        append_connection(file, conn, id, node, upstream, next_profile, profile_end)?;
        next_profile = profile_end;
    }
    lines(
        file,
        PATH,
        "Centerline",
        connections.iter().map(|c| c.centerline.as_slice()),
    )
}

fn append_rows(file: &mut File, row: Dataset) {
    if let Some(table) = file
        .datasets
        .iter_mut()
        .find(|table| table.name == row.name)
    {
        table.shape.as_mut().unwrap()[0] += row.shape.unwrap()[0];
        table.data.extend(row.data);
    } else {
        file.datasets.push(row);
    }
}

fn append_connection(
    file: &mut File,
    conn: &Connection,
    id: i32,
    snet_id: i32,
    upstream: &str,
    profile_start: i32,
    profile_end: i32,
) -> io::Result<()> {
    let legacy = crate::scaffold::is_legacy_66(file);
    let groupname = if conn.upstream == conn.downstream {
        format!("{}, {}", conn.upstream, conn.name)
    } else {
        format!("{} to {}, {}", conn.upstream, conn.downstream, conn.name)
    };
    let attrs = [
        ("Type", S("Connection", 16)),
        ("Mode", S("Weir/Gate/Culverts", 18)),
        ("River", S("", 16)),
        ("Reach", S("", 16)),
        ("RS", S("", 8)),
        ("Connection", S(&conn.name, 16)),
        ("Groupname", S(&groupname, 45)),
        ("US Type", S(upstream, 16)),
        ("US River", S("", 16)),
        ("US Reach", S("", 16)),
        ("US RS", S("", 8)),
        ("US SA/2D", S(&conn.upstream, 16)),
        ("DS Type", S("2D", 16)),
        ("DS River", S("", 16)),
        ("DS Reach", S("", 16)),
        ("DS RS", S("", 8)),
        ("DS SA/2D", S(&conn.downstream, 16)),
        ("Node Name", S("", 16)),
        ("Description", S(&conn.description, 512)),
        ("Last Edited", S(&conn.edited, 18)),
        ("Upstream Distance", F(NAN)),
        ("Weir Width", F(conn.width)),
        ("Weir Max Submergence", F(0.98)),
        ("Weir Min Elevation", F(NAN)),
        ("Weir Coef", F(conn.coefficient)),
        (
            "Weir Shape",
            S(if conn.ogee { "Ogee" } else { "Broad Crested" }, 16),
        ),
        ("Weir Design EG Head", F(conn.design_head)),
        ("Weir Design Spillway HT", F(conn.design_height)),
        ("Weir US Slope", F(0.0)),
        ("Weir DS Slope", F(0.0)),
        ("Linear Routing Positive Coef", F(conn.linear_positive)),
        ("Linear Routing Negative Coef", F(conn.linear_negative)),
        ("Linear Routing Elevation", F(NAN)),
        ("LW HW Position", I(0)),
        ("LW TW Position", I(0)),
        ("LW HW Distance", F(NAN)),
        ("LW TW Distance", F(NAN)),
        ("LW Span Multiple", B(false)),
        ("Use 2D for Overflow", B(conn.use_2d_for_overflow)),
        ("Use Velocity into 2D", B(false)),
        ("Hagers Weir Coef", F(NAN)),
        ("Hagers Height", F(NAN)),
        ("Hagers Slope", F(NAN)),
        ("Hagers Angle", F(NAN)),
        ("Hagers Radius", F(NAN)),
        ("Use WS for Weir Reference", B(!legacy)),
        ("Pilot Flow", F(NAN)),
        ("Culvert Groups", I(0)),
        ("Culverts Flap Gates", I(0)),
        ("Gate Groups", I(i32::from(conn.gate.is_some()))),
        ("HTAB FF Points", I(50)),
        ("HTAB RC Count", I(50)),
        ("HTAB RC Points", I(20)),
        ("HTAB HW Max", F(NAN)),
        ("HTAB TW Max", F(NAN)),
        ("HTAB Max Flow", F(NAN)),
        ("Cell Spacing Near", F(conn.cell_spacing[0])),
        ("Cell Spacing Far", F(conn.cell_spacing[1])),
        ("Near Repeats", I(conn.near_repeats)),
        ("Protection Radius", B(conn.protection_radius)),
        ("Use Friction in Momentum", B(true)),
        ("Use Weight in Momentum", B(false)),
        ("Use Critical US", B(true)),
        ("Use EG for Pressure Criteria", B(true)),
        ("Ice Option", I(0)),
        ("Weir Skew", F(0.0)),
        ("Pier Skew", F(0.0)),
        ("BR Contraction", F(0.3)),
        ("BR Expansion", F(0.5)),
        (if legacy { "BR Pier K" } else { "BR Opening K" }, F(0.08)),
        (
            if legacy {
                "BR Pier Elev"
            } else {
                "BR Opening Elev"
            },
            F(NAN),
        ),
        (
            if legacy {
                "BR Struct K"
            } else {
                "BR Overtopping K"
            },
            F(0.25),
        ),
        (
            if legacy {
                "BR Struct Elev"
            } else {
                "BR Overtopping Elev"
            },
            F(NAN),
        ),
        ("BR Struct Mann", F(0.016)),
        ("BR US Left Bank", F(NAN)),
        ("BR US Right Bank", F(NAN)),
        ("BR DS Left Bank", F(NAN)),
        ("BR DS Right Bank", F(NAN)),
        ("XS US Left Bank", F(NAN)),
        ("XS US Right Bank", F(NAN)),
        ("XS DS Left Bank", F(NAN)),
        ("XS DS Right Bank", F(NAN)),
        ("US Ineff Left Sta", F(NAN)),
        ("US Ineff Left Elev", F(NAN)),
        ("US Ineff Right Sta", F(NAN)),
        ("US Ineff Right Elev", F(NAN)),
        ("DS Ineff Left Sta", F(NAN)),
        ("DS Ineff Left Elev", F(NAN)),
        ("DS Ineff Right Sta", F(NAN)),
        ("DS Ineff Right Elev", F(NAN)),
        ("Use Override HW Connectivity", B(false)),
        ("Use Override TW Connectivity", B(false)),
        ("Use RC Family", B(conn.use_rc_family)),
        ("Use Override HTabIBCurves", B(false)),
        ("SNN ID", I(snet_id)),
        ("Default Centerline", B(false)),
    ];
    append_rows(file, records(&format!("{PATH}/Attributes"), &[&attrs])?);
    let mut bridge_defaults = vec![
        ("Structure ID", I(id)),
        ("Method", I(0)),
        ("Low Standard Step", B(true)),
        ("Use Momentum", B(false)),
        ("Momentum Cd", F(NAN)),
        ("Use Yarnell", B(false)),
        ("Yarnell K", F(NAN)),
        ("Momentum General", B(false)),
        ("Use WSPro", B(false)),
        ("WSPro El Top L", F(NAN)),
        ("WSPro El Top R", F(NAN)),
        ("WSPro El Toe L", F(NAN)),
        ("WSPro El Toe R", F(NAN)),
        ("WSPro Type", I(1)),
        ("WSPro Slope", F(NAN)),
        ("WSPro Width", F(NAN)),
        ("WSPro Centroid Sta", F(NAN)),
        ("WSPro Wing Wall Type", I(0)),
        ("WSPro Wing Wall Width", F(NAN)),
        ("WSPro Wing Wall Angle", F(NAN)),
        ("WSPro Wing Wall Radius", F(NAN)),
        ("WSPro Guide Banks Type", I(0)),
        ("WSPro Guide Banks Length", F(NAN)),
        ("WSPro Guide Banks Offset", F(NAN)),
        ("WSPro Guide Banks Angle", F(NAN)),
        ("WSPro Piers Continuous", B(true)),
        ("WSPro Sf Geom Mean", B(true)),
        ("WSPro Use Tables", B(true)),
        ("WSPro Use C/E Approach", B(false)),
        ("WSPro Use C/E Guide Banks", B(false)),
        ("WSPro Use C/E US XS", B(false)),
        ("WSPro Use C/E US BR", B(false)),
        ("WSPro Use C/E DS BR", B(false)),
        ("Use High Standard Step", B(true)),
        ("Submerged Inlet Cd", F(NAN)),
        ("Submerged Inlet-Outlet Cd", F(0.8)),
        ("Low Cord Weir Check", F(NAN)),
    ];
    if legacy {
        bridge_defaults.retain(|(key, _)| *key != "Momentum General");
    }
    append_rows(
        file,
        records(
            &format!("{PATH}/Bridge Coefficient Attributes"),
            &[&bridge_defaults],
        )?,
    );
    let count = profile_end - profile_start;
    append_rows(
        file,
        dataset(
            &format!("{PATH}/Profile Data"),
            F32,
            vec![count as u64, 2],
            conn.crest
                .iter()
                .flatten()
                .flat_map(|v| v.to_le_bytes())
                .collect(),
            vec![],
        ),
    );
    let names = [
        "Centerline Profile",
        "US XS Profile",
        "US BR Profile",
        "US BR Weir Profile",
        "US BR Lid Profile",
        "DS XS Profile",
        "DS BR Profile",
        "DS BR Weir Profile",
        "DS BR Lid Profile",
        "US XS Mann",
        "US BR Mann",
        "DS XS Mann",
        "DS BR Mann",
        "RC",
    ];
    let fields: Vec<_> = names
        .into_iter()
        .flat_map(|n| [format!("{n} (Index)"), format!("{n} (Count)")])
        .collect();
    let mut slots = vec![
        ("Centerline Profile (Index)", I(profile_start)),
        ("Centerline Profile (Count)", I(count)),
    ];
    for (i, key) in fields.iter().enumerate().skip(2) {
        slots.push((
            key.as_str(),
            I(if i.is_multiple_of(2) && i < 18 {
                profile_end
            } else {
                0
            }),
        ));
    }
    append_rows(file, records(&format!("{PATH}/Table Info"), &[&slots])?);
    if let Some(gate) = &conn.gate {
        append_gates(file, conn, gate, id)?;
    }
    Ok(())
}

fn append_gates(file: &mut File, conn: &Connection, gate: &GateGroup, id: i32) -> io::Result<()> {
    file.group_attrs.push((
        format!("{PATH}/Gate Groups/Openings"),
        [
            ("Bridge/Culvert Count", 0i32),
            (
                "Connection Count",
                i32::try_from(gate.openings.len()).map_err(invalid)?,
            ),
            ("Inline Structure Count", 0),
            ("Lateral Structure Count", 0),
        ]
        .into_iter()
        .map(|(key, value)| crate::h5write::Attr {
            name: key.to_string(),
            dtype: I32,
            shape: None,
            values: crate::h5write::Values::Bytes(value.to_le_bytes().to_vec()),
        })
        .collect(),
    ));
    append_gate_records(file, gate, id)?;
    let path_len: f64 = conn
        .centerline
        .windows(2)
        .map(|p| {
            let (dx, dy) = (p[1][0] - p[0][0], p[1][1] - p[0][1]);
            (dx * dx + dy * dy).sqrt()
        })
        .sum();
    let crest_len = conn.crest.last().unwrap()[0] - conn.crest[0][0];
    if crest_len <= 0.0 {
        return Err(invalid("gate opening has no crest length"));
    }
    // The native station scale is rounded once, after dividing the double length.
    let scale = (path_len / f64::from(crest_len)) as f32;
    let opening_lines = gate
        .openings
        .iter()
        .map(|(_, station)| {
            opening_line(
                &conn.centerline,
                (*station - conn.crest[0][0]) * scale,
                conn.width * scale,
            )
        })
        .collect::<io::Result<Vec<_>>>()?;
    lines(
        file,
        &format!("{PATH}/Gate Groups/Openings"),
        "Centerline",
        opening_lines.iter().map(<[_; 2]>::as_slice),
    )
}

pub(crate) fn append_gate_records(file: &mut File, gate: &GateGroup, id: i32) -> io::Result<()> {
    let mut gate_data = vec![
        ("Structure ID", I(id)),
        ("Name", S(&gate.name, 12)),
        ("Width", F(gate.width)),
        ("Height", F(gate.height)),
        ("Invert", F(gate.invert)),
        ("Method", I(0)),
        ("Use Momentum", B(false)),
        ("Sluice Coef", F(gate.sluice)),
        ("Radial Coef", F(gate.radial)),
        ("Trunion Exponent", F(gate.trunnion_exponent)),
        ("Open Exponent", F(gate.open_exponent)),
        ("Head Exponent", F(gate.head_exponent)),
        ("Trunion Height", F(0.0)),
        ("Orifice Coef", F(gate.orifice)),
        ("Head Reference", I(0)),
        ("Spillway Shape", S("Broad Crested", 16)),
        ("Weir Coef", F(gate.weir_coefficient)),
        ("Design Head", F(NAN)),
        ("Design Height", F(NAN)),
        ("Use Rehbok", B(false)),
        ("Use Kindsvater Carter", B(false)),
        ("Kindsvater Carter Method", I(0)),
        ("User Curve Set", S("", 64)),
        (
            "Openings",
            I(i32::try_from(gate.openings.len()).map_err(invalid)?),
        ),
    ];
    if crate::scaffold::is_legacy_66(file) {
        gate_data.retain(|(key, _)| *key != "Use Momentum");
    }
    file.datasets.push(records(
        &format!("{PATH}/Gate Groups/Attributes"),
        &[&gate_data],
    )?);
    let values = gate
        .openings
        .iter()
        .map(|(name, station)| {
            [
                ("Structure ID", I(id)),
                ("Gate Group ID", I(0)),
                ("Name", S(name, 32)),
                ("Station", F(*station)),
                ("Default Centerline", B(true)),
            ]
        })
        .collect::<Vec<_>>();
    let values = values.iter().map(<[_; 5]>::as_slice).collect::<Vec<_>>();
    file.datasets.push(records(
        &format!("{PATH}/Gate Groups/Openings/Attributes"),
        &values,
    )?);
    Ok(())
}

pub(crate) fn records(path: &str, rows: &[&[(&str, Value<'_>)]]) -> io::Result<Dataset> {
    let mut fields = Vec::new();
    let mut data = Vec::new();
    let mut size = 0;
    for (row, values) in rows.iter().enumerate() {
        let mut offset = 0;
        for (name, value) in *values {
            let (dtype, width) = match value {
                S(value, len) => {
                    text_field(&mut data, value, *len as usize)?;
                    (H5Type::Str { len: *len }, *len)
                }
                F(value) => {
                    data.extend(value.to_le_bytes());
                    (F32, 4)
                }
                I(value) => {
                    data.extend(value.to_le_bytes());
                    (I32, 4)
                }
                B(value) => {
                    data.push(u8::from(*value));
                    (U8, 1)
                }
            };
            if row == 0 {
                fields.push(Field {
                    name: (*name).to_string(),
                    offset,
                    dtype,
                });
            }
            offset += width;
        }
        size = offset;
    }
    Ok(dataset(
        path,
        H5Type::Compound { size, fields },
        vec![rows.len() as u64],
        data,
        vec![],
    ))
}

fn opening_line(line: &[[f64; 2]], station: f32, width: f32) -> io::Result<[[f64; 2]; 2]> {
    let station = f64::from(station);
    let shift = f64::from(width) / 2.0;
    let [x, y] = point_at_station(line, station)?;
    // The default gate section is perpendicular to the chord spanning the
    // opening's scaled width along the structure centerline.
    let before = point_at_station(line, station - shift)?;
    let after = point_at_station(line, station + shift)?;
    let [dx, dy] = [after[0] - before[0], after[1] - before[1]];
    let length = (dx * dx + dy * dy).sqrt();
    if length <= 0.0 || shift <= 0.0 {
        return Err(invalid("degenerate default gate opening"));
    }
    let [sx, sy] = [-dy / length * shift, dx / length * shift];
    Ok([[x - sx, y - sy], [x + sx, y + sy]])
}

fn point_at_station(line: &[[f64; 2]], station: f64) -> io::Result<[f64; 2]> {
    let mut start = 0.0;
    for segment in line.windows(2) {
        let [x, y] = segment[0];
        let [dx, dy] = [segment[1][0] - x, segment[1][1] - y];
        let length = (dx * dx + dy * dy).sqrt();
        if station <= start + length && length > 0.0 && station >= start {
            let fraction = (station - start) / length;
            return Ok([x + fraction * dx, y + fraction * dy]);
        }
        start += length;
    }
    Err(invalid(
        "gate opening station exceeds connection centerline",
    ))
}
