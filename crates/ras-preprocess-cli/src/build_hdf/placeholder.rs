//! Serialize the generated two-section solver network and its metadata.

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_stage4::h5write::{
    AsciiPadding, Attr, Dataset, Field, File, H5Type, Storage, Values,
};
use ras_commander_fast_preprocess_xs::{
    self as xs, FLOW_DISTRIBUTION, GEOM_PREPROCESS, PROPERTY_TABLES, XSEC_PROPERTIES,
};

const I32: H5Type = H5Type::Int {
    size: 4,
    signed: true,
};
const F32: H5Type = H5Type::Float { size: 4 };

pub(super) fn append(
    file: &mut File,
    names: &[String],
    connections: &[ras_commander_fast_preprocess_hdf::authored_geometry::Connection],
    metric: bool,
) -> Result<()> {
    let (length, area, flow, velocity, shear) = if metric {
        ("m", "m^2", "m^3/s", "1/m^2", "N*s^2/m^8")
    } else {
        ("ft", "ft^2", "cfs", "1/ft^2", "lbf*s^2/ft^8")
    };
    let mut tables = xs::pure_2d_tables(metric)?
        .datasets
        .into_iter()
        .map(|table| {
            let key = table.path.rsplit('/').next().unwrap_or_default();
            let attrs = match key {
                "Cell Info" => vec![space_strings(
                    "Column=",
                    32,
                    &[2],
                    &["Starting Index", "Count"],
                )],
                "XSEC Info" => vec![space_strings(
                    "Column=",
                    32,
                    &[3],
                    &["Starting Index", "Count", "DS Cell"],
                )],
                "Cell Value" => vec![space_strings(
                    "Variables",
                    32,
                    &[3, 2],
                    &["Elevation", length, "Volume", area, "Area", area],
                )],
                "XSEC Value" => vec![space_strings(
                    "Variables",
                    32,
                    &[23, 2],
                    &[
                        "Elevation",
                        length,
                        "Area LOB",
                        area,
                        "Area Chan",
                        area,
                        "Area ROB",
                        area,
                        "Area Ineff LOB",
                        area,
                        "Area Ineff Chan",
                        area,
                        "Area Ineff ROB",
                        area,
                        "Conv LOB",
                        flow,
                        "Conv Chan",
                        flow,
                        "Conv ROB",
                        flow,
                        "WP LOB",
                        length,
                        "WP Chan",
                        length,
                        "WP ROB",
                        length,
                        "Mann N LOB",
                        "",
                        "Mann N Chan",
                        "",
                        "Mann N ROB",
                        "",
                        "Top Width",
                        length,
                        "Top Width LOB",
                        length,
                        "Top Width Chan",
                        length,
                        "Top Width ROB",
                        length,
                        "Alpha",
                        "",
                        "Storage Area",
                        area,
                        "Beta",
                        "",
                    ],
                )],
                "Flow Normalized Shear Factor" => vec![
                    space_text("Fraction Shear", "Multiply by Total Q^2 for Shear"),
                    space_text("Units", shear),
                ],
                "Flow Normalized Velocity Factor" => vec![
                    space_text("Fraction Velocity", "Multiply by Total Q for Velocity"),
                    space_text("Units", velocity),
                ],
                "Stations" => vec![space_text(
                    "Flow Distribution Stations",
                    "Flow Distribution station for XSEC",
                )],
                "Water Surface" => vec![
                    space_text("Column 1", "Water Surface Elevation"),
                    space_text("Column 2", "Starting WSEL station for XSEC"),
                    space_text("Column 3", "Ending WSEL station for XSEC"),
                ],
                _ => vec![],
            };
            let dtype = match &table.values {
                xs::Values::I32(_) => I32,
                xs::Values::F32(_) => F32,
            };
            let mut dataset = raw(
                table.path,
                dtype,
                table.shape.iter().map(|&n| n as u64).collect(),
                table.values.le_bytes(),
            );
            dataset.attrs = attrs;
            dataset
        })
        .collect::<Vec<_>>();
    file.datasets.extend(tables.iter().filter_map(|t| {
        let suffix = t.name.strip_prefix(PROPERTY_TABLES)?;
        let mut alias = t.clone();
        alias.name = format!("{GEOM_PREPROCESS}/Property Tables{suffix}");
        Some(alias)
    }));
    file.datasets.append(&mut tables);
    let n = names.len() + connections.len() + 2;
    let internal = connections.first().filter(|c| c.upstream != c.downstream);
    let weir_count = i32::from(internal.is_some());
    file.group_attrs.extend([
        group_attr("IBC_CON", &[("MSP", weir_count), ("NIBC", weir_count)]),
        group_attr("NODE2ICS", &[("NUM", i32::try_from(n)?)]),
        group_attr("Reach Connections", &[("NRCH", 1), ("NROW", 4)]),
        group_attr("Skyline", &[("NROW", 4)]),
        (XSEC_PROPERTIES.to_string(), vec![i32_attr("ICS", 2)]),
    ]);
    let mut node_to_xs = vec![0; n];
    node_to_xs[n - 2..].copy_from_slice(&[1, 2]);
    let mut xs_to_node = vec![0; n];
    xs_to_node[..2].copy_from_slice(&[i32::try_from(n - 1)?, i32::try_from(n)?]);
    let mut node_to_ibc = vec![0; n];
    if let Some(connection) = internal {
        node_to_ibc[names.len()] = 1;
        let position = |name: &str| -> Result<i32> {
            let index = names
                .iter()
                .position(|value| name == value)
                .context("invalid connector area")?;
            Ok(i32::try_from(index + 1)?)
        };
        for (key, value) in [
            ("I1IBC", 1),
            ("IBCIX", 1),
            ("IBCTYP", 3),
            ("N1IBC", -position(&connection.upstream)?),
            ("N2IBC", 0),
            ("NLSCON", -position(&connection.downstream)?),
            ("snet_hc_pt", 0),
            ("snet_node_pt", i32::try_from(names.len() + 1)?),
            ("snet_node_type", 6),
            ("snet_type_pt", 1),
        ] {
            put_i32(file, &format!("IBC_CON/{key}"), vec![1], &[value]);
        }
        for (key, value) in [
            ("APART", "SA Connection"),
            ("BPART", connection.name.as_str()),
            ("CIBCTYP", "LA"),
            ("NAME", connection.name.as_str()),
        ] {
            file.datasets.push(raw(
                format!("{GEOM_PREPROCESS}/IBC_CON/{key}"),
                H5Type::FixedAscii {
                    len: value.len() as u32,
                    padding: AsciiPadding::SpacePad,
                },
                vec![1],
                value.as_bytes().to_vec(),
            ));
        }
    }
    for (name, values) in [
        ("ICS2NODE", xs_to_node),
        ("NODE2ICS", node_to_xs),
        ("NODE2IBC", node_to_ibc),
        ("NODE2NRC", vec![0; n]),
    ] {
        put_i32(file, &format!("NODE2ICS/{name}"), vec![n as u64], &values);
    }
    let node_fields = [
        ("River", 16),
        ("Reach", 16),
        ("Station", 8),
        ("Name", 16),
        ("Type", 16),
    ];
    let mut bytes = Vec::with_capacity(n * 76);
    for name in names {
        node(&mut bytes, &["", "", "", name, "2D Area"], &node_fields, 8)?;
    }
    for connection in connections {
        node(
            &mut bytes,
            &["", "", "", &connection.name, "SA 2D Conn"],
            &node_fields,
            6,
        )?;
    }
    for station in ["100", "0"] {
        node(
            &mut bytes,
            &["Fake River", "Fake Reach", station, "", "Cross Section"],
            &node_fields,
            1,
        )?;
    }
    let mut offset = 0;
    let mut fields = node_fields
        .iter()
        .map(|&(name, len)| {
            let field = Field {
                name: name.to_string(),
                offset,
                dtype: H5Type::FixedAscii {
                    len,
                    padding: AsciiPadding::SpacePad,
                },
            };
            offset += len;
            field
        })
        .collect::<Vec<_>>();
    fields.push(Field {
        name: "Snet Type".to_string(),
        offset,
        dtype: I32,
    });
    file.datasets.push(raw(
        format!("{GEOM_PREPROCESS}/Node Info/Node Attributes"),
        H5Type::Compound { size: 76, fields },
        vec![n as u64],
        bytes,
    ));

    // A single reach with two external sections has no junction or storage
    // equations. These four matrix rows are independent of the 2D mesh sizes.
    for (key, values) in [
        ("ICIDX", &[1, 3, 3][..]),
        ("ICSP", &[3, 4, 0]),
        ("ICSPRW", &[1, 2, 2, 2]),
        ("IDIA", &[1, 3, 7, 13]),
        ("IHIGH", &[0, 1, 2, 3]),
        ("ILEFT", &[0, 1, 2, 1]),
        ("IRIGHT", &[1, 2, 1, 0]),
        ("IROWZ", &[2, 4]),
    ] {
        put_i32(
            file,
            &format!("Skyline/{key}"),
            vec![values.len() as u64],
            values,
        );
    }
    let storage = vec![0; names.len()];
    put_i32(
        file,
        "Skyline/IROWZSA",
        vec![storage.len() as u64],
        &storage,
    );
    put_i32(
        file,
        "Storage Areas/NSAC",
        vec![storage.len() as u64],
        &storage,
    );
    for (key, value) in [
        ("ICSD", 2),
        ("ICSU", 1),
        ("IDSTYP", 0),
        ("IUSTYP", 0),
        ("NNDCON", 0),
        ("NNUCON", 0),
    ] {
        put_i32(file, &format!("Reach Connections/{key}"), vec![1], &[value]);
    }
    for key in ["IRDCON", "IRUCON", "NDCON", "NUCON"] {
        put_i32(
            file,
            &format!("Reach Connections/{key}"),
            vec![1, 5],
            &[0; 5],
        );
    }
    for key in ["QSIGND", "QSIGNU"] {
        file.datasets.push(raw(
            format!("{GEOM_PREPROCESS}/Reach Connections/{key}"),
            F32,
            vec![1, 5],
            vec![0; 20],
        ));
    }
    ensure!(
        file.datasets
            .iter()
            .any(|d| d.name.starts_with(FLOW_DISTRIBUTION)),
        "missing placeholder flow products"
    );
    Ok(())
}

fn node(bytes: &mut Vec<u8>, row: &[&str; 5], fields: &[(&str, u32); 5], kind: i32) -> Result<()> {
    for (&value, &(field, len)) in row.iter().zip(fields) {
        let len = usize::try_from(len)?;
        ensure!(
            value.is_ascii() && value.len() <= len,
            "invalid node {field}: {value:?}"
        );
        bytes.extend(value.as_bytes());
        bytes.resize(bytes.len() + len - value.len(), b' ');
    }
    bytes.extend(kind.to_le_bytes());
    Ok(())
}

fn group_attr(name: &str, attrs: &[(&str, i32)]) -> (String, Vec<Attr>) {
    (
        format!("{GEOM_PREPROCESS}/{name}"),
        attrs.iter().map(|&(n, v)| i32_attr(n, v)).collect(),
    )
}

pub(super) fn i32_attr(name: &str, value: i32) -> Attr {
    Attr {
        name: name.to_string(),
        dtype: I32,
        shape: None,
        values: Values::Bytes(value.to_le_bytes().to_vec()),
    }
}

pub(super) fn raw(name: String, dtype: H5Type, shape: Vec<u64>, data: Vec<u8>) -> Dataset {
    Dataset {
        name,
        dtype,
        shape: Some(shape),
        max_shape: None,
        data,
        fill: vec![],
        storage: Storage::default(),
        attrs: vec![],
    }
}

fn space_text(name: &str, value: &str) -> Attr {
    let mut attr = space_strings(name, value.len() as u32, &[], &[value]);
    attr.shape = None;
    attr
}

fn space_strings(name: &str, width: u32, shape: &[u64], values: &[&str]) -> Attr {
    let mut attr = strings(name, width, shape, values);
    attr.dtype = H5Type::FixedAscii {
        len: width,
        padding: AsciiPadding::SpacePad,
    };
    let Values::Bytes(data) = &mut attr.values else {
        unreachable!()
    };
    for byte in data {
        if *byte == 0 {
            *byte = b' ';
        }
    }
    attr
}

fn put_i32(file: &mut File, path: &str, shape: Vec<u64>, values: &[i32]) {
    file.datasets.push(raw(
        format!("{GEOM_PREPROCESS}/{path}"),
        I32,
        shape,
        values.iter().flat_map(|v| v.to_le_bytes()).collect(),
    ));
}

pub(super) fn strings(name: &str, width: u32, shape: &[u64], values: &[&str]) -> Attr {
    let mut data = Vec::with_capacity(width as usize * values.len());
    for &value in values {
        data.extend(value.as_bytes());
        data.resize(data.len() + width as usize - value.len(), 0);
    }
    Attr {
        name: name.to_string(),
        dtype: H5Type::Str { len: width },
        shape: Some(shape.to_vec()),
        values: Values::Bytes(data),
    }
}
