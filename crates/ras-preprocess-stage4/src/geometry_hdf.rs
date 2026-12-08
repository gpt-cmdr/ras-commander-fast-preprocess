//! Schema-preserving fresh HDF output for the carrier-free geometry compiler.

use std::io;

use hdf5_reader::{Attribute, ByteOrder, Datatype, StringEncoding, StringPadding, StringSize};
use ras_commander_fast_preprocess_hdf::{FLOW_AREAS_GROUP, mesh_handoff::MeshHdf};

use crate::h5write::{AsciiPadding, Attr, Dataset, File, H5Type, Storage, Values};

/// Import only the already validated mesh-owned groups, datasets and attributes.
pub fn mesh_file(mesh: &MeshHdf, area_names: &[String]) -> io::Result<File> {
    let geometry = mesh.geometry().file();
    let mut file = File::default();
    let paths = std::iter::once(FLOW_AREAS_GROUP.to_string()).chain(
        area_names
            .iter()
            .map(|name| format!("{FLOW_AREAS_GROUP}/{name}")),
    );
    for path in paths {
        let group = geometry.group(&path).map_err(invalid)?;
        let attrs = group.attributes().map_err(invalid)?;
        let attrs = attrs
            .into_iter()
            .map(import_attr)
            .collect::<io::Result<_>>()?;
        file.group_attrs.push((path.clone(), attrs));
        let (_, datasets) = group.member_names().map_err(invalid)?;
        for name in datasets {
            if path == FLOW_AREAS_GROUP && name == "Attributes" {
                continue;
            }
            let src = group.dataset(&name).map_err(invalid)?;
            let attrs = src
                .attributes()
                .into_iter()
                .map(import_attr)
                .collect::<io::Result<_>>()?;
            file.datasets.push(Dataset {
                name: format!("{path}/{name}"),
                dtype: import_type(src.dtype())?,
                shape: Some(src.shape().to_vec()),
                data: src.read_raw_bytes().map_err(invalid)?,
                attrs,
                storage: Storage::default(),
                max_shape: None,
                fill: Vec::new(),
            });
        }
    }
    Ok(file)
}

fn invalid(error: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error.to_string())
}

fn import_attr(attr: Attribute) -> io::Result<Attr> {
    Ok(Attr {
        name: attr.name,
        dtype: import_type(&attr.datatype)?,
        shape: (!attr.shape.is_empty()).then_some(attr.shape),
        values: Values::Bytes(attr.raw_data),
    })
}

fn import_type(dtype: &Datatype) -> io::Result<H5Type> {
    match *dtype {
        Datatype::FixedPoint {
            size,
            signed,
            byte_order: ByteOrder::LittleEndian,
        } => Ok(H5Type::Int { size, signed }),
        Datatype::FloatingPoint {
            size,
            byte_order: ByteOrder::LittleEndian,
            ..
        } => Ok(H5Type::Float { size }),
        Datatype::String {
            size: StringSize::Fixed(len),
            padding,
            encoding: StringEncoding::Ascii,
        } => Ok(H5Type::FixedAscii {
            len,
            padding: match padding {
                StringPadding::NullTerminate => AsciiPadding::NullTerminate,
                StringPadding::NullPad => AsciiPadding::NullPad,
                StringPadding::SpacePad => AsciiPadding::SpacePad,
            },
        }),
        _ => Err(invalid(format!("unsupported mesh datatype {dtype:?}"))),
    }
}
