//! Dataset messages compatible with the HDF5 layout used by HEC-RAS 7.0.2.

use super::{
    Attr, Dataset, MSG_ATTRIBUTE, MSG_DATASPACE, MSG_DATATYPE, MSG_FILL_VALUE, MSG_FILTERS,
    MSG_LAYOUT, Values, dataset_layout,
};

const MSG_OLD_FILL_VALUE: u16 = 4;

fn pad(bytes: &mut Vec<u8>) {
    bytes.resize(bytes.len().next_multiple_of(8), 0);
}

fn dataspace(shape: Option<&[u64]>, maximum: Option<&[u64]>) -> Vec<u8> {
    let mut bytes = vec![
        1,
        shape.map_or(0, |dims| dims.len()) as u8,
        u8::from(maximum.is_some()),
    ];
    bytes.resize(8, 0);
    for dim in shape.into_iter().chain(maximum).flatten() {
        bytes.extend_from_slice(&dim.to_le_bytes());
    }
    bytes
}

fn attribute(attr: &Attr) -> Vec<u8> {
    let mut dtype = Vec::new();
    attr.dtype.encode(&mut dtype, false);
    let space = dataspace(attr.shape.as_deref(), None);
    let mut header = vec![1, 0];
    header.extend_from_slice(&(attr.name.len() as u16 + 1).to_le_bytes());
    header.extend_from_slice(&(dtype.len() as u16).to_le_bytes());
    header.extend_from_slice(&(space.len() as u16).to_le_bytes());
    header.extend_from_slice(attr.name.as_bytes());
    header.push(0);
    pad(&mut header);
    pad(&mut dtype);
    header.extend_from_slice(&dtype);
    header.extend_from_slice(&space);
    if let Values::Bytes(bytes) = &attr.values {
        let length = attr.dtype.size() as usize
            * attr
                .shape
                .as_ref()
                .map_or(1, |s| s.iter().product::<u64>() as usize);
        header.extend_from_slice(bytes);
        header.resize(header.len() + length.saturating_sub(bytes.len()), 0);
    } else {
        unreachable!("geometry attributes must contain inline bytes");
    }
    header
}

fn write_header(messages: Vec<(u16, u8, Vec<u8>)>) -> Vec<u8> {
    let mut out = vec![1, 0];
    out.extend_from_slice(&(messages.len() as u16).to_le_bytes());
    out.extend_from_slice(&1u32.to_le_bytes());
    out.extend_from_slice(&[0; 8]);
    for (kind, flags, mut payload) in messages {
        pad(&mut payload);
        out.extend_from_slice(&kind.to_le_bytes());
        let len = u16::try_from(payload.len()).expect("qualified geometry message exceeds 64 KiB");
        out.extend_from_slice(&len.to_le_bytes());
        out.extend_from_slice(&[flags, 0, 0, 0]);
        out.extend_from_slice(&payload);
    }
    let length = (out.len() - 16) as u32;
    out[8..12].copy_from_slice(&length.to_le_bytes());
    out
}

pub(super) fn dataset_header(dataset: &Dataset, address: u64) -> Vec<u8> {
    let mut dtype = Vec::new();
    dataset.dtype.encode(&mut dtype, true);
    let shape = dataset.shape.as_deref();
    let space = dataspace(shape, dataset.max_shape.as_deref().or(shape));
    let mut messages = vec![
        (MSG_DATASPACE.into(), 0, space),
        (MSG_DATATYPE.into(), 1, dtype),
    ];

    let chunks = dataset.storage.chunks.as_deref();
    let mut fill = vec![2, if chunks.is_some() { 3 } else { 2 }, 2, 1];
    fill.extend_from_slice(&(dataset.fill.len() as u32).to_le_bytes());
    fill.extend_from_slice(&dataset.fill);
    messages.push((MSG_FILL_VALUE.into(), 1, fill));
    if !dataset.fill.is_empty() {
        let mut legacy_fill = (dataset.fill.len() as u32).to_le_bytes().to_vec();
        legacy_fill.extend_from_slice(&dataset.fill);
        messages.push((MSG_OLD_FILL_VALUE, 1, legacy_fill));
    }

    let is_chunked = chunks.is_some();
    if is_chunked && let Some(level) = dataset.storage.deflate {
        let mut filter = vec![1, 1, 0, 0, 0, 0, 0, 0];
        filter.extend_from_slice(&[1, 0, 8, 0, 1, 0, 1, 0]);
        filter.extend_from_slice(b"deflate\0");
        filter.extend_from_slice(&level.to_le_bytes());
        filter.extend_from_slice(&[0; 4]);
        messages.push((MSG_FILTERS.into(), 1, filter));
    }
    messages.push((
        MSG_LAYOUT.into(),
        u8::from(!is_chunked),
        dataset_layout(dataset, address, is_chunked),
    ));
    messages.extend(
        dataset
            .attrs
            .iter()
            .map(|attr| (MSG_ATTRIBUTE.into(), 0, attribute(attr))),
    );
    write_header(messages)
}
