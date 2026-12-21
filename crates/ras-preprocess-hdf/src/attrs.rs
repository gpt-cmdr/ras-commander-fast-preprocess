//! HDF5 attribute values and stored compound records, decoded without type promotion.
//!
//! Every number keeps its stored width (`f32` stays `f32`), so parity code can compare the exact
//! IEEE-754 bits HEC-RAS wrote.

use std::collections::BTreeMap;

use hdf5_reader::{Attribute, ByteOrder, Datatype, StringPadding, StringSize};
use serde::Serialize;

/// One decoded attribute (or compound field) value.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(untagged)]
pub enum AttrValue {
    I64(i64),
    U64(u64),
    F32(f32),
    F64(f64),
    Text(String),
    I64s(Vec<i64>),
    U64s(Vec<u64>),
    F32s(Vec<f32>),
    F64s(Vec<f64>),
    Texts(Vec<String>),
    /// A datatype this reader does not decode, described by its HDF5 class.
    Unsupported(String),
}

impl AttrValue {
    /// The value as `f32` when it is stored as a scalar `f32`.
    pub fn as_f32(&self) -> Option<f32> {
        match self {
            Self::F32(v) => Some(*v),
            Self::F32s(v) if v.len() == 1 => Some(v[0]),
            _ => None,
        }
    }

    /// The value as `f64` when it is stored as a scalar `f64` (an `f32` widens exactly).
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Self::F64(v) => Some(*v),
            Self::F32(v) => Some(f64::from(*v)),
            _ => None,
        }
    }

    /// The value as an integer when it is a stored integer scalar.
    pub fn as_i64(&self) -> Option<i64> {
        match self {
            Self::I64(v) => Some(*v),
            Self::U64(v) => i64::try_from(*v).ok(),
            _ => None,
        }
    }

    /// HEC-RAS stores flags as `u8` 0/1.
    pub fn as_bool(&self) -> Option<bool> {
        self.as_i64().map(|v| v != 0)
    }

    pub fn as_str(&self) -> Option<&str> {
        match self {
            Self::Text(s) => Some(s),
            Self::Texts(v) if v.len() == 1 => Some(&v[0]),
            _ => None,
        }
    }

    pub fn as_texts(&self) -> Option<Vec<String>> {
        match self {
            Self::Texts(v) => Some(v.clone()),
            Self::Text(s) => Some(vec![s.clone()]),
            _ => None,
        }
    }

    pub fn as_f64s(&self) -> Option<Vec<f64>> {
        match self {
            Self::F64s(v) => Some(v.clone()),
            Self::F32s(v) => Some(v.iter().map(|x| f64::from(*x)).collect()),
            _ => None,
        }
    }

    /// Unsigned byte arrays (HEC-RAS hashes).
    pub fn as_bytes(&self) -> Option<Vec<u8>> {
        match self {
            Self::U64s(v) => v.iter().map(|x| u8::try_from(*x).ok()).collect(),
            _ => None,
        }
    }
}

/// Decode every attribute of an object into a name-sorted map.
pub fn decode_attributes(attrs: &[Attribute]) -> BTreeMap<String, AttrValue> {
    attrs
        .iter()
        .map(|a| (a.name.clone(), decode_attribute(a)))
        .collect()
}

/// Decode one attribute. Scalars (shape `[]`) give scalar variants, others array variants.
pub fn decode_attribute(attr: &Attribute) -> AttrValue {
    let scalar = attr.shape.is_empty();
    match &attr.datatype {
        Datatype::String { .. } | Datatype::VarLen { .. } => match attr.read_strings() {
            Ok(mut v) if scalar && v.len() == 1 => AttrValue::Text(v.remove(0)),
            Ok(v) => AttrValue::Texts(v),
            Err(_) => attr
                .read_string()
                .map(AttrValue::Text)
                .unwrap_or_else(|e| AttrValue::Unsupported(format!("string: {e}"))),
        },
        dtype @ (Datatype::FixedPoint { .. } | Datatype::FloatingPoint { .. }) => {
            match decode_numeric_array(&attr.raw_data, dtype) {
                Some(values) => collapse(values, scalar),
                None => AttrValue::Unsupported(dtype_name(dtype)),
            }
        }
        other => AttrValue::Unsupported(dtype_name(other)),
    }
}

/// Decode numeric elements packed back to back in `raw`.
fn decode_numeric_array(raw: &[u8], dtype: &Datatype) -> Option<AttrValue> {
    let size = element_size(dtype)?;
    if size == 0 || !raw.len().is_multiple_of(size) {
        return None;
    }
    let mut out: Option<AttrValue> = None;
    for chunk in raw.chunks_exact(size) {
        let v = decode_scalar(chunk, dtype)?;
        out = Some(match (out, v) {
            (None, AttrValue::I64(x)) => AttrValue::I64s(vec![x]),
            (None, AttrValue::U64(x)) => AttrValue::U64s(vec![x]),
            (None, AttrValue::F32(x)) => AttrValue::F32s(vec![x]),
            (None, AttrValue::F64(x)) => AttrValue::F64s(vec![x]),
            (Some(AttrValue::I64s(mut a)), AttrValue::I64(x)) => {
                a.push(x);
                AttrValue::I64s(a)
            }
            (Some(AttrValue::U64s(mut a)), AttrValue::U64(x)) => {
                a.push(x);
                AttrValue::U64s(a)
            }
            (Some(AttrValue::F32s(mut a)), AttrValue::F32(x)) => {
                a.push(x);
                AttrValue::F32s(a)
            }
            (Some(AttrValue::F64s(mut a)), AttrValue::F64(x)) => {
                a.push(x);
                AttrValue::F64s(a)
            }
            _ => return None,
        });
    }
    out.or(Some(match dtype {
        Datatype::FloatingPoint { size: 4, .. } => AttrValue::F32s(Vec::new()),
        Datatype::FloatingPoint { .. } => AttrValue::F64s(Vec::new()),
        Datatype::FixedPoint { signed: true, .. } => AttrValue::I64s(Vec::new()),
        _ => AttrValue::U64s(Vec::new()),
    }))
}

fn collapse(values: AttrValue, scalar: bool) -> AttrValue {
    if !scalar {
        return values;
    }
    match values {
        AttrValue::I64s(v) if v.len() == 1 => AttrValue::I64(v[0]),
        AttrValue::U64s(v) if v.len() == 1 => AttrValue::U64(v[0]),
        AttrValue::F32s(v) if v.len() == 1 => AttrValue::F32(v[0]),
        AttrValue::F64s(v) if v.len() == 1 => AttrValue::F64(v[0]),
        other => other,
    }
}

fn element_size(dtype: &Datatype) -> Option<usize> {
    match dtype {
        Datatype::FixedPoint { size, .. } | Datatype::FloatingPoint { size, .. } => {
            Some(usize::from(*size))
        }
        Datatype::String {
            size: StringSize::Fixed(n),
            ..
        } => usize::try_from(*n).ok(),
        Datatype::Compound { size, .. } => usize::try_from(*size).ok(),
        _ => None,
    }
}

fn ordered<const N: usize>(bytes: &[u8], order: ByteOrder) -> Option<[u8; N]> {
    let mut a: [u8; N] = bytes.get(..N)?.try_into().ok()?;
    if matches!(order, ByteOrder::BigEndian) {
        a.reverse();
    }
    Some(a)
}

/// Decode one numeric or fixed-length string element.
pub(crate) fn decode_scalar(bytes: &[u8], dtype: &Datatype) -> Option<AttrValue> {
    Some(match dtype {
        Datatype::FloatingPoint {
            size: 4,
            byte_order,
        } => AttrValue::F32(f32::from_le_bytes(ordered::<4>(bytes, *byte_order)?)),
        Datatype::FloatingPoint {
            size: 8,
            byte_order,
        } => AttrValue::F64(f64::from_le_bytes(ordered::<8>(bytes, *byte_order)?)),
        Datatype::FixedPoint {
            size,
            signed,
            byte_order,
        } => {
            let n = usize::from(*size);
            if !(1..=8).contains(&n) || bytes.len() < n {
                return None;
            }
            let mut le = bytes[..n].to_vec();
            if matches!(byte_order, ByteOrder::BigEndian) {
                le.reverse();
            }
            let negative = *signed && le[n - 1] & 0x80 != 0;
            let mut buf = if negative { [0xffu8; 8] } else { [0u8; 8] };
            buf[..n].copy_from_slice(&le);
            if *signed {
                AttrValue::I64(i64::from_le_bytes(buf))
            } else {
                AttrValue::U64(u64::from_le_bytes(buf))
            }
        }
        Datatype::String {
            size: StringSize::Fixed(n),
            padding,
            ..
        } => {
            let n = usize::try_from(*n).ok()?;
            let raw = bytes.get(..n)?;
            let end = match padding {
                StringPadding::NullTerminate | StringPadding::NullPad => {
                    raw.iter().position(|b| *b == 0).unwrap_or(n)
                }
                StringPadding::SpacePad => n,
            };
            let text = String::from_utf8_lossy(&raw[..end]);
            AttrValue::Text(match padding {
                StringPadding::SpacePad => text.trim_end_matches(' ').to_string(),
                _ => text.into_owned(),
            })
        }
        _ => return None,
    })
}

/// A compact numpy-like name for a datatype (`<f4`, `<i4`, `|u1`, `|S16`, `compound(17)`).
pub fn dtype_name(dtype: &Datatype) -> String {
    let order = |o: &ByteOrder| match o {
        ByteOrder::LittleEndian => '<',
        ByteOrder::BigEndian => '>',
    };
    match dtype {
        Datatype::FixedPoint {
            size,
            signed,
            byte_order,
        } => {
            let o = if *size == 1 { '|' } else { order(byte_order) };
            format!("{o}{}{size}", if *signed { 'i' } else { 'u' })
        }
        Datatype::FloatingPoint { size, byte_order } => format!("{}f{size}", order(byte_order)),
        Datatype::String {
            size: StringSize::Fixed(n),
            ..
        } => format!("|S{n}"),
        Datatype::String { .. } => "vlen-str".into(),
        Datatype::Compound { fields, .. } => {
            let parts: Vec<String> = fields
                .iter()
                .map(|f| format!("{}:{}", f.name, dtype_name(&f.datatype)))
                .collect();
            format!("compound[{}]", parts.join(", "))
        }
        Datatype::Array { base, dims } => format!("array{dims:?}<{}>", dtype_name(base)),
        Datatype::Enum { base, .. } => format!("enum<{}>", dtype_name(base)),
        Datatype::VarLen { base, .. } => format!("vlen<{}>", dtype_name(base)),
        Datatype::Opaque { size, .. } => format!("opaque{size}"),
        Datatype::Reference { .. } => "reference".into(),
        Datatype::Bitfield { size, .. } => format!("bitfield{size}"),
    }
}

/// Decode the records of a compound dataset from its raw (file byte order) bytes.
pub fn decode_compound_records(
    raw: &[u8],
    dtype: &Datatype,
) -> Option<Vec<BTreeMap<String, AttrValue>>> {
    let Datatype::Compound { size, fields } = dtype else {
        return None;
    };
    let size = usize::try_from(*size).ok()?;
    if size == 0 || !raw.len().is_multiple_of(size) {
        return None;
    }
    let mut records = Vec::with_capacity(raw.len() / size);
    for rec in raw.chunks_exact(size) {
        let mut map = BTreeMap::new();
        for field in fields {
            let off = usize::try_from(field.byte_offset).ok()?;
            let value = rec
                .get(off..)
                .and_then(|b| decode_scalar(b, &field.datatype))
                .unwrap_or_else(|| AttrValue::Unsupported(dtype_name(&field.datatype)));
            map.insert(field.name.clone(), value);
        }
        records.push(map);
    }
    Some(records)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_fixed_point_sign_extends() {
        let dt = Datatype::FixedPoint {
            size: 4,
            signed: true,
            byte_order: ByteOrder::LittleEndian,
        };
        assert_eq!(
            decode_scalar(&(-7i32).to_le_bytes(), &dt),
            Some(AttrValue::I64(-7))
        );
    }

    #[test]
    fn f32_keeps_bits() {
        let dt = Datatype::FloatingPoint {
            size: 4,
            byte_order: ByteOrder::LittleEndian,
        };
        let v = decode_scalar(&0.01f32.to_le_bytes(), &dt).unwrap();
        assert_eq!(v.as_f32().unwrap().to_bits(), 0.01f32.to_bits());
    }

    #[test]
    fn null_padded_string_trims() {
        let dt = Datatype::String {
            size: StringSize::Fixed(8),
            encoding: hdf5_reader::StringEncoding::Ascii,
            padding: StringPadding::NullPad,
        };
        assert_eq!(
            decode_scalar(b"abc\0\0\0\0\0", &dt),
            Some(AttrValue::Text("abc".into()))
        );
    }
}

#[cfg(test)]
mod fixed_field_padding_tests {
    use super::*;

    #[test]
    fn fixed_string_padding_and_decoded_trailing_space_are_distinct() {
        let decode = |bytes: &[u8], padding| {
            decode_scalar(
                bytes,
                &Datatype::String {
                    size: StringSize::Fixed(8),
                    encoding: hdf5_reader::StringEncoding::Ascii,
                    padding,
                },
            )
            .unwrap()
        };
        assert_eq!(
            decode(b"Forest  ", StringPadding::SpacePad).as_str(),
            Some("Forest")
        );
        assert_eq!(
            decode(b"Forest \0", StringPadding::NullPad).as_str(),
            Some("Forest ")
        );
    }
}
