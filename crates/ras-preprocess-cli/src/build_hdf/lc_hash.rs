//! HEC-RAS 7.0.2's classification completion digest.

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::{landcover::LAND_COVER_GROUP, regions::TextLandCover};
use ras_commander_fast_preprocess_stage4::h5write::File;
use sha2::{Digest, Sha256};

const MISSING_COORDINATE: [u8; 8] = 0xfff8_0000_0000_0000_u64.to_le_bytes();
const MISSING_N: [u8; 4] = 0xffc0_0000_u32.to_le_bytes();

pub(super) fn calibration_hash(
    hdf: &File,
    authored: &TextLandCover,
    classes: &[String],
    use_saved_base: bool,
) -> Result<[u8; 32]> {
    let mut stream = NativeHash::default();
    if !authored.regions.is_empty() {
        append_polygons(&mut stream, hdf, authored.regions.len())?;
    }
    for region in &authored.regions {
        let mut overrides = region
            .table
            .iter()
            .filter(|(key, n)| !key.is_empty() && !n.is_nan())
            .collect::<Vec<_>>();
        overrides.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        ensure!(
            overrides.windows(2).all(|p| p[0].0 != p[1].0),
            "duplicate calibration override class"
        );
        for (name, n) in overrides {
            append_name(&mut stream, name)?;
            stream.append(&n.to_le_bytes());
        }
    }

    let mut base = Vec::with_capacity(classes.len() * 4);
    for name in classes {
        append_name(&mut stream, name)?;
        let value = authored
            .base
            .iter()
            .filter(|_| use_saved_base)
            .find(|(key, _)| key == name)
            .map_or(MISSING_N, |(_, n)| n.to_le_bytes());
        base.extend(value);
    }
    stream.append(&base);
    Ok(stream.finish())
}

fn append_name(stream: &mut NativeHash, value: &str) -> Result<()> {
    ensure!(value.is_ascii(), "non-ASCII calibration class {value:?}");
    stream.append(value.as_bytes());
    Ok(())
}

fn append_polygons(stream: &mut NativeHash, file: &File, count: usize) -> Result<()> {
    let get = |name| {
        file.datasets
            .iter()
            .find(|d| d.name == format!("{LAND_COVER_GROUP}/{name}"))
            .map(|d| d.data.as_slice())
            .with_context(|| format!("missing calibration dataset {name}"))
    };
    let info = get("Polygon Info")?;
    let points = get("Polygon Points")?;
    ensure!(
        info.len() == count * 16,
        "invalid calibration polygon count"
    );
    for record in info.as_chunks::<16>().0 {
        let word = |i| u32::from_le_bytes(record[i..i + 4].try_into().unwrap()) as usize;
        let offset = word(0) * 16;
        let bytes = points
            .get(offset..offset + word(4) * 16)
            .context("invalid calibration polygon range")?;
        let mut polygon = Vec::with_capacity(bytes.len() * 2);
        for xy in bytes.as_chunks::<16>().0 {
            polygon.extend(xy);
            polygon.extend(MISSING_COORDINATE);
            polygon.extend(MISSING_COORDINATE);
        }
        stream.append(&polygon);
    }
    Ok(())
}

#[derive(Default)]
pub(super) struct NativeHash {
    bytes: Vec<u8>,
    capacity: usize,
}

impl NativeHash {
    pub(super) fn append(&mut self, bytes: &[u8]) {
        let end = self.bytes.len() + bytes.len();
        if end > self.capacity {
            self.capacity = end.max(256).max(self.capacity * 2);
        }
        self.bytes.extend(bytes);
    }

    pub(super) fn finish(mut self) -> [u8; 32] {
        // The Windows writer hashes the whole growable backing array. A write
        // grows it to at least 256 bytes, double its capacity, or the new end.
        self.bytes.resize(self.capacity, 0);
        Sha256::digest(self.bytes).into()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn native_padding_depends_on_write_boundaries() {
        let mut separate = NativeHash::default();
        separate.append(&[7; 248]);
        separate.append(&[7; 12]);
        let mut together = NativeHash::default();
        together.append(&[7; 260]);
        let mut expected = vec![7; 260];
        expected.resize(512, 0);
        assert_eq!(
            separate.finish(),
            <[u8; 32]>::from(Sha256::digest(expected))
        );
        assert_eq!(
            together.finish(),
            <[u8; 32]>::from(Sha256::digest([7; 260]))
        );
    }
}
