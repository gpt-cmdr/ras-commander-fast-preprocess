//! Manning's n calibration regions of the plain-text geometry (`.g##`): the `LCMann` records.
//!
//! ```text
//! LCMann Table=6                      base overrides, one `<class>,<n>` row each
//! building,100
//! ...
//! LCMann Region Name=Flat Area        one block per region, in stored order
//! LCMann Region Table=6               the region's `<class>,<n>` rows
//! building,100
//! ...
//! LCMann Region Polygon=41            point count, then 16-character fixed-width x, y fields,
//! 407719.5427775071803114.11744808...  four fields (two points) per line
//! ```
//!
//! HEC-RAS writes these into `Geometry/Land Cover (Manning's n)` of the geometry HDF (region
//! polygons, attributes and the calibration table); RAS Mapper adds the region membership
//! (workstream R2).

use std::path::Path;

use crate::error::{Error, Result};
use crate::reader::GeometryHdf;

/// One calibration region of the plain text.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TextRegion {
    pub name: String,
    /// `(class name, n)` rows of `LCMann Region Table`, in stored order.
    pub table: Vec<(String, f32)>,
    /// `LCMann Region Polygon` points, as stored (not closed).
    pub polygon: Vec<[f64; 2]>,
}

/// The `LCMann` records of a plain-text geometry.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TextLandCover {
    /// `(class name, n)` rows of `LCMann Table`.
    pub base: Vec<(String, f32)>,
    pub regions: Vec<TextRegion>,
}

fn count_after(line: &str, key: &str) -> Option<usize> {
    line.strip_prefix(key)
        .map(|v| v.trim().parse().unwrap_or(0))
}

fn table_row(line: &str) -> Option<(String, f32)> {
    let (name, v) = line.rsplit_once(',')?;
    Some((name.to_string(), v.trim().parse().ok()?))
}

/// Parse the `LCMann` records of plain-text geometry `text`.
pub fn parse_land_cover_text(text: &str) -> TextLandCover {
    parse_land_cover_with(text, |token| token.parse().ok())
}

fn parse_land_cover_with(text: &str, coordinate: impl Fn(&str) -> Option<f64>) -> TextLandCover {
    let lines: Vec<&str> = text.lines().collect();
    let mut out = TextLandCover::default();
    let mut i = 0;
    while i < lines.len() {
        let line = lines[i].trim_end_matches('\r');
        if let Some(n) = count_after(line, "LCMann Table=") {
            out.base = lines
                .iter()
                .skip(i + 1)
                .take(n)
                .filter_map(|l| table_row(l.trim_end_matches('\r')))
                .collect();
            i += 1 + n;
            continue;
        }
        if let Some(name) = line.strip_prefix("LCMann Region Name=") {
            out.regions.push(TextRegion {
                name: name.trim_end().to_string(),
                ..Default::default()
            });
        } else if let Some(n) = count_after(line, "LCMann Region Table=") {
            let rows = lines
                .iter()
                .skip(i + 1)
                .take(n)
                .filter_map(|l| table_row(l.trim_end_matches('\r')))
                .collect();
            if let Some(r) = out.regions.last_mut() {
                r.table = rows;
            }
            i += 1 + n;
            continue;
        } else if let Some(n) = count_after(line, "LCMann Region Polygon=") {
            let mut vals = Vec::with_capacity(2 * n);
            let mut k = i + 1;
            while vals.len() < 2 * n && k < lines.len() {
                let l = lines[k].trim_end_matches('\r');
                let b = l.as_bytes();
                for c in b.chunks(16) {
                    if let Some(v) = coordinate(std::str::from_utf8(c).unwrap_or("").trim()) {
                        vals.push(v);
                    }
                }
                k += 1;
            }
            if let Some(r) = out.regions.last_mut() {
                r.polygon = vals.chunks_exact(2).map(|p| [p[0], p[1]]).collect();
            }
            i = k;
            continue;
        }
        i += 1;
    }
    out
}

/// Compile authored calibration only when each declared row is valid and
/// each calibration column can be addressed independently.
pub fn parse_land_cover_text_strict(text: &str) -> Result<TextLandCover> {
    use std::collections::BTreeSet;

    let invalid = |message| Error::invalid("authored land-cover calibration", message);
    let mut lines = text.lines().enumerate();
    let mut names = BTreeSet::from(["Land Cover Name", "Base Manning's n Value"]);
    let mut base_table = false;
    let mut region_table = None;
    while let Some((line, record)) = lines.next() {
        if let Some(name) = record.strip_prefix("LCMann Region Name=") {
            let name = name.trim_end();
            if name.is_empty() || !names.insert(name) {
                return Err(invalid(format!(
                    "line {}: invalid or duplicate region column {name:?}",
                    line + 1
                )));
            }
            region_table = Some(false);
            continue;
        }
        let count = if let Some(count) = record.strip_prefix("LCMann Table=") {
            if std::mem::replace(&mut base_table, true) {
                return Err(invalid(format!("line {}: duplicate base table", line + 1)));
            }
            count
        } else if let Some(count) = record.strip_prefix("LCMann Region Table=") {
            if region_table != Some(false) {
                return Err(invalid(format!(
                    "line {}: missing region or duplicate region table",
                    line + 1
                )));
            }
            region_table = Some(true);
            count
        } else {
            continue;
        };
        let count = count
            .trim()
            .parse::<usize>()
            .map_err(|_| invalid(format!("line {}: invalid calibration row count", line + 1)))?;
        let mut classes = BTreeSet::new();
        for offset in 0..count {
            let error = || {
                invalid(format!(
                    "line {}: malformed or duplicate calibration row",
                    line + offset + 2
                ))
            };
            let (_, row) = lines.next().ok_or_else(error)?;
            let (name, value) = table_row(row).ok_or_else(error)?;
            // The text writer reserves the first base row for the blank class.
            let blank_class = record.starts_with("LCMann Table=")
                && offset == 0
                && name.is_empty()
                && value.to_bits() == 0;
            if (name.trim().is_empty() && !blank_class)
                || name.contains('\0')
                || !value.is_finite()
                || !classes.insert(name)
            {
                return Err(error());
            }
        }
    }
    Ok(parse_land_cover_with(text, |token| {
        crate::hec702_text_double::parse_hec702_f64(token).ok()
    }))
}

/// The `LCMann` records of the plain-text geometry beside `g_hdf` (`<name>.g##`), `None` when
/// there is no such file.
pub fn read_land_cover_text(g_hdf: &Path) -> Result<Option<TextLandCover>> {
    read_land_cover_text_for_profile(g_hdf, None)
}

/// Read sibling calibration coordinates using the completed geometry's writer profile.
pub fn read_land_cover_text_for_profile(
    g_hdf: &Path,
    file_version: Option<&str>,
) -> Result<Option<TextLandCover>> {
    let Some(path) = crate::features::text_geometry_path(g_hdf) else {
        return Ok(None);
    };
    let bytes = std::fs::read(&path).map_err(|e| {
        Error::invalid(
            path.display().to_string(),
            format!("reading the plain-text geometry: {e}"),
        )
    })?;
    let text = String::from_utf8_lossy(&bytes);
    let parsed = if file_version == Some(crate::one_d_writeback::FILE_VERSION) {
        parse_land_cover_with(&text, |token| {
            crate::hec702_text_double::parse_hec702_f64(token).ok()
        })
    } else {
        parse_land_cover_text(&text)
    };
    Ok(Some(parsed))
}

impl GeometryHdf {
    /// The raw bytes and shape of dataset `path`, `None` when it does not exist.
    pub fn read_raw(&self, path: &str) -> Result<Option<(Vec<u64>, Vec<u8>)>> {
        let Ok(ds) = self.file().dataset(path) else {
            return Ok(None);
        };
        let raw = ds.read_raw_bytes().map_err(|e| Error::hdf5(path, e))?;
        Ok(Some((ds.shape().to_vec(), raw)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strict_base_allows_the_native_blank_class_zero_row() -> Result<()> {
        let input = "LCMann Table=2\n,0\nGrass,0.04\n";
        assert_eq!(
            parse_land_cover_text_strict(input)?.base,
            [(String::new(), 0.0), ("Grass".to_string(), 0.04)],
        );
        for invalid in [
            "LCMann Table=2\nGrass,0.04\n,0\n",
            "LCMann Table=1\n,0.03\n",
            "LCMann Region Name=Region\nLCMann Region Table=1\n,0\n",
        ] {
            assert!(parse_land_cover_text_strict(invalid).is_err(), "{invalid}");
        }
        Ok(())
    }

    #[test]
    fn strict_calibration_rejects_malformed_or_missing_rows() {
        for input in [
            "LCMann Table=2\nGrass,0.04\nForest,typo",
            "LCMann Table=2\nGrass,0.04",
            "LCMann Table=typo",
            "LCMann Region Name=Floodplain\nLCMann Region Table=1\nGrass,inf",
            "LCMann Table=2\nGrass,0.04\nGrass,0.05",
        ] {
            assert!(parse_land_cover_text_strict(input).is_err(), "{input}");
        }
        let input = "LCMann Table=1\nDeveloped, Open Space,0.04";
        assert_eq!(parse_land_cover_text_strict(input).unwrap().base.len(), 1);
    }

    #[test]
    fn strict_calibration_rejects_duplicate_or_reserved_region_columns() {
        for name in ["Floodplain", "Land Cover Name", "Base Manning's n Value"] {
            let input = format!("LCMann Region Name=Floodplain\nLCMann Region Name={name}");
            assert!(parse_land_cover_text_strict(&input).is_err(), "{input}");
        }
    }

    #[test]
    fn muncie_g04_region_records() {
        let text = "LCMann Time=Sep/08/2016 09:10:13\r\nLCMann Region Time=Dec/30/1899 00:00:00\r\nLCMann Table=2\r\nbuilding,100\r\nopen space,0.04\r\n\
LCMann Region Name=Flat Area\r\nLCMann Region Table=2\r\nbuilding,100\r\nopen space,0.036\r\nLCMann Region Polygon=3\r\n\
407719.5427775071803114.11744808407651.6971286041803151.12416566\r\n 407614.690411021803243.64095962\r\nChan Stop Cuts=-1 \r\n";
        let t = parse_land_cover_text(text);
        assert_eq!(
            t.base,
            vec![
                ("building".to_string(), 100.0),
                ("open space".to_string(), 0.04)
            ]
        );
        assert_eq!(t.regions.len(), 1);
        let r = &t.regions[0];
        assert_eq!(r.name, "Flat Area");
        assert_eq!(r.table[1], ("open space".to_string(), 0.036));
        assert_eq!(
            r.polygon,
            vec![
                [407719.542777507, 1803114.11744808],
                [407651.697128604, 1803151.12416566],
                [407614.69041102, 1803243.64095962]
            ]
        );
    }
}
