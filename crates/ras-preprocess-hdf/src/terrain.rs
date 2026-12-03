//! Terrain references: the geometry's `Terrain Filename` and the raster sources listed in a
//! HEC-RAS `Terrain.hdf`.

use std::path::{Component, Path, PathBuf};

use hdf5_reader::Hdf5File;
use serde::Serialize;

use crate::attrs::{AttrValue, decode_attributes};
use crate::error::{Error, Result};

/// One raster layer of a HEC-RAS terrain (`Terrain/<layer>` group).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct TerrainSource {
    /// Group name under `Terrain/`.
    pub name: String,
    /// The stored `File` attribute.
    pub file_attr: String,
    /// `File` resolved against the terrain HDF's folder.
    pub path: PathBuf,
    /// Stored `Priority` (0 = highest).
    pub priority: Option<i64>,
}

/// Join a HEC-RAS relative reference (`.\Terrain\Terrain.hdf`) onto `base`, accepting either
/// separator on every platform.
pub fn resolve_reference(base: &Path, reference: &str) -> Result<PathBuf> {
    let normalized = reference.trim().replace('\\', "/");
    let rel = Path::new(&normalized);
    if rel.is_absolute() || normalized.contains(':') {
        return Ok(PathBuf::from(reference.trim()));
    }
    let mut out = base.to_path_buf();
    for c in rel.components() {
        match c {
            Component::CurDir => {}
            Component::ParentDir => {
                if !out.pop() {
                    return Err(Error::Unresolved {
                        reference: reference.into(),
                        base: base.into(),
                    });
                }
            }
            Component::Normal(p) => out.push(p),
            _ => {
                return Err(Error::Unresolved {
                    reference: reference.into(),
                    base: base.into(),
                });
            }
        }
    }
    Ok(out)
}

/// The terrain HDF a geometry HDF references through its area's `Terrain Filename`.
pub fn resolve_terrain_hdf(geometry_hdf: &Path, terrain_filename: &str) -> Result<PathBuf> {
    let base = geometry_hdf.parent().unwrap_or(Path::new("."));
    resolve_reference(base, terrain_filename)
}

/// Raster sources of a `Terrain.hdf`, highest priority (lowest number) first.
pub fn read_terrain_sources(terrain_hdf: &Path) -> Result<Vec<TerrainSource>> {
    let label = terrain_hdf.display().to_string();
    let file = Hdf5File::open(terrain_hdf).map_err(|e| Error::hdf5(&label, e))?;
    let group = file
        .group("Terrain")
        .map_err(|_| Error::Missing(format!("{label}:Terrain")))?;
    let base = terrain_hdf.parent().unwrap_or(Path::new("."));
    let mut out = Vec::new();
    for g in group.groups().map_err(|e| Error::hdf5(&label, e))? {
        let attrs = decode_attributes(&g.attributes().map_err(|e| Error::hdf5(&label, e))?);
        let Some(file_attr) = attrs.get("File").and_then(AttrValue::as_str) else {
            continue;
        };
        out.push(TerrainSource {
            name: g.name().rsplit('/').next().unwrap_or_default().to_string(),
            file_attr: file_attr.to_string(),
            path: resolve_reference(base, file_attr)?,
            priority: attrs.get("Priority").and_then(AttrValue::as_i64),
        });
    }
    out.sort_by_key(|s| s.priority.unwrap_or(i64::MAX));
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolves_backslash_relative_reference() {
        let p = resolve_reference(Path::new("/data/model"), r".\Terrain\Terrain.hdf").unwrap();
        assert_eq!(
            p,
            Path::new("/data/model").join("Terrain").join("Terrain.hdf")
        );
        let q = resolve_reference(Path::new("/data/model"), r"..\shared\t.tif").unwrap();
        assert_eq!(q, Path::new("/data").join("shared").join("t.tif"));
    }
}
