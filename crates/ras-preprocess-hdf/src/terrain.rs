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
/// separator on every platform. When `base` is relative and `reference` climbs via `..`, `base`
/// is first anchored against the current working directory so bare or shallow relative bases
/// (such as `.` or empty) resolve ancestor directories cleanly instead of failing.
pub fn resolve_reference(base: &Path, reference: &str) -> Result<PathBuf> {
    let normalized = reference.trim().replace('\\', "/");
    let rel = Path::new(&normalized);
    if rel.is_absolute() || normalized.contains(':') {
        return Ok(PathBuf::from(reference.trim()));
    }
    let has_parent = rel.components().any(|c| matches!(c, Component::ParentDir));
    let mut out = PathBuf::new();
    let push_base = |out: &mut PathBuf, p: &Path| -> Result<()> {
        for c in p.components() {
            match c {
                Component::CurDir => {}
                Component::ParentDir => {
                    if matches!(out.components().next_back(), Some(Component::Normal(_))) {
                        out.pop();
                    } else if !out.is_absolute() {
                        out.push(c);
                    } else {
                        return Err(Error::Unresolved {
                            reference: reference.into(),
                            base: base.into(),
                        });
                    }
                }
                Component::Normal(s) => out.push(s),
                Component::RootDir | Component::Prefix(_) => out.push(c),
            }
        }
        Ok(())
    };
    if !base.has_root() && has_parent {
        let cwd = std::env::current_dir().map_err(|_| Error::Unresolved {
            reference: reference.into(),
            base: base.into(),
        })?;
        push_base(&mut out, &cwd)?;
        push_base(&mut out, base)?;
    } else {
        push_base(&mut out, base)?;
    }
    for c in rel.components() {
        match c {
            Component::CurDir => {}
            Component::ParentDir => {
                if matches!(out.components().next_back(), Some(Component::Normal(_))) {
                    out.pop();
                } else {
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
        assert!(resolve_reference(Path::new("/data"), r"..\..\too_far.tif").is_err());
    }

    #[test]
    fn resolves_parent_references_from_bare_and_shallow_relative_bases() {
        let cwd = std::env::current_dir().unwrap();
        let Some(parent) = cwd.parent() else {
            return;
        };
        let expected = parent.join("shared").join("Terrain.hdf");
        for base in [Path::new("."), Path::new("")] {
            let resolved = resolve_reference(base, r"..\shared\Terrain.hdf").unwrap();
            assert_eq!(resolved, expected, "base={base:?}");
        }
        let nested =
            resolve_reference(Path::new("nested/dir"), r"..\..\..\shared\Terrain.hdf").unwrap();
        assert_eq!(nested, expected);
    }
}
