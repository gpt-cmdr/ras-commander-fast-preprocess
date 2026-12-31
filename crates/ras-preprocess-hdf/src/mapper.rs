//! Authored terrain and classification layers in a RAS Mapper project.

use std::{collections::BTreeMap, fs, path::Path};

use anyhow::{Context, Result, ensure};
use quick_xml::{Reader, XmlVersion, events::Event};

use crate::resolve_reference;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Layer {
    pub name: String,
    pub filename: String,
    pub kind: LayerKind,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LayerKind {
    Terrain,
    Classification,
}

#[derive(Debug)]
pub struct MapperProject {
    pub projection: Option<String>,
    pub layers: Vec<Layer>,
    pub geometry_files: Vec<String>,
}

impl MapperProject {
    pub fn read(path: &Path) -> Result<Self> {
        Self::read_with_scope(path, Scope::General)
    }

    /// Read a Mapper project with projection and geometry declarations only
    /// for the standalone pure-1D writer.
    pub fn read_raster_free_river(path: &Path) -> Result<Self> {
        Self::read_with_scope(path, Scope::RasterFreeRiver)
    }

    /// Read the mixed writer's project with rasters and generated river layers.
    pub fn read_mixed_river(path: &Path) -> Result<Self> {
        Self::read_with_scope(path, Scope::MixedRiver)
    }

    fn read_with_scope(path: &Path, scope: Scope) -> Result<Self> {
        let raw =
            fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        let (projection_file, layers, geometry_files) = parse(&raw, scope)?;
        let base = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        let projection = projection_file
            .map(|reference| {
                let projection_file = resolve_reference(base, &reference)?;
                let wkt = fs::read_to_string(&projection_file)
                    .with_context(|| format!("reading {}", projection_file.display()))?;
                let wkt = wkt.trim().trim_start_matches('\u{feff}');
                ensure!(!wkt.is_empty(), "projection has no WKT");
                Ok(wkt.to_string())
            })
            .transpose()?;
        Ok(Self {
            projection,
            layers,
            geometry_files,
        })
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Scope {
    General,
    RasterFreeRiver,
    MixedRiver,
}

fn parse(raw: &str, scope: Scope) -> Result<(Option<String>, Vec<Layer>, Vec<String>)> {
    let mut reader = Reader::from_str(raw);
    let mut ancestors = Vec::<String>::new();
    let mut projection_file = None;
    let mut layers = Vec::new();
    let mut geometry_files = Vec::new();
    loop {
        let event = reader.read_event()?;
        let push = matches!(&event, Event::Start(_));
        match event {
            Event::Start(element) | Event::Empty(element) => {
                let name = element.name();
                if ancestors.is_empty() {
                    ensure!(name.as_ref() == "RASMapper", "expected RASMapper XML root");
                }
                if matches!(name.as_ref(), "RASProjectionFilename" | "Layer") {
                    let mut attributes = BTreeMap::new();
                    for attr in element.attributes() {
                        let attr = attr?;
                        attributes
                            .insert(attr.key, attr.normalized_value(XmlVersion::Implicit1_0)?);
                    }
                    let value = |key: &'static str| {
                        attributes
                            .get(&quick_xml::name::QName(key))
                            .map(|val| val.as_ref())
                    };
                    let filename = || -> Result<String> {
                        Ok(value("Filename")
                            .filter(|v| !v.is_empty())
                            .context("missing Filename in RAS Mapper layer")?
                            .to_string())
                    };
                    let under = ancestors.last().map(String::as_str);
                    match (name.as_ref(), under, value("Type")) {
                        ("Layer", Some("Terrains" | "MapLayers"), _)
                            if scope == Scope::RasterFreeRiver =>
                        {
                            anyhow::bail!(
                                "standalone 1D geometry requires a raster-free RAS Mapper project"
                            );
                        }
                        (
                            "Layer",
                            _,
                            Some("RASBankLines" | "RASEdgeLines" | "RASXSInterpolationSurface"),
                        ) if scope != Scope::General => {
                            ensure!(
                                scope == Scope::MixedRiver
                                    && attributes.keys().all(|key| matches!(
                                        key.as_ref(),
                                        "Type" | "Name" | "Checked"
                                    )),
                                "standalone river geometry requires banks, edges and TINs generated from the authored cuts"
                            );
                        }
                        ("RASProjectionFilename", Some("RASMapper"), _) => {
                            ensure!(projection_file.is_none(), "duplicate RAS projection");
                            projection_file = Some(filename()?);
                        }
                        ("Layer", Some("Geometries"), Some("RASGeometry")) => {
                            geometry_files.push(filename()?)
                        }
                        ("Layer", Some("Terrains"), Some("TerrainLayer"))
                        | ("Layer", Some("MapLayers"), Some("LandCoverLayer")) => {
                            layers.push(Layer {
                                name: value("Name")
                                    .filter(|v| !v.is_empty())
                                    .context("missing Name in RAS Mapper layer")?
                                    .to_string(),
                                filename: filename()?,
                                kind: if under == Some("Terrains") {
                                    LayerKind::Terrain
                                } else {
                                    LayerKind::Classification
                                },
                            });
                        }
                        _ => {}
                    }
                }
                if push {
                    ancestors.push(name.as_ref().to_string());
                }
            }
            Event::End(_) => {
                ancestors
                    .pop()
                    .context("unexpected closing RAS Mapper element")?;
            }
            Event::DocType(_) => {
                anyhow::bail!("external XML entities are unsupported in RAS Mapper projects")
            }
            Event::Eof => break,
            _ => {}
        }
    }
    ensure!(
        ancestors.is_empty() && !geometry_files.is_empty(),
        "missing or incomplete RAS Mapper Geometries"
    );
    Ok((projection_file, layers, geometry_files))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixed_mapper_allows_rasters_and_generated_layers_only() {
        let project = |layer: &str| {
            format!(
                r#"<RASMapper><Geometries><Layer Type="RASGeometry" Filename="Test.g01.hdf">{layer}</Layer></Geometries><Terrains><Layer Type="TerrainLayer" Name="Terrain" Filename="Terrain.hdf"/></Terrains></RASMapper>"#
            )
        };
        let allowed = project(
            r#"<Layer Type="RASBankLines" Checked="True"/><Layer Type="RASEdgeLines" Checked="False"/>"#,
        );
        let (_, layers, geometries) = parse(&allowed, Scope::MixedRiver).unwrap();
        assert_eq!(layers.len(), 1);
        assert_eq!(geometries, ["Test.g01.hdf"]);
        for kind in ["RASBankLines", "RASEdgeLines", "RASXSInterpolationSurface"] {
            let custom = project(&format!(r#"<Layer Type="{kind}" Filename="custom.shp"/>"#));
            assert!(parse(&custom, Scope::MixedRiver).is_err());
        }
    }
}
