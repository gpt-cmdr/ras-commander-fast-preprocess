//! Polygon-sampled classification tables for storage areas.

use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
};

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_core::{
    classification::PaintScratch,
    landcover::{Classification, ParameterTable, is_valid_value},
    polygon_raster::{Polygon, RasterGrid, RasterizeScratch},
};
use ras_commander_fast_preprocess_hdf::{
    GeometryHdf,
    attrs::{AttrValue, decode_attributes},
    digest::file_sha256,
    landcover::{ClassificationLayerFile, read_polygons},
};
use ras_commander_fast_preprocess_terrain::stage2::{
    AssociationLayer, TiffTileRule, layer_hdf_of, resolve_association,
};
use ras_commander_fast_preprocess_xs::STORAGE_AREAS;
use serde::Serialize;

const INFILTRATION: &str = "Infiltration";
const IMPERVIOUS: &str = "Percent Impervious";
const FAMILIES: [&str; 2] = [INFILTRATION, IMPERVIOUS];

#[derive(Debug, Clone)]
pub(crate) struct Dataset {
    pub path: String,
    pub dtype: String,
    pub shape: Vec<usize>,
    pub bytes: Vec<u8>,
}

#[derive(Debug, Clone, Default)]
pub(crate) struct Products {
    pub datasets: Vec<Dataset>,
    pub references: BTreeMap<String, String>,
    pub sources: BTreeMap<String, SourceGraph>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub(crate) struct SourceGraph {
    reference_file: Option<Source>,
    layer: Source,
    dependency: Option<Source>,
    raster: Source,
    raster_aux: Option<Source>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
struct Source {
    logical: String,
    resolved: String,
    sha256: String,
}

impl Source {
    fn read(path: &Path, dir: &Path, canonical_dir: &Path) -> Result<Self> {
        let relative = |path: &Path, root: &Path| -> Result<String> {
            Ok(path
                .strip_prefix(root)
                .with_context(|| format!("{} is outside the geometry directory", path.display()))?
                .to_str()
                .context("association source path is not Unicode")?
                .replace('\\', "/"))
        };
        let canonical = path.canonicalize()?;
        Ok(Self {
            logical: relative(path, dir)?,
            resolved: relative(&canonical, canonical_dir)?,
            sha256: file_sha256(&canonical)?,
        })
    }
}

impl SourceGraph {
    fn read(dir: &Path, canonical_dir: &Path, reference: &str) -> Result<(PathBuf, Self)> {
        let referenced = resolve_association(dir, reference);
        let path = layer_hdf_of(referenced.clone());
        let read = |path: &Path| Source::read(path, dir, canonical_dir);
        let layer = read(&path)?;
        let reference_file = (referenced != path)
            .then(|| read(&referenced))
            .transpose()?;
        let file = ClassificationLayerFile::open(&path)?;
        let (dependency, raster) = match file.virtual_dependencies.as_slice() {
            [] => (None, file.tiff_path()),
            [(dependency, _)] => (Some(read(dependency)?), dependency.with_extension("tif")),
            _ => anyhow::bail!("unsupported storage-area classification dependencies"),
        };
        let mut aux = raster.as_os_str().to_owned();
        aux.push(".aux.xml");
        let aux = Path::new(&aux);
        let graph = Self {
            reference_file,
            layer,
            dependency,
            raster: read(&raster)?,
            raster_aux: aux.is_file().then(|| read(aux)).transpose()?,
        };
        Ok((path, graph))
    }
}

struct Sample {
    fractions: Vec<(i32, f32)>,
    values: Vec<f32>,
}

/// Compute from the stored polygons and the associated source layers. The current writer
/// requires the output datasets and association metadata to exist in the target geometry.
pub(crate) fn compute(geometry: &GeometryHdf, qualified_layout: bool) -> Result<Products> {
    let file = geometry.file();
    let Ok(geom) = file.group("Geometry") else {
        return Ok(Products::default());
    };
    let storage = file.group(STORAGE_AREAS);
    let groups = match &storage {
        Ok(group) => group.member_names()?.0,
        Err(_) => Vec::new(),
    };
    ensure!(
        groups.iter().all(|name| FAMILIES.contains(&name.as_str())),
        "unsupported storage-area association groups: {}",
        groups
            .iter()
            .map(|name| sanitize_label(name))
            .collect::<Vec<_>>()
            .join(", ")
    );

    let attrs = decode_attributes(&geom.attributes()?);
    let association = |name: &str| {
        attrs
            .get(&format!("{name} Filename"))
            .and_then(AttrValue::as_str)
            .map(str::trim)
            .filter(|path| !path.is_empty())
    };
    let configured: Vec<_> = FAMILIES
        .into_iter()
        .filter_map(|name| association(name).map(|path| (name, path)))
        .collect();
    if configured.is_empty() && groups.is_empty() {
        return Ok(Products::default());
    }
    ensure!(
        qualified_layout,
        "storage-area associations require 2D flow areas and no 1D river components"
    );
    ensure!(
        groups.len() == configured.len()
            && configured
                .iter()
                .all(|(name, _)| groups.iter().any(|group| group == name)),
        "storage-area associations require matching geometry references and existing output groups"
    );
    let root = geometry.root_attributes()?;
    ensure!(
        root.is_us_customary() == Some(true)
            && root.projection.as_deref().is_some_and(|wkt| {
                wkt.trim_start().starts_with("PROJCS[") && wkt.contains(r#"UNIT["Foot_US","#)
            }),
        "storage-area associations require a projected US survey foot geometry"
    );

    let storage = storage.context("missing storage-area association output groups")?;
    let polygons = read_polygons(file, STORAGE_AREAS)?;
    let count = storage
        .dataset("Attributes")?
        .shape()
        .first()
        .copied()
        .unwrap_or(0);
    ensure!(
        count > 0 && polygons.len() as u64 == count,
        "invalid storage-area polygon count"
    );
    let polygons = polygons
        .into_iter()
        .map(|mut parts| {
            ensure!(
                parts.len() == 1,
                "storage-area associations require single-ring polygons"
            );
            let ring = parts.remove(0);
            ensure!(
                ring.len() >= 4
                    && ring.first() == ring.last()
                    && ring.iter().flatten().all(|v| v.is_finite()),
                "storage-area associations require finite closed polygons"
            );
            Ok(Polygon::new(ring))
        })
        .collect::<Result<Vec<_>>>()?;

    let dir = geometry
        .path()
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let dir = std::path::absolute(dir)?;
    let canonical_dir = dir.canonicalize()?;
    let mut result = Products::default();
    for (name, reference) in configured {
        ensure!(
            file.group(&format!("Geometry/{name}")).is_err(),
            "{name}: storage-area parameter calibration is unsupported"
        );
        let group_path = format!("{STORAGE_AREAS}/{name}");
        let group = file.group(&group_path)?;
        let group_attrs = decode_attributes(&group.attributes()?);
        ensure!(
            group_attrs
                .get(&format!("{name} Filename"))
                .and_then(AttrValue::as_str)
                == Some(reference),
            "{name}: stored association reference differs from the geometry reference"
        );
        let (path, sources) = SourceGraph::read(&dir, &canonical_dir, reference)
            .with_context(|| format!("reading storage-area {name} sources"))?;
        let layer = AssociationLayer::open(&path)
            .with_context(|| format!("opening storage-area {name} layer {}", path.display()))?;
        let source = match (&layer, name) {
            (
                AssociationLayer::Merged {
                    a, b: None, file, ..
                },
                INFILTRATION,
            ) if file.lc_type == "InfiltrationDeficitConstantLoss"
                && a.file.lc_type == "Soils"
                && a.file.classification_polygons.is_empty() =>
            {
                a
            }
            (AssociationLayer::Plain(plain), IMPERVIOUS) if plain.file.lc_type == "LandCover" => {
                plain
            }
            _ => anyhow::bail!("{name}: unsupported storage-area classification layer"),
        };
        ensure!(
            source.raster.is_some(),
            "{name}: missing classification raster"
        );

        let class = layer.classification();
        let layer_file = layer.file();
        let params = ParameterTable::from_rows(
            class,
            layer_file.parameter_names.clone(),
            &layer_file.variables,
        );
        let expected: &[&str] = match name {
            INFILTRATION => &[
                "Maximum Deficit",
                "Initial Deficit",
                "Potential Percolation Rate",
            ],
            IMPERVIOUS => &["ManningsN", "Percent Impervious"],
            _ => unreachable!(),
        };
        ensure!(
            params.names.len() == expected.len()
                && expected.iter().all(|p| params.index_of(p).is_some()),
            "{name}: unsupported parameter columns"
        );

        let samples = polygons
            .iter()
            .map(|polygon| -> Result<Sample> {
                let grid = RasterGrid::fit(
                    10_000,
                    polygon.max_x,
                    polygon.min_x,
                    polygon.max_y,
                    polygon.min_y,
                );
                let mut mask = vec![false; grid.cell_count()];
                ensure!(
                    polygon.rasterize(&grid, &mut mask, &mut RasterizeScratch::default()),
                    "{name}: storage-area polygon covers no sample centers"
                );
                let mut ids = Vec::new();
                source.resample(
                    &grid,
                    &mut Vec::new(),
                    &mut PaintScratch::default(),
                    &mut ids,
                    TiffTileRule::Native,
                )?;
                if let AssociationLayer::Merged { merged, .. } = &layer {
                    ids.iter_mut().for_each(|id| *id = merged.merge(*id, 0));
                }
                sample_polygon(&ids, &mask, class, &params)
            })
            .collect::<Result<Vec<_>>>()?;
        let products = products(&group_path, &params.names, &samples, &layer_file.properties)?;
        let (child_groups, names) = group.member_names()?;
        ensure!(
            child_groups.is_empty() && names.len() == products.len(),
            "{name}: unsupported storage-area output schema"
        );
        for item in &products {
            let target = file.dataset(&item.path)?;
            ensure!(
                target
                    .shape()
                    .iter()
                    .copied()
                    .eq(item.shape.iter().map(|&size| size as u64)),
                "{}: generated shape {:?} differs from existing {:?}",
                item.path,
                item.shape,
                target.shape()
            );
        }
        let (_, current_sources) = SourceGraph::read(&dir, &canonical_dir, reference)?;
        ensure!(
            sources == current_sources,
            "{name}: storage-area association sources changed during computation"
        );
        result
            .references
            .insert(name.to_owned(), reference.to_owned());
        result.sources.insert(name.to_owned(), sources);
        result.datasets.extend(products);
    }
    Ok(result)
}

/// Escape terminal control characters from untrusted HDF group/object names while leaving
/// ordinary printable labels intact.
fn sanitize_label(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        if c.is_control() {
            out.extend(c.escape_debug());
        } else {
            out.push(c);
        }
    }
    out
}

fn sample_polygon(
    ids: &[i32],
    mask: &[bool],
    class: &Classification,
    params: &ParameterTable,
) -> Result<Sample> {
    let count = mask.iter().filter(|&&inside| inside).count();
    ensure!(count > 0, "storage-area polygon covers no sample centers");
    let pixel_weight = 1.0 / count as f64;
    let mut totals = vec![0.0; params.names.len()];
    let mut counts: Vec<(i32, usize)> = Vec::new();
    for (&id, &inside) in ids.iter().zip(mask) {
        if !inside {
            continue;
        }
        if let Some(index) = class.index_of_id(id) {
            for (sum, values) in totals.iter_mut().zip(&params.values) {
                let value = values[index];
                if is_valid_value(value) {
                    *sum += f64::from(value) * pixel_weight;
                }
            }
        }
        // Classification rows follow first occurrence in the north-to-south raster scan.
        if let Some((_, n)) = counts.iter_mut().find(|(key, _)| *key == id) {
            *n += 1;
        } else {
            counts.push((id, 1));
        }
    }
    Ok(Sample {
        fractions: counts
            .into_iter()
            .map(|(id, n)| (id, n as f32 / count as f32))
            .collect(),
        values: totals.into_iter().map(|v| v as f32).collect(),
    })
}

fn products(
    group: &str,
    names: &[String],
    rows: &[Sample],
    properties: &[(String, f32)],
) -> Result<Vec<Dataset>> {
    let dataset = |name: &str, dtype: &str, shape: Vec<usize>, bytes: Vec<u8>| Dataset {
        path: format!("{group}/{name}"),
        dtype: dtype.into(),
        shape,
        bytes,
    };
    let mut info = Vec::new();
    let mut ids = Vec::new();
    let mut fractions = Vec::new();
    for row in rows {
        info.extend(i32::try_from(ids.len() / 4)?.to_le_bytes());
        info.extend(i32::try_from(row.fractions.len())?.to_le_bytes());
        for &(id, weight) in &row.fractions {
            ids.extend(id.to_le_bytes());
            fractions.extend(weight.to_le_bytes());
        }
    }
    let classes = ids.len() / 4;
    let mut out = vec![
        dataset("Classification Info", "<i4", vec![rows.len(), 2], info),
        dataset("Classification Value IDs", "<i4", vec![classes], ids),
        dataset(
            "Classification Value Fractions",
            "<f4",
            vec![classes],
            fractions,
        ),
    ];
    for (column, name) in names.iter().enumerate() {
        let bytes = rows
            .iter()
            .flat_map(|row| row.values[column].to_le_bytes())
            .collect();
        out.push(dataset(name, "<f4", vec![rows.len()], bytes));
    }
    if let Some(width) = properties.iter().map(|(name, _)| name.len()).max() {
        ensure!(
            width > 0 && properties.iter().all(|(name, _)| name.is_ascii()),
            "storage-area property names must be nonempty ASCII"
        );
        let mut bytes = Vec::with_capacity(properties.len() * (width + 4));
        for (name, value) in properties {
            bytes.extend(name.as_bytes());
            bytes.resize(bytes.len() + width - name.len(), 0);
            bytes.extend(value.to_le_bytes());
        }
        out.push(dataset(
            "Properties",
            &format!("[('Name','S{width}'),('Value','<f4')]"),
            vec![properties.len()],
            bytes,
        ));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polygon_sampling_keeps_first_seen_classes_and_weights_all_covered_pixels() {
        let classes = Classification::new([(2, "Soil A".into()), (9, "Soil B".into())]);
        let params = ParameterTable::from_rows(
            &classes,
            vec!["Parameter".into()],
            &[("Soil A".into(), vec![9.0])],
        );
        let sample =
            sample_polygon(&[2, 9, 2, 9], &[false, true, true, true], &classes, &params).unwrap();
        assert_eq!(sample.fractions, [(9, 2.0 / 3.0), (2, 1.0 / 3.0)]);
        assert_eq!(sample.values, [3.0]);
    }
}
