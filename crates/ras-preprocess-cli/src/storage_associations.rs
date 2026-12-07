//! Polygon-sampled classification tables for storage areas.

use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
};

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_core::{
    classification::{LayerType, PaintScratch},
    landcover::{Classification, ParameterTable, is_valid_value},
    polygon_raster::{Polygon, RasterGrid, RasterizeScratch},
};
use ras_commander_fast_preprocess_hdf::{
    GeometryHdf,
    attrs::{AttrValue, decode_attributes, dtype_name},
    digest::file_sha256,
    landcover::{ClassificationLayerFile, FamilyCalibration, read_polygons},
};
use ras_commander_fast_preprocess_terrain::stage2::{
    AssociationLayer, PlainLayer, TiffTileRule, layer_hdf_of, resolve_association,
};
use ras_commander_fast_preprocess_xs::STORAGE_AREAS;
use serde::Serialize;

const INFILTRATION: &str = "Infiltration";
const IMPERVIOUS: &str = "Percent Impervious";
const SPIRAL_FACTOR: &str = "Spiral Intensity Source Factor";
const FAMILIES: [&str; 2] = [INFILTRATION, IMPERVIOUS];

const DEFICIT_CONSTANT: &[&str] = &[
    "Maximum Deficit",
    "Initial Deficit",
    "Potential Percolation Rate",
];
const CURVE_NUMBER: &[&str] = &[
    "Curve Number",
    "Abstraction Ratio",
    "Minimum Infiltration Rate",
];
const GREEN_AMPT: &[&str] = &[
    "Wetting Front Suction",
    "Saturated Hydraulic Conductivity",
    "Initial Soil Water Content",
    "Saturated Soil Water Content",
    "Residual Soil Water Content",
    "Pore Size Distribution Index",
];
const PERCENT_IMPERVIOUS_COLUMNS: &[&str] = &["ManningsN", "Percent Impervious"];

fn parameter_schema(
    family: &str,
    layer_type: &str,
    replay: bool,
) -> Option<&'static [&'static str]> {
    match (family, LayerType::from_lc_type(layer_type)) {
        (INFILTRATION, LayerType::DeficitConstant) => Some(DEFICIT_CONSTANT),
        (INFILTRATION, LayerType::ScsCurveNumber) if replay => Some(CURVE_NUMBER),
        (INFILTRATION, LayerType::GreenAmpt) if replay => Some(GREEN_AMPT),
        (IMPERVIOUS, _) if layer_type == "LandCover" => Some(PERCENT_IMPERVIOUS_COLUMNS),
        _ => None,
    }
}

fn profile_columns_match(expected: &[&str], authored: &[String], replay: bool) -> bool {
    let required = match expected {
        _ if !replay => expected,
        _ if expected == CURVE_NUMBER => &CURVE_NUMBER[..2],
        _ if expected == GREEN_AMPT => &GREEN_AMPT[..4],
        _ if expected == PERCENT_IMPERVIOUS_COLUMNS => &PERCENT_IMPERVIOUS_COLUMNS[1..],
        _ => expected,
    };
    required
        .iter()
        .all(|name| authored.iter().any(|column| column == name))
        && authored.iter().all(|name| {
            expected.contains(&name.as_str())
                || (replay && expected == PERCENT_IMPERVIOUS_COLUMNS && name == SPIRAL_FACTOR)
        })
        && authored
            .iter()
            .enumerate()
            .all(|(index, name)| !authored[..index].contains(name))
}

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
    #[serde(skip_serializing_if = "Option::is_none")]
    second_dependency: Option<Dependency>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
struct Dependency {
    layer: Source,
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
    fn read(
        dir: &Path,
        canonical_dir: &Path,
        reference: &str,
        qualification_replay: bool,
    ) -> Result<(PathBuf, Self)> {
        let referenced = resolve_association(dir, reference);
        let path = layer_hdf_of(referenced.clone());
        let read = |path: &Path| Source::read(path, dir, canonical_dir);
        let layer = read(&path)?;
        let reference_file = (referenced != path)
            .then(|| read(&referenced))
            .transpose()?;
        let file = ClassificationLayerFile::open(&path)?;
        let dependencies = file.virtual_dependencies.as_slice();
        ensure!(
            dependencies.len() <= if qualification_replay { 2 } else { 1 },
            "unsupported storage-area classification dependencies"
        );
        let read_raster = |raster: &Path| -> Result<(Source, Option<Source>)> {
            let mut aux = raster.as_os_str().to_owned();
            aux.push(".aux.xml");
            let aux = Path::new(&aux);
            Ok((read(raster)?, aux.is_file().then(|| read(aux)).transpose()?))
        };
        let (dependency, raster_path) = match dependencies.first() {
            Some((dependency, _)) => (Some(read(dependency)?), dependency.with_extension("tif")),
            None => (None, file.tiff_path()),
        };
        let second_dependency = dependencies
            .get(1)
            .map(|(path, _)| -> Result<Dependency> {
                let (raster, raster_aux) = read_raster(&path.with_extension("tif"))?;
                Ok(Dependency {
                    layer: read(path)?,
                    raster,
                    raster_aux,
                })
            })
            .transpose()?;
        let (raster, raster_aux) = read_raster(&raster_path)?;
        let graph = Self {
            reference_file,
            layer,
            dependency,
            raster,
            raster_aux,
            second_dependency,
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
pub(crate) fn compute(
    geometry: &GeometryHdf,
    qualified_layout: bool,
    qualified_one_d: bool,
    qualification_replay: bool,
) -> Result<Products> {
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
        qualified_layout || (qualification_replay && qualified_one_d),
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
        projected_sampling_units(
            root.units_system.as_deref(),
            root.projection.as_deref(),
            qualification_replay,
        ),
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
        .map(|parts| sampling_polygon(parts, qualification_replay))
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
            qualification_replay || file.group(&format!("Geometry/{name}")).is_err(),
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
        let (path, sources) =
            SourceGraph::read(&dir, &canonical_dir, reference, qualification_replay)
                .with_context(|| format!("reading storage-area {name} sources"))?;
        let layer = AssociationLayer::open(&path)
            .with_context(|| format!("opening storage-area {name} layer {}", path.display()))?;
        let layer_file = layer.file();
        let expected = parameter_schema(name, &layer_file.lc_type, qualification_replay)
            .with_context(|| format!("{name}: unsupported storage-area classification layer"))?;
        match (&layer, name) {
            (AssociationLayer::Merged { a, b, .. }, INFILTRATION)
                if qualification_replay
                    || (b.is_none()
                        && a.file.lc_type == "Soils"
                        && a.file.classification_polygons.is_empty()) => {}
            (AssociationLayer::Plain(_), IMPERVIOUS) => {}
            _ => anyhow::bail!("{name}: unsupported storage-area classification layer"),
        }
        let combined = merged_sampling_classes(&layer)?;
        let class = combined.as_ref().unwrap_or_else(|| layer.classification());
        let mut params = ParameterTable::from_rows(
            class,
            layer_file.parameter_names.clone(),
            &layer_file.variables,
        );
        ensure!(
            profile_columns_match(expected, &params.names, qualification_replay),
            "{name}: unsupported parameter columns"
        );
        let calibration = if qualification_replay {
            geometry.family_calibration(name)?
        } else {
            None
        };
        let regions = match calibration {
            Some(calibration) => {
                prepare_calibration(&mut params, class, &layer_file.variables, calibration)?
            }
            None => Vec::new(),
        };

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
                let ids = classification_pixels(&layer, &grid)?;
                let overrides = regions
                    .iter()
                    .map(|region| {
                        let mut region_mask = vec![false; grid.cell_count()];
                        region.polygon.rasterize(
                            &grid,
                            &mut region_mask,
                            &mut RasterizeScratch::default(),
                        );
                        (region_mask, region.values.as_slice())
                    })
                    .collect::<Vec<_>>();
                sample_polygon(&ids, &mask, class, &params, &overrides)
            })
            .collect::<Result<Vec<_>>>()?;
        let mut products = products(&group_path, &params.names, &samples, &layer_file.properties)?;
        let (child_groups, names) = group.member_names()?;
        products.extend(implicit_spiral_factor(
            name,
            qualification_replay && qualified_one_d,
            &params.names,
            &names,
            samples.len(),
        ));
        ensure!(
            child_groups.is_empty() && names.len() == products.len(),
            "{name}: unsupported storage-area output schema"
        );
        for item in &products {
            let target = file.dataset(&item.path)?;
            ensure!(
                !item.path.ends_with(SPIRAL_FACTOR) || dtype_name(target.dtype()) == item.dtype,
                "{}: expected a little-endian float32 output",
                item.path
            );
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
        let (_, current_sources) =
            SourceGraph::read(&dir, &canonical_dir, reference, qualification_replay)?;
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

// Some 1D carriers store the land-cover default even when there is no source column.
// Replay compares against the stored table schema and computes the default without
// reading the table's values.
fn implicit_spiral_factor(
    family: &str,
    replay_one_d: bool,
    source_names: &[String],
    output_names: &[String],
    count: usize,
) -> Option<Dataset> {
    if family != IMPERVIOUS
        || !replay_one_d
        || source_names.iter().any(|name| name == SPIRAL_FACTOR)
        || !output_names.iter().any(|name| name == SPIRAL_FACTOR)
    {
        return None;
    }
    Some(Dataset {
        path: format!("{STORAGE_AREAS}/{family}/{SPIRAL_FACTOR}"),
        dtype: "<f4".into(),
        shape: vec![count],
        bytes: 0.0_f32.to_le_bytes().repeat(count),
    })
}

fn projected_sampling_units(units: Option<&str>, projection: Option<&str>, replay: bool) -> bool {
    let (Some(units), Some(wkt)) = (units, projection) else {
        return false;
    };
    let wkt = wkt.trim_start();
    let projected = wkt.starts_with("PROJCS[");
    if units.trim().eq_ignore_ascii_case("US Customary") {
        return (projected || (replay && wkt.starts_with("LOCAL_CS[")))
            && wkt.contains(r#"UNIT["Foot_US","#);
    }
    let Some((_, linear_units)) = wkt.rsplit_once("UNIT[") else {
        return false;
    };
    let Some((name, rest)) = linear_units.split_once(',') else {
        return false;
    };
    let metres = matches!(
        name.trim_matches('"').to_ascii_lowercase().as_str(),
        "meter" | "metre"
    ) && rest
        .split([',', ']'])
        .next()
        .and_then(|s| s.trim().parse::<f64>().ok())
        == Some(1.0);
    replay
        && (projected || wkt.starts_with("LOCAL_CS["))
        && (units.trim().eq_ignore_ascii_case("SI Units")
            || units.trim().eq_ignore_ascii_case("SI"))
        && metres
}

fn sampling_polygon(parts: Vec<Vec<[f64; 2]>>, replay: bool) -> Result<Polygon> {
    ensure!(
        !parts.is_empty() && (replay || parts.len() == 1),
        "storage-area associations require single-ring polygons"
    );
    ensure!(
        parts.iter().all(|ring| {
            ring.len() >= 4
                && ring.first() == ring.last()
                && ring.iter().flatten().all(|v| v.is_finite())
        }),
        "storage-area associations require finite closed polygons"
    );
    if replay {
        let min_y = parts
            .iter()
            .flatten()
            .map(|p| p[1])
            .fold(f64::INFINITY, f64::min);
        let signed_area: f64 = parts
            .iter()
            .map(|part| {
                let mut sum = 0.0;
                for edge in part.windows(2) {
                    let [a, b] = [edge[0], edge[1]];
                    sum += ((a[1] - min_y) + (b[1] - min_y)) * (b[0] - a[0]);
                }
                sum * 0.5
            })
            .sum();
        ensure!(
            signed_area.is_finite() && signed_area > 0.0,
            "storage-area replay requires already normalized polygon orientation"
        );
    }
    if parts.len() == 1 {
        return Ok(Polygon::new(parts.into_iter().next().unwrap()));
    }
    let mut boundary: Vec<_> = parts.into_iter().flatten().collect();
    // Sampling uses a single cyclic point sequence. Earlier ring endpoints stay
    // in the sequence, and the final repeated endpoint drops.
    boundary.pop();
    Ok(Polygon::new(boundary))
}

fn classification_pixels(layer: &AssociationLayer, grid: &RasterGrid) -> Result<Vec<i32>> {
    let resample = |source: &PlainLayer| -> Result<Vec<i32>> {
        ensure!(source.raster.is_some(), "missing classification raster");
        let mut ids = Vec::new();
        source.resample(
            grid,
            &mut Vec::new(),
            &mut PaintScratch::default(),
            &mut ids,
            TiffTileRule::Native,
        )?;
        Ok(ids)
    };
    match layer {
        AssociationLayer::Plain(source) => resample(source),
        AssociationLayer::Merged { a, b, merged, .. } => {
            let mut ids = resample(a)?;
            if let Some(b) = b {
                let second = resample(b)?;
                ensure!(ids.len() == second.len(), "classification grids differ");
                for (first, second) in ids.iter_mut().zip(second) {
                    *first = if *first == -1 || second == -1 {
                        -1
                    } else {
                        ensure!(
                            merged.a_index.contains_key(first)
                                && merged.b_index.contains_key(&second),
                            "raster class is missing from a merged dependency"
                        );
                        merged.merge(*first, second)
                    };
                }
            } else {
                ids.iter_mut().for_each(|id| *id = merged.merge(*id, 0));
            }
            Ok(ids)
        }
    }
}

fn merged_sampling_classes(layer: &AssociationLayer) -> Result<Option<Classification>> {
    let AssociationLayer::Merged {
        a,
        b: Some(b),
        merged,
        ..
    } = layer
    else {
        return Ok(None);
    };
    Ok(Some(merge_class_names(
        &a.layer.classification,
        &b.layer.classification,
        merged,
    )?))
}

fn merge_class_names(
    a: &Classification,
    b: &Classification,
    merged: &ras_commander_fast_preprocess_core::landcover::MergedClassifier,
) -> Result<Classification> {
    // The layer lists must agree with the stored classes and their raster ID order.
    for (classification, map) in [(a, &merged.a_index), (b, &merged.b_index)] {
        let ordered =
            std::iter::once(0).chain(classification.ids.iter().copied().filter(|&id| id != 0));
        ensure!(
            ordered
                .enumerate()
                .all(|(index, id)| map.get(&id) == Some(&(index as i32))),
            "merged dependency lists do not match the input class order"
        );
    }
    ensure!(
        merged.b_count as usize == b.len(),
        "invalid second dependency class count"
    );
    let mut names = vec![(0, "NoData".to_owned())];
    for (&aid, a_name) in a.ids.iter().zip(&a.names) {
        for (&bid, b_name) in b.ids.iter().zip(&b.names) {
            let id = merged.merge(aid, bid);
            if id > 0 {
                names.push((id, format!("{a_name} : {b_name}")));
            }
        }
    }
    Ok(Classification::new(names))
}

struct CalibrationRegion {
    polygon: Polygon,
    // Parameter-major, indexed by the input classification's class index.
    values: Vec<Vec<Option<f32>>>,
}

type RasterOverride<'a> = (Vec<bool>, &'a [Vec<Option<f32>>]);

fn prepare_calibration(
    params: &mut ParameterTable,
    classes: &Classification,
    authored: &[(String, Vec<f32>)],
    calibration: FamilyCalibration,
) -> Result<Vec<CalibrationRegion>> {
    for (class, values) in &calibration.base_overrides {
        let Some(index) = classes.index_of_name(class) else {
            continue;
        };
        let Some((_, base)) = authored
            .iter()
            .rev()
            .find(|(name, _)| name.eq_ignore_ascii_case(class))
        else {
            continue;
        };
        for (name, &value) in calibration.base_parameters.iter().zip(values) {
            if let Some(parameter) = params.index_of(name)
                && parameter < base.len()
                && value != -9999.0
            {
                // Replace an authored entry before dropping missing values. A
                // missing class entry does not become a new base parameter.
                params.values[parameter][index] = value;
            }
        }
    }
    ensure!(
        calibration.region_polygons.len() == calibration.regions.len(),
        "calibration regions and polygon counts differ"
    );
    let mut regions = calibration
        .region_polygons
        .into_iter()
        .map(|parts| {
            Ok(CalibrationRegion {
                polygon: sampling_polygon(parts, true)?,
                values: vec![vec![None; classes.len()]; params.names.len()],
            })
        })
        .collect::<Result<Vec<_>>>()?;
    for (name, columns, rows) in calibration.region_values {
        let Some(parameter) = params.index_of(&name) else {
            continue;
        };
        ensure!(
            rows.len() == regions.len(),
            "calibration value and polygon counts differ"
        );
        for (region, row) in regions.iter_mut().zip(rows) {
            for (class, value) in columns.iter().zip(row) {
                if let Some(index) = classes.index_of_name(class)
                    && is_valid_value(value)
                {
                    region.values[parameter][index] = Some(value);
                }
            }
        }
    }
    Ok(regions)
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
    overrides: &[RasterOverride<'_>],
) -> Result<Sample> {
    let count = mask.iter().filter(|&&inside| inside).count();
    ensure!(count > 0, "storage-area polygon covers no sample centers");
    let pixel_weight = 1.0 / count as f64;
    let mut totals = vec![0.0; params.names.len()];
    let mut counts: Vec<(i32, usize)> = Vec::new();
    ensure!(
        ids.len() == mask.len(),
        "classification and polygon grids differ"
    );
    for (pixel, (&id, &inside)) in ids.iter().zip(mask).enumerate() {
        if !inside {
            continue;
        }
        if let Some(index) = class.index_of_id(id) {
            for (parameter, (sum, values)) in totals.iter_mut().zip(&params.values).enumerate() {
                let value = overrides
                    .iter()
                    .find_map(|(covered, columns)| {
                        covered[pixel]
                            .then_some(columns[parameter][index])
                            .flatten()
                    })
                    .unwrap_or(values[index]);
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
    fn additional_methods_keep_their_columns_and_shared_table_types() {
        for (kind, columns) in [
            ("InfiltrationGreenAmpt", GREEN_AMPT),
            ("InfiltrationSCSCurveNumber", CURVE_NUMBER),
        ] {
            assert!(parameter_schema(INFILTRATION, kind, false).is_none());
            assert_eq!(parameter_schema(INFILTRATION, kind, true), Some(columns));
            let names: Vec<_> = columns.iter().map(|name| (*name).to_owned()).collect();
            let tables = products(
                INFILTRATION,
                &names,
                &[Sample {
                    fractions: vec![(8, 1.0)],
                    values: vec![0.0; names.len()],
                }],
                &[("Reset Time".into(), 4.0)],
            )
            .unwrap();
            assert_eq!(tables.len(), names.len() + 4);
            assert_eq!(
                (tables[0].dtype.as_str(), tables[0].shape.as_slice()),
                ("<i4", &[1_usize, 2][..])
            );
            assert_eq!(tables[1].dtype, "<i4");
            assert_eq!(tables[2].dtype, "<f4");
            for (table, name) in tables[3..].iter().zip(names) {
                assert_eq!(table.path, format!("{INFILTRATION}/{name}"));
                assert_eq!(table.dtype, "<f4");
                assert_eq!(table.shape, vec![1]);
            }
            assert_eq!(
                tables.last().unwrap().dtype,
                "[('Name','S10'),('Value','<f4')]"
            );
        }
    }

    #[test]
    fn replay_profiles_distinguish_optional_columns_from_missing_values() {
        let core = CURVE_NUMBER[..2]
            .iter()
            .map(|name| (*name).to_owned())
            .collect::<Vec<_>>();
        assert!(profile_columns_match(CURVE_NUMBER, &core, true));
        assert!(!profile_columns_match(CURVE_NUMBER, &core[..1], true));
        let full = GREEN_AMPT
            .iter()
            .map(|name| (*name).to_owned())
            .collect::<Vec<_>>();
        assert!(profile_columns_match(GREEN_AMPT, &full[..4], true));
        assert!(!profile_columns_match(GREEN_AMPT, &full[..3], true));
    }

    #[test]
    fn implicit_spiral_factor_requires_a_one_d_replay_output_without_a_source_column() {
        let source = [IMPERVIOUS.into()];
        let output = [IMPERVIOUS.into(), SPIRAL_FACTOR.into()];
        let generated = implicit_spiral_factor(IMPERVIOUS, true, &source, &output, 2).unwrap();
        assert_eq!(
            generated.path,
            format!("{STORAGE_AREAS}/{IMPERVIOUS}/{SPIRAL_FACTOR}")
        );
        assert_eq!(generated.dtype, "<f4");
        assert_eq!(generated.shape, [2]);
        assert_eq!(generated.bytes, [0; 8]);
        assert!(implicit_spiral_factor(IMPERVIOUS, false, &source, &output, 2).is_none());
        assert!(implicit_spiral_factor(IMPERVIOUS, true, &source, &source, 2).is_none());
        assert!(implicit_spiral_factor(IMPERVIOUS, true, &output, &output, 2).is_none());
        assert!(implicit_spiral_factor(INFILTRATION, true, &source, &output, 2).is_none());
    }

    #[test]
    fn calibration_uses_authored_base_entries_and_per_parameter_region_priority() {
        let classes = Classification::new([(5, "A".into()), (12, "B".into())]);
        let authored = vec![("A".into(), vec![10.0])];
        let mut params = ParameterTable::from_rows(&classes, vec!["Rate".into()], &authored);
        let ring = || {
            vec![vec![
                [0.0, 0.0],
                [0.0, 1.0],
                [1.0, 1.0],
                [1.0, 0.0],
                [0.0, 0.0],
            ]]
        };
        let regions = prepare_calibration(
            &mut params,
            &classes,
            &authored,
            FamilyCalibration {
                regions: vec![
                    ("First".into(), "Different mesh".into()),
                    ("Second".into(), "".into()),
                ],
                region_polygons: vec![ring(), ring()],
                base_parameters: vec!["Rate".into()],
                base_overrides: vec![("A".into(), vec![20.0]), ("B".into(), vec![123.0])],
                region_values: vec![(
                    "Rate".into(),
                    vec!["A".into(), "B".into()],
                    vec![vec![0.0, -9999.0], vec![40.0, 60.0]],
                )],
            },
        )
        .unwrap();
        assert_eq!(params.values[0][classes.index_of_id(5).unwrap()], 20.0);
        assert!(params.values[0][classes.index_of_id(12).unwrap()].is_nan());
        let masks = [
            (vec![true, true, false, false], regions[0].values.as_slice()),
            (vec![true, true, false, false], regions[1].values.as_slice()),
        ];
        let sample =
            sample_polygon(&[5, 12, 5, 12], &[true; 4], &classes, &params, &masks).unwrap();
        assert_eq!(sample.values, [20.0]);
        assert_eq!(sample.fractions, [(5, 0.5), (12, 0.5)]);
    }

    #[test]
    fn multipart_sampling_connects_stored_rings_in_order() {
        let outer = vec![
            [0.0, 0.0],
            [0.0, 10.0],
            [10.0, 10.0],
            [10.0, 0.0],
            [0.0, 0.0],
        ];
        let hole = vec![[3.0, 3.0], [7.0, 3.0], [7.0, 7.0], [3.0, 7.0], [3.0, 3.0]];
        assert!(sampling_polygon(vec![outer.clone(), hole.clone()], false).is_err());
        let flat = sampling_polygon(vec![outer, hole], true).unwrap();
        assert_eq!(flat.points[4..6], [[0.0, 0.0], [3.0, 3.0]]);
        assert_eq!(flat.points[8..], [[3.0, 7.0], [0.0, 0.0]]);
        let grid = RasterGrid::new(10, 10, 10.0, 0.0, 10.0, 0.0);
        let mut mask = vec![false; grid.cell_count()];
        assert!(flat.rasterize(&grid, &mut mask, &mut RasterizeScratch::default()));
        // The connecting edges exclude this pixel below the stored inner ring.
        assert!(!mask[grid.cell_index(7, 1) as usize]);
        assert!(mask[grid.cell_index(7, 8) as usize]);
    }

    #[test]
    fn metric_replay_uses_unscaled_project_coordinates() {
        let metres = Some(r#"PROJCS["Example",UNIT["metre",1.0]]"#);
        let label = Some("SI Units");
        assert!(!projected_sampling_units(label, metres, false));
        assert!(projected_sampling_units(label, metres, true));
        assert!(!projected_sampling_units(
            Some("US Customary"),
            metres,
            true
        ));
        assert!(!projected_sampling_units(
            label,
            Some(r#"PROJCS["Example",UNIT["metre",0.3048]]"#),
            true
        ));
    }

    #[test]
    fn merged_classes_use_dependency_ids_and_axis_order() {
        use ras_commander_fast_preprocess_core::landcover::MergedClassifier;
        let a = Classification::new([
            (0, "NoData".into()),
            (18, "Grass".into()),
            (7, "Forest".into()),
        ]);
        let b = Classification::new([(0, "NoData".into()), (9, "A".into()), (17, "B".into())]);
        let merged = MergedClassifier::new(&a, &b, &a.names, &b.names);
        let combined = merge_class_names(&a, &b, &merged).unwrap();
        assert_eq!(merged.merge(18, 17), 5);
        assert_eq!(combined.id_of_name("Grass : B"), Some(5));
        assert_eq!(combined.id_of_name("Forest : A"), Some(7));
        let alternate =
            MergedClassifier::new(&a, &b, &a.names, &["NoData".into(), "B".into(), "A".into()]);
        assert!(merge_class_names(&a, &b, &alternate).is_err());
    }

    #[test]
    fn polygon_sampling_keeps_first_seen_classes_and_weights_all_covered_pixels() {
        let classes = Classification::new([(2, "Soil A".into()), (9, "Soil B".into())]);
        let params = ParameterTable::from_rows(
            &classes,
            vec!["Parameter".into()],
            &[("Soil A".into(), vec![9.0])],
        );
        let sample = sample_polygon(
            &[2, 9, 2, 9],
            &[false, true, true, true],
            &classes,
            &params,
            &[],
        )
        .unwrap();
        assert_eq!(sample.fractions, [(9, 2.0 / 3.0), (2, 1.0 / 3.0)]);
        assert_eq!(sample.values, [3.0]);
    }
}
