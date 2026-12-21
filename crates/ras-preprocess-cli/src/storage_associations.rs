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
    landcover::{ClassificationLayerFile, read_polygons},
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

fn parameter_schema(family: &str, layer_type: &str) -> Option<&'static [&'static str]> {
    match (family, LayerType::from_lc_type(layer_type)) {
        (INFILTRATION, LayerType::DeficitConstant) => Some(DEFICIT_CONSTANT),
        (INFILTRATION, LayerType::ScsCurveNumber) => Some(CURVE_NUMBER),
        (INFILTRATION, LayerType::GreenAmpt) => Some(GREEN_AMPT),
        (IMPERVIOUS, _) if layer_type == "LandCover" => Some(PERCENT_IMPERVIOUS_COLUMNS),
        _ => None,
    }
}

fn qualified_layer(layer: &AssociationLayer, family: &str, schema: &[&str]) -> bool {
    match (layer, family) {
        (AssociationLayer::Merged { a, b: None, .. }, INFILTRATION) => {
            (schema == DEFICIT_CONSTANT || schema == GREEN_AMPT)
                && a.file.lc_type == "Soils"
                && a.file.classification_polygons.is_empty()
        }
        (AssociationLayer::Merged { a, b: Some(b), .. }, INFILTRATION) => {
            schema == CURVE_NUMBER
                && a.file.lc_type == "LandCover"
                && b.file.lc_type == "Soils"
                && a.file.classification_polygons.is_empty()
                && b.file.classification_polygons.is_empty()
        }
        (AssociationLayer::Plain(_), IMPERVIOUS) => true,
        _ => false,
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
    fn read(dir: &Path, canonical_dir: &Path, reference: &str) -> Result<(PathBuf, Self)> {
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
            dependencies.len() <= 2,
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
    if let Ok(info) = file.dataset(&format!("{STORAGE_AREAS}/Polygon Info")) {
        ensure!(
            matches!(info.shape(), [_, 4]),
            "storage-area Polygon Info requires four columns"
        );
        ensure!(
            info.read_array::<i32>()?
                .iter()
                .skip(3)
                .step_by(4)
                .all(|count| *count <= 1),
            "multipart storage-area polygons require native preprocessing"
        );
    }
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
    if !configured.is_empty() {
        check_calibration_groups(&configured, &geom.member_names()?.0)?;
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
        "storage-area associations require US survey feet and a supported coordinate system"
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
        let layer_meta = ClassificationLayerFile::open(&path)
            .with_context(|| format!("opening storage-area {name} layer {}", path.display()))?;
        check_layer_file_crs(root.projection.as_deref(), &layer_meta, name)?;
        let layer = AssociationLayer::open(&path)
            .with_context(|| format!("opening storage-area {name} layer {}", path.display()))?;
        let layer_file = layer.file();
        let expected = parameter_schema(name, &layer_file.lc_type)
            .with_context(|| format!("{name}: unsupported storage-area classification layer"))?;
        let additional_method = expected == GREEN_AMPT || expected == CURVE_NUMBER;
        if !qualification_replay {
            ensure!(
                qualified_layer(&layer, name, expected),
                "{name}: unsupported storage-area classification layer"
            );
            if additional_method {
                ensure!(
                    root.file_version.as_deref() == Some(crate::scope::XS_FILE_VERSION)
                        && attrs
                            .get("Complete Geometry")
                            .and_then(AttrValue::as_str)
                            .is_some_and(|value| value.trim().eq_ignore_ascii_case("true")),
                    "{name}: storage-area associations require a completed HEC-RAS 7.0.2 geometry"
                );
            }
        } else {
            ensure!(
                matches!(
                    (&layer, name),
                    (AssociationLayer::Merged { .. }, INFILTRATION)
                        | (AssociationLayer::Plain(_), IMPERVIOUS)
                ),
                "{name}: unsupported storage-area classification layer"
            );
        }
        if additional_method && !qualification_replay {
            for polygon in &polygons {
                ensure!(
                    polygon.area().is_finite() && polygon.area() > 0.0,
                    "storage-area associations require already normalized polygon orientation"
                );
            }
        }
        let combined = merged_sampling_classes(&layer)?;
        let class = combined.as_ref().unwrap_or_else(|| layer.classification());
        let params = ParameterTable::from_rows(
            class,
            layer_file.parameter_names.clone(),
            &layer_file.variables,
        );
        ensure!(
            profile_columns_match(expected, &params.names, qualification_replay),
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
                let ids = classification_pixels(&layer, &grid)?;
                sample_polygon(&ids, &mask, class, &params)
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

// Some 1D carriers store the land-cover default even when there is no source column.
// The default is computed from the established schema without reading the table's values.
fn implicit_spiral_factor(
    family: &str,
    qualified_one_d: bool,
    source_names: &[String],
    output_names: &[String],
    count: usize,
) -> Option<Dataset> {
    if family != IMPERVIOUS
        || !qualified_one_d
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

fn wkt_crs_family(wkt: &str) -> &'static str {
    let wkt = wkt.trim();
    if wkt.starts_with("PROJCS[") {
        "PROJCS"
    } else if wkt.starts_with("LOCAL_CS[") {
        "LOCAL_CS"
    } else if wkt.starts_with("GEOGCS[") {
        "GEOGCS"
    } else {
        "OTHER"
    }
}

fn wkt_top_fields(body: &str) -> Option<Vec<&str>> {
    let mut quoted = false;
    let mut depth = 0_usize;
    let mut start = 0;
    let mut fields = Vec::new();
    for (i, ch) in body.char_indices().chain([(body.len(), ',')]) {
        match ch {
            '"' => quoted = !quoted,
            '[' if !quoted => depth += 1,
            ']' if !quoted => depth = depth.checked_sub(1)?,
            ',' if !quoted && depth == 0 => {
                fields.push(body[start..i].trim());
                start = i + 1;
            }
            _ => {}
        }
    }
    if quoted || depth != 0 {
        None
    } else {
        Some(fields)
    }
}

fn wkt_unquote(text: &str) -> Option<&str> {
    text.trim().strip_prefix('"')?.strip_suffix('"')
}

fn parse_projcs_signature(wkt: &str) -> Option<(String, BTreeMap<String, f64>)> {
    let body = wkt.trim().strip_prefix("PROJCS[")?.strip_suffix(']')?;
    let scale = projected_foot_scale(body)?;
    if (scale - 1200.0 / 3937.0).abs() > 5.0e-11 {
        return None;
    }
    let mut projection = None;
    let mut params = BTreeMap::new();
    for field in wkt_top_fields(body)? {
        let Some((key, value)) = field.split_once('[') else {
            continue;
        };
        let Some(inner) = value.strip_suffix(']') else {
            continue;
        };
        match key.trim() {
            "PROJECTION" => {
                let name = wkt_unquote(inner.split(',').next()?)?;
                projection = Some(name.to_ascii_lowercase());
            }
            "PARAMETER" => {
                let (name, val) = inner.split_once(',')?;
                let name = wkt_unquote(name)?.to_ascii_lowercase();
                let number = val.trim().parse::<f64>().ok()?;
                if !number.is_finite() {
                    return None;
                }
                params.insert(name, number);
            }
            _ => {}
        }
    }
    Some((projection.unwrap_or_default(), params))
}

fn param_close(a: f64, b: f64) -> bool {
    let diff = (a - b).abs();
    diff <= 1.0e-4 || diff <= 1.0e-9 * a.abs().max(b.abs())
}

fn projcs_definitions_compatible(geom_wkt: &str, layer_wkt: &str) -> bool {
    let (Some((g_proj, mut g_params)), Some((l_proj, mut l_params))) = (
        parse_projcs_signature(geom_wkt),
        parse_projcs_signature(layer_wkt),
    ) else {
        return false;
    };
    if g_proj != l_proj {
        return false;
    }
    // Conic projections may list standard_parallel_1 and standard_parallel_2 in either order.
    let g_sp = (
        g_params.remove("standard_parallel_1"),
        g_params.remove("standard_parallel_2"),
    );
    let l_sp = (
        l_params.remove("standard_parallel_1"),
        l_params.remove("standard_parallel_2"),
    );
    let sp_ok = match (g_sp, l_sp) {
        ((None, None), (None, None)) => true,
        ((Some(a1), Some(a2)), (Some(b1), Some(b2))) => {
            (param_close(a1, b1) && param_close(a2, b2))
                || (param_close(a1, b2) && param_close(a2, b1))
        }
        ((Some(a), None), (Some(b), None)) | ((None, Some(a)), (None, Some(b))) => {
            param_close(a, b)
        }
        _ => false,
    };
    if !sp_ok || g_params.len() != l_params.len() {
        return false;
    }
    g_params
        .iter()
        .all(|(key, &gv)| l_params.get(key).is_some_and(|&lv| param_close(gv, lv)))
}

fn crs_family_compatible(geom_projection: Option<&str>, layer_projection: Option<&str>) -> bool {
    let Some(layer_wkt) = layer_projection.map(str::trim).filter(|s| !s.is_empty()) else {
        return true;
    };
    let Some(geom_wkt) = geom_projection.map(str::trim).filter(|s| !s.is_empty()) else {
        return false;
    };
    let geom_kind = wkt_crs_family(geom_wkt);
    let layer_kind = wkt_crs_family(layer_wkt);
    match (geom_kind, layer_kind) {
        ("PROJCS", "PROJCS") => projcs_definitions_compatible(geom_wkt, layer_wkt),
        ("LOCAL_CS", "LOCAL_CS") => {
            projected_sampling_units(Some("US Customary"), Some(layer_wkt), true)
        }
        _ => false,
    }
}

fn check_layer_file_crs(
    geom_projection: Option<&str>,
    layer: &ClassificationLayerFile,
    family: &str,
) -> Result<()> {
    let check_one = |proj: Option<&str>| -> Result<()> {
        ensure!(
            crs_family_compatible(geom_projection, proj),
            "{family}: association layer CRS does not match the geometry coordinate system"
        );
        Ok(())
    };
    check_one(layer.projection.as_deref())?;
    for (dep_path, _) in &layer.virtual_dependencies {
        let dep = ClassificationLayerFile::open(dep_path).with_context(|| {
            format!(
                "opening storage-area {family} dependency {}",
                dep_path.display()
            )
        })?;
        check_one(dep.projection.as_deref())?;
    }
    Ok(())
}

pub(crate) fn projected_sampling_units(
    units: Option<&str>,
    projection: Option<&str>,
    allow_local: bool,
) -> bool {
    let (Some(units), Some(wkt)) = (units, projection) else {
        return false;
    };
    let wkt = wkt.trim();
    let body = wkt
        .strip_prefix("PROJCS[")
        .or_else(|| allow_local.then(|| wkt.strip_prefix("LOCAL_CS[")).flatten())
        .and_then(|wkt| wkt.strip_suffix(']'));
    units.trim().eq_ignore_ascii_case("US Customary")
        && body.and_then(projected_foot_scale).is_some_and(|scale| {
            // Accept the source WKT rounded to ten decimal places.
            (scale - 1200.0 / 3937.0).abs() <= 5.0e-11
        })
}

// GEOGCS and its angular UNIT are nested inside the projected CRS.
fn projected_foot_scale(body: &str) -> Option<f64> {
    let mut quoted = false;
    let mut depth = 0_usize;
    let mut start = 0;
    let mut scale = None;
    for (i, ch) in body.char_indices().chain([(body.len(), ',')]) {
        match ch {
            '"' => quoted = !quoted,
            '[' if !quoted => depth += 1,
            ']' if !quoted => depth = depth.checked_sub(1)?,
            ',' if !quoted && depth == 0 => {
                let field = body[start..i].trim();
                start = i + 1;
                if let Some((key, value)) = field.split_once('[')
                    && key.trim_end() == "UNIT"
                {
                    let (name, rest) = value.strip_suffix(']')?.split_once(',')?;
                    let number = rest.split(',').next()?.trim().parse::<f64>().ok()?;
                    if name.trim() != r#""Foot_US""# || scale.replace(number).is_some() {
                        return None;
                    }
                }
            }
            _ => {}
        }
    }
    if quoted || depth != 0 { None } else { scale }
}

fn sampling_polygon(parts: Vec<Vec<[f64; 2]>>, require_normalized: bool) -> Result<Polygon> {
    let [ring]: [Vec<[f64; 2]>; 1] = parts
        .try_into()
        .map_err(|_| anyhow::anyhow!("storage-area associations require single-ring polygons"))?;
    ensure!(
        ring.len() >= 4
            && ring.first() == ring.last()
            && ring.iter().flatten().all(|v| v.is_finite()),
        "storage-area associations require finite closed polygons"
    );
    let polygon = Polygon::new(ring);
    if require_normalized {
        let area = polygon.area();
        ensure!(
            area.is_finite() && area > 0.0,
            "storage-area associations require already normalized polygon orientation"
        );
    }
    Ok(polygon)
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

fn check_calibration_groups(configured: &[(&str, &str)], groups: &[String]) -> Result<()> {
    for (family, _) in configured {
        ensure!(
            !groups.iter().any(|group| group == family),
            "{family}: storage-area calibration overrides require native preprocessing"
        );
    }
    Ok(())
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
    ensure!(
        ids.len() == mask.len(),
        "classification and polygon grids differ"
    );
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
    fn additional_methods_keep_their_columns_and_shared_table_types() {
        for (kind, columns) in [
            ("InfiltrationGreenAmpt", GREEN_AMPT),
            ("InfiltrationSCSCurveNumber", CURVE_NUMBER),
        ] {
            assert_eq!(parameter_schema(INFILTRATION, kind), Some(columns));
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
    fn implicit_spiral_factor_requires_a_one_d_output_without_a_source_column() {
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
    fn calibration_refusal_is_limited_to_configured_storage_area_families() {
        for family in FAMILIES {
            let configured = [(family, "classification.hdf")];
            assert!(check_calibration_groups(&configured, &[]).is_ok());
            let error = check_calibration_groups(&configured, &[family.into()]).unwrap_err();
            assert_eq!(
                error.to_string(),
                format!(
                    "{family}: storage-area calibration overrides require native preprocessing"
                )
            );
            assert!(check_calibration_groups(&[], &[family.into()]).is_ok());
        }
    }

    #[test]
    fn multipart_storage_area_sampling_is_refused_in_normal_and_replay_modes() {
        let outer = vec![
            [0.0, 0.0],
            [0.0, 10.0],
            [10.0, 10.0],
            [10.0, 0.0],
            [0.0, 0.0],
        ];
        let hole = vec![[3.0, 3.0], [7.0, 3.0], [7.0, 7.0], [3.0, 7.0], [3.0, 3.0]];
        for replay in [false, true] {
            assert!(sampling_polygon(vec![outer.clone()], replay).is_ok());
            let error = sampling_polygon(vec![outer.clone(), hole.clone()], replay).unwrap_err();
            assert!(error.to_string().contains("single-ring polygons"));
        }
    }

    #[test]
    fn storage_area_associations_refuse_si_even_in_comparison_replay() {
        let metres = Some(r#"PROJCS["Example",UNIT["metre",1.0]]"#);
        let feet = Some(r#"PROJCS["Example",UNIT["Foot_US",0.3048006096012192]]"#);
        let local_feet = Some(r#"LOCAL_CS["Example",UNIT["Foot_US",0.3048006096012192]]"#);
        for replay in [false, true] {
            assert!(!projected_sampling_units(Some("SI Units"), metres, replay));
            assert!(!projected_sampling_units(Some("SI"), feet, replay));
            assert!(!projected_sampling_units(
                Some("US Customary"),
                metres,
                replay
            ));
            assert!(projected_sampling_units(Some("US Customary"), feet, replay));
        }
        assert!(!projected_sampling_units(
            Some("US Customary"),
            local_feet,
            false
        ));
        assert!(projected_sampling_units(
            Some("US Customary"),
            local_feet,
            true
        ));
    }

    #[test]
    fn mismatched_geometry_and_association_layer_crs_families_are_refused() {
        let proj_pa = Some(
            r#"PROJCS["NAD_1983_StatePlane_Pennsylvania_North_FIPS_3701_Feet",GEOGCS["GCS_North_American_1983",DATUM["D_North_American_1983",SPHEROID["GRS_1980",6378137.0,298.257222101]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",1968500.0],PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",-77.75],PARAMETER["Standard_Parallel_1",40.88333333333333],PARAMETER["Standard_Parallel_2",41.95],PARAMETER["Latitude_Of_Origin",40.16666666666666],UNIT["Foot_US",0.3048006096012192]]"#,
        );
        let proj_la_geom = Some(
            r#"PROJCS["NAD_1983_2011_StatePlane_South_FIPS_1702_Ft_US",GEOGCS["GCS_NAD_1983_2011",DATUM["D_NAD_1983_2011",SPHEROID["GRS_1980",6378137.0,298.257222101]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",3280833.333333333],PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",-91.33333333333333],PARAMETER["Standard_Parallel_1",29.3],PARAMETER["Standard_Parallel_2",30.7],PARAMETER["Latitude_Of_Origin",28.5],UNIT["Foot_US",0.3048006096012192]]"#,
        );
        let proj_la_soils = Some(
            r#"PROJCS["NAD83 / FIPS 1702 South (ftUS)",GEOGCS["GCS_North_American_1983",DATUM["D_North_American_1983",SPHEROID["GRS_1980",6378137,298.257222101]],PRIMEM["Greenwich",0],UNIT["Degree",0.017453292519943295]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["standard_parallel_1",30.7],PARAMETER["standard_parallel_2",29.3],PARAMETER["latitude_of_origin",28.5],PARAMETER["central_meridian",-91.33333333333333],PARAMETER["false_easting",3280833.333300001],PARAMETER["false_northing",0],UNIT["Foot_US",0.30480060960121924]]"#,
        );
        let proj_pa_metres = Some(
            r#"PROJCS["NAD_1983_StatePlane_Pennsylvania_North_FIPS_3701_Metres",PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",600000.0],PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",-77.75],PARAMETER["Standard_Parallel_1",40.88333333333333],PARAMETER["Standard_Parallel_2",41.95],PARAMETER["Latitude_Of_Origin",40.16666666666666],UNIT["metre",1.0]]"#,
        );
        let local_ft = Some(r#"LOCAL_CS["Example",UNIT["Foot_US",0.3048006096012192]]"#);
        let local_m = Some(r#"LOCAL_CS["Example",UNIT["metre",1.0]]"#);
        let geog = Some(r#"GEOGCS["GCS_WGS_1984",UNIT["Degree",0.0174532925199433]]"#);

        // LOCAL_CS geometry paired with a projected, geographic, or metre-local layer is refused.
        assert!(!crs_family_compatible(local_ft, proj_pa));
        assert!(!crs_family_compatible(local_ft, geog));
        assert!(!crs_family_compatible(local_ft, local_m));
        // Projected geometry paired with local, geographic, metre-projected, or a different zone is refused.
        assert!(!crs_family_compatible(proj_pa, local_ft));
        assert!(!crs_family_compatible(proj_pa, geog));
        assert!(!crs_family_compatible(proj_pa, proj_pa_metres));
        assert!(!crs_family_compatible(proj_pa, proj_la_geom));
        // Equivalent projected survey-foot definitions (including swapped conic parallels) and matching local pass.
        assert!(crs_family_compatible(proj_la_geom, proj_la_soils));
        assert!(crs_family_compatible(proj_pa, proj_pa));
        assert!(crs_family_compatible(local_ft, local_ft));
        assert!(crs_family_compatible(local_ft, None));
        assert!(crs_family_compatible(proj_pa, None));
    }

    #[test]
    fn projected_sampling_requires_the_root_us_survey_foot_scale() {
        let accepts = |wkt| projected_sampling_units(Some("US Customary"), Some(wkt), false);
        assert!(accepts(
            r#"PROJCS["Example", GEOGCS["G",UNIT["Degree",0.017]],UNIT ["Foot_US",0.3048006096,AUTHORITY["EPSG","9003"]]]"#
        ));
        for wkt in [
            r#"PROJCS["Example",UNIT["Foot_US",1]]"#,
            r#"PROJCS["Example",UNIT["Foot_US",0.3048]]"#,
            r#"PROJCS["Example",UNIT["Foot_US",NaN]]"#,
            r#"PROJCS["Example",GEOGCS["G",UNIT["Foot_US",0.3048006096]],UNIT["metre",1]]"#,
            r#"PROJCS["Example",GEOGCS["G",UNIT["Foot_US",0.3048006096]]]"#,
            r#"PROJCS["Example",UNIT["Foot_US",0.3048006096],UNIT["Foot_US",0.3048006096]]"#,
        ] {
            assert!(!accepts(wkt), "{wkt}");
        }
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
        let sample =
            sample_polygon(&[2, 9, 2, 9], &[false, true, true, true], &classes, &params).unwrap();
        assert_eq!(sample.fractions, [(9, 2.0 / 3.0), (2, 1.0 / 3.0)]);
        assert_eq!(sample.values, [3.0]);
    }
}

#[cfg(test)]
mod census_tests {
    use super::*;

    #[test]
    fn census_storage_polygon_info_rejects_multipart_and_short_rows() {
        use ras_commander_fast_preprocess_hdf::GeometryHdf;
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("Storage.g01.hdf");
        for (cols, data, reason) in [
            (0, vec![], None),
            (4, vec![0_i32, 5, 0, 1], None),
            (
                4,
                vec![0, 10, 0, 2],
                Some("multipart storage-area polygons"),
            ),
            (3, vec![0, 5, 0], Some("Polygon Info requires four columns")),
        ] {
            let datasets = if cols == 0 {
                Vec::new()
            } else {
                vec![ras_commander_fast_preprocess_stage4::h5write::Dataset {
                    name: "Geometry/Storage Areas/Polygon Info".into(),
                    dtype: ras_commander_fast_preprocess_stage4::h5write::H5Type::Int {
                        size: 4,
                        signed: true,
                    },
                    shape: Some(vec![1, cols]),
                    max_shape: None,
                    data: data.into_iter().flat_map(i32::to_le_bytes).collect(),
                    fill: vec![0; 4],
                    storage: Default::default(),
                    attrs: Vec::new(),
                }]
            };
            let file = ras_commander_fast_preprocess_stage4::h5write::File {
                datasets,
                attrs: Vec::new(),
                group_attrs: vec![("Geometry".into(), Vec::new())],
            };
            std::fs::write(
                &path,
                ras_commander_fast_preprocess_stage4::h5write::encode(&file),
            )
            .unwrap();
            let hdf = GeometryHdf::open(&path).unwrap();
            for (one_d, replay) in [(false, false), (true, true)] {
                let result = compute(&hdf, !one_d, one_d, replay);
                if let Some(reason) = reason {
                    let err = result.err().unwrap();
                    assert!(err.to_string().contains(reason), "{err:#}");
                } else {
                    assert!(result.is_ok());
                }
            }
        }
    }
}
