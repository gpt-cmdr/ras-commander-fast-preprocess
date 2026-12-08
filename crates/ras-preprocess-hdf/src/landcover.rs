//! Stage 2 inputs: land cover / classification layer HDFs and the geometry land cover
//! calibration tables, plus generic reads of the Stage 2 output datasets for parity checks.
//!
//! A classification layer HDF (`LandCover.hdf`, `Infiltration.hdf`,...) holds
//! `Raster Map (ID, Name)`, `Variables (Name, <one f32 column per parameter>)`, optional
//! `Properties (Name, Value)`, optional `Classification Polygons`, and for a virtual
//! (merged) layer the root attributes `Virtual Dependencies` / `Virtual Dependency Types` and
//! the `Dependency Classifications` name lists. Its raster is the sibling `.tif` of the same
//! stem.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use hdf5_reader::{Datatype, Hdf5File};

use crate::attrs::{AttrValue, decode_attributes, decode_compound_records, dtype_name};
use crate::error::{Error, Result};
use crate::reader::{Element, GeometryHdf};

/// A compound dataset: field names in stored order and one map per record.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CompoundTable {
    pub fields: Vec<String>,
    pub rows: Vec<BTreeMap<String, AttrValue>>,
}

impl CompoundTable {
    pub fn text(&self, row: usize, field: &str) -> String {
        self.rows[row]
            .get(field)
            .and_then(AttrValue::as_str)
            .unwrap_or_default()
            .to_string()
    }

    pub fn f32(&self, row: usize, field: &str) -> f32 {
        self.rows[row]
            .get(field)
            .and_then(AttrValue::as_f32)
            .unwrap_or(f32::NAN)
    }

    pub fn i64(&self, row: usize, field: &str) -> Option<i64> {
        self.rows[row].get(field).and_then(AttrValue::as_i64)
    }
}

/// Read a compound dataset; `None` when it does not exist.
pub fn read_compound(file: &Hdf5File, path: &str) -> Result<Option<CompoundTable>> {
    let Ok(ds) = file.dataset(path) else {
        return Ok(None);
    };
    let Datatype::Compound { fields, .. } = ds.dtype() else {
        return Err(Error::Dtype {
            path: path.into(),
            expected: "compound".into(),
            found: dtype_name(ds.dtype()),
        });
    };
    let names = fields.iter().map(|f| f.name.clone()).collect();
    let raw = ds.read_raw_bytes().map_err(|e| Error::hdf5(path, e))?;
    let rows = decode_compound_records(&raw, ds.dtype()).unwrap_or_default();
    Ok(Some(CompoundTable {
        fields: names,
        rows,
    }))
}

/// Read a numeric dataset of exactly element type `T` (any shape, flattened).
pub fn read_flat<T: Element>(file: &Hdf5File, path: &str) -> Result<Option<(Vec<u64>, Vec<T>)>> {
    let Ok(ds) = file.dataset(path) else {
        return Ok(None);
    };
    if !T::matches(ds.dtype()) {
        return Err(Error::Dtype {
            path: path.into(),
            expected: T::DTYPE.into(),
            found: dtype_name(ds.dtype()),
        });
    }
    let shape = ds.shape().to_vec();
    let n = shape.iter().product::<u64>() as usize;
    let mut out = vec![T::default(); n];
    if n > 0 {
        ds.read_into(&mut out).map_err(|e| Error::hdf5(path, e))?;
    }
    Ok(Some((shape, out)))
}

/// A one-dimensional integer dataset of any stored width, widened to `i64`.
pub fn read_integers(file: &Hdf5File, path: &str) -> Result<Option<Vec<i64>>> {
    let Ok(ds) = file.dataset(path) else {
        return Ok(None);
    };
    let dtype = ds.dtype().clone();
    let raw = ds.read_raw_bytes().map_err(|e| Error::hdf5(path, e))?;
    match dtype {
        Datatype::FixedPoint { size, .. } => Ok(Some(
            raw.chunks_exact(usize::from(size))
                .filter_map(|c| crate::attrs::decode_scalar(c, &dtype).and_then(|v| v.as_i64()))
                .collect(),
        )),
        // Legacy layers store `IDs` as an 8-bit bitfield (little-endian unsigned).
        Datatype::Bitfield { size, .. } => Ok(Some(
            raw.chunks_exact(usize::from(size))
                .map(|c| {
                    c.iter()
                        .rev()
                        .fold(0i64, |acc, b| (acc << 8) | i64::from(*b))
                })
                .collect(),
        )),
        other => Err(Error::Dtype {
            path: path.into(),
            expected: "integer".into(),
            found: dtype_name(&other),
        }),
    }
}

/// A one-dimensional fixed-length string dataset.
pub fn read_fixed_strings(file: &Hdf5File, path: &str) -> Result<Option<Vec<String>>> {
    let Ok(ds) = file.dataset(path) else {
        return Ok(None);
    };
    let dtype = ds.dtype().clone();
    let Datatype::String {
        size: hdf5_reader::StringSize::Fixed(n),
        ..
    } = dtype
    else {
        return Err(Error::Dtype {
            path: path.into(),
            expected: "fixed string".into(),
            found: dtype_name(&dtype),
        });
    };
    let raw = ds.read_raw_bytes().map_err(|e| Error::hdf5(path, e))?;
    Ok(Some(
        raw.chunks_exact(n as usize)
            .filter_map(|c| {
                crate::attrs::decode_scalar(c, &dtype).and_then(|v| v.as_str().map(str::to_string))
            })
            .collect(),
    ))
}

/// Polygon features of a group with `Polygon Info` (`[point start, point count, part start,
/// part count]`), `Polygon Parts` (`[point start within the feature, point count]`) and
/// `Polygon Points`: one list of rings per feature.
pub fn read_polygons(file: &Hdf5File, group: &str) -> Result<Vec<Vec<Vec<[f64; 2]>>>> {
    let info = read_flat::<i32>(file, &format!("{group}/Polygon Info"))?;
    let parts = read_flat::<i32>(file, &format!("{group}/Polygon Parts"))?;
    let points = read_flat::<f64>(file, &format!("{group}/Polygon Points"))?;
    let (Some((_, info)), Some((_, parts)), Some((_, points))) = (info, parts, points) else {
        return Ok(Vec::new());
    };
    let pt = |i: usize| [points[2 * i], points[2 * i + 1]];
    let npts = points.len() / 2;
    let mut out = Vec::with_capacity(info.len() / 4);
    for f in info.chunks_exact(4) {
        let (p0, part0, nparts) = (f[0] as usize, f[2] as usize, f[3] as usize);
        let mut rings = Vec::with_capacity(nparts);
        for k in part0..part0 + nparts {
            let (s, n) = (parts[2 * k] as usize, parts[2 * k + 1] as usize);
            let start = p0 + s;
            if start + n > npts {
                return Err(Error::invalid(
                    group,
                    format!("part {k} exceeds the points"),
                ));
            }
            rings.push((start..start + n).map(pt).collect());
        }
        out.push(rings);
    }
    Ok(out)
}

/// One classification layer HDF.
#[derive(Debug, Clone, Default)]
pub struct ClassificationLayerFile {
    pub path: PathBuf,
    /// Root `LC Type` (`LandCover`, `Soils`, `InfiltrationSCSCurveNumber`,...).
    pub lc_type: String,
    /// Root `Projection` WKT when stored on the classification layer HDF.
    pub projection: Option<String>,
    /// `Raster Map`: `(ID, Name)` in stored order.
    pub raster_map: Vec<(i32, String)>,
    /// `Variables` parameter column names (after `Name`), in stored order.
    pub parameter_names: Vec<String>,
    /// `Variables` rows: class name and one value per parameter column.
    pub variables: Vec<(String, Vec<f32>)>,
    /// `Properties` rows.
    pub properties: Vec<(String, f32)>,
    /// `Classification Polygons`: class name and rings per feature, in stored order.
    pub classification_polygons: Vec<(String, Vec<Vec<[f64; 2]>>)>,
    /// Virtual dependencies resolved against the layer file's folder, with their types.
    pub virtual_dependencies: Vec<(PathBuf, String)>,
    /// `Dependency Classifications`: one name list per dependency column (empty names dropped).
    pub dependency_classifications: Vec<(String, Vec<String>)>,
}

impl ClassificationLayerFile {
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let file = Hdf5File::open(&path).map_err(|e| Error::hdf5(path.display().to_string(), e))?;
        let root = file.root_group().map_err(|e| Error::hdf5("/", e))?;
        let attrs = decode_attributes(&root.attributes().map_err(|e| Error::hdf5("/", e))?);
        let texts = |k: &str| {
            attrs
                .get(k)
                .and_then(AttrValue::as_texts)
                .unwrap_or_default()
        };
        let lc_type = attrs
            .get("LC Type")
            .and_then(AttrValue::as_str)
            .unwrap_or_default()
            .to_string();
        let projection = attrs
            .get("Projection")
            .and_then(AttrValue::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_string);
        let dir = path.parent().map(Path::to_path_buf).unwrap_or_default();
        let deps = texts("Virtual Dependencies");
        let dep_types = texts("Virtual Dependency Types");
        let virtual_dependencies = deps
            .iter()
            .enumerate()
            .map(|(i, d)| {
                (
                    resolve_relative(&dir, d),
                    dep_types.get(i).cloned().unwrap_or_default(),
                )
            })
            .collect();

        let mut out = Self {
            path,
            lc_type,
            projection,
            virtual_dependencies,
            ..Default::default()
        };
        if let Some(t) = read_compound(&file, "Raster Map")? {
            out.raster_map = (0..t.rows.len())
                .map(|r| (t.i64(r, "ID").unwrap_or(0) as i32, t.text(r, "Name")))
                .collect();
        }
        if out.raster_map.is_empty() {
            // Legacy (pre-2.0) land cover layer: parallel `IDs`, `Names`, `ManningsN` datasets.
            let ids = read_integers(&file, "IDs")?;
            let names = read_fixed_strings(&file, "Names")?;
            if let (Some(ids), Some(names)) = (ids, names) {
                out.raster_map = ids
                    .iter()
                    .zip(&names)
                    .map(|(i, n)| (*i as i32, n.clone()))
                    .collect();
                if let Some((_, n)) = read_flat::<f32>(&file, "ManningsN")? {
                    out.parameter_names = vec!["ManningsN".into()];
                    out.variables = names
                        .iter()
                        .zip(n)
                        .map(|(name, v)| (name.clone(), vec![v]))
                        .collect();
                }
            }
        }
        if let Some(t) = read_compound(&file, "Variables")? {
            out.parameter_names = t
                .fields
                .iter()
                .filter(|f| f.as_str() != "Name")
                .cloned()
                .collect();
            out.variables = (0..t.rows.len())
                .map(|r| {
                    (
                        t.text(r, "Name"),
                        out.parameter_names.iter().map(|p| t.f32(r, p)).collect(),
                    )
                })
                .collect();
        }
        if let Some(t) = read_compound(&file, "Properties")? {
            out.properties = (0..t.rows.len())
                .map(|r| (t.text(r, "Name"), t.f32(r, "Value")))
                .collect();
        }
        if let Some(t) = read_compound(&file, "Dependency Classifications")? {
            out.dependency_classifications = t
                .fields
                .iter()
                .map(|f| {
                    let names = (0..t.rows.len())
                        .map(|r| t.text(r, f))
                        .filter(|s| !s.is_empty())
                        .collect();
                    (f.clone(), names)
                })
                .collect();
        }
        if file.group("Classification Polygons").is_ok() {
            let attrs =
                read_compound(&file, "Classification Polygons/Attributes")?.unwrap_or_default();
            let polys = read_polygons(&file, "Classification Polygons")?;
            out.classification_polygons = polys
                .into_iter()
                .enumerate()
                .map(|(i, rings)| {
                    let name = if i < attrs.rows.len() {
                        attrs.text(i, "Classification")
                    } else {
                        String::new()
                    };
                    (name, rings)
                })
                .collect();
        }
        Ok(out)
    }

    /// The raster: the sibling GeoTIFF of the same stem.
    pub fn tiff_path(&self) -> PathBuf {
        self.path.with_extension("tif")
    }

    pub fn is_virtual(&self) -> bool {
        !self.virtual_dependencies.is_empty()
    }
}

/// Resolve a HEC-RAS relative reference (`.\Soils Data\x.hdf`, `..\Land Classification\y.hdf`)
/// against a folder.
pub fn resolve_relative(dir: &Path, reference: &str) -> PathBuf {
    let r = reference.trim().replace('\\', "/");
    let p = Path::new(&r);
    if p.is_absolute() {
        return p.to_path_buf();
    }
    let mut out = dir.to_path_buf();
    for c in r.split('/') {
        match c {
            "" | "." => {}
            ".." => {
                out.pop();
            }
            c => out.push(c),
        }
    }
    out
}

/// `Geometry/Land Cover (Manning's n)`: calibration table and region polygons.
#[derive(Debug, Clone, Default)]
pub struct LandCoverCalibration {
    /// Region names (`Attributes/Name`) and their 2D area (`2D Area Name`).
    pub regions: Vec<(String, String)>,
    /// Region rings per region, in stored order.
    pub region_polygons: Vec<Vec<Vec<[f64; 2]>>>,
    /// `(Land Cover Name, Base Manning's n Value, one value per region column)`.
    pub rows: Vec<(String, f32, Vec<f32>)>,
    /// Region column names of the calibration table.
    pub region_columns: Vec<String>,
}

/// `Geometry/<Family>`: a classification family's calibration (infiltration, percent
/// impervious,...). `-9999` (or any invalid value) means "no override".
#[derive(Debug, Clone, Default)]
pub struct FamilyCalibration {
    /// Region names (`Attributes/Name`) and their 2D area (`2D Area Name`, often absent).
    pub regions: Vec<(String, String)>,
    /// Region rings per region, in stored order.
    pub region_polygons: Vec<Vec<Vec<[f64; 2]>>>,
    /// Parameter columns of `Base Overrides`.
    pub base_parameters: Vec<String>,
    /// `Base Overrides` rows: `(Land Cover Name, one value per base parameter)`.
    pub base_overrides: Vec<(String, Vec<f32>)>,
    /// `Variables/<parameter>`: `(parameter, class-name columns, one row per region)`.
    pub region_values: Vec<(String, Vec<String>, Vec<Vec<f32>>)>,
}

pub const LAND_COVER_GROUP: &str = "Geometry/Land Cover (Manning's n)";

impl GeometryHdf {
    /// The land cover calibration tables, `None` when the group is absent.
    pub fn land_cover_calibration(&self) -> Result<Option<LandCoverCalibration>> {
        let file = self.file();
        if file.group(LAND_COVER_GROUP).is_err() {
            return Ok(None);
        }
        let mut out = LandCoverCalibration::default();
        if let Some(t) = read_compound(file, &format!("{LAND_COVER_GROUP}/Attributes"))? {
            out.regions = (0..t.rows.len())
                .map(|r| (t.text(r, "Name"), t.text(r, "2D Area Name")))
                .collect();
        }
        out.region_polygons = read_polygons(file, LAND_COVER_GROUP)?;
        if let Some(t) = read_compound(file, &format!("{LAND_COVER_GROUP}/Calibration Table"))? {
            out.region_columns = t.fields.iter().skip(2).cloned().collect();
            out.rows = (0..t.rows.len())
                .map(|r| {
                    (
                        t.text(r, "Land Cover Name"),
                        t.f32(r, "Base Manning's n Value"),
                        out.region_columns.iter().map(|c| t.f32(r, c)).collect(),
                    )
                })
                .collect();
        }
        Ok(Some(out))
    }

    /// The calibration tables of a classification family (`Geometry/Infiltration`,
    /// `Geometry/Percent Impervious`,...), `None` when the group is absent. RAS Mapper writes
    /// them like the land cover ones, with the region values per parameter.
    pub fn family_calibration(&self, family_group: &str) -> Result<Option<FamilyCalibration>> {
        let file = self.file();
        let group = format!("Geometry/{family_group}");
        if file.group(&group).is_err() {
            return Ok(None);
        }
        let mut out = FamilyCalibration::default();
        if let Some(t) = read_compound(file, &format!("{group}/Attributes"))? {
            out.regions = (0..t.rows.len())
                .map(|r| (t.text(r, "Name"), t.text(r, "2D Area Name")))
                .collect();
        }
        out.region_polygons = read_polygons(file, &group)?;
        if let Some(t) = read_compound(file, &format!("{group}/Base Overrides"))? {
            out.base_parameters = t
                .fields
                .iter()
                .filter(|f| f.as_str() != "Land Cover Name")
                .cloned()
                .collect();
            out.base_overrides = (0..t.rows.len())
                .map(|r| {
                    (
                        t.text(r, "Land Cover Name"),
                        out.base_parameters.iter().map(|p| t.f32(r, p)).collect(),
                    )
                })
                .collect();
        }
        for name in self.dataset_names(&format!("{group}/Variables")) {
            if let Some(t) = read_compound(file, &format!("{group}/Variables/{name}"))? {
                let rows = (0..t.rows.len())
                    .map(|r| t.fields.iter().map(|c| t.f32(r, c)).collect())
                    .collect();
                out.region_values.push((name, t.fields.clone(), rows));
            }
        }
        Ok(Some(out))
    }

    /// A one-dimensional `f32` dataset by full path.
    pub fn read_f32s(&self, path: &str) -> Result<Option<Vec<f32>>> {
        Ok(read_flat::<f32>(self.file(), path)?.map(|(_, v)| v))
    }

    /// A one-dimensional `i32` dataset by full path.
    pub fn read_i32s(&self, path: &str) -> Result<Option<Vec<i32>>> {
        Ok(read_flat::<i32>(self.file(), path)?.map(|(_, v)| v))
    }

    /// Names of the datasets of a group in stored order (empty when absent).
    pub fn dataset_names(&self, group: &str) -> Vec<String> {
        self.file()
            .group(group)
            .ok()
            .and_then(|g| g.member_names().ok())
            .map(|(_, d)| d)
            .unwrap_or_default()
    }
}
