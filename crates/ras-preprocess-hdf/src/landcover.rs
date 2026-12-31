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

/// A compound dataset: field names in stored order, float32 field names, and one map per record.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CompoundTable {
    pub fields: Vec<String>,
    /// Names of compound fields whose HDF datatype is 32-bit IEEE floating point.
    pub float32_fields: Vec<String>,
    /// Names of compound fields whose HDF datatype is a fixed-point integer.
    pub integer_fields: Vec<String>,
    /// Names of fields that the compound string decoder can read.
    pub text_fields: Vec<String>,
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
    let float32_fields = fields
        .iter()
        .filter(|f| matches!(f.datatype, Datatype::FloatingPoint { size: 4, .. }))
        .map(|f| f.name.clone())
        .collect();
    let integer_fields = fields
        .iter()
        .filter(|f| matches!(f.datatype, Datatype::FixedPoint { .. }))
        .map(|f| f.name.clone())
        .collect();
    let text_fields = fields
        .iter()
        .filter(|f| {
            matches!(
                f.datatype,
                Datatype::String {
                    size: hdf5_reader::StringSize::Fixed(_),
                    ..
                }
            )
        })
        .map(|f| f.name.clone())
        .collect();
    let raw = ds.read_raw_bytes().map_err(|e| Error::hdf5(path, e))?;
    let rows = decode_compound_records(&raw, ds.dtype()).unwrap_or_default();
    Ok(Some(CompoundTable {
        fields: names,
        float32_fields,
        integer_fields,
        text_fields,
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

/// Polygon features of a group with `<prefix> Info` (`[point start, point count, part start,
/// part count]`), `<prefix> Parts` (`[point start within the feature, point count]`) and
/// `<prefix> Points`: one list of rings per feature.
pub fn read_polygons(file: &Hdf5File, group: &str) -> Result<Vec<Vec<Vec<[f64; 2]>>>> {
    read_polygons_with_prefix(file, group, "Polygon")
}

fn read_polygons_with_prefix(
    file: &Hdf5File,
    group: &str,
    prefix: &str,
) -> Result<Vec<Vec<Vec<[f64; 2]>>>> {
    let info = read_flat::<i32>(file, &format!("{group}/{prefix} Info"))?;
    let parts = read_flat::<i32>(file, &format!("{group}/{prefix} Parts"))?;
    let points = read_flat::<f64>(file, &format!("{group}/{prefix} Points"))?;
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
    /// Whether a V2 Raster Map dataset declares a sibling TIFF.
    pub has_raster_map: bool,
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
    /// Read only the root `LC Type` attribute without decoding or validating any datasets.
    pub fn read_lc_type(path: impl AsRef<Path>) -> Result<Option<String>> {
        let path = path.as_ref();
        let file = Hdf5File::open(path).map_err(|e| Error::hdf5(path.display().to_string(), e))?;
        let root = file.root_group().map_err(|e| Error::hdf5("/", e))?;
        let attrs = decode_attributes(&root.attributes().map_err(|e| Error::hdf5("/", e))?);
        Ok(attrs
            .get("LC Type")
            .and_then(AttrValue::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned))
    }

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
            out.has_raster_map = true;
            out.raster_map = decode_raster_map(&t)?;
        } else {
            // Legacy layers use parallel IDs, Names, and optional ManningsN datasets.
            let ids = read_integers(&file, "IDs")?;
            let names = read_fixed_strings(&file, "Names")?;
            if let (Some(ids), Some(names)) = (ids, names) {
                let mannings = read_flat::<f32>(&file, "ManningsN")?.map(|(_, values)| values);
                validate_legacy_raster_map_lengths(
                    ids.len(),
                    names.len(),
                    mannings.as_ref().map(Vec::len),
                )?;
                out.raster_map = ids
                    .into_iter()
                    .zip(names.iter().cloned())
                    .map(|(id, name)| (id as i32, name))
                    .collect();
                if let Some(values) = mannings {
                    out.parameter_names = vec!["ManningsN".into()];
                    out.variables = names
                        .into_iter()
                        .zip(values)
                        .map(|(name, value)| (name, vec![value]))
                        .collect();
                }
            }
        }
        if let Some(t) = read_compound(&file, "Variables")? {
            validate_variables_schema(&t)?;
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

fn decode_raster_map(table: &CompoundTable) -> Result<Vec<(i32, String)>> {
    for field in ["ID", "Name"] {
        if table
            .fields
            .iter()
            .filter(|name| name.as_str() == field)
            .count()
            != 1
        {
            return Err(Error::invalid(
                "Raster Map",
                format!("expected a single field named {field}"),
            ));
        }
    }
    table
        .rows
        .iter()
        .enumerate()
        .map(|(row, fields)| {
            let convert_rounded = |v: f64| {
                let rounded = v.round_ties_even();
                (f64::from(i32::MIN)..=f64::from(i32::MAX))
                    .contains(&rounded)
                    .then_some(rounded as i32)
            };
            let id = match fields.get("ID") {
                Some(AttrValue::I64(value)) => i32::try_from(*value).ok(),
                Some(AttrValue::U64(value)) => i32::try_from(*value).ok(),
                Some(AttrValue::F32(value)) => convert_rounded(f64::from(*value)),
                Some(AttrValue::F64(value)) => convert_rounded(*value),
                Some(AttrValue::Text(value)) => {
                    value.trim().parse::<f64>().ok().and_then(convert_rounded)
                }
                _ => None,
            }
            .ok_or_else(|| {
                Error::invalid("Raster Map", format!("row {row} ID cannot convert to i32"))
            })?;
            let name = match fields.get("Name") {
                Some(AttrValue::Text(value)) => value.clone(),
                Some(AttrValue::I64(value)) => value.to_string(),
                Some(AttrValue::U64(value)) => value.to_string(),
                Some(AttrValue::F32(value)) => value.to_string(),
                Some(AttrValue::F64(value)) => value.to_string(),
                _ => {
                    return Err(Error::invalid(
                        "Raster Map",
                        format!("row {row} Name cannot convert to text"),
                    ));
                }
            };
            Ok((id, name))
        })
        .collect()
}

fn validate_legacy_raster_map_lengths(
    ids: usize,
    names: usize,
    mannings: Option<usize>,
) -> Result<()> {
    if ids != names {
        return Err(Error::invalid(
            "IDs",
            format!("legacy class count {ids} differs from Names count {names}"),
        ));
    }
    if let Some(count) = mannings
        && count != ids
    {
        return Err(Error::invalid(
            "ManningsN",
            format!("legacy value count {count} differs from IDs count {ids}"),
        ));
    }
    Ok(())
}

fn validate_variables_schema(table: &CompoundTable) -> Result<()> {
    if !table.text_fields.iter().any(|name| name == "Name") {
        return Err(Error::invalid(
            "Variables",
            "expected a text field named Name",
        ));
    }
    if let Some(field) = table
        .fields
        .iter()
        .find(|field| field.as_str() != "Name" && !table.float32_fields.contains(field))
    {
        return Err(Error::invalid(
            "Variables",
            format!("field {field:?} must be Float32"),
        ));
    }
    Ok(())
}

/// Resolve a HEC-RAS relative reference (`.\Soils Data\x.hdf`, `..\Land Classification\y.hdf`)
/// against a folder. When `dir` is relative and `reference` climbs via `..`, `dir` is anchored
/// against the current working directory first.
pub fn resolve_relative(dir: &Path, reference: &str) -> PathBuf {
    let r = reference.trim().replace('\\', "/");
    let p = Path::new(&r);
    if p.is_absolute() {
        return p.to_path_buf();
    }
    let has_parent = r.split('/').any(|c| c == "..");
    let mut out = if !dir.has_root() && has_parent {
        std::env::current_dir()
            .map(|cwd| {
                let mut anchored = cwd;
                for c in dir.components() {
                    match c {
                        std::path::Component::CurDir => {}
                        std::path::Component::ParentDir => {
                            anchored.pop();
                        }
                        other => anchored.push(other),
                    }
                }
                anchored
            })
            .unwrap_or_else(|_| dir.to_path_buf())
    } else {
        dir.to_path_buf()
    };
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
    /// Float32 members available for region values, in compound member order.
    pub region_columns: Vec<String>,
    /// All compound members in stored order, including members with an incompatible datatype.
    pub calibration_members: Vec<String>,
    /// Record count before discarding rows whose class names cannot be decoded.
    pub calibration_row_count: usize,
    /// Whether a `Calibration Table` compound dataset with both required base members was present
    /// (true even when it contains zero rows; false for legacy non-compound layouts).
    pub has_calibration_table: bool,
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

const LAND_COVER_NAME_COL: &str = "Land Cover Name";
const BASE_MANNINGS_N_COL: &str = "Base Manning's n Value";

/// Case comparison rules for calibration member names. The default uses en-US casing.
#[derive(Debug, Clone, Copy, Default)]
pub struct MemberNameCulture {
    turkic: bool,
}

impl MemberNameCulture {
    pub fn from_locale(locale: &str) -> Self {
        let language = locale
            .split(['-', '_', '.', '@'])
            .next()
            .unwrap_or_default();
        Self {
            turkic: language.eq_ignore_ascii_case("tr") || language.eq_ignore_ascii_case("az"),
        }
    }

    pub fn current() -> Self {
        ["LC_ALL", "LC_COLLATE", "LANG"]
            .into_iter()
            .filter_map(|key| std::env::var(key).ok())
            .find(|value| !value.is_empty())
            .map_or_else(Self::default, |value| Self::from_locale(&value))
    }

    fn equivalent(self, left: &str, right: &str) -> bool {
        let case = |c: char| match (self.turkic, c) {
            (true, 'I' | '\u{0131}') => '\u{0131}',
            (true, 'i' | '\u{0130}') => 'I',
            (_, '\u{0131}') => c,
            _ => {
                let mut upper = c.to_uppercase();
                let first = upper.next().unwrap_or(c);
                if upper.next().is_some() { c } else { first }
            }
        };
        left.chars().map(case).eq(right.chars().map(case))
    }

    fn first_member(self, fields: &[String], target: &str) -> Option<usize> {
        fields.iter().position(|name| self.equivalent(name, target))
    }
}

impl LandCoverCalibration {
    /// Resolve the first matching member, then require Float32 at that member.
    pub fn region_column(&self, name: &str, culture: MemberNameCulture) -> Option<usize> {
        let member = culture.first_member(&self.calibration_members, name)?;
        let name = &self.calibration_members[member];
        self.region_columns.iter().position(|column| column == name)
    }
}

fn parse_calibration_table(
    table: &CompoundTable,
    culture: MemberNameCulture,
    calibration: &mut LandCoverCalibration,
) {
    let (Some(name), Some(base)) = (
        culture.first_member(&table.fields, LAND_COVER_NAME_COL),
        culture.first_member(&table.fields, BASE_MANNINGS_N_COL),
    ) else {
        return;
    };
    let name = &table.fields[name];
    let base = &table.fields[base];
    calibration.has_calibration_table = true;
    calibration.calibration_members.clone_from(&table.fields);
    calibration.region_columns.clone_from(&table.float32_fields);
    calibration.calibration_row_count = table.rows.len();
    if !table.text_fields.contains(name) {
        return;
    }
    let base_is_float32 = table.float32_fields.contains(base);
    calibration.rows = table
        .rows
        .iter()
        .enumerate()
        .filter_map(|(index, row)| {
            let class = row.get(name)?.as_str()?.to_owned();
            let base = if base_is_float32 {
                table.f32(index, base)
            } else {
                f32::NAN
            };
            let values = calibration
                .region_columns
                .iter()
                .map(|col| table.f32(index, col))
                .collect();
            Some((class, base, values))
        })
        .collect();
}

impl GeometryHdf {
    /// The land cover calibration tables, `None` when the group is absent.
    pub fn land_cover_calibration(&self) -> Result<Option<LandCoverCalibration>> {
        self.land_cover_calibration_with_culture(MemberNameCulture::current())
    }

    pub fn land_cover_calibration_with_culture(
        &self,
        culture: MemberNameCulture,
    ) -> Result<Option<LandCoverCalibration>> {
        let file = self.file();
        if file.group(LAND_COVER_GROUP).is_err() {
            return Ok(None);
        }
        let mut out = LandCoverCalibration::default();
        if let Some(t) = read_compound(file, &format!("{LAND_COVER_GROUP}/Attributes"))? {
            out.regions = (0..t.rows.len())
                .map(|r| (t.text(r, "Name"), t.text(r, "2D Area Name")))
                .collect();
            out.region_polygons = read_polygons(file, LAND_COVER_GROUP)?;
        } else if let Some(names) =
            read_fixed_strings(file, &format!("{LAND_COVER_GROUP}/Region Names"))?
        {
            out.regions = names.into_iter().map(|n| (n, String::new())).collect();
            out.region_polygons = read_polygons_with_prefix(file, LAND_COVER_GROUP, "Region")?;
        } else {
            out.region_polygons = read_polygons(file, LAND_COVER_GROUP)?;
        }
        if let Some(t) = read_compound(file, &format!("{LAND_COVER_GROUP}/Calibration Table"))? {
            parse_calibration_table(&t, culture, &mut out);
        } else if let (Some(names), Some((_, vals))) = (
            read_fixed_strings(file, &format!("{LAND_COVER_GROUP}/Land Cover Names"))?,
            read_flat::<f32>(file, &format!("{LAND_COVER_GROUP}/Base Manning's n"))?,
        ) {
            out.rows = names
                .into_iter()
                .zip(vals)
                .map(|(name, base_n)| (name, base_n, Vec::new()))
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

#[cfg(test)]
mod tests {
    use super::*;

    fn compound(fields: &[&str], text: &[&str], float32: &[&str]) -> CompoundTable {
        let names = |fields: &[&str]| fields.iter().map(|n| (*n).into()).collect();
        CompoundTable {
            fields: names(fields),
            text_fields: names(text),
            float32_fields: names(float32),
            integer_fields: Vec::new(),
            rows: Vec::new(),
        }
    }

    fn parse(table: &CompoundTable, locale: &str) -> LandCoverCalibration {
        let mut calibration = LandCoverCalibration::default();
        parse_calibration_table(
            table,
            MemberNameCulture::from_locale(locale),
            &mut calibration,
        );
        calibration
    }

    #[test]
    fn calibration_rejects_either_missing_base_member() {
        for fields in [
            ["North", LAND_COVER_NAME_COL],
            ["North", BASE_MANNINGS_N_COL],
        ] {
            let table = compound(&fields, &[LAND_COVER_NAME_COL], &["North"]);
            let cal = parse(&table, "en-US");
            assert!(!cal.has_calibration_table);
            assert!(cal.rows.is_empty());
            assert!(cal.region_columns.is_empty());
        }
    }

    #[test]
    fn calibration_matches_member_names_using_selected_culture() {
        let base = "BASE MANNING'S N VALUE";
        let fields = [base, "PIER", LAND_COVER_NAME_COL];
        let table = compound(&fields, &[LAND_COVER_NAME_COL], &[base, "PIER"]);
        let english = MemberNameCulture::from_locale("en-US");
        let turkish = MemberNameCulture::from_locale("tr_TR.UTF-8");
        let cal = parse(&table, "en-US");
        assert!(cal.has_calibration_table);
        assert_eq!(cal.region_column("pier", english), Some(1));
        assert_eq!(cal.region_column("pier", turkish), None);
        assert_eq!(cal.region_column("pıer", turkish), Some(1));
        assert!(!parse(&table, "tr-TR").has_calibration_table);
    }

    #[test]
    fn calibration_checks_first_member_type_and_allows_base_binding() {
        let en = MemberNameCulture::default();
        for (regions, expected) in [(["NORTH", "North"], None), (["North", "NORTH"], Some(0))] {
            let table = compound(
                &[
                    regions[0],
                    regions[1],
                    BASE_MANNINGS_N_COL,
                    LAND_COVER_NAME_COL,
                ],
                &[LAND_COVER_NAME_COL],
                &["North", BASE_MANNINGS_N_COL],
            );
            let cal = parse(&table, "en-US");
            assert_eq!(cal.region_column("north", en), expected);
            assert_eq!(cal.region_column(BASE_MANNINGS_N_COL, en), Some(1));
        }
        for fields in [["NORTH", "North"], ["North", "NORTH"]] {
            let table = compound(
                &[
                    fields[0],
                    fields[1],
                    LAND_COVER_NAME_COL,
                    BASE_MANNINGS_N_COL,
                ],
                &[LAND_COVER_NAME_COL],
                &fields,
            );
            assert_eq!(parse(&table, "en-US").region_column("north", en), Some(0));
        }
    }

    #[test]
    fn calibration_does_not_alias_numeric_class_names_to_blank() {
        let mut table = compound(
            &[LAND_COVER_NAME_COL, BASE_MANNINGS_N_COL],
            &[],
            &[BASE_MANNINGS_N_COL],
        );
        table.rows.push(BTreeMap::from([
            (LAND_COVER_NAME_COL.into(), AttrValue::I64(7)),
            (BASE_MANNINGS_N_COL.into(), AttrValue::F32(0.08)),
        ]));
        let cal = parse(&table, "en-US");
        assert_eq!(cal.calibration_row_count, 1);
        assert!(cal.rows.is_empty());
        table.text_fields.push(LAND_COVER_NAME_COL.into());
        table.rows[0].insert(LAND_COVER_NAME_COL.into(), AttrValue::Text(String::new()));
        assert_eq!(parse(&table, "en-US").rows[0].0, "");
    }

    #[test]
    fn calibration_region_survives_a_non_float32_base_member() {
        let mut table = compound(
            &[LAND_COVER_NAME_COL, BASE_MANNINGS_N_COL, "North"],
            &[LAND_COVER_NAME_COL],
            &["North"],
        );
        table.rows.push(BTreeMap::from([
            (LAND_COVER_NAME_COL.into(), AttrValue::Text("Woods".into())),
            (BASE_MANNINGS_N_COL.into(), AttrValue::F64(0.09)),
            ("North".into(), AttrValue::F32(0.08)),
        ]));
        let cal = parse(&table, "en-US");
        assert!(cal.rows[0].1.is_nan());
        assert_eq!(cal.rows[0].2, vec![0.08]);
    }

    #[test]
    fn variables_require_an_exact_text_name_member() {
        for table in [
            compound(&["ManningsN"], &[], &["ManningsN"]),
            compound(&["name", "ManningsN"], &["name"], &["ManningsN"]),
            compound(&["Name", "ManningsN"], &[], &["ManningsN"]),
        ] {
            assert!(validate_variables_schema(&table).is_err());
        }
        assert!(
            validate_variables_schema(&compound(&["Name", "ManningsN"], &["Name"], &["ManningsN"]))
                .is_ok()
        );
    }

    #[test]
    fn variables_require_float32_mannings() {
        let mut table = compound(&["Name", "ManningsN"], &["Name"], &[]);
        assert!(validate_variables_schema(&table).is_err());
        table.float32_fields.push("ManningsN".into());
        assert!(validate_variables_schema(&table).is_ok());
    }

    #[test]
    fn variables_require_float32_for_every_other_member_in_either_order() {
        for fields in [
            ["Name", "ManningsN", "Other"],
            ["Name", "Other", "ManningsN"],
        ] {
            let mut table = compound(&fields, &["Name"], &["ManningsN"]);
            assert!(validate_variables_schema(&table).is_err());
            table.float32_fields.push("Other".into());
            assert!(validate_variables_schema(&table).is_ok());
        }
    }

    #[test]
    fn raster_map_requires_exact_id_and_name_members() {
        for fields in [["Id", "Name"], ["ID", "name"]] {
            assert!(decode_raster_map(&compound(&fields, &[], &[])).is_err());
        }
        for fields in [["ID", "ID", "Name"], ["ID", "Name", "Name"]] {
            assert!(decode_raster_map(&compound(&fields, &[], &[])).is_err());
        }
        assert!(decode_raster_map(&compound(&["ID", "Name"], &[], &[])).is_ok());
    }

    #[test]
    fn raster_map_converts_each_id_and_name() {
        let mut table = compound(&["ID", "Name"], &[], &["ID"]);
        for (id, name, expected) in [
            (AttrValue::F32(7.0), AttrValue::I64(42), (7, "42")),
            (
                AttrValue::F64(6.5),
                AttrValue::Text("Grass".into()),
                (6, "Grass"),
            ),
            (AttrValue::F64(7.5), AttrValue::U64(42), (8, "42")),
            (AttrValue::F64(-2.5), AttrValue::F32(0.5), (-2, "0.5")),
            (AttrValue::Text("7".into()), AttrValue::F64(0.5), (7, "0.5")),
            (
                AttrValue::F64(f64::from(i32::MIN) - 0.5),
                AttrValue::I64(0),
                (i32::MIN, "0"),
            ),
            (
                AttrValue::I64(i64::from(i32::MAX)),
                AttrValue::I64(0),
                (i32::MAX, "0"),
            ),
        ] {
            table.rows = vec![BTreeMap::from([("ID".into(), id), ("Name".into(), name)])];
            assert_eq!(
                decode_raster_map(&table).unwrap(),
                [(expected.0, expected.1.into())]
            );
        }
    }

    #[test]
    fn raster_map_refuses_id_overflow_and_unconvertible_values() {
        let mut table = compound(&["ID", "Name"], &[], &[]);
        for id in [
            AttrValue::I64(i64::from(i32::MAX) + 1),
            AttrValue::I64(i64::from(i32::MIN) - 1),
            AttrValue::U64(u64::MAX),
            AttrValue::F32(f32::NAN),
            AttrValue::F64(f64::INFINITY),
            AttrValue::F64(f64::from(i32::MAX) + 0.5),
            AttrValue::Text("Grass".into()),
        ] {
            table.rows = vec![BTreeMap::from([
                ("ID".into(), id),
                ("Name".into(), AttrValue::Text("Grass".into())),
            ])];
            assert!(
                decode_raster_map(&table)
                    .unwrap_err()
                    .to_string()
                    .contains("row 0 ID")
            );
        }
        table.rows[0].insert("ID".into(), AttrValue::I64(7));
        table.rows[0].insert("Name".into(), AttrValue::Unsupported("array".into()));
        assert!(
            decode_raster_map(&table)
                .unwrap_err()
                .to_string()
                .contains("row 0 Name")
        );
    }

    #[test]
    fn legacy_raster_map_requires_matching_array_lengths() {
        let ids = [1, 2];
        assert!(validate_legacy_raster_map_lengths(ids.len(), ["Grass"].len(), Some(1)).is_err());
        let names = ["Grass", "Woods"];
        assert!(validate_legacy_raster_map_lengths(ids.len(), names.len(), Some(1)).is_err());
        assert!(validate_legacy_raster_map_lengths(ids.len(), names.len(), Some(2)).is_ok());
        assert!(validate_legacy_raster_map_lengths(ids.len(), names.len(), None).is_ok());
    }
}
