//! Transactional replacement of existing HEC-RAS 7.0.2 cross-section tables.
//!
//! Reads and verification use the workspace's pure Rust reader. Only writing
//! the staged file needs a compatible, caller-supplied HDF5 shared library.

mod native;

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File, OpenOptions};
use std::io::{self, Write};
use std::path::{Path, PathBuf};

pub use crate::digest::file_sha256;
use anyhow::{Context, Result, ensure};
use hdf5_reader::{ByteOrder, Dataset, Datatype, StringSize, group::Group};
use serde::Serialize;
use sha2::{Digest, Sha256};
use tempfile::{Builder, NamedTempFile};

use crate::{AttrValue, GeometryHdf, attrs::decode_attributes};

pub const FILE_VERSION: &str = "HEC-RAS 7.0.2 October 2026";
/// Root attribute stamped on geometries assembled by `ras-preprocess build-hdf`.
pub const BUILD_HDF_PRODUCER_ATTR: &str = "ras-commander Producer";
/// Root attribute value stamped on geometries assembled by `ras-preprocess build-hdf`.
pub const BUILD_HDF_PRODUCER_VALUE: &str = "ras-preprocess build-hdf";

const CELL_INFO_PATH: &str = "Geometry/Cross Sections/Property Tables/Cell Info";
const CELL_VALUE_PATH: &str = "Geometry/Cross Sections/Property Tables/Cell Value";

/// One qualified HTAB dataset in row-major little-endian order.
pub struct Table {
    pub path: String,
    pub dtype: &'static str,
    pub shape: Vec<u64>,
    pub bytes: Vec<u8>,
}

#[derive(Debug, Serialize)]
pub struct DatasetReceipt {
    pub sha256_before: String,
    pub sha256_after: String,
    pub written: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub alias_of: Option<String>,
}

#[derive(Debug, Serialize)]
pub struct Receipt {
    pub geometry_hdf: PathBuf,
    pub backup: PathBuf,
    pub file_version: &'static str,
    pub hdf5_library_version: [u32; 3],
    pub sha256_before: String,
    pub sha256_after: String,
    pub exact_readback: bool,
    pub mtime_restored: bool,
    pub datasets: BTreeMap<String, DatasetReceipt>,
}

pub fn check_geometry(hdf: &GeometryHdf) -> Result<()> {
    let root = hdf.file().root_group()?;
    let root_attrs = decode_attributes(&root.attributes()?);
    ensure!(
        !root_attrs.contains_key(BUILD_HDF_PRODUCER_ATTR),
        "1D write-back requires a native HEC-RAS geometry; refusing target marked with {BUILD_HDF_PRODUCER_ATTR:?} ({:?})",
        root_attrs
            .get(BUILD_HDF_PRODUCER_ATTR)
            .and_then(AttrValue::as_str)
            .unwrap_or("<non-string>")
    );
    let version = root_attrs.get("File Version").and_then(AttrValue::as_str);
    ensure!(
        version == Some(FILE_VERSION),
        "1D write-back requires root File Version {FILE_VERSION:?}; found {version:?}"
    );
    let geometry = hdf.file().group("Geometry")?;
    let attrs = decode_attributes(&geometry.attributes()?);
    ensure!(
        attrs
            .get("Complete Geometry")
            .and_then(AttrValue::as_str)
            .is_some_and(|v| v.eq_ignore_ascii_case("true")),
        "Complete Geometry is not True"
    );
    Ok(())
}

fn matches_structure_rating_row(row: &BTreeMap<String, AttrValue>, name: &str) -> bool {
    let text = |field| row.get(field).and_then(AttrValue::as_str).map(str::trim);
    let integer = |field| row.get(field).and_then(AttrValue::as_i64);
    let is_crossing =
        text("Groupname") == Some(name) && matches!(text("Type"), Some("Culvert" | "Bridge"));
    let is_storage_connection = text("Connection") == Some(name)
        && text("Type") == Some("Connection")
        && text("Mode") == Some("Weir/Gate/Culverts")
        && text("US Type") == Some("SA")
        && text("DS Type") == Some("SA")
        && text("US SA/2D")
            .zip(text("DS SA/2D"))
            .is_some_and(|(us, ds)| !us.is_empty() && !ds.is_empty() && us != ds)
        && integer("Use RC Family") == Some(1);
    is_crossing || is_storage_connection
}

fn structure_rating_group_exists(hdf: &GeometryHdf, name: &str) -> Result<bool> {
    let dataset = hdf.file().dataset("Geometry/Structures/Attributes")?;
    let records =
        crate::attrs::decode_compound_records(&dataset.read_raw_bytes()?, dataset.dtype())
            .context("invalid native structure attributes")?;
    Ok(records
        .iter()
        .any(|row| matches_structure_rating_row(row, name)))
}

fn expected_schema(path: &str) -> Option<(&'static str, Option<u64>)> {
    let (group, leaf) = path.rsplit_once('/')?;
    let schema = match (group, leaf) {
        ("Geometry/Cross Sections/Property Tables", "XSEC Info") => ("<i4", Some(3)),
        ("Geometry/Cross Sections/Property Tables", "XSEC Value") => ("<f4", Some(23)),
        ("Geometry/Cross Sections/Property Tables", "Cell Info" | "Junction Cell Info") => {
            ("<i4", Some(2))
        }
        ("Geometry/Cross Sections/Property Tables", "Cell Value" | "Junction Cell Value") => {
            ("<f4", Some(3))
        }
        ("Geometry/Cross Sections/Flow Distribution", "Info") => ("<i4", Some(3)),
        ("Geometry/Cross Sections/Flow Distribution", "Water Surface") => ("<f4", Some(3)),
        (
            "Geometry/Cross Sections/Flow Distribution",
            "Stations"
            | "Area"
            | "Conveyance"
            | "Flow Normalized Velocity Factor"
            | "Flow Normalized Shear Factor"
            | "Top Width"
            | "Wetted Perimeter",
        ) => ("<f4", Some(0)),
        (
            "Geometry/GeomPreprocess/XSEC Properties",
            "Manning Flow Table" | "Manning Seasonal Table",
        ) => ("<i4", None),
        (
            "Geometry/GeomPreprocess/XSEC Properties",
            "ELV"
            | "Priessman Elevation"
            | "Priessman Width"
            | "SLGCH"
            | "SLGV"
            | "Top of Pilot Channel"
            | "ZINC"
            | "ZMN"
            | "ZSTRT"
            | "Z_OB_Store",
        ) => ("<f4", None),
        ("Geometry/Storage Areas", "Polygon Area") => ("<f8", None),
        (group, "Info" | "Values")
            if group
                .strip_prefix("Geometry/Structures/Property Tables/")
                .is_some_and(|name| !name.is_empty() && !name.contains('/')) =>
        {
            (if leaf == "Info" { "<i4" } else { "<f4" }, Some(2))
        }
        _ => return None,
    };
    Some(schema)
}

struct CellValueContext<'a> {
    native_bytes: &'a [u8],
    terminal_rows: BTreeSet<usize>,
}

fn parse_terminal_cell_rows(bytes: &[u8], cell_value_rows: u64) -> Option<BTreeSet<usize>> {
    if !bytes.len().is_multiple_of(8) {
        return None;
    }
    let mut terminals = BTreeSet::new();
    for pair in bytes.as_chunks::<8>().0 {
        let start = i32::from_le_bytes([pair[0], pair[1], pair[2], pair[3]]);
        let count = i32::from_le_bytes([pair[4], pair[5], pair[6], pair[7]]);
        if start < 0 || count < 0 {
            return None;
        }
        let start = u64::try_from(start).ok()?;
        let count = u64::try_from(count).ok()?;
        let end = start.checked_add(count)?;
        if end > cell_value_rows {
            return None;
        }
        if count > 0 {
            terminals.insert(usize::try_from(end - 1).ok()?);
        }
    }
    Some(terminals)
}

fn read_cell_value_context(
    hdf: &GeometryHdf,
    table: &Table,
    ds: &Dataset,
    written: &BTreeMap<&str, &Table>,
) -> Result<Option<(Vec<u8>, BTreeSet<usize>)>> {
    if table.path != CELL_VALUE_PATH
        || table.dtype != "<f4"
        || ds.shape() != table.shape.as_slice()
        || *ds.dtype()
            != (Datatype::FloatingPoint {
                size: 4,
                byte_order: ByteOrder::LittleEndian,
            })
    {
        return Ok(None);
    }
    let &[cell_rows, 3] = table.shape.as_slice() else {
        return Ok(None);
    };
    let native_bytes = ds
        .read_raw_bytes()
        .with_context(|| format!("reading existing {}", table.path))?;
    let Ok(info_ds) = hdf.file().dataset(CELL_INFO_PATH) else {
        return Ok(None);
    };
    if info_ds.shape().len() != 2
        || info_ds.shape()[1] != 2
        || *info_ds.dtype()
            != (Datatype::FixedPoint {
                size: 4,
                signed: true,
                byte_order: ByteOrder::LittleEndian,
            })
    {
        return Ok(None);
    }
    let native_info_bytes = info_ds
        .read_raw_bytes()
        .with_context(|| format!("reading existing {CELL_INFO_PATH}"))?;
    let Some(mut terminal_rows) = parse_terminal_cell_rows(&native_info_bytes, cell_rows) else {
        return Ok(None);
    };
    if let Some(written_info) = written.get(CELL_INFO_PATH) {
        if written_info.dtype != "<i4"
            || written_info.shape.len() != 2
            || written_info.shape[1] != 2
        {
            return Ok(None);
        }
        let Some(written_terminals) = parse_terminal_cell_rows(&written_info.bytes, cell_rows)
        else {
            return Ok(None);
        };
        terminal_rows.retain(|row| written_terminals.contains(row));
    }
    Ok(Some((native_bytes, terminal_rows)))
}

fn check_table(
    table: &Table,
    current: &[u64],
    max: &[u64],
    chunked: bool,
    cell_context: Option<&CellValueContext<'_>>,
) -> Result<()> {
    let (dtype, cols) = expected_schema(&table.path)
        .with_context(|| format!("unqualified 1D dataset {}", table.path))?;
    ensure!(
        table.dtype == dtype,
        "{}: expected dtype {dtype}",
        table.path
    );
    let want = &table.shape;
    let valid_cols = match (cols, want.as_slice()) {
        (None, [_]) => true,
        (Some(cols), [_, width]) => *width > 0 && (cols == 0 || *width == cols),
        _ => false,
    };
    ensure!(
        valid_cols && want.len() == current.len() && want[1..] == current[1..],
        "{}: incompatible shape {:?} for existing {current:?}",
        table.path,
        want
    );
    ensure!(
        want == current || (chunked && max.first().is_some_and(|&rows| want[0] <= rows)),
        "{}: shape {:?} exceeds existing layout or maxshape {max:?}",
        table.path,
        want
    );
    let width = if dtype == "<f8" { 8usize } else { 4usize };
    let size = want
        .iter()
        .try_fold(width, |n, &d| n.checked_mul(usize::try_from(d).ok()?));
    ensure!(
        size == Some(table.bytes.len()),
        "{}: invalid byte count",
        table.path
    );
    if dtype == "<f4" {
        let nan_allowed = table.path.ends_with("/Priessman Elevation")
            || table.path.ends_with("/Top of Pilot Channel");
        let allow_native_cell_area_posinf = table.path == CELL_VALUE_PATH
            && cell_context.is_some_and(|ctx| ctx.native_bytes.len() == table.bytes.len());
        let native_chunks = cell_context.map(|ctx| ctx.native_bytes.as_chunks::<4>().0);
        ensure!(
            table
                .bytes
                .as_chunks::<4>()
                .0
                .iter()
                .enumerate()
                .all(|(index, &raw)| {
                    let value = f32::from_le_bytes(raw);
                    let row = index / 3;
                    let col = index % 3;
                    value.is_finite()
                        || (nan_allowed && value.is_nan())
                        || (allow_native_cell_area_posinf
                            && col == 2
                            && cell_context.is_some_and(|ctx| ctx.terminal_rows.contains(&row))
                            && value.is_infinite()
                            && value.is_sign_positive()
                            && native_chunks.is_some_and(|native| {
                                let existing = f32::from_le_bytes(native[index]);
                                existing.is_infinite() && existing.is_sign_positive()
                            }))
                }),
            "{}: unexpected non-finite values",
            table.path
        );
    }
    if table
        .path
        .starts_with("Geometry/Structures/Property Tables/")
    {
        ensure!(
            want == current,
            "{}: a structure rating dataset must retain its native shape",
            table.path
        );
    }
    if dtype == "<f8" {
        ensure!(
            want == current,
            "{}: polygon area requires one value per existing polygon",
            table.path
        );
        ensure!(
            table.bytes.as_chunks::<8>().0.iter().all(|&raw| {
                let value = f64::from_le_bytes(raw);
                value.is_finite() && value >= 0.0
            }),
            "{}: polygon areas must be finite and non-negative",
            table.path
        );
    }
    Ok(())
}

fn check_readback(table: &Table, shape: &[u64], bytes: &[u8]) -> Result<()> {
    ensure!(
        table.shape == shape && table.bytes == bytes,
        "{}: failed exact byte readback",
        table.path
    );
    Ok(())
}

fn contains_variable_length(dtype: &Datatype) -> bool {
    match dtype {
        Datatype::VarLen { .. }
        | Datatype::String {
            size: StringSize::Variable,
            ..
        } => true,
        Datatype::Array { base, .. } => contains_variable_length(base),
        Datatype::Compound { fields, .. } => {
            fields.iter().any(|f| contains_variable_length(&f.datatype))
        }
        _ => false,
    }
}

fn dataset_digest(ds: &Dataset, bytes: &[u8]) -> Result<String> {
    let mut hash = Sha256::new();
    let dtype = ds.raw_datatype()?;
    hash.update((dtype.len() as u64).to_le_bytes());
    hash.update(dtype);
    hash.update((ds.shape().len() as u64).to_le_bytes());
    for dim in ds.shape() {
        hash.update(dim.to_le_bytes());
    }
    hash.update(bytes);
    Ok(format!("{:x}", hash.finalize()))
}

#[derive(Clone)]
struct DatasetState {
    address: u64,
    digest: String,
}

fn is_native_table_alias(path: &str, table: &str) -> bool {
    table
        .strip_prefix("Geometry/Cross Sections/Property Tables/")
        .zip(path.strip_prefix("Geometry/GeomPreprocess/Property Tables/"))
        .is_some_and(|(name, alias)| name == alias)
}

fn dataset_hashes(
    hdf: &GeometryHdf,
    expected: &BTreeMap<&str, &Table>,
) -> Result<BTreeMap<String, DatasetState>> {
    fn visit(
        group: &Group,
        prefix: &str,
        ancestors: &mut BTreeSet<u64>,
        expected: &BTreeMap<&str, &Table>,
        out: &mut BTreeMap<String, DatasetState>,
    ) -> Result<()> {
        ensure!(
            ancestors.insert(group.address()),
            "cyclic HDF group at {prefix}"
        );
        let (groups, datasets) = group.members()?;
        for ds in datasets {
            let path = format!("{prefix}{}", ds.name());
            ensure!(
                !contains_variable_length(ds.dtype()),
                "{path}: cannot verify variable-length dataset bytes"
            );
            let bytes = ds
                .read_raw_bytes()
                .with_context(|| format!("reading {path}"))?;
            if let Some(table) = expected.get(path.as_str()) {
                check_readback(table, ds.shape(), &bytes)?;
            }
            out.insert(
                path,
                DatasetState {
                    address: ds.address(),
                    digest: dataset_digest(&ds, &bytes)?,
                },
            );
        }
        for child in groups {
            let path = format!("{prefix}{}/", child.name());
            visit(&child, &path, ancestors, expected, out)?;
        }
        ancestors.remove(&group.address());
        Ok(())
    }

    let mut result = BTreeMap::new();
    visit(
        &hdf.file().root_group()?,
        "",
        &mut BTreeSet::new(),
        expected,
        &mut result,
    )?;
    for path in expected.keys() {
        ensure!(result.contains_key(*path), "{path}: missing from readback");
    }
    Ok(result)
}

fn dataset_receipts(
    before: &BTreeMap<String, DatasetState>,
    after: BTreeMap<String, DatasetState>,
    written: &BTreeMap<&str, &Table>,
) -> Result<BTreeMap<String, DatasetReceipt>> {
    ensure!(
        before.keys().eq(after.keys()),
        "dataset inventory changed during write-back"
    );
    for (path, table) in written {
        ensure!(
            after[*path].address == after[&table.path].address,
            "{path}: alias disconnected from {}",
            table.path
        );
    }
    after
        .into_iter()
        .map(|(path, after)| {
            let prior = &before[&path];
            let table = written.get(path.as_str());
            let alias_of = table
                .filter(|table| table.path != path)
                .map(|table| table.path.clone());
            ensure!(
                table.is_some() || prior.digest == after.digest,
                "{path}: untouched dataset changed"
            );
            Ok((
                path,
                DatasetReceipt {
                    sha256_before: prior.digest.clone(),
                    sha256_after: after.digest,
                    written: table.is_some(),
                    alias_of,
                },
            ))
        })
        .collect()
}

struct Lock(PathBuf);

impl Lock {
    fn acquire(target: &Path) -> Result<Self> {
        let path = target.with_file_name(format!(
            ".{}.writeback.lock",
            target.file_name().unwrap_or_default().to_string_lossy()
        ));
        let mut file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&path)
            .with_context(|| format!("acquiring exclusive write-back lock {}", path.display()))?;
        let guard = Self(path);
        writeln!(file, "pid={}", std::process::id())?;
        Ok(guard)
    }
}

impl Drop for Lock {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

fn sibling_copy(source: &Path, label: &str, suffix: &str) -> Result<NamedTempFile> {
    let parent = source.parent().context("missing geometry parent")?;
    let mut copy = Builder::new()
        .prefix(label)
        .suffix(suffix)
        .tempfile_in(parent)?;
    io::copy(&mut File::open(source)?, copy.as_file_mut())?;
    copy.as_file()
        .set_permissions(fs::metadata(source)?.permissions())?;
    copy.as_file().sync_all()?;
    Ok(copy)
}

fn publish(
    stage: NamedTempFile,
    target: &Path,
    original_sha: &str,
    modified: std::time::SystemTime,
    restore_mtime: bool,
) -> Result<()> {
    ensure!(
        file_sha256(target)? == original_sha,
        "target changed during write-back"
    );
    if restore_mtime {
        stage.as_file().set_modified(modified)?;
    }
    stage.as_file().sync_all()?;
    stage
        .persist(target)
        .with_context(|| format!("replacing {}", target.display()))?;
    Ok(())
}

fn validate_tables_internal<'a>(
    hdf: &GeometryHdf,
    tables: &'a [Table],
) -> Result<(
    BTreeMap<&'a str, &'a Table>,
    Vec<bool>,
    BTreeMap<u64, &'a Table>,
)> {
    ensure!(!tables.is_empty(), "no 1D tables to write");
    let mut written = BTreeMap::new();
    for table in tables {
        ensure!(
            written.insert(table.path.as_str(), table).is_none(),
            "{}: duplicate dataset",
            table.path
        );
    }
    check_geometry(hdf)?;
    let mut resize = Vec::with_capacity(tables.len());
    let mut by_address = BTreeMap::new();
    for table in tables {
        let ds = hdf
            .file()
            .dataset(&table.path)
            .with_context(|| format!("{}: target dataset must already exist", table.path))?;
        if let Some(path) = table
            .path
            .strip_prefix("Geometry/Structures/Property Tables/")
        {
            let (name, _) = path
                .rsplit_once('/')
                .context("invalid structure rating dataset path")?;
            ensure!(
                structure_rating_group_exists(hdf, name)?,
                "{}: structure is not a qualified 1D culvert or storage-area connection rating family",
                table.path
            );
        }
        let cell_context_owned = read_cell_value_context(hdf, table, &ds, &written)?;
        let cell_context = cell_context_owned
            .as_ref()
            .map(|(native_bytes, terminal_rows)| CellValueContext {
                native_bytes: native_bytes.as_slice(),
                terminal_rows: terminal_rows.clone(),
            });
        check_table(
            table,
            ds.shape(),
            ds.max_dims().unwrap_or(ds.shape()),
            ds.chunks().is_some(),
            cell_context.as_ref(),
        )?;
        let native_type = match table.dtype {
            "<i4" => Datatype::FixedPoint {
                size: 4,
                signed: true,
                byte_order: ByteOrder::LittleEndian,
            },
            "<f4" => Datatype::FloatingPoint {
                size: 4,
                byte_order: ByteOrder::LittleEndian,
            },
            "<f8" => Datatype::FloatingPoint {
                size: 8,
                byte_order: ByteOrder::LittleEndian,
            },
            _ => unreachable!("qualified table schema"),
        };
        ensure!(
            ds.dtype() == &native_type,
            "{}: native dtype differs from {}",
            table.path,
            table.dtype
        );
        ensure!(
            by_address.insert(ds.address(), table).is_none(),
            "{}: target object already has a write payload",
            table.path
        );
        resize.push(table.shape != ds.shape());
    }
    Ok((written, resize, by_address))
}

/// Validate provenance, schema compatibility, finiteness, and target layout for a
/// 1D write-back payload without modifying the file or loading a C HDF5 runtime.
pub fn validate_write_back(hdf: &GeometryHdf, tables: &[Table]) -> Result<()> {
    validate_tables_internal(hdf, tables)?;
    Ok(())
}

/// Replace existing 1D HTAB datasets in a completed, staged geometry.
///
/// Pass only coherently generated tables for this geometry. The source digest
/// binds the products to the original bytes. The shared library must be a
/// trusted HDF5 1.10+ library for the current process architecture.
///
/// # Safety
/// The library and its dependencies must implement the HDF5 1.10+ C ABI.
pub unsafe fn write_back(
    target: &Path,
    source_sha256: &str,
    tables: &[Table],
    library: &Path,
    restore_mtime: bool,
) -> Result<Receipt> {
    let metadata = fs::symlink_metadata(target)?;
    ensure!(
        metadata.is_file() && !metadata.permissions().readonly(),
        "target must be a writable regular file"
    );
    let target = std::path::absolute(target)?;
    let _lock = Lock::acquire(&target)?;
    ensure!(
        file_sha256(&target)? == source_sha256,
        "target changed since tables were generated"
    );
    let modified = metadata.modified()?;

    let hdf = GeometryHdf::open(&target)?;
    let (mut written, resize, by_address) = validate_tables_internal(&hdf, tables)?;
    let before = dataset_hashes(&hdf, &BTreeMap::new())?;
    drop(hdf);
    for path in written.keys() {
        ensure!(
            before.contains_key(*path),
            "{path}: dataset outside target inventory"
        );
    }

    for (path, state) in &before {
        if let Some(table) = by_address.get(&state.address) {
            if path != &table.path {
                ensure!(
                    is_native_table_alias(path, &table.path),
                    "{path}: unexpected alias of written dataset {}",
                    table.path
                );
            }
            written.insert(path, table);
        }
    }

    // SAFETY: the caller supplies a trusted, compatible HDF5 runtime.
    let native = unsafe { native::Library::load(library)? };
    let filename = target.file_name().unwrap_or_default().to_string_lossy();
    let backup = sibling_copy(&target, &format!("{filename}.pre-writeback."), ".bak")?;
    let stage = sibling_copy(&target, &format!(".{filename}.writeback-stage."), ".tmp")?;
    ensure!(
        file_sha256(backup.path())? == source_sha256 && file_sha256(stage.path())? == source_sha256,
        "target changed while staging"
    );
    backup.as_file().set_modified(modified)?;
    backup.as_file().sync_all()?;
    let (_, backup) = backup.keep().context("retaining pre-writeback backup")?;

    let hdf5_library_version = native.write(stage.path(), tables, &resize)?;
    let hdf = GeometryHdf::open(stage.path())?;
    check_geometry(&hdf)?;
    let datasets = dataset_receipts(&before, dataset_hashes(&hdf, &written)?, &written)?;
    drop(hdf);
    let sha256_after = file_sha256(stage.path())?;
    publish(stage, &target, source_sha256, modified, restore_mtime)?;
    Ok(Receipt {
        geometry_hdf: target,
        backup,
        file_version: FILE_VERSION,
        hdf5_library_version,
        sha256_before: source_sha256.to_owned(),
        sha256_after,
        exact_readback: true,
        mtime_restored: restore_mtime,
        datasets,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table() -> Table {
        Table {
            path: "Geometry/Cross Sections/Property Tables/Cell Value".to_owned(),
            dtype: "<f4",
            shape: vec![2, 3],
            bytes: [0.0f32, 1.0, 2.0, 3.0, 4.0, 5.0]
                .into_iter()
                .flat_map(f32::to_le_bytes)
                .collect(),
        }
    }

    #[test]
    fn guards_allow_only_schema_compatible_writes() {
        let mut input = table();
        assert!(check_table(&input, &[2, 3], &[2, 3], false, None).is_ok());
        assert!(check_table(&input, &[1, 3], &[u64::MAX, 3], true, None).is_ok());
        assert!(check_table(&input, &[1, 3], &[1, 3], true, None).is_err());
        assert!(check_table(&input, &[1, 3], &[u64::MAX, 3], false, None).is_err());
        assert!(check_table(&input, &[2, 2], &[2, 2], true, None).is_err());
        assert!(check_table(&input, &[6], &[6], true, None).is_err());
        input.dtype = "<i4";
        assert!(check_table(&input, &[2, 3], &[2, 3], false, None).is_err());
        input.dtype = "<f4";
        input.bytes[..4].copy_from_slice(&f32::INFINITY.to_le_bytes());
        assert!(check_table(&input, &[2, 3], &[2, 3], false, None).is_err());
        input.bytes[..4].copy_from_slice(&0.0f32.to_le_bytes());
        input.bytes.pop();
        assert!(check_table(&input, &[2, 3], &[2, 3], false, None).is_err());
    }

    #[test]
    fn cell_value_allows_positive_infinity_only_matching_native_terminal_surface_area() {
        let mut input = table();
        let finite_native = input.bytes.clone();
        let terminal_row_1 = BTreeSet::from([1usize]);
        // Put +inf in row 1, col 2 (terminal surface area of a [0, 2] reach cell).
        input.bytes[20..24].copy_from_slice(&f32::INFINITY.to_le_bytes());
        assert!(check_table(&input, &[2, 3], &[2, 3], false, None).is_err());
        assert!(
            check_table(
                &input,
                &[2, 3],
                &[2, 3],
                false,
                Some(&CellValueContext {
                    native_bytes: &finite_native,
                    terminal_rows: terminal_row_1.clone(),
                }),
            )
            .is_err()
        );

        let mut matching_native = finite_native.clone();
        matching_native[20..24].copy_from_slice(&f32::INFINITY.to_le_bytes());
        assert!(
            check_table(
                &input,
                &[2, 3],
                &[2, 3],
                false,
                Some(&CellValueContext {
                    native_bytes: &matching_native,
                    terminal_rows: terminal_row_1.clone(),
                }),
            )
            .is_ok()
        );

        // Non-terminal row +inf in col 2 stays refused even when matching native bytes.
        let mut non_terminal_input = table();
        non_terminal_input.bytes[8..12].copy_from_slice(&f32::INFINITY.to_le_bytes());
        let mut non_terminal_native = finite_native.clone();
        non_terminal_native[8..12].copy_from_slice(&f32::INFINITY.to_le_bytes());
        assert!(
            check_table(
                &non_terminal_input,
                &[2, 3],
                &[2, 3],
                false,
                Some(&CellValueContext {
                    native_bytes: &non_terminal_native,
                    terminal_rows: terminal_row_1.clone(),
                }),
            )
            .is_err()
        );

        // Empty terminal-row set refuses terminal +inf even when matching native bytes.
        assert!(
            check_table(
                &input,
                &[2, 3],
                &[2, 3],
                false,
                Some(&CellValueContext {
                    native_bytes: &matching_native,
                    terminal_rows: BTreeSet::new(),
                }),
            )
            .is_err()
        );

        // -inf and NaN in col 2 stay refused even if present in native bytes.
        for bad in [f32::NEG_INFINITY, f32::NAN] {
            let mut bad_input = table();
            bad_input.bytes[20..24].copy_from_slice(&bad.to_le_bytes());
            let mut bad_native = finite_native.clone();
            bad_native[20..24].copy_from_slice(&bad.to_le_bytes());
            assert!(
                check_table(
                    &bad_input,
                    &[2, 3],
                    &[2, 3],
                    false,
                    Some(&CellValueContext {
                        native_bytes: &bad_native,
                        terminal_rows: terminal_row_1.clone(),
                    }),
                )
                .is_err()
            );
        }

        // +inf in col 0 or col 1 stays refused even if present in native bytes.
        for offset in [0usize, 4, 12, 16] {
            let mut bad_input = table();
            bad_input.bytes[offset..offset + 4].copy_from_slice(&f32::INFINITY.to_le_bytes());
            let mut bad_native = finite_native.clone();
            bad_native[offset..offset + 4].copy_from_slice(&f32::INFINITY.to_le_bytes());
            assert!(
                check_table(
                    &bad_input,
                    &[2, 3],
                    &[2, 3],
                    false,
                    Some(&CellValueContext {
                        native_bytes: &bad_native,
                        terminal_rows: terminal_row_1.clone(),
                    }),
                )
                .is_err()
            );
        }
    }

    #[test]
    fn parse_terminal_cell_rows_extracts_reach_cell_ends_only() {
        let info = |pairs: &[[i32; 2]]| -> Vec<u8> {
            pairs
                .iter()
                .flat_map(|pair| pair.iter().flat_map(|v| v.to_le_bytes()))
                .collect()
        };
        assert_eq!(
            parse_terminal_cell_rows(&info(&[[0, 2], [2, 3], [5, 1]]), 6),
            Some(BTreeSet::from([1, 4, 5]))
        );
        // Out-of-bounds or negative Cell Info rows are rejected.
        assert_eq!(parse_terminal_cell_rows(&info(&[[0, 7]]), 6), None);
        assert_eq!(parse_terminal_cell_rows(&info(&[[-1, 2]]), 6), None);
        assert_eq!(parse_terminal_cell_rows(&info(&[[0, -1]]), 6), None);
        assert_eq!(parse_terminal_cell_rows(&[0u8; 7], 6), None);
    }

    #[test]
    fn structure_rating_rows_match_culverts_and_sa_connections_only() {
        let row = |pairs: &[(&str, AttrValue)]| -> BTreeMap<String, AttrValue> {
            pairs
                .iter()
                .map(|(k, v)| ((*k).to_owned(), v.clone()))
                .collect()
        };
        let culvert = row(&[
            ("Type", AttrValue::Text("Culvert".into())),
            (
                "Groupname",
                AttrValue::Text("Beaver Creek, Kentwood (5.4)".into()),
            ),
        ]);
        assert!(matches_structure_rating_row(
            &culvert,
            "Beaver Creek, Kentwood (5.4)"
        ));
        assert!(!matches_structure_rating_row(&culvert, "Other"));

        let sa_conn = row(&[
            ("Type", AttrValue::Text("Connection".into())),
            ("Mode", AttrValue::Text("Weir/Gate/Culverts".into())),
            ("US Type", AttrValue::Text("SA".into())),
            ("DS Type", AttrValue::Text("SA".into())),
            ("US SA/2D", AttrValue::Text("Marsh".into())),
            ("DS SA/2D", AttrValue::Text("Ramden".into())),
            ("Use RC Family", AttrValue::I64(1)),
            (
                "Groupname",
                AttrValue::Text("Marsh to Ramden, Clv Marsh-Ramden".into()),
            ),
            ("Connection", AttrValue::Text("Clv Marsh-Ramden".into())),
        ]);
        assert!(matches_structure_rating_row(&sa_conn, "Clv Marsh-Ramden"));
        assert!(!matches_structure_rating_row(
            &sa_conn,
            "Marsh to Ramden, Clv Marsh-Ramden"
        ));

        let mut no_family = sa_conn.clone();
        no_family.insert("Use RC Family".into(), AttrValue::I64(0));
        assert!(!matches_structure_rating_row(
            &no_family,
            "Clv Marsh-Ramden"
        ));

        let mut two_d_conn = sa_conn.clone();
        two_d_conn.insert("DS Type".into(), AttrValue::Text("2D".into()));
        assert!(!matches_structure_rating_row(
            &two_d_conn,
            "Clv Marsh-Ramden"
        ));

        let bridge = row(&[
            ("Type", AttrValue::Text("Bridge".into())),
            (
                "Groupname",
                AttrValue::Text("Beaver Creek, Kentwood (5.4)".into()),
            ),
        ]);
        assert!(matches_structure_rating_row(
            &bridge,
            "Beaver Creek, Kentwood (5.4)"
        ));
    }

    #[test]
    fn readback_compares_bits_and_shape() {
        let input = table();
        assert!(check_readback(&input, &[2, 3], &input.bytes).is_ok());
        assert!(check_readback(&input, &[3, 2], &input.bytes).is_err());
        let mut bytes = input.bytes.clone();
        bytes[..4].copy_from_slice(&(-0.0f32).to_le_bytes());
        assert!(check_readback(&input, &[2, 3], &bytes).is_err());
    }

    #[test]
    fn receipts_cover_untouched_datasets_and_refuse_any_difference() {
        let input = table();
        let alias = "Geometry/GeomPreprocess/Property Tables/Cell Value";
        assert!(is_native_table_alias(alias, &input.path));
        assert!(!is_native_table_alias("Geometry/Coordinates", &input.path));
        let written = BTreeMap::from([(input.path.as_str(), &input), (alias, &input)]);
        let state = |address, digest: &str| DatasetState {
            address,
            digest: digest.to_string(),
        };
        let before = BTreeMap::from([
            (input.path.clone(), state(1, "table-before")),
            (alias.to_owned(), state(1, "table-before")),
            ("Coordinates".to_owned(), state(2, "coords")),
        ]);
        let mut after = before.clone();
        after.insert(input.path.clone(), state(1, "table-after"));
        after.insert(alias.to_owned(), state(1, "table-after"));
        let receipt = dataset_receipts(&before, after.clone(), &written).unwrap();
        assert!(receipt[&input.path].written);
        assert_eq!(receipt[&input.path].sha256_after, "table-after");
        assert_eq!(
            receipt[alias].alias_of.as_deref(),
            Some(input.path.as_str())
        );
        assert!(!receipt["Coordinates"].written);
        assert_eq!(
            receipt["Coordinates"].sha256_before,
            receipt["Coordinates"].sha256_after
        );
        let mut detached = after.clone();
        detached.get_mut(alias).unwrap().address = 3;
        assert!(dataset_receipts(&before, detached, &written).is_err());
        after.insert("Coordinates".to_string(), state(2, "different"));
        assert!(dataset_receipts(&before, after.clone(), &written).is_err());
        after.remove("Coordinates");
        assert!(dataset_receipts(&before, after, &written).is_err());
    }

    #[test]
    fn verified_sibling_replaces_target_under_lock_with_backup_and_mtime() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let target = dir.path().join("test.g01.hdf");
        let input = table();
        fs::write(&target, b"original")?;
        let modified = std::time::UNIX_EPOCH + std::time::Duration::from_secs(1_700_000_000);
        OpenOptions::new()
            .write(true)
            .open(&target)?
            .set_modified(modified)?;
        let original_sha = file_sha256(&target)?;
        let lock = Lock::acquire(&target)?;
        assert!(Lock::acquire(&target).is_err());
        let (_, backup) = sibling_copy(&target, "backup-", ".bak")?.keep()?;
        let mut stage = Builder::new().tempfile_in(dir.path())?;
        stage.write_all(&input.bytes)?;
        check_readback(&input, &[2, 3], &fs::read(stage.path())?)?;
        publish(stage, &target, &original_sha, modified, true)?;
        assert_eq!(fs::read(backup)?, b"original");
        assert_eq!(fs::read(&target)?, input.bytes);
        assert_eq!(fs::metadata(&target)?.modified()?, modified);
        drop(lock);
        assert!(Lock::acquire(&target).is_ok());
        Ok(())
    }

    #[test]
    fn replacement_refuses_when_target_changes_after_staging() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let target = dir.path().join("test.g01.hdf");
        fs::write(&target, b"original")?;
        let original_sha = file_sha256(&target)?;
        let stage = sibling_copy(&target, "stage-", ".tmp")?;
        let stage_path = stage.path().to_path_buf();
        fs::write(&target, b"another writer")?;
        assert!(publish(stage, &target, &original_sha, std::time::UNIX_EPOCH, false).is_err());
        assert!(!stage_path.exists());
        assert_eq!(fs::read(target)?, b"another writer");
        Ok(())
    }
}
