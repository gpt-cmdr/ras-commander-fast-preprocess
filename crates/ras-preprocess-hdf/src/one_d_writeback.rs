//! Transactional replacement of existing HEC-RAS 7.0.2 cross-section tables.
//!
//! Reads and verification use the workspace's pure Rust reader. Only writing
//! the staged file needs a compatible, caller-supplied HDF5 shared library.

mod native;

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File, OpenOptions};
use std::io::{self, Write};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use hdf5_reader::{ByteOrder, Dataset, Datatype, StringSize, group::Group};
use serde::Serialize;
use sha2::{Digest, Sha256};
use tempfile::{Builder, NamedTempFile};

use crate::{AttrValue, GeometryHdf, attrs::decode_attributes};

pub const FILE_VERSION: &str = "HEC-RAS 7.0.2 October 2026";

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

pub fn file_sha256(path: &Path) -> Result<String> {
    let mut f = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut hash = Sha256::new();
    io::copy(&mut f, &mut hash)?;
    Ok(format!("{:x}", hash.finalize()))
}

pub fn check_geometry(hdf: &GeometryHdf) -> Result<()> {
    let version = hdf.root_attributes()?.file_version;
    ensure!(
        version.as_deref() == Some(FILE_VERSION),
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

fn culvert_group_exists(hdf: &GeometryHdf, name: &str) -> Result<bool> {
    let dataset = hdf.file().dataset("Geometry/Structures/Attributes")?;
    let records =
        crate::attrs::decode_compound_records(&dataset.read_raw_bytes()?, dataset.dtype())
            .context("invalid native structure attributes")?;
    Ok(records.iter().any(|row| {
        let text = |field| row.get(field).and_then(AttrValue::as_str).map(str::trim);
        text("Groupname") == Some(name) && text("Type") == Some("Culvert")
    }))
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

fn check_table(table: &Table, current: &[u64], max: &[u64], chunked: bool) -> Result<()> {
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
        ensure!(
            table.bytes.as_chunks::<4>().0.iter().all(|&raw| {
                let value = f32::from_le_bytes(raw);
                value.is_finite() || (nan_allowed && value.is_nan())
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
            "{}: a culvert dataset must retain its native shape",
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

    ensure!(!tables.is_empty(), "no 1D tables to write");
    let mut written = BTreeMap::new();
    for table in tables {
        ensure!(
            written.insert(table.path.as_str(), table).is_none(),
            "{}: duplicate dataset",
            table.path
        );
    }
    let hdf = GeometryHdf::open(&target)?;
    check_geometry(&hdf)?;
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
                .context("invalid culvert dataset path")?;
            ensure!(
                culvert_group_exists(&hdf, name)?,
                "{}: structure is not a 1D culvert",
                table.path
            );
            check_readback(table, ds.shape(), &ds.read_raw_bytes()?)?;
        }
        check_table(
            table,
            ds.shape(),
            ds.max_dims().unwrap_or(ds.shape()),
            ds.chunks().is_some(),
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
        assert!(check_table(&input, &[2, 3], &[2, 3], false).is_ok());
        assert!(check_table(&input, &[1, 3], &[u64::MAX, 3], true).is_ok());
        assert!(check_table(&input, &[1, 3], &[1, 3], true).is_err());
        assert!(check_table(&input, &[1, 3], &[u64::MAX, 3], false).is_err());
        assert!(check_table(&input, &[2, 2], &[2, 2], true).is_err());
        assert!(check_table(&input, &[6], &[6], true).is_err());
        input.dtype = "<i4";
        assert!(check_table(&input, &[2, 3], &[2, 3], false).is_err());
        input.dtype = "<f4";
        input.bytes[..4].copy_from_slice(&f32::INFINITY.to_le_bytes());
        assert!(check_table(&input, &[2, 3], &[2, 3], false).is_err());
        input.bytes[..4].copy_from_slice(&0.0f32.to_le_bytes());
        input.bytes.pop();
        assert!(check_table(&input, &[2, 3], &[2, 3], false).is_err());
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
