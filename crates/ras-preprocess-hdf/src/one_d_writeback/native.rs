use std::ffi::{CString, c_char, c_int, c_uint, c_void};
use std::path::Path;
use std::sync::Mutex;

use anyhow::{Context, Result, ensure};

use super::Table;

// HDF5 1.10+ public ABI. The engine never links or builds HDF5.
type Hid = i64;
type Close = unsafe extern "C" fn(Hid) -> c_int;
const DEFAULT: Hid = 0;
const ALL: Hid = 0;
const RDWR: c_uint = 1;
const VIRTUAL: c_int = 3;

static NATIVE_LOCK: Mutex<()> = Mutex::new(());

struct Handle(Hid, Close);

impl Handle {
    fn open(id: Hid, close: Close, what: &str) -> Result<Self> {
        ensure!(id >= 0, "HDF5 could not open {what}");
        Ok(Self(id, close))
    }

    fn close(mut self) -> Result<()> {
        let id = std::mem::replace(&mut self.0, -1);
        // SAFETY: this handle owns a live identifier of the corresponding kind.
        ensure!(unsafe { (self.1)(id) } >= 0, "HDF5 close failed");
        Ok(())
    }
}

impl Drop for Handle {
    fn drop(&mut self) {
        if self.0 >= 0 {
            // SAFETY: the matching close function outlives the identifier.
            unsafe { (self.1)(self.0) };
        }
    }
}

pub(super) struct Library {
    _library: libloading::Library,
    init: unsafe extern "C" fn() -> c_int,
    version: unsafe extern "C" fn(*mut c_uint, *mut c_uint, *mut c_uint) -> c_int,
    open_file: unsafe extern "C" fn(*const c_char, c_uint, Hid) -> Hid,
    close_file: Close,
    open_dataset: unsafe extern "C" fn(Hid, *const c_char, Hid) -> Hid,
    close_dataset: Close,
    get_space: unsafe extern "C" fn(Hid) -> Hid,
    close_space: Close,
    get_dims: unsafe extern "C" fn(Hid, *mut u64, *mut u64) -> c_int,
    get_type: unsafe extern "C" fn(Hid) -> Hid,
    close_type: Close,
    types_equal: unsafe extern "C" fn(Hid, Hid) -> c_int,
    f32_le: *const Hid,
    f64_le: *const Hid,
    i32_le: *const Hid,
    get_creation_plist: unsafe extern "C" fn(Hid) -> Hid,
    close_plist: Close,
    external_count: unsafe extern "C" fn(Hid) -> c_int,
    layout: unsafe extern "C" fn(Hid) -> c_int,
    set_extent: unsafe extern "C" fn(Hid, *const u64) -> c_int,
    write_dataset: unsafe extern "C" fn(Hid, Hid, Hid, Hid, Hid, *const c_void) -> c_int,
}

impl Library {
    /// The caller supplies a trusted, ABI-compatible HDF5 runtime.
    pub(super) unsafe fn load(path: &Path) -> Result<Self> {
        ensure!(
            path.is_absolute() && path.is_file(),
            "HDF5 library must be an absolute file path"
        );
        // SAFETY: caller vouches for this native runtime and its public ABI.
        let library = unsafe { libloading::Library::new(path) }
            .with_context(|| format!("loading HDF5 library {}", path.display()))?;
        macro_rules! symbol {
            ($name:literal) => {{
                // SAFETY: field types match the HDF5 1.10+ declarations; the
                // library is kept alive for as long as any pointer can be used.
                *unsafe { library.get(concat!($name, "\0").as_bytes()) }
                    .with_context(|| concat!("HDF5 runtime lacks ", $name))?
            }};
        }
        Ok(Self {
            init: symbol!("H5open"),
            version: symbol!("H5get_libversion"),
            open_file: symbol!("H5Fopen"),
            close_file: symbol!("H5Fclose"),
            open_dataset: symbol!("H5Dopen2"),
            close_dataset: symbol!("H5Dclose"),
            get_space: symbol!("H5Dget_space"),
            close_space: symbol!("H5Sclose"),
            get_dims: symbol!("H5Sget_simple_extent_dims"),
            get_type: symbol!("H5Dget_type"),
            close_type: symbol!("H5Tclose"),
            types_equal: symbol!("H5Tequal"),
            f32_le: symbol!("H5T_IEEE_F32LE_g"),
            f64_le: symbol!("H5T_IEEE_F64LE_g"),
            i32_le: symbol!("H5T_STD_I32LE_g"),
            get_creation_plist: symbol!("H5Dget_create_plist"),
            close_plist: symbol!("H5Pclose"),
            external_count: symbol!("H5Pget_external_count"),
            layout: symbol!("H5Pget_layout"),
            set_extent: symbol!("H5Dset_extent"),
            write_dataset: symbol!("H5Dwrite"),
            _library: library,
        })
    }

    pub(super) fn write(
        &self,
        stage: &Path,
        tables: &[Table],
        resize: &[bool],
    ) -> Result<[c_uint; 3]> {
        let _guard = NATIVE_LOCK
            .lock()
            .map_err(|_| anyhow::anyhow!("HDF5 write lock poisoned"))?;
        let path = CString::new(stage.to_str().context("HDF5 staging path is not UTF-8")?)?;
        // SAFETY: the library ABI was checked by the caller, path is terminated
        // and open handles are confined to this scope. All HDF5 calls are serialized.
        let (mut major, mut minor, mut patch) = (0, 0, 0);
        let file = unsafe {
            ensure!(
                (self.version)(&mut major, &mut minor, &mut patch) >= 0,
                "HDF5 version check failed"
            );
            ensure!(
                (major, minor) >= (1, 10),
                "write-back needs HDF5 1.10 or later"
            );
            ensure!((self.init)() >= 0, "HDF5 initialization failed");
            Handle::open(
                (self.open_file)(path.as_ptr(), RDWR, DEFAULT),
                self.close_file,
                "staged HDF",
            )?
        };
        for (table, &resize) in tables.iter().zip(resize) {
            self.write_table(&file, table, resize)?;
        }
        file.close()?;
        Ok([major, minor, patch])
    }

    fn check_extent(&self, ds: Hid, expected: &[u64], resize: bool) -> Result<()> {
        use std::ptr::null_mut;
        // SAFETY: ds is live. Ask for rank before providing the dimension buffer.
        unsafe {
            let space = Handle::open((self.get_space)(ds), self.close_space, "dataset space")?;
            let rank = (self.get_dims)(space.0, null_mut(), null_mut());
            ensure!(rank as usize == expected.len(), "HDF5 dataset rank changed");
            let mut dimensions = vec![0; expected.len()];
            ensure!(
                (self.get_dims)(space.0, dimensions.as_mut_ptr(), null_mut()) == rank,
                "HDF5 could not read dataset dimensions"
            );
            ensure!(
                (resize && dimensions[1..] == expected[1..]) || dimensions == expected,
                "HDF5 dataset extent differs from the write buffer"
            );
            space.close()
        }
    }

    fn write_table(&self, file: &Handle, table: &Table, resize: bool) -> Result<()> {
        let path = CString::new(table.path.as_str())?;
        // SAFETY: identifiers and symbols belong to this live library; the
        // Rust preflight checked rank, shape and byte count. The exact file
        // dtype is compared before any HDF5 transfer, avoiding conversion.
        unsafe {
            let ds = Handle::open(
                (self.open_dataset)(file.0, path.as_ptr(), DEFAULT),
                self.close_dataset,
                &table.path,
            )?;
            let ty = Handle::open((self.get_type)(ds.0), self.close_type, "dataset type")?;
            let expected = match table.dtype {
                "<f4" => *self.f32_le,
                "<f8" => *self.f64_le,
                "<i4" => *self.i32_le,
                _ => unreachable!("preflight permits only f64, f32 and i32"),
            };
            ensure!(
                (self.types_equal)(ty.0, expected) > 0,
                "{}: native dtype differs from {}",
                table.path,
                table.dtype
            );
            let plist = Handle::open(
                (self.get_creation_plist)(ds.0),
                self.close_plist,
                "dataset creation properties",
            )?;
            let layout = (self.layout)(plist.0);
            ensure!(
                (self.external_count)(plist.0) == 0 && (0..VIRTUAL).contains(&layout),
                "{}: requires local, non-virtual dataset storage",
                table.path
            );
            self.check_extent(ds.0, &table.shape, resize)?;
            if resize {
                ensure!(
                    (self.set_extent)(ds.0, table.shape.as_ptr()) >= 0,
                    "{}: resize failed",
                    table.path
                );
                self.check_extent(ds.0, &table.shape, false)?;
            }
            if !table.bytes.is_empty() {
                ensure!(
                    (self.write_dataset)(
                        ds.0,
                        ty.0,
                        ALL,
                        ALL,
                        DEFAULT,
                        table.bytes.as_ptr().cast()
                    ) >= 0,
                    "{}: HDF5 write failed",
                    table.path
                );
            }
            plist.close()?;
            ty.close()?;
            ds.close()
        }
    }
}
