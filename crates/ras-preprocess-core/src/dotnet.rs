//! Small helpers that reproduce.NET base-library semantics the native code relies on.
//!
//! Only behavior that can change a result bit is mirrored here: float comparison order
//! (NaN handling), sort placement of NaN, and the exact binary-search probe sequence.

use std::cmp::Ordering;

/// `System.Single.CompareTo`: total order where NaN sorts before every number and equals
/// itself. `-0.0` and `+0.0` compare equal.
#[inline]
pub fn single_compare_to(a: f32, b: f32) -> Ordering {
    if a < b {
        Ordering::Less
    } else if a > b {
        Ordering::Greater
    } else if a == b {
        Ordering::Equal
    } else if a.is_nan() {
        if b.is_nan() {
            Ordering::Equal
        } else {
            Ordering::Less
        }
    } else {
        Ordering::Greater
    }
}

/// Ascending sort of floats as `List<float>.Sort()` orders values: NaN first, then by `<`.
///
/// The.NET sort is unstable, so the relative order of `-0.0` and `+0.0` is unspecified
/// natively; it is resolved here by input order (stable sort). Only the value written,
/// never the arithmetic, can differ, and only for exact signed zeros.
pub fn sort_singles(values: &mut [f32]) {
    values.sort_by(|a, b| single_compare_to(*a, *b));
}

/// `Array.BinarySearch<T>(array, value, comparer)`: classic lo/hi bisection returning the
/// matching index, or the bitwise complement of the insertion point. The probe sequence
/// matters when several entries compare equal, so it is reproduced exactly.
pub fn binary_search_by<T>(
    items: &[T],
    mut compare_to_value: impl FnMut(&T) -> Ordering,
) -> Result<usize, usize> {
    let mut lo: isize = 0;
    let mut hi: isize = items.len() as isize - 1;
    while lo <= hi {
        let i = lo + ((hi - lo) >> 1);
        match compare_to_value(&items[i as usize]) {
            Ordering::Equal => return Ok(i as usize),
            Ordering::Less => lo = i + 1,
            Ordering::Greater => hi = i - 1,
        }
    }
    Err(lo as usize)
}

/// Which implementation [`math_pow`] is using.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PowBackend {
    /// `pow` exported by `msvcr120_clr0400.dll`, the C runtime behind.NET Framework 4.x
    /// `System.Math.Pow` (HEC-RAS 7.0.1 RasMapper runs on.NET Framework). Bit-identical
    /// to the native preprocessor's `Math.Pow` on the same CPU.
    ClrFramework,
    /// Rust `f64::powf` (the platform C runtime); the default backend. Differs from the
    /// .NET Framework routine by 1 ulp on a small fraction of inputs, which can flip
    /// near-tie conveyance comparisons and change a bisected table row.
    Std,
}

/// `System.Math.Pow`. With the opt-in `clr-pow` feature (strict-parity diagnostics) this
/// is the.NET Framework routine the native preprocessor calls; by default it is Rust
/// `f64::powf`, accepted under the 2026-11-23 decision that a <=1-ulp difference from
/// native is tolerated in favor of performance.
#[inline]
pub fn math_pow(x: f64, y: f64) -> f64 {
    match clr_pow() {
        Some(f) => f(x, y),
        None => x.powf(y),
    }
}

/// Reports the active [`math_pow`] backend (record it in parity receipts).
pub fn pow_backend() -> PowBackend {
    if clr_pow().is_some() {
        PowBackend::ClrFramework
    } else {
        PowBackend::Std
    }
}

type PowFn = extern "C" fn(f64, f64) -> f64;

#[cfg(all(windows, feature = "clr-pow"))]
fn clr_pow() -> Option<PowFn> {
    use std::sync::OnceLock;
    static POW: OnceLock<Option<PowFn>> = OnceLock::new();
    *POW.get_or_init(|| {
        if std::env::var_os("RAS_PREPROCESS_STD_POW").is_some() {
            return None;
        }
        unsafe extern "system" {
            fn LoadLibraryW(name: *const u16) -> *mut core::ffi::c_void;
            fn GetProcAddress(
                module: *mut core::ffi::c_void,
                name: *const u8,
            ) -> *mut core::ffi::c_void;
        }
        let name: Vec<u16> = "msvcr120_clr0400.dll".encode_utf16().chain([0]).collect();
        // SAFETY: plain Win32 calls with NUL-terminated names; the module is never
        // unloaded, and the CRT `pow` symbol has the C signature double(double, double).
        unsafe {
            let module = LoadLibraryW(name.as_ptr());
            if module.is_null() {
                return None;
            }
            let sym = GetProcAddress(module, c"pow".as_ptr().cast());
            if sym.is_null() {
                None
            } else {
                Some(std::mem::transmute::<*mut core::ffi::c_void, PowFn>(sym))
            }
        }
    })
}

#[cfg(not(all(windows, feature = "clr-pow")))]
fn clr_pow() -> Option<PowFn> {
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nan_sorts_first() {
        let mut v = [3.0, f32::NAN, -1.0, 2.0];
        sort_singles(&mut v);
        assert!(v[0].is_nan());
        assert_eq!(&v[1..], &[-1.0, 2.0, 3.0]);
    }

    #[test]
    fn binary_search_matches_dotnet_complement() {
        let v = [1.0f32, 2.0, 4.0];
        let f = |t: f32| binary_search_by(&v, |x| single_compare_to(*x, t));
        assert_eq!(f(2.0), Ok(1));
        assert_eq!(f(3.0), Err(2));
        assert_eq!(f(0.0), Err(0));
        assert_eq!(f(5.0), Err(3));
    }
}
