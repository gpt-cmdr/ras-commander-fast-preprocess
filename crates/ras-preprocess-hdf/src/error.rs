//! Errors raised while reading a geometry HDF.

use std::path::PathBuf;

/// Result alias for this crate.
pub type Result<T> = std::result::Result<T, Error>;

/// A refusal to read: the file, an object or its layout is not what the reader requires.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// The HDF5 layer failed (open, parse, decode).
    #[error("{path}: {source}")]
    Hdf5 {
        path: String,
        #[source]
        source: hdf5_reader::error::Error,
    },
    /// A required group or dataset is absent.
    #[error("missing HDF object `{0}`")]
    Missing(String),
    /// The named 2D flow area does not exist.
    #[error("2D flow area `{name}` not found; available: {available:?}")]
    UnknownArea {
        name: String,
        available: Vec<String>,
    },
    /// A dataset's datatype differs from the one the reader requires (no silent conversion).
    #[error("`{path}`: expected dtype {expected}, found {found}")]
    Dtype {
        path: String,
        expected: String,
        found: String,
    },
    /// A dataset's shape differs from the one the reader requires.
    #[error("`{path}`: expected shape {expected}, found {found:?}")]
    Shape {
        path: String,
        expected: String,
        found: Vec<u64>,
    },
    /// Stored values contradict each other (packed ranges out of bounds, mismatched lengths).
    #[error("`{path}`: {message}")]
    Invalid { path: String, message: String },
    /// A file referenced by the geometry (terrain) could not be resolved.
    #[error("cannot resolve `{reference}` relative to {base}")]
    Unresolved { reference: String, base: PathBuf },
}

impl Error {
    pub(crate) fn hdf5(path: impl Into<String>, source: hdf5_reader::error::Error) -> Self {
        Self::Hdf5 {
            path: path.into(),
            source,
        }
    }

    pub(crate) fn invalid(path: impl Into<String>, message: impl Into<String>) -> Self {
        Self::Invalid {
            path: path.into(),
            message: message.into(),
        }
    }
}
