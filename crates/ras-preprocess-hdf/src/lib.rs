//! Read HEC-RAS 2D geometry HDF (`.g##.hdf`) preprocessor inputs and outputs without C HDF5.
//!
//! Built on `hdf5-reader` (the pure-Rust HDF5 reader, at the version the other RAS Commander engines pin). `terrio::hecras` exposes
//! HEC-RAS files as vector layers; the packed `Info`/`Values` property tables, tolerances and
//! per-face roughness the preprocessor kernels need are read here directly.
//!
//! ```no_run
//! use ras_commander_fast_preprocess_hdf::GeometryHdf;
//! let g = GeometryHdf::open("EtherHollow.g01.hdf")?;
//! let area = g.read_area(Some("DebrisFlowArea"))?;
//! let face0 = area.faces_area_elevation.as_ref().unwrap().row(0).unwrap();
//! println!("{} faces, face 0 has {} table rows", area.counts().faces, face0.len());
//! # Ok::<(), ras_commander_fast_preprocess_hdf::Error>(())
//! ```

pub mod attrs;
pub mod authored_geometry;
pub mod bundle_inputs;
pub mod digest;
pub mod error;
pub mod features;
pub mod hec702_text_double;
pub mod landcover;
pub mod mapper;
pub mod mesh_handoff;
pub mod one_d_writeback;
pub mod packed;
pub mod reader;
pub mod regions;
pub mod terrain;

pub use attrs::AttrValue;
pub use error::{Error, Result};
pub use features::{Component, FeatureCount, GeometryFeatures, Source as FeatureSource};
pub use packed::{PackedStats, PackedTable};
pub use reader::{
    Area2D, AreaAttributes, AreaCounts, AreaParts, DatasetMeta, FLOW_AREAS_GROUP, FLOW_AREAS_TABLE,
    FlowAreaRecord, GeometryHdf, Matrix, PARALLEL_READ_BYTES, RootAttributes, Tolerances, names,
};
pub use terrain::{TerrainSource, read_terrain_sources, resolve_reference, resolve_terrain_hdf};
