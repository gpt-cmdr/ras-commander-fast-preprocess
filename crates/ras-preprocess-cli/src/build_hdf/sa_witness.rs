//! Scratch qualification of the authored storage-area scaffold.

use anyhow::{Context, Result};
use ras_commander_fast_preprocess_hdf::authored_geometry::{
    Project, authored_text, storage_area::StorageArea,
};
use ras_commander_fast_preprocess_stage4::h5write::{self, File};

use super::{sa_scaffold, storage};

#[test]
fn qualify_authored_storage_scaffold() -> Result<()> {
    use std::{io::Write, path::PathBuf};
    let Some(geometry) = std::env::var_os("RAS_PREPROCESS_C2_SA_GEOMETRY").map(PathBuf::from)
    else {
        return Ok(());
    };
    let output =
        std::env::var_os("RAS_PREPROCESS_C2_SA_OUTPUT").context("missing scratch output")?;
    let prj = std::env::var_os("RAS_PREPROCESS_C2_SA_PROJECT")
        .map(PathBuf::from)
        .unwrap_or_else(|| geometry.with_extension("prj"));
    let units = Project::read(&prj)?.units;
    let area = StorageArea::parse(&authored_text(&geometry)?, units)?;
    let mut file = File::default();
    sa_scaffold::append(&mut file, area)?;
    storage::apply(&mut file)?;
    std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)?
        .write_all(&h5write::encode_native_geometry(&file)?)?;
    Ok(())
}
