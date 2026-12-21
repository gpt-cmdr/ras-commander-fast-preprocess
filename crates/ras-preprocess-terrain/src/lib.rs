//! Terrain raster access on terrio (pure-Rust GeoTIFF/COG, no C GDAL).
//!
//! This first cut opens one GeoTIFF lazily and reads windows of band 1 as `f32` (NaN where a
//! pixel is nodata). The tile cache, multi-source priority mosaic and HEC-RAS sampling rules of
//! the implementation plan (Phase 2) build on it.

pub mod cache;
pub mod classification_raster;
pub mod regions;
pub mod stage2;

use std::path::{Path, PathBuf};

use terrio::{FloatReadOptions, LazyRaster, Window};

/// Errors from terrain access.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("{path}: {source}")]
    Terrio {
        path: PathBuf,
        #[source]
        source: terrio::Error,
    },
    #[error("{0}: not a GeoTIFF terrio can open lazily")]
    NotGeoTiff(PathBuf),
    #[error("{path}: {reason}")]
    ClassificationRaster { path: PathBuf, reason: &'static str },
    #[error("window {window:?} exceeds the {width}x{height} raster")]
    Window {
        window: (usize, usize, usize, usize),
        width: usize,
        height: usize,
    },
    #[error("non-UTF-8 path {0:?}")]
    Path(PathBuf),
}

pub type Result<T> = std::result::Result<T, Error>;

/// A lazily read single-band terrain GeoTIFF.
pub struct TerrainRaster {
    path: PathBuf,
    raster: LazyRaster,
}

/// A window of `f32` pixels, row-major.
#[derive(Debug, Clone, PartialEq)]
pub struct WindowF32 {
    pub x: usize,
    pub y: usize,
    pub width: usize,
    pub height: usize,
    pub values: Vec<f32>,
}

impl WindowF32 {
    pub fn get(&self, col: usize, row: usize) -> Option<f32> {
        (col < self.width && row < self.height).then(|| self.values[row * self.width + col])
    }

    pub fn valid_count(&self) -> usize {
        self.values.iter().filter(|v| !v.is_nan()).count()
    }
}

impl TerrainRaster {
    /// Open a GeoTIFF without decoding pixels.
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let s = path.to_str().ok_or_else(|| Error::Path(path.clone()))?;
        let raster = LazyRaster::open_tiff(s)
            .map_err(|source| Error::Terrio {
                path: path.clone(),
                source,
            })?
            .ok_or_else(|| Error::NotGeoTiff(path.clone()))?;
        Ok(Self { path, raster })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn width(&self) -> usize {
        self.raster.width()
    }

    pub fn height(&self) -> usize {
        self.raster.height()
    }

    pub fn band_count(&self) -> usize {
        self.raster.band_count()
    }

    /// GDAL order: `[origin_x, pixel_w, row_rot, origin_y, col_rot, pixel_h]`.
    pub fn geo_transform(&self) -> [f64; 6] {
        self.raster.geo_transform()
    }

    pub fn nodata(&self) -> Option<f64> {
        self.raster.nodata()
    }

    /// Tile (or strip) size in pixels, when the file is chunked.
    pub fn block_size(&self) -> Option<(usize, usize)> {
        self.raster.block_size()
    }

    /// Pixel (column, row) containing world coordinate `(x, y)` for a north-up raster.
    pub fn pixel_of(&self, x: f64, y: f64) -> Option<(usize, usize)> {
        let gt = self.geo_transform();
        if gt[2] != 0.0 || gt[4] != 0.0 || gt[1] == 0.0 || gt[5] == 0.0 {
            return None;
        }
        let col = ((x - gt[0]) / gt[1]).floor();
        let row = ((y - gt[3]) / gt[5]).floor();
        (col >= 0.0
            && row >= 0.0
            && (col as usize) < self.width()
            && (row as usize) < self.height())
        .then_some((col as usize, row as usize))
    }

    /// Read band 1 of a window as `f32`, NaN where invalid (nodata or masked).
    pub fn read_window_f32(
        &mut self,
        x: usize,
        y: usize,
        width: usize,
        height: usize,
    ) -> Result<WindowF32> {
        let window = Window::new(x, y, width, height);
        if !window.fits(self.width(), self.height()) {
            return Err(Error::Window {
                window: (x, y, width, height),
                width: self.width(),
                height: self.height(),
            });
        }
        let options = FloatReadOptions {
            bands: vec![1],
            ..Default::default()
        };
        let values = self
            .raster
            .read_window_f32(window, &options)
            .map_err(|source| Error::Terrio {
                path: self.path.clone(),
                source,
            })?;
        Ok(WindowF32 {
            x,
            y,
            width,
            height,
            values,
        })
    }
}
