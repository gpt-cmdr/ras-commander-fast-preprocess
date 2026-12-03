//! Comparison of Rust Stage 4 products with the native ones stored in a geometry HDF.
//!
//! Per dataset: the share of cells (or face points) whose values are bitwise identical and the
//! largest ulp distance among values that are not (f32 bit patterns mapped to ordered integers;
//! NaN equals NaN only bitwise). Volume tables are compared cell by cell: a cell matches when
//! its row count and every value are bitwise equal. Cells whose stitch TIN could not be built
//! (native would have thrown) are reported separately and excluded from the "supported" rates.

use ras_commander_fast_preprocess_hdf::Area2D;
use serde::Serialize;

use crate::pipeline::{AreaStage4, flags};

/// Ordered-integer image of an f32 for ulp distances.
fn ordered(v: f32) -> i64 {
    let b = v.to_bits() as i32 as i64;
    if b < 0 { -(b & 0x7fff_ffff) } else { b }
}

/// ulp distance; `u64::MAX` when exactly one side is NaN.
pub fn ulp_distance(a: f32, b: f32) -> u64 {
    if a.to_bits() == b.to_bits() {
        return 0;
    }
    if a.is_nan() || b.is_nan() {
        return u64::MAX;
    }
    // Signed zeros are not bitwise equal: count them as one step apart.
    (ordered(a) - ordered(b)).unsigned_abs().max(1)
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct DatasetParity {
    pub compared: usize,
    pub bitwise: usize,
    pub bitwise_rate: f64,
    /// Over compared values that differ (0 when all match); `u64::MAX` for a NaN mismatch.
    pub max_ulp: u64,
    /// Values within 1 ulp but not bitwise.
    pub within_1_ulp: usize,
    pub first_mismatch: Option<usize>,
}

impl DatasetParity {
    fn finish(&mut self) {
        self.bitwise_rate = if self.compared == 0 {
            1.0
        } else {
            self.bitwise as f64 / self.compared as f64
        };
    }
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct CurveParity {
    pub cells: usize,
    pub row_count_mismatch: usize,
    pub bitwise_cells: usize,
    pub bitwise_rate: f64,
    pub values_compared: usize,
    pub values_bitwise: usize,
    pub max_ulp: u64,
    pub first_mismatch: Option<usize>,
    pub first_row_count_mismatch: Option<usize>,
}

#[derive(Debug, Clone, Default, Serialize)]
pub struct AreaParity {
    pub area: String,
    pub cells: usize,
    pub excluded_stitch_tin_cells: usize,
    /// All cells.
    pub volume_all: CurveParity,
    /// Excluding cells whose stitch TIN failed to build.
    pub volume: CurveParity,
    pub surface_area: DatasetParity,
    pub minimum_elevation_all: DatasetParity,
    pub minimum_elevation: DatasetParity,
    pub facepoints_elevation: Option<DatasetParity>,
}

fn compare_scalars(rust: &[f32], native: &[f32], include: impl Fn(usize) -> bool) -> DatasetParity {
    let mut p = DatasetParity::default();
    for (i, (a, b)) in rust.iter().zip(native).enumerate() {
        if !include(i) {
            continue;
        }
        p.compared += 1;
        let d = ulp_distance(*a, *b);
        if d == 0 {
            p.bitwise += 1;
        } else {
            if d == 1 {
                p.within_1_ulp += 1;
            }
            p.max_ulp = p.max_ulp.max(d);
            p.first_mismatch.get_or_insert(i);
        }
    }
    p.finish();
    p
}

fn compare_curves(r: &AreaStage4, native: &Area2D, include: impl Fn(usize) -> bool) -> CurveParity {
    let mut p = CurveParity::default();
    let Some(t) = &native.cells_volume_elevation else {
        return p;
    };
    for c in 0..r.volume_info.len().min(t.len()) {
        if !include(c) {
            continue;
        }
        p.cells += 1;
        let [s, n] = r.volume_info[c];
        let mine = &r.volume_values[s as usize..(s + n) as usize];
        let theirs = t.row(c).unwrap_or(&[]);
        if mine.len() != theirs.len() {
            p.row_count_mismatch += 1;
            p.first_row_count_mismatch.get_or_insert(c);
            p.first_mismatch.get_or_insert(c);
            continue;
        }
        let mut same = true;
        for (a, b) in mine.iter().zip(theirs) {
            for k in 0..2 {
                p.values_compared += 1;
                let d = ulp_distance(a[k], b[k]);
                if d == 0 {
                    p.values_bitwise += 1;
                } else {
                    same = false;
                    p.max_ulp = p.max_ulp.max(d);
                }
            }
        }
        if same {
            p.bitwise_cells += 1;
        } else {
            p.first_mismatch.get_or_insert(c);
        }
    }
    p.bitwise_rate = if p.cells == 0 {
        1.0
    } else {
        p.bitwise_cells as f64 / p.cells as f64
    };
    p
}

/// Compare one area's Rust products with the native ones in `native`.
pub fn compare(r: &AreaStage4, native: &Area2D) -> AreaParity {
    // Since the stitch TIN port, only cells whose TIN build failed (native would have thrown)
    // are excluded; `excluded_stitch_tin_cells` counts those.
    let supported = |c: usize| {
        r.cell_flags
            .get(c)
            .is_none_or(|f| f & flags::TIN_ERROR == 0)
    };
    AreaParity {
        area: r.area.clone(),
        cells: r.volume_info.len(),
        excluded_stitch_tin_cells: r
            .cell_flags
            .iter()
            .filter(|f| *f & flags::TIN_ERROR != 0)
            .count(),
        volume_all: compare_curves(r, native, |_| true),
        volume: compare_curves(r, native, supported),
        surface_area: compare_scalars(
            &r.surface_area,
            native.cells_surface_area.as_deref().unwrap_or(&[]),
            |_| true,
        ),
        minimum_elevation_all: compare_scalars(
            &r.minimum_elevation,
            native.cells_minimum_elevation.as_deref().unwrap_or(&[]),
            |_| true,
        ),
        minimum_elevation: compare_scalars(
            &r.minimum_elevation,
            native.cells_minimum_elevation.as_deref().unwrap_or(&[]),
            supported,
        ),
        facepoints_elevation: r.facepoints_elevation.as_ref().map(|fp| {
            compare_scalars(
                fp,
                native.facepoints_elevation.as_deref().unwrap_or(&[]),
                |_| true,
            )
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ulp_across_zero_and_nan() {
        assert_eq!(ulp_distance(1.0, 1.0), 0);
        assert_eq!(ulp_distance(1.0, f32::from_bits(1.0f32.to_bits() + 1)), 1);
        assert_eq!(ulp_distance(0.0, -0.0), 1);
        assert_eq!(ulp_distance(f32::NAN, f32::NAN), 0);
        assert_eq!(ulp_distance(f32::NAN, 1.0), u64::MAX);
        assert_eq!(ulp_distance(f32::from_bits(1), -f32::from_bits(1)), 2);
    }
}
