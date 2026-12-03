//! Storage-area products (workstream S2).
//!
//! `Geometry/Storage Areas/Polygon Area` is the only computed storage-area dataset of a
//! HEC-RAS 7.0.2 geometry without area associations: the elevation-volume curves
//! (`Volume Elevation Info` and `Values`) are authored inputs, copied through unchanged,
//! and compute never re-derives them from the terrain. Each area is the polygon's signed
//! area on the stored (counter-clockwise) ring, in float64:
//!
//! - `minY` is the minimum Y over every point of the polygon;
//! - for each part, a running float64 sum starts at zero and adds
//!   `((A.y - minY) + (B.y - minY)) * (B.x - A.x)` for each consecutive point pair, in
//!   that operation order and with plain sequential addition; the part sum times 0.5 is
//!   added to the total;
//! - a polygon with no points, fewer than four points when its first point equals its
//!   last, or fewer than three otherwise has area 0.
//!
//! Study: `2026-12-01-1d-inline-lateral-storage-connections-7.0.2.md` section 3.2.

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::GeometryHdf;

use crate::topology::Product;

pub const STORAGE_AREAS: &str = "Geometry/Storage Areas";

fn int_rows<const N: usize>(hdf: &GeometryHdf, name: &str) -> Result<Vec<[i32; N]>> {
    let ds = hdf.file().dataset(&format!("{STORAGE_AREAS}/{name}"))?;
    ensure!(
        matches!(ds.shape(), [_, n] if *n as usize == N),
        "{name}: expected {N} columns, found {:?}",
        ds.shape()
    );
    Ok(ds
        .read_array::<i32>()?
        .into_raw_vec_and_offset()
        .0
        .chunks_exact(N)
        .map(|r| std::array::from_fn(|i| r[i]))
        .collect())
}

fn range<T>(values: &[T], start: i32, count: i32) -> Result<&[T]> {
    let start = usize::try_from(start)?;
    let count = usize::try_from(count)?;
    values
        .get(start..start.checked_add(count).context("polygon index overflow")?)
        .context("polygon range outside its values")
}

/// Signed area of one stored polygon (all parts), or 0 for an invalid polygon.
pub fn polygon_area(points: &[[f64; 2]], parts: &[[i32; 2]]) -> Result<f64> {
    let n = points.len();
    let closed = n > 0 && points[0] == points[n - 1];
    if n == 0 || (closed && n < 4) || n < 3 {
        return Ok(0.0);
    }
    let min_y = points.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min);
    let mut total = 0.0f64;
    for &[start, count] in parts {
        let ring = range(points, start, count)?;
        let mut sum = 0.0f64;
        for pair in ring.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            sum += ((a[1] - min_y) + (b[1] - min_y)) * (b[0] - a[0]);
        }
        total += sum * 0.5;
    }
    Ok(total)
}

/// `Polygon Area` of every storage area, in feature order, or `None` when the geometry
/// has no storage areas.
pub fn polygon_areas(hdf: &GeometryHdf) -> Result<Option<Product>> {
    let file = hdf.file();
    let Ok(attributes) = file.dataset(&format!("{STORAGE_AREAS}/Attributes")) else {
        return Ok(None);
    };
    let count = attributes.shape().first().copied().unwrap_or(0) as usize;
    if count == 0 {
        return Ok(None);
    }
    let info = int_rows::<4>(hdf, "Polygon Info")?;
    let parts = int_rows::<2>(hdf, "Polygon Parts")?;
    ensure!(
        info.len() == count,
        "Polygon Info does not have one row per storage area"
    );
    let points: Vec<[f64; 2]> = file
        .dataset(&format!("{STORAGE_AREAS}/Polygon Points"))?
        .read_array::<f64>()?
        .into_raw_vec_and_offset()
        .0
        .chunks_exact(2)
        .map(|r| [r[0], r[1]])
        .collect();
    let mut areas = Vec::with_capacity(count);
    for [point_start, point_count, part_start, part_count] in info {
        let polygon = range(&points, point_start, point_count)?;
        let polygon_parts = range(&parts, part_start, part_count)?;
        areas.push(polygon_area(polygon, polygon_parts)?);
    }
    Ok(Some(Product::f64(
        format!("{STORAGE_AREAS}/Polygon Area"),
        &areas,
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The native sum is positive for a ring that runs clockwise in x-right, y-up axes,
    /// the orientation native stores (it reverses rings of the other orientation).
    #[test]
    fn stored_ring_orientation_gives_a_positive_area() {
        let stored = [[0.0, 0.0], [0.0, 3.0], [2.0, 3.0], [2.0, 0.0], [0.0, 0.0]];
        assert_eq!(polygon_area(&stored, &[[0, 5]]).unwrap(), 6.0);
        let reversed = [[0.0, 0.0], [2.0, 0.0], [2.0, 3.0], [0.0, 3.0], [0.0, 0.0]];
        assert_eq!(polygon_area(&reversed, &[[0, 5]]).unwrap(), -6.0);
    }

    #[test]
    fn degenerate_polygons_are_zero() {
        let closed = [[0.0, 0.0], [1.0, 1.0], [0.0, 0.0]];
        assert_eq!(polygon_area(&closed, &[[0, 3]]).unwrap(), 0.0);
        assert_eq!(
            polygon_area(&[[0.0, 0.0], [1.0, 0.0]], &[[0, 2]]).unwrap(),
            0.0
        );
        assert_eq!(polygon_area(&[], &[]).unwrap(), 0.0);
    }
}
