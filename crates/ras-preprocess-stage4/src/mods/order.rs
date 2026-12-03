//! The feature order of a polygon modification layer: its spatial index.
//!
//! - **Bins:** `max(1, min(4096, round_half_even(n / 32)))`, where `n` counts every feature of
//!   the layer, skipped ones included, laid out by the native routine over the union of the
//!   feature boxes ([`RasterGrid::fit`]: square cells 1.01 x the larger span, centred, row 0 the
//!   top row).
//! - **Content:** each feature is listed, by its bounding box, in every bin of its row/column
//!   range, in ID order, so a bin lists IDs ascending.
//! - **Raster query** (Stage 4): the bins over the raster's extent, row by row, each feature at
//!   its first appearance.
//! - **Polyline query** (Stage 1): per face segment in order, the bins the segment rasterizer
//!   visits, each feature at its first appearance; a layer obstructs every face in the union of
//!   these queries over the faces, in face-index order.
//!
//! Under 48 features there is one bin, and every query is the ascending ID order.

use ras_commander_fast_preprocess_core::face_profile::{Seg, rasterize_segment};
use ras_commander_fast_preprocess_core::polygon_raster::RasterGrid;

/// A polygon layer's spatial index; bins hold positions in the layer's built feature list.
#[derive(Debug, Clone)]
pub struct PolygonIndex {
    grid: RasterGrid,
    bins: Vec<Vec<u32>>,
    /// Built features.
    count: usize,
}

/// the native routine: `max(1, min(4096, round_half_even(n / 32)))`.
pub fn reasonable_bin_count(n: usize) -> i32 {
    ((n as f64 / 32.0).round_ties_even() as i64).clamp(1, 4096) as i32
}

impl PolygonIndex {
    /// `boxes`: every feature's `[min_x, min_y, max_x, max_y]` in ID order (`None` for a feature
    /// with no points); `built[k]`: its position in the built list, if it was built.
    /// `None` when the index has one bin (ID order).
    pub fn new(boxes: &[Option<[f64; 4]>], built: &[Option<usize>]) -> Option<Self> {
        let want = reasonable_bin_count(boxes.len());
        let mut u = [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        for b in boxes.iter().flatten() {
            u = [
                u[0].min(b[0]),
                u[1].min(b[1]),
                u[2].max(b[2]),
                u[3].max(b[3]),
            ];
        }
        if want <= 1 || !u[0].is_finite() {
            return None;
        }
        let grid = RasterGrid::fit(want, u[2], u[0], u[3], u[1]);
        if grid.cell_count() <= 1 {
            return None;
        }
        let mut bins = vec![Vec::new(); grid.cell_count()];
        let count = built.iter().flatten().count();
        for (b, pos) in boxes.iter().zip(built) {
            let (Some(b), Some(pos)) = (b, pos) else {
                continue;
            };
            if let Some((r0, r1, c0, c1)) = range(&grid, b[0], b[2], b[1], b[3]) {
                for r in r0..=r1 {
                    for c in c0..=c1 {
                        bins[grid.cell_index(r, c) as usize].push(*pos as u32);
                    }
                }
            }
        }
        Some(Self { grid, bins, count })
    }

    /// The raster query over `[min_x, max_x, min_y, max_y]`.
    pub fn query_extent(&self, e: [f64; 4], out: &mut Vec<usize>, seen: &mut Vec<bool>) {
        out.clear();
        seen.clear();
        seen.resize(self.count, false);
        let Some((r0, r1, c0, c1)) = range(&self.grid, e[0], e[1], e[2], e[3]) else {
            return;
        };
        for r in r0..=r1 {
            for c in c0..=c1 {
                for &i in &self.bins[self.grid.cell_index(r, c) as usize] {
                    if !seen[i as usize] {
                        seen[i as usize] = true;
                        out.push(i as usize);
                    }
                }
            }
        }
    }

    /// Appends the polyline query of `pts` to `out` (features not yet `seen`).
    pub fn query_polyline(&self, pts: &[[f64; 2]], out: &mut Vec<usize>, seen: &mut [bool]) {
        for w in pts.windows(2) {
            let seg = Seg::new(w[0][0], w[0][1], w[1][0], w[1][1]);
            rasterize_segment(&self.grid, &seg, 0.0, |r, c| {
                if r < 0 || c < 0 || r >= self.grid.rows || c >= self.grid.cols {
                    return;
                }
                for &i in &self.bins[self.grid.cell_index(r, c) as usize] {
                    if !seen[i as usize] {
                        seen[i as usize] = true;
                        out.push(i as usize);
                    }
                }
            });
        }
    }

    /// The layer's Stage 1 order: the union of the polyline queries over `faces` in order.
    pub fn union_over<'a>(&self, faces: impl Iterator<Item = &'a [[f64; 2]]>) -> Vec<usize> {
        let mut out = Vec::new();
        let mut seen = vec![false; self.count];
        for pts in faces {
            self.query_polyline(pts, &mut out, &mut seen);
            if out.len() == self.count {
                break;
            }
        }
        out
    }

    pub fn grid(&self) -> &RasterGrid {
        &self.grid
    }

    pub fn bins(&self) -> &[Vec<u32>] {
        &self.bins
    }
}

/// Bin rows and columns of `g` over `[min_x, max_x] x [min_y, max_y]`, clamped; `None` when the
/// box misses the grid.
fn range(
    g: &RasterGrid,
    min_x: f64,
    max_x: f64,
    min_y: f64,
    max_y: f64,
) -> Option<(i32, i32, i32, i32)> {
    if max_x < g.min_x || min_x > g.max_x || max_y < g.min_y || min_y > g.max_y {
        return None;
    }
    let col = |x: f64| g.col(x).clamp(0, g.cols - 1);
    let row = |y: f64| g.row(y).clamp(0, g.rows - 1);
    Some((row(max_y), row(min_y), col(min_x), col(max_x)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sq(x: f64, y: f64, w: f64) -> Option<[f64; 4]> {
        Some([x, y, x + w, y + w])
    }

    #[test]
    fn bin_counts_round_half_even() {
        assert_eq!(reasonable_bin_count(47), 1);
        assert_eq!(reasonable_bin_count(48), 2);
        assert_eq!(reasonable_bin_count(80), 2);
        assert_eq!(reasonable_bin_count(96), 3);
        assert_eq!(reasonable_bin_count(160), 5);
        assert_eq!(reasonable_bin_count(1_000_000), 4096);
    }

    #[test]
    fn under_48_features_is_id_order() {
        let boxes: Vec<_> = (0..47).map(|i| sq(i as f64 * 10.0, 0.0, 5.0)).collect();
        let built: Vec<_> = (0..47).map(Some).collect();
        assert!(PolygonIndex::new(&boxes, &built).is_none());
    }

    #[test]
    fn two_columns_list_the_left_bin_first() {
        // 64 features over a 3:1 extent: one row, two columns split at x = 150.
        let mut boxes: Vec<_> = (0..64)
            .map(|i| sq(i as f64 * 4.0 + 20.0, 40.0, 1.0))
            .collect();
        boxes[0] = sq(0.0, 0.0, 1.0);
        boxes[63] = Some([299.0, 99.0, 300.0, 100.0]);
        // Feature 5 right of the split only, feature 40 straddling it.
        boxes[5] = Some([160.0, 50.0, 170.0, 60.0]);
        boxes[40] = Some([140.0, 50.0, 165.0, 60.0]);
        let built: Vec<_> = (0..64).map(Some).collect();
        let ix = PolygonIndex::new(&boxes, &built).unwrap();
        assert_eq!((ix.grid().rows, ix.grid().cols), (1, 2));
        let (mut out, mut seen) = (Vec::new(), Vec::new());
        let pos = |out: &[usize], k: usize| out.iter().position(|&i| i == k).unwrap();
        // A window across the split: the left bin first, so 40 before 5.
        ix.query_extent([145.0, 168.0, 52.0, 58.0], &mut out, &mut seen);
        assert!(pos(&out, 40) < pos(&out, 5), "{out:?}");
        // A window in the right bin only: ascending IDs.
        ix.query_extent([155.0, 168.0, 52.0, 58.0], &mut out, &mut seen);
        assert!(pos(&out, 5) < pos(&out, 40), "{out:?}");
        // A polyline from left to right meets the left bin first; right to left, the right one.
        let (mut o, mut s) = (Vec::new(), vec![false; 64]);
        ix.query_polyline(&[[145.0, 55.0], [168.0, 55.0]], &mut o, &mut s);
        assert!(pos(&o, 40) < pos(&o, 5));
        let (mut o, mut s) = (Vec::new(), vec![false; 64]);
        ix.query_polyline(&[[168.0, 55.0], [145.0, 55.0]], &mut o, &mut s);
        assert!(pos(&o, 5) < pos(&o, 40));
        // The union over faces keeps each feature's first appearance, faces in order.
        let faces: [&[[f64; 2]]; 2] = [
            &[[160.0, 55.0], [168.0, 55.0]],
            &[[140.0, 55.0], [148.0, 55.0]],
        ];
        let u = ix.union_over(faces.iter().copied());
        assert!(pos(&u, 5) < pos(&u, 40));
    }
}
