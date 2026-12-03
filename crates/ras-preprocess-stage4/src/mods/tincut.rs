//! A modification TIN with the triangle spatial index native the native routine walks
//! the modification's own station/elevation points along a face.
//!
//! The walk is the one the stored stitch TIN already uses in Stage 1
//! ([`crate::stage1::StoredStitchTin`]): per face segment, the index bins it passes through; per
//! bin, every listed triangle (duplicates included): the segment ends it contains and its edge
//! crossings. Then sort and `Filter(0)`. Unlike the stitch TIN, an empty result is `None`.

use ras_commander_fast_preprocess_core::dotnet::math_pow;
use ras_commander_fast_preprocess_core::face_profile::{
    Seg, SortAlgorithm, filter_keep_list, grown_capacity, intersect_xy, rasterize_segment,
    sort_by_station,
};
use ras_commander_fast_preprocess_core::polygon_raster::RasterGrid;
use ras_commander_fast_preprocess_core::profile::Point;

use super::tin::CleanTin;

const TIN_BOX_MARGIN: f64 = 1e-3;

#[derive(Debug, Clone)]
pub struct TinCut {
    pub tin: CleanTin,
    /// `[min_x, max_x, min_y, max_y]` over the points the triangles use.
    pub extent: [f64; 4],
    index_grid: RasterGrid,
    bins: Vec<Vec<u32>>,
    boxes: Vec<[f64; 4]>,
}

impl TinCut {
    pub fn new(tin: CleanTin) -> Option<Self> {
        if tin.triangles.is_empty() {
            return None;
        }
        let mut e = [f64::MAX, f64::MIN, f64::MAX, f64::MIN];
        for t in &tin.triangles {
            for &i in t {
                let p = tin.points[i as usize];
                e[0] = e[0].min(p[0]);
                e[1] = e[1].max(p[0]);
                e[2] = e[2].min(p[1]);
                e[3] = e[3].max(p[1]);
            }
        }
        let bin_count =
            ((tin.triangles.len() as f64 / 32.0).round_ties_even() as i64).clamp(1, 4096) as i32;
        let index_grid = RasterGrid::fit(bin_count, e[1], e[0], e[3], e[2]);
        let mut bins = vec![Vec::new(); index_grid.cell_count()];
        let mut boxes = Vec::with_capacity(tin.triangles.len());
        for (t, tri) in tin.triangles.iter().enumerate() {
            let [x0, x1, x2] = tri.map(|i| tin.points[i as usize][0]);
            let [y0, y1, y2] = tri.map(|i| tin.points[i as usize][1]);
            let (mnx, mxx) = (x0.min(x1).min(x2), x0.max(x1).max(x2));
            let (mny, mxy) = (y0.min(y1).min(y2), y0.max(y1).max(y2));
            boxes.push([
                mnx - TIN_BOX_MARGIN,
                mxx + TIN_BOX_MARGIN,
                mny - TIN_BOX_MARGIN,
                mxy + TIN_BOX_MARGIN,
            ]);
            let r = index_grid.row_col_range(mnx, mxx, mny, mxy);
            for row in r.min_row..=r.max_row {
                for col in r.min_col..=r.max_col {
                    bins[index_grid.cell_index(row, col) as usize].push(t as u32);
                }
            }
        }
        Some(Self {
            tin,
            extent: e,
            index_grid,
            bins,
            boxes,
        })
    }

    /// The triangles whose index bins overlap `[min_x, max_x, min_y, max_y]`, ascending (the
    /// rasterizer's overwrite order is the triangle order, so the subset keeps it).
    pub fn triangles_near(&self, e: [f64; 4], out: &mut Vec<u32>) {
        out.clear();
        let g = &self.index_grid;
        if e[1] < g.min_x || e[0] > g.max_x || e[3] < g.min_y || e[2] > g.max_y {
            return;
        }
        let r = g.row_col_range(
            e[0].max(g.min_x),
            e[1].min(g.max_x),
            e[2].max(g.min_y),
            e[3].min(g.max_y),
        );
        for row in r.min_row..=r.max_row {
            for col in r.min_col..=r.max_col {
                out.extend_from_slice(&self.bins[g.cell_index(row, col) as usize]);
            }
        }
        out.sort_unstable();
        out.dedup();
    }

    fn compute_z(&self, t: usize, x: f64, y: f64) -> Option<f64> {
        let [p0, p1, p2] = self.tin.triangles[t].map(|i| self.tin.points[i as usize]);
        let n1 = p1[1] - p2[1];
        let n2 = p0[0] - p2[0];
        let n3 = p2[0] - p1[0];
        let n4 = p0[1] - p2[1];
        let n5 = n1 * n2 + n3 * n4;
        let n6 = x - p2[0];
        let n7 = y - p2[1];
        let l0 = (n1 * n6 + n3 * n7) / n5;
        let l1 = (n2 * n7 - n4 * n6) / n5;
        let l2 = 1.0 - l0 - l1;
        (l0 >= 0.0 && l1 >= 0.0 && l2 >= 0.0 && l0 <= 1.0 && l1 <= 1.0 && l2 <= 1.0)
            .then(|| p0[2] * l0 + p1[2] * l1 + p2[2] * l2)
    }

    /// Elevation from the first containing triangle in the point's spatial bin.
    pub(crate) fn point_z(&self, x: f64, y: f64) -> Option<f32> {
        let [xmin, xmax, ymin, ymax] = self.extent;
        if x < xmin || x > xmax || y < ymin || y > ymax {
            return None;
        }
        let grid = &self.index_grid;
        let row = grid.row(y).clamp(0, grid.rows - 1);
        let col = grid.col(x).clamp(0, grid.cols - 1);
        self.bins[grid.cell_index(row, col) as usize]
            .iter()
            .find_map(|&t| self.compute_z(t as usize, x, y))
            .map(|z| z as f32)
    }

    /// the native routine along one face polyline (tolerance 0); `None` when nothing is found.
    pub fn face_profile(&self, pts: &[[f64; 2]], algo: SortAlgorithm) -> Option<Vec<Point>> {
        let [emnx, emxx, emny, emxy] = self.extent;
        let (mut mnx, mut mxx, mut mny, mut mxy) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
        for p in pts {
            mnx = mnx.min(p[0]);
            mxx = mxx.max(p[0]);
            mny = mny.min(p[1]);
            mxy = mxy.max(p[1]);
        }
        if pts.len() < 2 || mxx < emnx || mnx > emxx || mny > emxy || mxy < emny {
            return None;
        }
        let mut prof: Vec<Point> = Vec::new();
        let mut start = 0.0f64;
        for w in pts.windows(2) {
            let seg = Seg::new(w[0][0], w[0][1], w[1][0], w[1][1]);
            let len = seg.length();
            if seg.mbr_overlaps(emnx, emxx, emny, emxy) {
                rasterize_segment(&self.index_grid, &seg, 0.0, |r, c| {
                    let bin = &self.bins[self.index_grid.cell_index(r, c) as usize];
                    for &t in bin {
                        let t = t as usize;
                        let b = &self.boxes[t];
                        if !seg.mbr_overlaps(b[0], b[1], b[2], b[3]) {
                            continue;
                        }
                        if let Some(z) = self.compute_z(t, seg.ax, seg.ay) {
                            prof.push(Point::new(start as f32, z as f32));
                        }
                        if let Some(z) = self.compute_z(t, seg.bx, seg.by) {
                            prof.push(Point::new((start + len) as f32, z as f32));
                        }
                        let tri = self.tin.triangles[t];
                        for e in 0..3 {
                            let (i0, i1) = match e {
                                0 => (tri[0], tri[1]),
                                1 => (tri[1], tri[2]),
                                _ => (tri[2], tri[0]),
                            };
                            let (p, q) =
                                (self.tin.points[i0 as usize], self.tin.points[i1 as usize]);
                            let es = Seg::new(p[0], p[1], q[0], q[1]);
                            if let Some((_, t2, x, y)) = intersect_xy(&seg, &es, 1e-6) {
                                let d =
                                    (math_pow(seg.ax - x, 2.0) + math_pow(seg.ay - y, 2.0)).sqrt();
                                let z = p[2] + t2 * (q[2] - p[2]);
                                prof.push(Point::new((start + d) as f32, z as f32));
                            }
                        }
                    }
                });
            }
            start += len;
        }
        if prof.is_empty() {
            return None;
        }
        let cap = grown_capacity(prof.len());
        sort_by_station(&mut prof, cap, algo);
        let mut keep = Vec::new();
        filter_keep_list(&prof, 0.0, &mut keep);
        let out: Vec<Point> = keep.iter().map(|&i| prof[i]).collect();
        (!out.is_empty()).then_some(out)
    }
}
