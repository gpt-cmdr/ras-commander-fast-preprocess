//! Where a face lies inside a polygon footprint: the contained station intervals of a face
//! polyline
//! Ellipses are in [`super::ellipse`].

use ras_commander_fast_preprocess_core::face_profile::{Seg, intersect_xy};

pub use super::ellipse::EllipseShape;

/// Tolerance of the contained-subsegment routines.
pub const TOL: f64 = 1e-5;

/// A polygon footprint: rings (closed) with their bounding box.
#[derive(Debug, Clone)]
pub struct Rings {
    pub rings: Vec<Vec<[f64; 2]>>,
    pub bbox: [f64; 4],
    /// Whether this is a ground-line offset polygon. Crossing stations are `length × t2 +
    /// cumulative` for every footprint since workstream R, so this no longer changes
    /// the arithmetic; it records the footprint's origin.
    pub param_station: bool,
}

impl Rings {
    pub fn new(rings: Vec<Vec<[f64; 2]>>) -> Self {
        let mut b = [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        for r in &rings {
            for p in r {
                b = [
                    b[0].min(p[0]),
                    b[1].min(p[1]),
                    b[2].max(p[0]),
                    b[3].max(p[1]),
                ];
            }
        }
        Self {
            rings,
            bbox: b,
            param_station: false,
        }
    }

    /// the native routine: half-open in x, strictly above the edge, even-odd.
    pub fn contains(&self, px: f64, py: f64) -> bool {
        let b = self.bbox;
        if px < b[0] || px > b[2] || py < b[1] || py > b[3] {
            return false;
        }
        let mut count = 0u32;
        for r in &self.rings {
            for w in r.windows(2) {
                let (a, bb) = (w[0], w[1]);
                let (lo, hi) = if a[0] <= bb[0] { (a, bb) } else { (bb, a) };
                if lo[0] <= px && px < hi[0] {
                    let f = (bb[0] - px) / (bb[0] - a[0]);
                    let ey = a[1] * f + bb[1] * (1.0 - f);
                    if py > ey {
                        count += 1;
                    }
                }
            }
        }
        count % 2 == 1
    }

    fn near_perimeter(&self, p: [f64; 2], tol: f64) -> bool {
        self.rings.iter().any(|r| {
            r.windows(2)
                .any(|w| point_seg_distance(p, w[0], w[1]) <= tol)
        })
    }

    /// The contained station intervals `[s, e]` (binary64) of face polyline `pts` whose
    /// segment lengths are `seg_len` (native Pow-based) and total length `total`.
    pub fn contained(&self, pts: &[[f64; 2]], seg_len: &[f64], total: f64) -> Vec<[f64; 2]> {
        let b = self.bbox;
        let (mut mnx, mut mxx, mut mny, mut mxy) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
        for p in pts {
            mnx = mnx.min(p[0]);
            mxx = mxx.max(p[0]);
            mny = mny.min(p[1]);
            mxy = mxy.max(p[1]);
        }
        if pts.len() < 2 || mxx < b[0] || mnx > b[2] || mny > b[3] || mxy < b[1] {
            return Vec::new();
        }
        // Intersections, polygon segment first, face segment second.
        let mut xs: Vec<(f64, usize)> = Vec::new();
        let mut last_xy: Option<(f64, f64)> = None;
        let mut cum = 0.0;
        for (i, w) in pts.windows(2).enumerate() {
            let fs = Seg::new(w[0][0], w[0][1], w[1][0], w[1][1]);
            for r in &self.rings {
                for e in r.windows(2) {
                    let ps = Seg::new(e[0][0], e[0][1], e[1][0], e[1][1]);
                    if let Some((_, t2, x, y)) = intersect_xy(&ps, &fs, 1e-6) {
                        if last_xy == Some((x, y)) {
                            continue;
                        }
                        last_xy = Some((x, y));
                        // The station is `f.Length × t2 + cumulative`, in that operand order, for
                        // ground-line offset polygons
                        // and buffered polygons alike (with the buffered ring at integer × (1 / 1e5): o_g4t face 32 is bitwise
                        // only with both; workstream R).
                        xs.push((seg_len[i] * t2 + cum, i));
                    }
                }
            }
            cum += seg_len[i];
        }
        if xs.is_empty() && pts.iter().all(|p| self.contains(p[0], p[1])) {
            return vec![[0.0, total]];
        }
        xs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut start = pts[0];
        if self.near_perimeter(start, TOL) {
            let (dx, dy) = (pts[1][0] - pts[0][0], pts[1][1] - pts[0][1]);
            let l = (dx * dx + dy * dy).sqrt();
            if l > 0.0 {
                start = [pts[0][0] + dx / l * TOL, pts[0][1] + dy / l * TOL];
            }
            if let Some(&(s, seg)) = xs.first()
                && seg == 0
                && s <= TOL
            {
                xs.remove(0);
            }
        }
        let mut inside = self.contains(start[0], start[1]);
        let mut out = Vec::new();
        let mut entry = 0.0;
        for &(c, _) in &xs {
            if inside {
                if c > entry {
                    out.push([entry, c]);
                }
                inside = false;
            } else {
                entry = c;
                inside = true;
            }
        }
        if inside && total > entry {
            out.push([entry, total]);
        }
        out
    }
}

fn point_seg_distance(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let l2 = dx * dx + dy * dy;
    let t = if l2 > 0.0 {
        (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (x, y) = (a[0] + t * dx - p[0], a[1] + t * dy - p[1]);
    (x * x + y * y).sqrt()
}
