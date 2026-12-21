//! Affine terrain modifications (`Type = Rectangle`, `Triangle`, `Pier`, `Tree`):
//! geometry, containment, and Stage 1 / Stage 4 obstruction rules.

use ras_commander_fast_preprocess_core::face_profile::{Seg, intersect_xy};

use super::contain::{Rings, TOL};
use super::ellipse::{EllipseSection, EllipseShape, EllipseTangent};
use super::gdip::GdiMatrix;

/// Rotate points in place around `center` by `angle`.
pub fn rotate_points_around_center(pts: &mut [[f64; 2]], center: [f64; 2], angle: f64) {
    if angle == 0.0 {
        return;
    }
    let m = GdiMatrix::rotate(-(angle as f32));
    for p in pts {
        let (rx, ry) = m.apply((p[0] - center[0]) as f32, (p[1] - center[1]) as f32);
        *p = [center[0] + rx as f64, center[1] + ry as f64];
    }
}

/// Rotate one bounding-box point around `center` by `angle`.
pub fn rotate_point_around_center(pt: [f64; 2], center: [f64; 2], angle: f64) -> [f64; 2] {
    let mut pts = [pt];
    rotate_points_around_center(&mut pts, center, angle);
    pts[0]
}

/// Build the closed 9-point modification bounding box ring `[UL, UM, UR, RM, LR, LM, LL, LeftMid, UL]` from `unrot_bbox`
/// (`[min_x, min_y, max_x, max_y]`) and rotates it around `center` by `angle` degrees.
pub fn make_modification_bounding_box(unrot_bbox: [f64; 4], center: [f64; 2], angle: f64) -> Rings {
    let [x0, y0, x1, y1] = unrot_bbox;
    let xm = (x0 + x1) * 0.5;
    let ym = (y0 + y1) * 0.5;
    let mut ring = vec![
        [x0, y1], // 0: UpperLeft
        [xm, y1], // 1: UpperMidside
        [x1, y1], // 2: UpperRight
        [x1, ym], // 3: RightMidside
        [x1, y0], // 4: LowerRight
        [xm, y0], // 5: LowerMidside
        [x0, y0], // 6: LowerLeft
        [x0, ym], // 7: LeftMidside
        [x0, y1], // 8: UpperLeft (closing vertex)
    ];
    rotate_points_around_center(&mut ring, center, angle);
    Rings::new(vec![ring])
}

/// Whether bounding box `b` overlaps a polyline (inclusive, binary64).
pub fn overlaps_polyline(b: [f64; 4], pts: &[[f64; 2]]) -> bool {
    if pts.is_empty() {
        return false;
    }
    let (mut mnx, mut mxx, mut mny, mut mxy) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for p in pts {
        if p[0].is_nan() || p[1].is_nan() {
            return false;
        }
        mnx = mnx.min(p[0]);
        mxx = mxx.max(p[0]);
        mny = mny.min(p[1]);
        mxy = mxy.max(p[1]);
    }
    !(b[2] < mnx || b[0] > mxx || b[1] > mxy || b[3] < mny)
}

/// Whether two bounding boxes overlap (inclusive, binary64).
pub fn extents_overlap(a: [f64; 4], b: [f64; 4]) -> bool {
    !(a[2] < b[0] || a[0] > b[2] || a[1] > b[3] || a[3] < b[1])
}

/// Union of two 2D bounding boxes.
pub fn union_extent(a: [f64; 4], b: [f64; 4]) -> [f64; 4] {
    [
        a[0].min(b[0]),
        a[1].min(b[1]),
        a[2].max(b[2]),
        a[3].max(b[3]),
    ]
}

/// Whether bounding box `b` contains `(x, y)` (inclusive, binary64).
pub fn extent_contains_point(b: [f64; 4], x: f64, y: f64) -> bool {
    x >= b[0] && x <= b[2] && y >= b[1] && y <= b[3]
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

fn rings_intersect_polyline(rings: &Rings, pts: &[[f64; 2]]) -> bool {
    for w in pts.windows(2) {
        let fs = Seg::new(w[0][0], w[0][1], w[1][0], w[1][1]);
        for r in &rings.rings {
            for e in r.windows(2) {
                let ps = Seg::new(e[0][0], e[0][1], e[1][0], e[1][1]);
                if intersect_xy(&ps, &fs, 1e-6).is_some() {
                    return true;
                }
            }
        }
    }
    false
}

/// Oriented rectangular terrain modification shape.
#[derive(Debug, Clone)]
pub struct RectangleShape {
    pub center: [f64; 2],
    pub width: f64,
    pub height: f64,
    pub angle: f64,
    pub mbb: Rings,
}

impl RectangleShape {
    pub fn new(center: [f64; 2], width: f64, height: f64, angle: f64) -> Self {
        let unrot = [
            center[0] - width / 2.0,
            center[1] - height / 2.0,
            center[0] + width / 2.0,
            center[1] + height / 2.0,
        ];
        let mbb = make_modification_bounding_box(unrot, center, angle);
        Self {
            center,
            width,
            height,
            angle,
            mbb,
        }
    }

    pub fn is_valid(&self) -> bool {
        !self.center[0].is_nan()
            && !self.center[1].is_nan()
            && !self.width.is_nan()
            && !self.height.is_nan()
    }

    pub fn unrotated_bbox(&self) -> [f64; 4] {
        [
            self.center[0] - self.width / 2.0,
            self.center[1] - self.height / 2.0,
            self.center[0] + self.width / 2.0,
            self.center[1] + self.height / 2.0,
        ]
    }

    pub fn mbb_point(&self, idx: usize) -> [f64; 2] {
        self.mbb.rings[0][idx]
    }

    pub fn contains_point(&self, x: f64, y: f64) -> bool {
        self.mbb.contains(x, y)
    }

    /// Whether the polyline lies inside the rectangle's modification bounding box.
    pub fn contains_polyline(&self, pts: &[[f64; 2]]) -> bool {
        if pts.len() < 2 || !overlaps_polyline(self.mbb.bbox, pts) {
            return false;
        }
        pts.iter().all(|p| self.mbb.contains(p[0], p[1]))
            && !rings_intersect_polyline(&self.mbb, pts)
    }

    /// Station intervals along the polyline contained inside this rectangle.
    pub fn contained_subsegments(
        &self,
        pts: &[[f64; 2]],
        seg_len: &[f64],
        total: f64,
    ) -> Vec<[f64; 2]> {
        self.mbb.contained(pts, seg_len, total)
    }
}

/// Oriented triangular terrain modification shape.
#[derive(Debug, Clone)]
pub struct TriangleShape {
    pub center: [f64; 2],
    pub width: f64,
    pub height: f64,
    pub angle: f64,
    /// Unrotated vertices `_ptA`, `_ptB`, `_ptC` (used by `DistanceToPoint`).
    pub pt_a: [f64; 2],
    pub pt_b: [f64; 2],
    pub pt_c: [f64; 2],
    /// Rotated vertices `_ptARotated`, `_ptBRotated`, `_ptCRotated`.
    pub pt_a_rot: [f64; 2],
    pub pt_b_rot: [f64; 2],
    pub pt_c_rot: [f64; 2],
    pub mbb: Rings,
}

impl TriangleShape {
    /// Construct a triangle from three unrotated vertices, a rotation center, and an angle.
    pub fn from_points(
        center: [f64; 2],
        pt_a: [f64; 2],
        pt_b: [f64; 2],
        pt_c: [f64; 2],
        angle: f64,
    ) -> Self {
        let min_x = pt_a[0].min(pt_b[0]).min(pt_c[0]);
        let max_x = pt_a[0].max(pt_b[0]).max(pt_c[0]);
        let min_y = pt_a[1].min(pt_b[1]).min(pt_c[1]);
        let max_y = pt_a[1].max(pt_b[1]).max(pt_c[1]);
        let width = max_x - min_x;
        let height = max_y - min_y;
        let [pt_a_rot, pt_b_rot, pt_c_rot] = Self::rotated_points(center, angle, pt_a, pt_b, pt_c);
        let unrot = [min_x, min_y, max_x, max_y];
        let mbb = make_modification_bounding_box(unrot, center, angle);
        Self {
            center,
            width,
            height,
            angle,
            pt_a,
            pt_b,
            pt_c,
            pt_a_rot,
            pt_b_rot,
            pt_c_rot,
            mbb,
        }
    }

    /// Construct an isosceles triangle from center, width, height, rotation angle, and pivot mode.
    pub fn from_wh(
        center: [f64; 2],
        width: f64,
        height: f64,
        angle: f64,
        rotate_on_ab: bool,
    ) -> Self {
        let min_x = center[0] - width / 2.0;
        let max_x = center[0] + width / 2.0;
        let (min_y, max_y) = if rotate_on_ab {
            (center[1], center[1] + height)
        } else {
            (center[1] - height / 2.0, center[1] + height / 2.0)
        };
        let pt_a = [min_x, min_y];
        let pt_b = [max_x, min_y];
        let pt_c = [(min_x + max_x) / 2.0, max_y];
        let [pt_a_rot, pt_b_rot, pt_c_rot] = Self::rotated_points(center, angle, pt_a, pt_b, pt_c);
        let unrot = [
            pt_a[0].min(pt_b[0]).min(pt_c[0]),
            pt_a[1].min(pt_b[1]).min(pt_c[1]),
            pt_a[0].max(pt_b[0]).max(pt_c[0]),
            pt_a[1].max(pt_b[1]).max(pt_c[1]),
        ];
        let mbb = make_modification_bounding_box(unrot, center, angle);
        Self {
            center,
            width,
            height,
            angle,
            pt_a,
            pt_b,
            pt_c,
            pt_a_rot,
            pt_b_rot,
            pt_c_rot,
            mbb,
        }
    }

    /// Rotated triangle vertices: always executes binary32 GDI+ rotation by `-angle` about `(0, 0)`
    /// relative to `center`, even when `angle == 0`.
    fn rotated_points(
        center: [f64; 2],
        angle: f64,
        pt_a: [f64; 2],
        pt_b: [f64; 2],
        pt_c: [f64; 2],
    ) -> [[f64; 2]; 3] {
        let m = GdiMatrix::rotate_at((-angle) as f32, 0.0, 0.0);
        let rot = |p: [f64; 2]| {
            let (rx, ry) = m.apply((p[0] - center[0]) as f32, (p[1] - center[1]) as f32);
            [rx as f64 + center[0], ry as f64 + center[1]]
        };
        [rot(pt_a), rot(pt_b), rot(pt_c)]
    }

    pub fn is_valid(&self) -> bool {
        !self.center[0].is_nan()
            && !self.center[1].is_nan()
            && !self.width.is_nan()
            && !self.height.is_nan()
            && !self.pt_a[0].is_nan()
            && !self.pt_a[1].is_nan()
            && !self.pt_b[0].is_nan()
            && !self.pt_b[1].is_nan()
            && !self.pt_c[0].is_nan()
            && !self.pt_c[1].is_nan()
    }

    pub fn unrotated_bbox(&self) -> [f64; 4] {
        [
            self.pt_a[0].min(self.pt_b[0]).min(self.pt_c[0]),
            self.pt_a[1].min(self.pt_b[1]).min(self.pt_c[1]),
            self.pt_a[0].max(self.pt_b[0]).max(self.pt_c[0]),
            self.pt_a[1].max(self.pt_b[1]).max(self.pt_c[1]),
        ]
    }

    /// Point-in-triangle test using barycentric coordinates with `tolerance = 1e-6`.
    pub fn contains_point(&self, x: f64, y: f64) -> bool {
        let (pt0, pt1, pt2) = (self.pt_a_rot, self.pt_b_rot, self.pt_c_rot);
        let a = pt1[1] - pt2[1];
        let b = pt0[0] - pt2[0];
        let c = pt2[0] - pt1[0];
        let d = pt0[1] - pt2[1];
        let denom = a * b + c * d;
        let dx = x - pt2[0];
        let dy = y - pt2[1];
        let l0 = (a * dx + c * dy) / denom;
        let l1 = (b * dy - d * dx) / denom;
        let l2 = 1.0 - l0 - l1;
        let tol = 1e-6;
        l0 >= -tol
            && l1 >= -tol
            && l2 >= -tol
            && l0 <= 1.0 + tol
            && l1 <= 1.0 + tol
            && l2 <= 1.0 + tol
    }

    /// Whether every vertex of the polyline lies inside this triangle.
    pub fn contains_polyline(&self, pts: &[[f64; 2]]) -> bool {
        if pts.len() < 2 || !overlaps_polyline(self.mbb.bbox, pts) {
            return false;
        }
        pts.iter().all(|p| self.contains_point(p[0], p[1]))
    }

    /// Distance from point `p` to the unrotated triangle edges (matching native).
    fn distance_to_point(&self, p: [f64; 2]) -> f64 {
        let da = point_seg_distance(p, self.pt_a, self.pt_b);
        let db = point_seg_distance(p, self.pt_b, self.pt_c);
        let dc = point_seg_distance(p, self.pt_c, self.pt_a);
        da.min(db).min(dc)
    }

    /// Station intervals along the polyline contained inside this triangle.
    pub fn contained_subsegments(
        &self,
        pts: &[[f64; 2]],
        seg_len: &[f64],
        total: f64,
    ) -> Vec<[f64; 2]> {
        if pts.len() < 2 {
            return Vec::new();
        }
        let mut cum = Vec::with_capacity(seg_len.len());
        let mut acc = 0.0;
        for &l in seg_len {
            acc += l;
            cum.push(acc);
        }
        let edges = [
            Seg::new(
                self.pt_a_rot[0],
                self.pt_a_rot[1],
                self.pt_b_rot[0],
                self.pt_b_rot[1],
            ),
            Seg::new(
                self.pt_b_rot[0],
                self.pt_b_rot[1],
                self.pt_c_rot[0],
                self.pt_c_rot[1],
            ),
            Seg::new(
                self.pt_c_rot[0],
                self.pt_c_rot[1],
                self.pt_a_rot[0],
                self.pt_a_rot[1],
            ),
        ];
        // Outer loop: triangle edges; inner loop: polyline segments (`GetLineIntersectionMulti`).
        let mut xs: Vec<(f64, usize, f64)> = Vec::new();
        let mut last_xy: Option<(f64, f64)> = None;
        for tri_seg in &edges {
            for (seg_idx, w) in pts.windows(2).enumerate() {
                let face_seg = Seg::new(w[0][0], w[0][1], w[1][0], w[1][1]);
                if let Some((_, t2, x, y)) = intersect_xy(tri_seg, &face_seg, 1e-6) {
                    if last_xy == Some((x, y)) {
                        continue;
                    }
                    last_xy = Some((x, y));
                    let mut st = seg_len[seg_idx] * t2;
                    if seg_idx > 0 {
                        st += cum[seg_idx - 1];
                    }
                    xs.push((st, seg_idx, t2));
                }
            }
        }
        xs.sort_by(|a, b| a.0.total_cmp(&b.0));

        let mut start = pts[0];
        if self.distance_to_point(start) < TOL {
            if seg_len[0] > 0.0 {
                let f = TOL / seg_len[0];
                start = [
                    pts[0][0] + f * (pts[1][0] - pts[0][0]),
                    pts[0][1] + f * (pts[1][1] - pts[0][1]),
                ];
            }
            if let Some(&(_, seg_idx, t2)) = xs.first()
                && seg_idx == 0
                && t2 * seg_len[0] < TOL
            {
                xs.remove(0);
            }
        }

        let mut inside = if self.contains_point(start[0], start[1]) {
            if xs.is_empty() {
                return vec![[0.0, total]];
            }
            true
        } else {
            if xs.is_empty() {
                return Vec::new();
            }
            false
        };

        let mut out = Vec::new();
        let mut entry = 0.0;
        for &(s, _, _) in &xs {
            if inside {
                if entry != s {
                    out.push([entry, s]);
                }
                inside = false;
            } else {
                entry = s;
                inside = true;
            }
        }
        if inside && entry != total {
            out.push([entry, total]);
        }
        out
    }
}

/// Nose cap shape on a [`PierShape`].
#[derive(Debug, Clone)]
pub enum PierCap {
    Ellipse {
        shape: EllipseShape,
        section: EllipseSection,
        mbb_bbox: [f64; 4],
    },
    Triangle(TriangleShape),
}

impl PierCap {
    pub fn mbb_bbox(&self) -> [f64; 4] {
        match self {
            PierCap::Ellipse { mbb_bbox, .. } => *mbb_bbox,
            PierCap::Triangle(t) => t.mbb.bbox,
        }
    }

    pub fn unrotated_bbox(&self) -> [f64; 4] {
        match self {
            PierCap::Ellipse { shape, section, .. } => shape.unrotated_bbox_section(*section),
            PierCap::Triangle(t) => t.unrotated_bbox(),
        }
    }

    pub fn contains_point(&self, x: f64, y: f64) -> bool {
        match self {
            PierCap::Ellipse { shape, section, .. } => shape.contains_section(*section, x, y),
            PierCap::Triangle(t) => t.contains_point(x, y),
        }
    }

    pub fn contains_polyline(&self, pts: &[[f64; 2]]) -> bool {
        match self {
            PierCap::Ellipse { shape, section, .. } => {
                shape.contains_polyline_section(*section, pts)
            }
            PierCap::Triangle(t) => t.contains_polyline(pts),
        }
    }

    pub fn contained_subsegments(
        &self,
        pts: &[[f64; 2]],
        seg_len: &[f64],
        total: f64,
    ) -> Result<Vec<[f64; 2]>, EllipseTangent> {
        match self {
            PierCap::Ellipse { shape, section, .. } => {
                shape.contained_subsegments_section(*section, pts, seg_len, total)
            }
            PierCap::Triangle(t) => Ok(t.contained_subsegments(pts, seg_len, total)),
        }
    }
}

/// Bridge-pier terrain modification shape (body plus optional top and bottom nose caps).
#[derive(Debug, Clone)]
pub struct PierShape {
    pub center: [f64; 2],
    pub angle: f64,
    pub body: Option<RectangleShape>,
    pub top_cap: Option<PierCap>,
    pub bottom_cap: Option<PierCap>,
    pub mbb: Rings,
}

impl PierShape {
    /// Build a pier shape from authored parameters (`top_type` and `bot_type`: `0 = Ellipse`, `1 = Triangle`).
    #[allow(clippy::too_many_arguments)]
    pub fn from_params(
        center: [f64; 2],
        angle: f64,
        width: f64,
        rect_height: f64,
        top_ry: f64,
        top_type: i32,
        bot_ry: f64,
        bot_type: i32,
    ) -> Result<Self, String> {
        let mut body: Option<RectangleShape> = None;
        let mut top_cap: Option<PierCap> = None;
        let mut bottom_cap: Option<PierCap> = None;

        if width > 0.0 && rect_height > 0.0 {
            let b = RectangleShape::new(center, width, rect_height, angle);
            if top_ry > 0.0 {
                let pt = b.mbb_point(1); // UpperMidside
                top_cap = Some(match top_type {
                    0 => {
                        let s = EllipseShape {
                            center: pt,
                            rx: b.width / 2.0,
                            ry: top_ry,
                            angle,
                        };
                        PierCap::Ellipse {
                            shape: s,
                            section: EllipseSection::Top,
                            mbb_bbox: s.modification_box_section(EllipseSection::Top),
                        }
                    }
                    1 => PierCap::Triangle(TriangleShape::from_wh(
                        pt,
                        b.width,
                        top_ry * 2.0,
                        angle,
                        true,
                    )),
                    _ => return Err(format!("unsupported pier top cap type {top_type}")),
                });
            }
            if bot_ry > 0.0 {
                let pt = b.mbb_point(5); // LowerMidside
                bottom_cap = Some(match bot_type {
                    0 => {
                        let s = EllipseShape {
                            center: pt,
                            rx: b.width / 2.0,
                            ry: bot_ry,
                            angle,
                        };
                        PierCap::Ellipse {
                            shape: s,
                            section: EllipseSection::Bottom,
                            mbb_bbox: s.modification_box_section(EllipseSection::Bottom),
                        }
                    }
                    1 => PierCap::Triangle(TriangleShape::from_wh(
                        pt,
                        b.width,
                        bot_ry * 2.0,
                        (angle + 180.0) % 360.0,
                        true,
                    )),
                    _ => return Err(format!("unsupported pier bottom cap type {bot_type}")),
                });
            }
            body = Some(b);
        } else if (top_ry > 0.0 || bot_ry > 0.0) && width > 0.0 {
            if top_ry > 0.0 {
                top_cap = Some(match top_type {
                    0 => {
                        let s = EllipseShape {
                            center,
                            rx: width / 2.0,
                            ry: top_ry,
                            angle,
                        };
                        PierCap::Ellipse {
                            shape: s,
                            section: EllipseSection::Top,
                            mbb_bbox: s.modification_box_section(EllipseSection::Top),
                        }
                    }
                    1 => PierCap::Triangle(TriangleShape::from_wh(
                        center,
                        width,
                        top_ry * 2.0,
                        angle,
                        bot_ry > 0.0,
                    )),
                    _ => return Err(format!("unsupported pier top cap type {top_type}")),
                });
            }
            if bot_ry > 0.0 {
                bottom_cap = Some(match bot_type {
                    0 => {
                        let s = EllipseShape {
                            center,
                            rx: width / 2.0,
                            ry: bot_ry,
                            angle,
                        };
                        PierCap::Ellipse {
                            shape: s,
                            section: EllipseSection::Bottom,
                            mbb_bbox: s.modification_box_section(EllipseSection::Bottom),
                        }
                    }
                    1 => PierCap::Triangle(TriangleShape::from_wh(
                        center,
                        width,
                        bot_ry * 2.0,
                        (angle + 180.0) % 360.0,
                        top_cap.is_some(),
                    )),
                    _ => return Err(format!("unsupported pier bottom cap type {bot_type}")),
                });
            }
        }

        let unrot = Self::compute_unrotated_bbox(&body, &top_cap, &bottom_cap);
        let mbb = make_modification_bounding_box(unrot, center, angle);
        Ok(Self {
            center,
            angle,
            body,
            top_cap,
            bottom_cap,
            mbb,
        })
    }

    /// Compute the combined unrotated bounding box of the pier body and caps.
    fn compute_unrotated_bbox(
        body: &Option<RectangleShape>,
        top_cap: &Option<PierCap>,
        bottom_cap: &Option<PierCap>,
    ) -> [f64; 4] {
        let mut ext: Option<[f64; 4]> = None;
        if let Some(b) = body {
            ext = Some(b.unrotated_bbox());
        }
        if let Some(tc) = top_cap {
            ext = Some(match ext {
                None => tc.unrotated_bbox(),
                Some(e) => {
                    let um = [(e[0] + e[2]) * 0.5, e[3]];
                    let tc_box = match tc {
                        PierCap::Ellipse { shape, .. } => [
                            um[0] - shape.rx,
                            um[1] - shape.ry,
                            um[0] + shape.rx,
                            um[1] + shape.ry,
                        ],
                        PierCap::Triangle(t) => {
                            let c = [um[0], um[1] + t.height / 2.0];
                            [
                                c[0] - t.width / 2.0,
                                c[1] - t.height / 2.0,
                                c[0] + t.width / 2.0,
                                c[1] + t.height / 2.0,
                            ]
                        }
                    };
                    union_extent(e, tc_box)
                }
            });
        }
        if let Some(bc) = bottom_cap {
            ext = Some(match ext {
                None => bc.unrotated_bbox(),
                Some(e) => {
                    if let Some(b) = body {
                        let bb = b.unrotated_bbox();
                        let lm = [(bb[0] + bb[2]) * 0.5, bb[1]];
                        let bc_box = match bc {
                            PierCap::Ellipse { shape, .. } => [
                                lm[0] - shape.rx,
                                lm[1] - shape.ry,
                                lm[0] + shape.rx,
                                lm[1] + shape.ry,
                            ],
                            PierCap::Triangle(t) => {
                                let c = [lm[0], lm[1] - t.height / 2.0];
                                [
                                    c[0] - t.width / 2.0,
                                    c[1] - t.height / 2.0,
                                    c[0] + t.width / 2.0,
                                    c[1] + t.height / 2.0,
                                ]
                            }
                        };
                        union_extent(e, bc_box)
                    } else {
                        let bc_box = match bc {
                            PierCap::Ellipse { .. } => bc.unrotated_bbox(),
                            PierCap::Triangle(t) => {
                                let ll = [e[0], e[1]];
                                let lr = [e[2], e[1]];
                                let tip = [(e[0] + e[2]) * 0.5, e[1] - t.height];
                                [
                                    ll[0].min(lr[0]).min(tip[0]),
                                    ll[1].min(lr[1]).min(tip[1]),
                                    ll[0].max(lr[0]).max(tip[0]),
                                    ll[1].max(lr[1]).max(tip[1]),
                                ]
                            }
                        };
                        union_extent(e, bc_box)
                    }
                }
            });
        }
        ext.unwrap_or([f64::NAN, f64::NAN, f64::NAN, f64::NAN])
    }

    /// Whether the pier has finite geometry and at least one valid component.
    pub fn is_valid(&self) -> bool {
        let bad_coords = self.center[0].is_nan() || self.center[1].is_nan() || self.angle.is_nan();
        let has_part = self.body.is_some() || self.top_cap.is_some() || self.bottom_cap.is_some();
        !(bad_coords && has_part) && has_part
    }

    pub fn contains_point(&self, x: f64, y: f64) -> bool {
        if let Some(b) = &self.body
            && b.contains_point(x, y)
        {
            return true;
        }
        if let Some(tc) = &self.top_cap
            && tc.contains_point(x, y)
        {
            return true;
        }
        if let Some(bc) = &self.bottom_cap
            && bc.contains_point(x, y)
        {
            return true;
        }
        false
    }

    /// Point containment using pre-rotated coordinates (used during raster obstruction).
    pub fn contains_rotated_pt(
        &self,
        orig_x: f64,
        orig_y: f64,
        rot_y: f64,
        body_in_view: bool,
        top_in_view: bool,
        bot_in_view: bool,
    ) -> bool {
        if body_in_view
            && let Some(b) = &self.body
            && b.contains_point(orig_x, orig_y)
        {
            return true;
        }
        if top_in_view && let Some(tc) = &self.top_cap {
            let hit = match tc {
                PierCap::Ellipse { shape, section, .. } => {
                    shape.contains_rotated_pt(*section, orig_x, orig_y, rot_y)
                }
                PierCap::Triangle(t) => t.contains_point(orig_x, orig_y),
            };
            if hit {
                return true;
            }
        }
        if bot_in_view && let Some(bc) = &self.bottom_cap {
            let hit = match bc {
                PierCap::Ellipse { shape, section, .. } => {
                    shape.contains_rotated_pt(*section, orig_x, orig_y, rot_y)
                }
                PierCap::Triangle(t) => t.contains_point(orig_x, orig_y),
            };
            if hit {
                return true;
            }
        }
        false
    }

    /// Whether the polyline lies inside any component of the pier.
    pub fn contains_polyline(&self, pts: &[[f64; 2]]) -> bool {
        self.body.as_ref().is_some_and(|b| b.contains_polyline(pts))
            || self
                .top_cap
                .as_ref()
                .is_some_and(|tc| tc.contains_polyline(pts))
            || self
                .bottom_cap
                .as_ref()
                .is_some_and(|bc| bc.contains_polyline(pts))
    }

    /// Station intervals along the polyline contained inside this pier.
    pub fn contained_subsegments(
        &self,
        pts: &[[f64; 2]],
        seg_len: &[f64],
        total: f64,
    ) -> Result<Vec<[f64; 2]>, EllipseTangent> {
        let mut out = Vec::new();
        if let Some(b) = &self.body {
            out.extend(b.contained_subsegments(pts, seg_len, total));
        }
        if let Some(tc) = &self.top_cap {
            out.extend(tc.contained_subsegments(pts, seg_len, total)?);
        }
        if let Some(bc) = &self.bottom_cap {
            out.extend(bc.contained_subsegments(pts, seg_len, total)?);
        }
        Ok(out)
    }
}

/// Trunk shape on a [`TreeShape`].
#[derive(Debug, Clone)]
pub enum TreeTrunk {
    Rectangular(RectangleShape),
    Sharp(TriangleShape),
}

impl TreeTrunk {
    pub fn unrotated_bbox(&self) -> [f64; 4] {
        match self {
            TreeTrunk::Rectangular(r) => r.unrotated_bbox(),
            TreeTrunk::Sharp(t) => t.unrotated_bbox(),
        }
    }

    pub fn mbb_bbox(&self) -> [f64; 4] {
        match self {
            TreeTrunk::Rectangular(r) => r.mbb.bbox,
            TreeTrunk::Sharp(t) => t.mbb.bbox,
        }
    }

    pub fn contains_point(&self, x: f64, y: f64) -> bool {
        match self {
            TreeTrunk::Rectangular(r) => r.contains_point(x, y),
            TreeTrunk::Sharp(t) => t.contains_point(x, y),
        }
    }

    pub fn contains_polyline(&self, pts: &[[f64; 2]]) -> bool {
        match self {
            TreeTrunk::Rectangular(r) => r.contains_polyline(pts),
            TreeTrunk::Sharp(t) => t.contains_polyline(pts),
        }
    }

    pub fn contained_subsegments(
        &self,
        pts: &[[f64; 2]],
        seg_len: &[f64],
        total: f64,
    ) -> Vec<[f64; 2]> {
        match self {
            TreeTrunk::Rectangular(r) => r.contained_subsegments(pts, seg_len, total),
            TreeTrunk::Sharp(t) => t.contained_subsegments(pts, seg_len, total),
        }
    }
}

/// Fallen-tree terrain modification shape (trunk plus optional root wad).
#[derive(Debug, Clone)]
pub struct TreeShape {
    pub center: [f64; 2],
    pub angle: f64,
    pub trunk_diameter: f64,
    pub trunk_length: f64,
    pub root_wad_thickness: f64,
    pub root_wad_diameter: f64,
    pub trunk: TreeTrunk,
    pub root_wad: RectangleShape,
    pub mbb: Rings,
}

impl TreeShape {
    /// Build a tree shape from authored parameters (`trunk_type`: `0 = Rectangular`, `1 = Sharp`).
    #[allow(clippy::too_many_arguments)]
    pub fn from_params(
        center: [f64; 2],
        angle: f64,
        trunk_diameter: f64,
        trunk_length: f64,
        trunk_type: i32,
        root_wad_thickness: f64,
        root_wad_diameter: f64,
    ) -> Result<Self, String> {
        let trunk = match trunk_type {
            0 => TreeTrunk::Rectangular(RectangleShape::new(
                center,
                trunk_diameter,
                trunk_length,
                angle,
            )),
            1 => TreeTrunk::Sharp(TriangleShape::from_wh(
                center,
                trunk_diameter,
                trunk_length,
                angle,
                false,
            )),
            _ => return Err(format!("unsupported tree trunk type {trunk_type}")),
        };
        let tbox = trunk.unrotated_bbox();
        let lm_x = (tbox[0] + tbox[2]) * 0.5;
        let lm_y = tbox[1];
        let rw_center =
            rotate_point_around_center([lm_x, lm_y - root_wad_thickness / 2.0], center, angle);
        let root_wad = RectangleShape::new(rw_center, root_wad_diameter, root_wad_thickness, angle);

        // Unrotated bounding box (note native subtracts `root_wad.width / 2.0`
        // rather than `root_wad.height / 2.0` when positioning the unrotated root-wad proxy).
        let rw_proxy_center = [lm_x, lm_y - root_wad_diameter / 2.0];
        let rw_proxy_box = [
            rw_proxy_center[0] - root_wad_diameter / 2.0,
            rw_proxy_center[1] - root_wad_thickness / 2.0,
            rw_proxy_center[0] + root_wad_diameter / 2.0,
            rw_proxy_center[1] + root_wad_thickness / 2.0,
        ];
        let unrot = union_extent(tbox, rw_proxy_box);
        let mbb = make_modification_bounding_box(unrot, center, angle);

        Ok(Self {
            center,
            angle,
            trunk_diameter,
            trunk_length,
            root_wad_thickness,
            root_wad_diameter,
            trunk,
            root_wad,
            mbb,
        })
    }

    pub fn is_valid(&self) -> bool {
        !self.center[0].is_nan() && !self.center[1].is_nan() && !self.angle.is_nan()
    }

    /// Point containment test against the tree's root wad and trunk.
    /// Returns `(any_hit, root_wad_hit, trunk_hit)`.
    pub fn contains_point_parts(&self, x: f64, y: f64) -> (bool, bool, bool) {
        let trunk_hit = self.trunk.contains_point(x, y);
        let rw_hit = self.root_wad.contains_point(x, y);
        (trunk_hit || rw_hit, rw_hit, trunk_hit)
    }

    pub fn contains_polyline(&self, pts: &[[f64; 2]]) -> bool {
        self.trunk.contains_polyline(pts) || self.root_wad.contains_polyline(pts)
    }

    /// Station intervals along the polyline contained inside this tree.
    pub fn contained_subsegments(
        &self,
        pts: &[[f64; 2]],
        seg_len: &[f64],
        total: f64,
    ) -> Vec<[f64; 2]> {
        let mut out = self.trunk.contained_subsegments(pts, seg_len, total);
        out.extend(self.root_wad.contained_subsegments(pts, seg_len, total));
        out.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let thresh = self.trunk_length * 1e-4;
        let mut i = out.len().saturating_sub(1);
        while i >= 1 {
            if (out[i - 1][1] - out[i][0]).abs() < thresh {
                out[i - 1][1] = out[i][1];
                out.remove(i);
            }
            i -= 1;
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rectangle_unrotated_and_rotated_containment_and_crossing() {
        let r0 = RectangleShape::new([100.0, 200.0], 40.0, 20.0, 0.0);
        assert!(r0.is_valid());
        assert!(r0.contains_point(100.0, 200.0));
        assert!(r0.contains_point(119.9, 209.9));
        assert!(!r0.contains_point(120.1, 200.0));

        let pts = [[50.0, 200.0], [150.0, 200.0]];
        let iv = r0.contained_subsegments(&pts, &[100.0], 100.0);
        assert_eq!(iv.len(), 1);
        assert!((iv[0][0] - 30.0).abs() < 1e-9);
        assert!((iv[0][1] - 70.0).abs() < 1e-9);

        // 90-deg rotation swaps width and height.
        let r90 = RectangleShape::new([100.0, 200.0], 40.0, 20.0, 90.0);
        assert!(r90.contains_point(100.0, 219.5));
        assert!(!r90.contains_point(119.5, 200.0));
        assert!(r90.contains_point(109.5, 200.0));
    }

    #[test]
    fn triangle_containment_and_crossing() {
        let tri = TriangleShape::from_wh([100.0, 200.0], 40.0, 30.0, 0.0, false);
        assert!(tri.is_valid());
        assert!(tri.contains_point(100.0, 200.0));
        assert!(tri.contains_point(100.0, 186.0));
        assert!(!tri.contains_point(119.0, 214.0));

        let pts = [[70.0, 190.0], [130.0, 190.0]];
        let iv = tri.contained_subsegments(&pts, &[60.0], 60.0);
        assert_eq!(iv.len(), 1);
        assert!(iv[0][0] > 10.0 && iv[0][1] < 50.0 && iv[0][1] > iv[0][0]);
    }

    #[test]
    fn pier_body_caps_and_cap_only() {
        let p =
            PierShape::from_params([100.0, 200.0], 135.0, 20.0, 40.0, 15.0, 0, 15.0, 0).unwrap();
        assert!(p.is_valid());
        assert!(p.body.is_some());
        assert!(matches!(p.top_cap, Some(PierCap::Ellipse { .. })));
        assert!(matches!(p.bottom_cap, Some(PierCap::Ellipse { .. })));
        assert!(p.contains_point(100.0, 200.0));

        // Cap-only pier (body height = 0) with mixed caps.
        let cap_only =
            PierShape::from_params([100.0, 200.0], 0.0, 20.0, 0.0, 12.0, 0, 12.0, 1).unwrap();
        assert!(cap_only.is_valid());
        assert!(cap_only.body.is_none());
        assert!(matches!(cap_only.top_cap, Some(PierCap::Ellipse { .. })));
        assert!(matches!(cap_only.bottom_cap, Some(PierCap::Triangle(_))));
        assert!(cap_only.contains_point(100.0, 206.0));
        assert!(cap_only.contains_point(100.0, 194.0));

        // Unknown cap type is rejected.
        assert!(PierShape::from_params([0.0, 0.0], 0.0, 10.0, 20.0, 5.0, 9, 5.0, 0).is_err());
    }

    #[test]
    fn tree_rectangular_and_sharp_trunks_and_root_wad() {
        let rect_tree =
            TreeShape::from_params([100.0, 200.0], 0.0, 10.0, 40.0, 0, 20.0, 30.0).unwrap();
        assert!(rect_tree.is_valid());
        assert!(matches!(rect_tree.trunk, TreeTrunk::Rectangular(_)));
        // Trunk spans Y in [180, 220]; root wad sits below trunk at Y in [160, 180].
        assert_eq!(
            rect_tree.contains_point_parts(100.0, 200.0),
            (true, false, true)
        );
        assert_eq!(
            rect_tree.contains_point_parts(100.0, 170.0),
            (true, true, false)
        );
        // Face crossing continuously from root wad through trunk merges adjacent subsegments.
        let pts = [[100.0, 150.0], [100.0, 230.0]];
        let iv = rect_tree.contained_subsegments(&pts, &[80.0], 80.0);
        assert_eq!(iv.len(), 1);
        assert!((iv[0][0] - 10.0).abs() < 1e-6);
        assert!((iv[0][1] - 70.0).abs() < 1e-6);

        let sharp_tree =
            TreeShape::from_params([100.0, 200.0], 25.0, 10.0, 40.0, 1, 20.0, 30.0).unwrap();
        assert!(matches!(sharp_tree.trunk, TreeTrunk::Sharp(_)));
        assert!(TreeShape::from_params([0.0, 0.0], 0.0, 10.0, 40.0, 7, 20.0, 30.0).is_err());
    }
}
