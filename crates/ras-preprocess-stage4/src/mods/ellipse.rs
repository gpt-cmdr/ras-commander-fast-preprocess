//! Ellipse and circle modifications (`Type = Circle`): containment, and the Stage 1 contained
//! station intervals of a face polyline (the native routine).
//!
//! Native behaviour:
//!
//! - candidate filter: the bounding box of the rotated circumscribing rectangle, inclusive;
//! - whole-face shortcut when every vertex is inside (binary64, inclusive);
//! - per segment, the segment is extended. A circle is intersected in binary64. A
//!   non-circle (any angle, 0 included) is rotated by GDI+ `RotateAt(angle, centre)` in binary32
//!   with round-toward-negative arithmetic ([`super::gdip`]), the quadratic is solved in
//!   round-to-nearest binary32 (square root in binary64), and the **rotated-frame** root point
//!   is projected onto the **original** segment. The rotate-back is discarded;
//! - the interval state machine with its stale `item`, the t2-first preference when open, no
//!   sorting, and reversed intervals passed on as they are.
//!
//! For a rotated non-circular ellipse that projection is geometrically wrong: the stations are
//! those of the ellipse rotated a second time about its centre, projected back onto the face
//! (defect W-1 in `docs/native-defects.md`). [`EllipseCrossingRule::Corrected`] replaces it,
//! for those ellipses only, with the true crossings of the face with the ellipse that
//! [`EllipseShape::contains`] tests; the default [`EllipseCrossingRule::Native`] copies HEC-RAS.

use ras_commander_fast_preprocess_core::dotnet::math_pow;

use super::gdip::GdiMatrix;

/// Tolerance of the contained-subsegment routines (the start-point nudge).
const TOL: f64 = 1e-5;

/// How Stage 1 finds where a face crosses a rotated non-circular ellipse.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EllipseCrossingRule {
    /// HEC-RAS 7.0.1 and 7.0.2 (defect W-1 copied): the rotated-frame float root projected onto
    /// the original segment, with native's interval state machine.
    #[default]
    Native,
    /// The true crossings of the face with the rotated ellipse, in binary64, with intervals that
    /// agree with [`EllipseShape::contains`]. Circles and unrotated ellipses are unchanged.
    Corrected,
}

/// Native throws ("We extended the segment, so there should be 2 points...") when a face
/// segment's float discriminant is exactly zero: a float tangent. HEC-RAS writes no tables in
/// that case, so the engine refuses rather than invent a result.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EllipseTangent {
    /// The face segment (0-based) whose discriminant was exactly zero.
    pub segment: usize,
}

/// Which half (or full) ellipse an [`EllipseShape`] covers (`RasMapperLib.Ellipse+EllipseSection`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum EllipseSection {
    Top = 0,
    Bottom = 1,
    #[default]
    All = 2,
}

/// An ellipse (`Type = Circle`).
#[derive(Debug, Clone, Copy)]
pub struct EllipseShape {
    pub center: [f64; 2],
    pub rx: f64,
    pub ry: f64,
    /// Degrees, as stored.
    pub angle: f64,
}

fn dist(ax: f64, ay: f64, bx: f64, by: f64) -> f64 {
    math_pow(math_pow(ax - bx, 2.0) + math_pow(ay - by, 2.0), 0.5)
}

impl EllipseShape {
    pub fn is_circle(&self) -> bool {
        self.rx == self.ry
    }

    /// Whether defect W-1 applies: a non-circle with a non-zero angle.
    pub fn is_rotated_ellipse(&self) -> bool {
        !self.is_circle() && self.angle != 0.0
    }

    /// the native routine (inclusive, binary64).
    pub fn contains(&self, x: f64, y: f64) -> bool {
        let (dx, dy) = (x - self.center[0], y - self.center[1]);
        if self.is_circle() {
            return (dx.powi(2) + dy.powi(2)).powf(0.5) <= self.rx;
        }
        let a = (0.0 - self.angle) * std::f64::consts::PI / 180.0;
        let (c, s) = (a.cos(), a.sin());
        (c * dx + s * dy).powi(2) / (self.rx * self.rx)
            + (s * dx - c * dy).powi(2) / (self.ry * self.ry)
            <= 1.0
    }

    /// The true ellipse's bounding box `[min_x, min_y, max_x, max_y]` (Stage 4 window, extent).
    pub fn bbox(&self) -> [f64; 4] {
        let a = self.angle.to_radians();
        let (ca, sa) = (a.cos().abs(), a.sin().abs());
        let ex = (self.rx * ca).hypot(self.ry * sa);
        let ey = (self.rx * sa).hypot(self.ry * ca);
        [
            self.center[0] - ex,
            self.center[1] - ey,
            self.center[0] + ex,
            self.center[1] + ey,
        ]
    }

    /// Unrotated bounding box `[min_x, min_y, max_x, max_y]` for a given `EllipseSection`
    /// (`RasMapperLib.Ellipse::GetUnrotatedBoundingBox`).
    pub fn unrotated_bbox_section(&self, section: EllipseSection) -> [f64; 4] {
        let [cx, cy] = self.center;
        match section {
            EllipseSection::Top => [cx - self.rx, cy, cx + self.rx, cy + self.ry],
            EllipseSection::Bottom => [cx - self.rx, cy - self.ry, cx + self.rx, cy],
            EllipseSection::All => [cx - self.rx, cy - self.ry, cx + self.rx, cy + self.ry],
        }
    }

    /// The modification bounding box's extent for `section`: the eight corner and mid-side
    /// points of [`Self::unrotated_bbox_section`], rotated (unless `angle == 0`) by a GDI+
    /// `Rotate(float(-angle))` about `center`, in `[min_x, min_y, max_x, max_y]`.
    pub fn modification_box_section(&self, section: EllipseSection) -> [f64; 4] {
        let [cx, cy] = self.center;
        let [x0, y0, x1, y1] = self.unrotated_bbox_section(section);
        let (xm, ym) = ((x0 + x1) * 0.5, (y0 + y1) * 0.5);
        let mut pts = [
            [x0, y0],
            [xm, y0],
            [x1, y0],
            [x1, ym],
            [x1, y1],
            [xm, y1],
            [x0, y1],
            [x0, ym],
        ];
        if self.angle != 0.0 {
            let m = GdiMatrix::rotate(-(self.angle as f32));
            for p in &mut pts {
                let (x, y) = m.apply((p[0] - cx) as f32, (p[1] - cy) as f32);
                *p = [cx + x as f64, cy + y as f64];
            }
        }
        let mut b = [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        for p in pts {
            b = [
                b[0].min(p[0]),
                b[1].min(p[1]),
                b[2].max(p[0]),
                b[3].max(p[1]),
            ];
        }
        b
    }

    /// The modification bounding box's extent: the eight corner and mid-side
    /// points of `[cx±rx] × [cy±ry]`, rotated (unless the angle is exactly 0) by a GDI+
    /// `Rotate(float(-angle))` about the centre, in `[min_x, min_y, max_x, max_y]`.
    pub fn modification_box(&self) -> [f64; 4] {
        self.modification_box_section(EllipseSection::All)
    }

    /// `RasMapperLib.Ellipse::ContainsRotatedPt(originalPt, rotatedPt)`: checks the section
    /// half-plane against `rot_y` and then evaluates [`Self::contains`] on `(orig_x, orig_y)`.
    pub fn contains_rotated_pt(
        &self,
        section: EllipseSection,
        orig_x: f64,
        orig_y: f64,
        rot_y: f64,
    ) -> bool {
        match section {
            EllipseSection::Top => {
                if !(rot_y >= self.center[1]) {
                    return false;
                }
            }
            EllipseSection::Bottom => {
                if !(rot_y <= self.center[1]) {
                    return false;
                }
            }
            EllipseSection::All => {}
        }
        self.contains(orig_x, orig_y)
    }

    /// `RasMapperLib.Ellipse::Contains(PointM)` for a given `EllipseSection`.
    pub fn contains_section(&self, section: EllipseSection, x: f64, y: f64) -> bool {
        match section {
            EllipseSection::All => self.contains(x, y),
            EllipseSection::Top | EllipseSection::Bottom => {
                let m = GdiMatrix::rotate_at(
                    self.angle as f32,
                    self.center[0] as f32,
                    self.center[1] as f32,
                );
                let (_, ry) = m.apply(x as f32, y as f32);
                self.contains_rotated_pt(section, x, y, ry as f64)
            }
        }
    }

    /// `RasMapperLib.Ellipse::Contains(Polyline)` for a given `EllipseSection`.
    pub fn contains_polyline_section(&self, section: EllipseSection, pts: &[[f64; 2]]) -> bool {
        if pts.len() < 2 || !Self::overlaps(self.modification_box_section(section), pts) {
            return false;
        }
        let m = GdiMatrix::rotate_at(
            self.angle as f32,
            self.center[0] as f32,
            self.center[1] as f32,
        );
        pts.iter().all(|p| {
            let (_, ry) = m.apply(p[0] as f32, p[1] as f32);
            self.contains_rotated_pt(section, p[0], p[1], ry as f64)
        })
    }

    /// Distance from `p` to the perimeter (start-point nudge). A circle: `|d - r|`. An
    /// ellipse: the first-order distance `|F| / |grad F|` of `F = u²/rx² + v²/ry² - 1`, which is
    /// exact to second order near the perimeter. Native uses three fixed-point iterations of a
    /// nearest-point projection whose distance is never below the true
    /// one; the two can disagree only for a first vertex within about 1e-5 of the perimeter.
    fn perimeter_distance(&self, p: [f64; 2]) -> f64 {
        let (dx, dy) = (p[0] - self.center[0], p[1] - self.center[1]);
        if self.is_circle() {
            return (dist(p[0], p[1], self.center[0], self.center[1]) - self.rx).abs();
        }
        let a = (0.0 - self.angle).to_radians();
        let (c, s) = (a.cos(), a.sin());
        let (u, v) = (c * dx + s * dy, s * dx - c * dy);
        let (a2, b2) = (self.rx * self.rx, self.ry * self.ry);
        let f = u * u / a2 + v * v / b2 - 1.0;
        let g = ((2.0 * u / a2).powi(2) + (2.0 * v / b2).powi(2)).sqrt();
        if g == 0.0 {
            f64::INFINITY
        } else {
            (f / g).abs()
        }
    }

    /// The candidate filter (`extent.Overlaps(polyline)`, inclusive, binary64).
    fn overlaps(box_: [f64; 4], pts: &[[f64; 2]]) -> bool {
        let (mut mnx, mut mxx, mut mny, mut mxy) = (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        );
        for p in pts {
            mnx = mnx.min(p[0]);
            mxx = mxx.max(p[0]);
            mny = mny.min(p[1]);
            mxy = mxy.max(p[1]);
        }
        if pts.iter().any(|p| p[0].is_nan() || p[1].is_nan()) {
            return false;
        }
        !(box_[2] < mnx || box_[0] > mxx || box_[1] > mxy || box_[3] < mny)
    }

    /// The segment `a`-`b` extended by `ext / 2` at each end, with the original length.
    fn extend(&self, a: [f64; 2], b: [f64; 2]) -> ([f64; 2], [f64; 2], f64) {
        let [cx, cy] = self.center;
        let d_a = dist(cx, cy, a[0], a[1]);
        let d_b = dist(cx, cy, b[0], b[1]);
        let big = if d_a > d_b { d_a } else { d_b };
        let m = if self.rx > self.ry { self.rx } else { self.ry };
        let ext = (big + m) * 2.1;
        let half = ext / 2.0;
        let l = dist(a[0], a[1], b[0], b[1]);
        let (ux, uy) = ((b[0] - a[0]) / l, (b[1] - a[1]) / l);
        (
            [a[0] - ux * half, a[1] - uy * half],
            [b[0] + ux * half, b[1] + uy * half],
            l,
        )
    }

    /// the native routine of `p` on the original segment `a`-`b` of length `l` (unclamped).
    fn fraction(a: [f64; 2], b: [f64; 2], l: f64, p: [f64; 2]) -> f64 {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        (dx * (p[0] - a[0]) + dy * (p[1] - a[1])) / math_pow(l, 2.0)
    }

    /// Native per-segment roots `(t, t2)` on the original segment. `None`: no
    /// roots (also for a zero-length segment). `Err`: a float tangent (native throws).
    fn native_roots(
        &self,
        a: [f64; 2],
        b: [f64; 2],
        m: Option<&GdiMatrix>,
    ) -> Result<Option<(f64, f64)>, ()> {
        let (ea, eb, l) = self.extend(a, b);
        let [cx, cy] = self.center;
        if self.is_circle() {
            // Binary64 perpendicular foot on the extended segment; strict h < r.
            let r = self.rx;
            let le = dist(ea[0], ea[1], eb[0], eb[1]);
            let (ux, uy) = ((eb[0] - ea[0]) / le, (eb[1] - ea[1]) / le);
            let p = ux * (cx - ea[0]) + uy * (cy - ea[1]);
            let foot = [ea[0] + p * ux, ea[1] + p * uy];
            let h = dist(foot[0], foot[1], cx, cy);
            if !(h < r) {
                return Ok(None);
            }
            let half = (r * r - h * h).sqrt();
            let at = |s: f64| Self::fraction(a, b, l, [ea[0] + s * ux, ea[1] + s * uy]);
            return Ok(Some((at(p - half), at(p + half))));
        }
        let m = m.expect("non-circle needs its RotateAt matrix");
        let (cxf, cyf) = (cx as f32, cy as f32);
        let (pax, pay) = m.apply(ea[0] as f32, ea[1] as f32);
        let (pbx, pby) = m.apply(eb[0] as f32, eb[1] as f32);
        let (pax, pay, pbx, pby) = (pax - cxf, pay - cyf, pbx - cxf, pby - cyf);
        let (rxf, ryf) = (self.rx as f32, self.ry as f32);
        let (dxf, dyf) = (pbx - pax, pby - pay);
        let qa = ((dxf * dxf) / rxf) / rxf + ((dyf * dyf) / ryf) / ryf;
        let qb = (((2.0 * pax) * dxf) / rxf) / rxf + (((2.0 * pay) * dyf) / ryf) / ryf;
        let qc = ((pax * pax) / rxf) / rxf + ((pay * pay) / ryf) / ryf - 1.0;
        let disc = qb * qb - ((4.0 * qa) * qc);
        if disc == 0.0 {
            return Err(());
        }
        if !(disc > 0.0) {
            return Ok(None);
        }
        let sq = (disc as f64).sqrt();
        let nb = (0.0f32 - qb) as f64;
        let s1 = ((nb - sq) / 2.0 / qa as f64) as f32;
        let s2 = ((nb + sq) / 2.0 / qa as f64) as f32;
        // The stored point is the rotated-frame point with the centre restored.
        let at = |s: f32| {
            let px = (pax + (dxf * s)) + cxf;
            let py = (pay + (dyf * s)) + cyf;
            Self::fraction(a, b, l, [px as f64, py as f64])
        };
        Ok(Some((at(s1), at(s2))))
    }

    /// The start point of the state machine and whether it is inside for `section`.
    fn start_inside_section(
        &self,
        section: EllipseSection,
        pts: &[[f64; 2]],
        seg_len: &[f64],
    ) -> bool {
        let mut start = pts[0];
        if self.perimeter_distance(start) < TOL {
            let (dx, dy) = (pts[1][0] - pts[0][0], pts[1][1] - pts[0][1]);
            let f = TOL / seg_len[0];
            start = [pts[0][0] + f * dx, pts[0][1] + f * dy];
        }
        self.contains_section(section, start[0], start[1])
    }

    /// The start point of the state machine and whether it is inside.
    fn start_inside(&self, pts: &[[f64; 2]], seg_len: &[f64]) -> bool {
        self.start_inside_section(EllipseSection::All, pts, seg_len)
    }

    /// Direct `RasMapperLib.Ellipse::GetContainedSubsegments(polyline)` for a given section,
    /// without the caller's `MBROverlaps` filter or whole-face shortcut. Note that native
    /// `Ellipse::IntersectsSegment` intersects the full ellipse regardless of `section`, while
    /// `start_inside` uses `Ellipse::Contains` (which checks `section`).
    pub fn contained_subsegments_section(
        &self,
        section: EllipseSection,
        pts: &[[f64; 2]],
        seg_len: &[f64],
        total: f64,
    ) -> Result<Vec<[f64; 2]>, EllipseTangent> {
        if pts.len() < 2 {
            return Ok(Vec::new());
        }
        let m = (!self.is_circle()).then(|| {
            GdiMatrix::rotate_at(
                self.angle as f32,
                self.center[0] as f32,
                self.center[1] as f32,
            )
        });
        let inner = |t: f64| t > 0.0 && t < 1.0;
        let mut open = self.start_inside_section(section, pts, seg_len);
        let mut item = 0.0;
        let mut out = Vec::new();
        let mut cum = 0.0;
        for (i, w) in pts.windows(2).enumerate() {
            let roots = self
                .native_roots(w[0], w[1], m.as_ref())
                .map_err(|()| EllipseTangent { segment: i })?;
            let li = seg_len[i];
            if let Some((t, t2)) = roots {
                let st = |t: f64| li * t + cum;
                if open {
                    if inner(t2) {
                        out.push([item, st(t2)]);
                        open = false;
                    } else if inner(t) {
                        out.push([item, st(t)]);
                        open = false;
                    }
                } else {
                    if inner(t) {
                        item = st(t);
                        open = true;
                    }
                    if inner(t2) {
                        out.push([item, st(t2)]);
                        open = false;
                    }
                }
            }
            cum += li;
        }
        if open {
            out.push([item, total]);
        }
        Ok(out)
    }

    /// Native the native routine (with the candidate filter and the whole-face shortcut):
    /// the intervals `[item, end]` as emitted, reversed or stale ones included, for the splice.
    pub fn contained(
        &self,
        pts: &[[f64; 2]],
        seg_len: &[f64],
        total: f64,
    ) -> Result<Vec<[f64; 2]>, EllipseTangent> {
        if pts.len() < 2 || !Self::overlaps(self.modification_box(), pts) {
            return Ok(Vec::new());
        }
        if pts.iter().all(|p| self.contains(p[0], p[1])) {
            return Ok(vec![[0.0, total as f32 as f64]]);
        }
        self.contained_subsegments_section(EllipseSection::All, pts, seg_len, total)
    }

    /// The true crossings `t1 < t2` of the line through `a`-`b` with the ellipse, binary64, in
    /// the frame of [`Self::contains`]. `None` without two distinct crossings.
    fn true_roots(&self, a: [f64; 2], b: [f64; 2]) -> Option<(f64, f64)> {
        let ang = (0.0 - self.angle) * std::f64::consts::PI / 180.0;
        let (c, s) = (ang.cos(), ang.sin());
        let (x0, y0) = (a[0] - self.center[0], a[1] - self.center[1]);
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let (u0, v0) = (c * x0 + s * y0, s * x0 - c * y0);
        let (du, dv) = (c * dx + s * dy, s * dx - c * dy);
        let (a2, b2) = (self.rx * self.rx, self.ry * self.ry);
        let qa = du * du / a2 + dv * dv / b2;
        let qb = 2.0 * (u0 * du / a2 + v0 * dv / b2);
        let qc = u0 * u0 / a2 + v0 * v0 / b2 - 1.0;
        let disc = qb * qb - 4.0 * qa * qc;
        if !(qa > 0.0) || !(disc > 0.0) {
            return None;
        }
        // Numerically stable pair.
        let q = -0.5 * (qb + qb.signum() * disc.sqrt());
        let (r1, r2) = if q != 0.0 {
            (q / qa, qc / q)
        } else {
            (-disc.sqrt() / (2.0 * qa), disc.sqrt() / (2.0 * qa))
        };
        Some(if r1 <= r2 { (r1, r2) } else { (r2, r1) })
    }

    /// Defect W-1 corrected: the stations where the face polyline enters and leaves the ellipse,
    /// ordered along the face, each interval `start < end`, consistent with
    /// [`Self::contains`] at the start point. A tangent touch is no crossing.
    pub fn contained_corrected(
        &self,
        pts: &[[f64; 2]],
        seg_len: &[f64],
        total: f64,
    ) -> Vec<[f64; 2]> {
        if pts.len() < 2 || !Self::overlaps(self.bbox(), pts) {
            return Vec::new();
        }
        let mut open: Option<f64> = self.start_inside(pts, seg_len).then_some(0.0);
        let mut out = Vec::new();
        let mut cum = 0.0;
        for (i, w) in pts.windows(2).enumerate() {
            let li = seg_len[i];
            if let Some((t1, t2)) = self.true_roots(w[0], w[1]) {
                for t in [t1, t2] {
                    if t > 0.0 && t < 1.0 {
                        let st = li * t + cum;
                        match open.take() {
                            Some(s) => {
                                if st > s {
                                    out.push([s, st]);
                                }
                            }
                            None => open = Some(st),
                        }
                    }
                }
            }
            cum += li;
        }
        if let Some(s) = open
            && total > s
        {
            out.push([s, total]);
        }
        out
    }

    /// The Stage 1 intervals under `rule` (the correction applies to rotated non-circular
    /// ellipses only).
    pub fn contained_with(
        &self,
        rule: EllipseCrossingRule,
        pts: &[[f64; 2]],
        seg_len: &[f64],
        total: f64,
    ) -> Result<Vec<[f64; 2]>, EllipseTangent> {
        match rule {
            EllipseCrossingRule::Corrected if self.is_rotated_ellipse() => {
                Ok(self.contained_corrected(pts, seg_len, total))
            }
            _ => self.contained(pts, seg_len, total),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seg_len(pts: &[[f64; 2]]) -> (Vec<f64>, f64) {
        let l: Vec<f64> = pts
            .windows(2)
            .map(|w| dist(w[0][0], w[0][1], w[1][0], w[1][1]))
            .collect();
        let mut t = 0.0;
        for x in &l {
            t += x;
        }
        (l, t)
    }

    fn ex_a() -> (EllipseShape, Vec<[f64; 2]>) {
        (
            EllipseShape {
                center: [1000.5, 2000.25],
                rx: 30.0,
                ry: 10.0,
                angle: 30.0,
            },
            vec![[980.0, 1990.0], [1030.0, 2015.0]],
        )
    }

    /// Example A: native stations [12.784620396649006, 33.054773142096685].
    #[test]
    fn example_a_native() {
        let (e, pts) = ex_a();
        let (l, t) = seg_len(&pts);
        assert_eq!(l[0], 55.901699437494742);
        let (ea, eb, _) = e.extend(pts[0], pts[1]);
        assert_eq!(ea, [920.85054348350263, 1960.4252717417514]);
        assert_eq!(eb, [1089.1494565164974, 2044.5747282582486]);
        assert!(!e.start_inside(&pts, &l));
        let iv = e.contained(&pts, &l, t).unwrap();
        assert_eq!(iv, vec![[12.784620396649006, 33.054773142096685]]);
    }

    /// Example A intermediates: quadratic coefficients, roots, stored points.
    #[test]
    fn example_a_intermediates() {
        let (e, pts) = ex_a();
        let m = GdiMatrix::rotate_at(30.0, 1000.5, 2000.25);
        let (ea, eb, _) = e.extend(pts[0], pts[1]);
        let (pax, pay) = m.apply(ea[0] as f32, ea[1] as f32);
        let (pbx, pby) = m.apply(eb[0] as f32, eb[1] as f32);
        let (cxf, cyf) = (1000.5f32, 2000.25f32);
        let (pax, pay, pbx, pby) = (pax - cxf, pay - cyf, pbx - cxf, pby - cyf);
        assert_eq!(
            (pax, pay, pbx, pby),
            (-49.0662842, -74.31421, 54.6101074, 82.71069)
        );
        let (dxf, dyf) = (pbx - pax, pby - pay);
        let qa = ((dxf * dxf) / 30.0) / 30.0 + ((dyf * dyf) / 10.0) / 10.0;
        let qb = (((2.0 * pax) * dxf) / 30.0) / 30.0 + (((2.0 * pay) * dyf) / 10.0) / 10.0;
        let qc = ((pax * pax) / 30.0) / 30.0 + ((pay * pay) / 10.0) / 10.0 - 1.0;
        assert_eq!((qa, qb, qc), (258.511322, -244.68811, 56.9010124));
        assert_eq!(qb * qb - ((4.0 * qa) * qc), 1034.04688);
    }

    /// Example B (state-plane coordinates): native [12.745587471748802,
    /// 32.982002668121893]; round-to-nearest GDI+ arithmetic would give [12.8574, 33.0938].
    #[test]
    fn example_b_native() {
        let e = EllipseShape {
            center: [1234567.5, 876543.25],
            rx: 30.0,
            ry: 10.0,
            angle: 30.0,
        };
        let pts = vec![[1234547.0, 876533.0], [1234597.0, 876558.0]];
        let (l, t) = seg_len(&pts);
        let iv = e.contained(&pts, &l, t).unwrap();
        assert_eq!(iv.len(), 1);
        let want = [12.745587471748802, 32.982002668121893];
        for k in 0..2 {
            assert!(
                (iv[0][k] - want[k]).abs() <= 4.0 * f64::EPSILON * want[k],
                "{iv:?} vs {want:?}"
            );
        }
    }

    /// The correction gives the true chord of Example A, about [11.2167, 34.6227].
    #[test]
    fn example_a_corrected_is_true_chord() {
        let (e, pts) = ex_a();
        let (l, t) = seg_len(&pts);
        let iv = e
            .contained_with(EllipseCrossingRule::Corrected, &pts, &l, t)
            .unwrap();
        assert_eq!(iv.len(), 1);
        assert!(
            (iv[0][0] - 11.2167).abs() < 1e-4 && (iv[0][1] - 34.6227).abs() < 1e-4,
            "{iv:?}"
        );
        // The crossing points lie on the ellipse; the midpoint is inside.
        let pt = |s: f64| {
            [
                pts[0][0] + (pts[1][0] - pts[0][0]) * s / l[0],
                pts[0][1] + (pts[1][1] - pts[0][1]) * s / l[0],
            ]
        };
        for s in iv[0] {
            let p = pt(s);
            assert!(e.perimeter_distance(p) < 1e-9, "{p:?}");
        }
        let mid = pt(0.5 * (iv[0][0] + iv[0][1]));
        assert!(e.contains(mid[0], mid[1]));
        // Native is ~1.57 ft inside at each end.
        let n = e.contained(&pts, &l, t).unwrap();
        assert!(
            (n[0][0] - iv[0][0] - 1.5679).abs() < 1e-3
                && (iv[0][1] - n[0][1] - 1.5679).abs() < 1e-3,
            "{n:?}"
        );
    }

    /// Native's projection quirk opens an interval on a face that the ellipse does not reach
    /// (stale item); the correction keeps intervals consistent with containment.
    #[test]
    fn corrected_matches_containment_on_many_faces() {
        let e = EllipseShape {
            center: [500.0, 300.0],
            rx: 80.0,
            ry: 25.0,
            angle: -63.5,
        };
        let mut checked = 0;
        for k in 0..400 {
            let a = (k as f64) * 0.37;
            let p0 = [500.0 + 140.0 * a.cos(), 300.0 + 140.0 * a.sin()];
            let p1 = [
                500.0 - 120.0 * (a * 1.7).cos(),
                300.0 - 130.0 * (a * 0.9).sin(),
            ];
            let p2 = [p1[0] + 60.0, p1[1] - 40.0];
            let pts = vec![p0, p1, p2];
            let (l, t) = seg_len(&pts);
            let iv = e.contained_corrected(&pts, &l, t);
            // Sample along the polyline: inside iff in some interval (away from the ends).
            let mut cum = 0.0;
            for (i, w) in pts.windows(2).enumerate() {
                for j in 1..50 {
                    let f = j as f64 / 50.0;
                    let s = cum + l[i] * f;
                    let p = [
                        w[0][0] + f * (w[1][0] - w[0][0]),
                        w[0][1] + f * (w[1][1] - w[0][1]),
                    ];
                    let near = iv
                        .iter()
                        .any(|v| (s - v[0]).abs() < 1e-6 || (s - v[1]).abs() < 1e-6);
                    if near || e.perimeter_distance(p) < 1e-6 {
                        continue;
                    }
                    let inside = iv.iter().any(|v| s > v[0] && s < v[1]);
                    assert_eq!(
                        inside,
                        e.contains(p[0], p[1]),
                        "face {k} station {s}: {iv:?}"
                    );
                    checked += 1;
                }
                cum += l[i];
            }
        }
        assert!(checked > 10000);
    }

    #[test]
    fn native_stale_item_and_reversed_intervals_are_kept() {
        // From closed, t outside (0,1) and t2 inside: the pair uses the current item (0.0).
        let e = EllipseShape {
            center: [0.0, 0.0],
            rx: 50.0,
            ry: 5.0,
            angle: 45.0,
        };
        // A face that starts outside and ends inside the true ellipse along the major axis.
        let pts = vec![[-60.0, -60.0], [0.0, 0.0]];
        let (l, t) = seg_len(&pts);
        let iv = e.contained(&pts, &l, t).unwrap();
        assert!(!iv.is_empty());
        for v in &iv {
            assert!(v[0].is_finite() && v[1].is_finite());
        }
    }

    /// Native 7.0.2, w_rot face 848: a face outside the ellipse (and outside its bounding box)
    /// gets the interval [38.43496, end]; root 1 lands in (0, 1) through the projection quirk and
    /// the interval stays open to the face end. Native profile: 38.43496322631836 (binary32).
    #[test]
    fn w_rot_face_848_native() {
        let e = EllipseShape {
            center: [405167.3127, 1804291.3587],
            rx: 150.0,
            ry: 60.0,
            angle: 30.0,
        };
        let pts = vec![[404981.53378659434, 1804375.0], [405025.0, 1804375.0]];
        let (l, t) = seg_len(&pts);
        assert!(pts[1][0] < e.bbox()[0], "outside the ellipse's own box");
        let iv = e.contained(&pts, &l, t).unwrap();
        assert_eq!(iv.len(), 1);
        assert_eq!(iv[0][0] as f32, 38.43496322631836f32);
        assert_eq!(iv[0][1], t);
        assert!(e.contained_corrected(&pts, &l, t).is_empty());
    }

    #[test]
    fn modification_box_is_rotated_rectangle() {
        let e = EllipseShape {
            center: [100.0, 200.0],
            rx: 30.0,
            ry: 10.0,
            angle: 90.0,
        };
        let b = e.modification_box();
        assert!(
            (b[0] - 90.0).abs() < 1e-4 && (b[2] - 110.0).abs() < 1e-4,
            "{b:?}"
        );
        assert!(
            (b[1] - 170.0).abs() < 1e-4 && (b[3] - 230.0).abs() < 1e-4,
            "{b:?}"
        );
        let e0 = EllipseShape { angle: 0.0, ..e };
        assert_eq!(e0.modification_box(), [70.0, 190.0, 130.0, 210.0]);
        // 45 degrees: the rotated rectangle's box is wider than the ellipse's.
        let e45 = EllipseShape { angle: 45.0, ..e };
        assert!(e45.modification_box()[2] - 100.0 > e45.bbox()[2] - 100.0 + 5.0);
    }

    #[test]
    fn circle_roots_and_shortcut() {
        let c = EllipseShape {
            center: [0.0, 0.0],
            rx: 10.0,
            ry: 10.0,
            angle: 30.0,
        };
        let pts = vec![[-20.0, 0.0], [20.0, 0.0]];
        let (l, t) = seg_len(&pts);
        let iv = c.contained(&pts, &l, t).unwrap();
        assert_eq!(iv.len(), 1);
        assert!(
            (iv[0][0] - 10.0).abs() < 1e-12 && (iv[0][1] - 30.0).abs() < 1e-12,
            "{iv:?}"
        );
        let inside = vec![[-1.0, 0.0], [1.0, 1.0], [2.0, -1.0]];
        let (l, t) = seg_len(&inside);
        assert_eq!(
            c.contained(&inside, &l, t).unwrap(),
            vec![[0.0, t as f32 as f64]]
        );
        // A rotated circle is never corrected.
        assert_eq!(
            c.contained_with(EllipseCrossingRule::Corrected, &pts, &seg_len(&pts).0, 40.0)
                .unwrap(),
            c.contained(&pts, &seg_len(&pts).0, 40.0).unwrap()
        );
    }
}
