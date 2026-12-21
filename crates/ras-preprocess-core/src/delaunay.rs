//! Modification TINs: RAS Mapper's Delaunay factory with constraint edges, the
//! perimeter-constrained TIN of polygon modifications, and the edge-function TIN rasterizer
//! that Stage 4 uses for modification TINs.
//!
//! Ported from `ras-commander-fast-map` `src/export_tin.rs` (gpt-cmdr, MIT), which implements
//! RAS Mapper 7.0.1's factory and was checked point for point against RAS Mapper. The factory, `perimeter_tin`
//! and the rasterizer are unchanged apart from the raster type ([`RasterGrid`], whose pixel
//! geometry equals fast-map's `TileGrid`).
#![allow(dead_code)]

use crate::polygon_raster::RasterGrid;

/// A constraint segment: points A and B as (x, y, z, m).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Seg {
    pub a: [f64; 4],
    pub b: [f64; 4],
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TinError(pub &'static str);

const DEL: u8 = 64;
const NONE: i32 = -1;

#[derive(Clone, Copy, Debug)]
struct Tri {
    v: [i32; 3],
    n: [i32; 3],
    /// Bits 0-2: constraint edge 0-2; bits 3-5: perimeter edge 0-2; 64: deleted.
    f: u8,
}

#[inline]
fn cross(ax: f64, ay: f64, bx: f64, by: f64, cx: f64, cy: f64) -> f64 {
    (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
}

#[inline]
pub fn close_to(px: f64, py: f64, qx: f64, qy: f64, d: f64) -> bool {
    let a = (px - qx).abs();
    if a > d {
        return false;
    }
    let b = (py - qy).abs();
    if b > d {
        return false;
    }
    (a * a + b * b).sqrt() <= d
}

#[inline]
fn dist(ax: f64, ay: f64, bx: f64, by: f64) -> f64 {
    let (dx, dy) = (ax - bx, ay - by);
    (dx * dx + dy * dy).sqrt()
}

/// Delaunay TIN factory with constraint edges.
struct Factory {
    tol: f64,
    x: Vec<f64>,
    y: Vec<f64>,
    z: Vec<f64>,
    m: Vec<f64>,
    t: Vec<Tri>,
    /// Deleted-triangle stack (slots reused last in, first out).
    ds: Vec<i32>,
    /// Start of the point-location walk; persists across calls.
    wt: i32,
    crossings: u64,
    /// D-7: the flag lookup rule. `None` (Stage 4 modification TINs): an edge the triangle does
    /// not hold is not flagged, the qualified pre-R2 behaviour (see [`crate::tin_rules`]).
    /// `Some(rule)` (Stage 2 containment, [`DevTin`]): the process-wide rule.
    spokes: Option<crate::tin_rules::SplitSpokeRule>,
}

impl Factory {
    fn new(tol: f64) -> Self {
        Factory {
            tol,
            x: Vec::new(),
            y: Vec::new(),
            z: Vec::new(),
            m: Vec::new(),
            t: Vec::new(),
            ds: Vec::new(),
            wt: 0,
            crossings: 0,
            spokes: None,
        }
    }

    fn add_point(&mut self, x: f64, y: f64, z: f64, m: f64) -> i32 {
        self.x.push(x);
        self.y.push(y);
        self.z.push(z);
        self.m.push(m);
        (self.x.len() - 1) as i32
    }

    fn add_tri(&mut self, v: [i32; 3], n: [i32; 3]) -> i32 {
        let tri = Tri { v, n, f: 0 };
        if let Some(slot) = self.ds.pop() {
            self.t[slot as usize] = tri;
            slot
        } else {
            self.t.push(tri);
            (self.t.len() - 1) as i32
        }
    }

    #[inline]
    fn tri(&self, t: i32) -> Tri {
        self.t[t as usize]
    }

    #[inline]
    fn mark(&mut self, t: i32) {
        self.t[t as usize].f |= DEL;
    }

    #[inline]
    fn deleted(&self, t: i32) -> bool {
        self.t[t as usize].f & DEL != 0
    }

    fn is_super(&self, t: i32) -> bool {
        self.tri(t).v.iter().any(|&p| p < 8)
    }

    #[inline]
    fn xy(&self, p: i32) -> (f64, f64) {
        (self.x[p as usize], self.y[p as usize])
    }

    /// Walk from the last found triangle towards (`x`, `y`).
    fn find(&mut self, x: f64, y: f64) -> i32 {
        let n = self.t.len() as i64;
        let mut t = self.wt.max(0);
        if t as i64 > n - 1 {
            t = 0;
        }
        let (mut num, mut prev) = (0_i64, NONE);
        loop {
            let tr = self.tri(t);
            let (p0, p1, p2) = (self.xy(tr.v[0]), self.xy(tr.v[1]), self.xy(tr.v[2]));
            let c = [
                cross(p0.0, p0.1, p1.0, p1.1, x, y),
                cross(p1.0, p1.1, p2.0, p2.1, x, y),
                cross(p2.0, p2.1, p0.0, p0.1, x, y),
            ];
            let k = if c[0] < c[1] {
                if c[0] < c[2] { 0 } else { 2 }
            } else if c[1] < c[2] {
                1
            } else {
                2
            };
            if c[k] >= 0.0 {
                self.wt = t;
                return t;
            }
            let nx = tr.n[k];
            if prev == nx {
                if self.spokes.is_some() {
                    return t.min(prev);
                }
                self.wt = t;
                return t;
            }
            prev = t;
            t = nx;
            num += 1;
            if t == NONE || num == n {
                if self.spokes.is_none() {
                    self.wt = t;
                }
                return NONE;
            }
        }
    }

    fn closest(&self, x: f64, y: f64, v: [i32; 3]) -> i32 {
        let d = v.map(|p| {
            let (px, py) = self.xy(p);
            dist(x, y, px, py)
        });
        if d[0] < d[1] {
            if d[0] < d[2] { v[0] } else { v[2] }
        } else if d[1] < d[2] {
            v[1]
        } else {
            v[2]
        }
    }

    /// Containing triangle and the vertex within `tol`, if any.
    fn find_tp(&mut self, x: f64, y: f64) -> (i32, i32) {
        let t = self.find(x, y);
        if t == NONE {
            return (NONE, NONE);
        }
        let v = self.tri(t).v;
        let tol = self.tol;
        if v.iter().any(|&p| {
            let (px, py) = self.xy(p);
            close_to(x, y, px, py, tol)
        }) {
            return (t, self.closest(x, y, v));
        }
        (t, NONE)
    }

    fn find_nearest(&mut self, x: f64, y: f64) -> (i32, i32) {
        let t = self.find(x, y);
        if t == NONE {
            return (NONE, NONE);
        }
        (t, self.closest(x, y, self.tri(t).v))
    }

    fn update_zm(&mut self, p: i32, z: f64, m: f64) {
        if !z.is_nan() {
            self.z[p as usize] = z;
        }
        if !m.is_nan() {
            self.m[p as usize] = m;
        }
    }

    /// Whether (`x`, `y`) lies in the circumcircle of live triangle `at`.
    fn in_hole(&self, at: i32, x: f64, y: f64) -> Result<bool, TinError> {
        if at == NONE || self.deleted(at) {
            return Ok(false);
        }
        let tr = self.tri(at);
        let p = tr.v.map(|v| self.xy(v));
        let ((ax, ay), (bx, by), (cx, cy)) = (p[0], p[1], p[2]);
        let (n1, n2) = (bx - ax, by - ay);
        let n3 = n1 * n1 + n2 * n2;
        let (n4, n5) = (cx - ax, cy - ay);
        let n6 = n4 * n4 + n5 * n5;
        let n7 = 2.0 * (n1 * n5 - n2 * n4);
        if n7 == 0.0 {
            return Err(TinError("colinear triangle"));
        }
        let ccx = ax + (n5 * n3 - n2 * n6) / n7;
        let ccy = ay + (n1 * n6 - n4 * n3) / n7;
        let r = dist(ax, ay, ccx, ccy);
        if !close_to(x, y, ccx, ccy, r) {
            return Ok(false);
        }
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            let ((ux, uy), (vx, vy)) = (p[i], p[j]);
            if ux == vx && vx == x && ((y > uy && y > vy) || (y < uy && y < vy)) {
                return Ok(false);
            }
        }
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            let ((ux, uy), (vx, vy)) = (p[i], p[j]);
            if uy == vy && vy == y && ((x > ux && x > vx) || (x < ux && x < vx)) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Refill the cavity of the deleted stack around point `p`; returns the
    /// boundary edges `[a, b, outside neighbour, new triangle]`.
    fn fill_hole(&mut self, p: i32) -> Vec<[i32; 4]> {
        let mut edges: Vec<[i32; 4]> = Vec::new();
        for &item in self.ds.iter().rev() {
            let tr = self.t[item as usize];
            for e in 0..3 {
                let a = tr.n[e];
                if a == NONE || !self.deleted(a) {
                    edges.push([tr.v[e], tr.v[(e + 1) % 3], a, NONE]);
                }
            }
        }
        // point -> (triangle whose edge starts there, triangle whose edge ends there)
        let mut links: Vec<(i32, i32, i32)> = Vec::with_capacity(edges.len());
        fn link(links: &mut Vec<(i32, i32, i32)>, p: i32) -> &mut (i32, i32, i32) {
            let i = match links.iter().position(|l| l.0 == p) {
                Some(i) => i,
                None => {
                    links.push((p, 0, 0));
                    links.len() - 1
                }
            };
            &mut links[i]
        }
        let (mut fl2, mut fl3) = (false, false);
        for e in edges.iter_mut() {
            let nt = self.add_tri([e[0], e[1], p], [e[2], NONE, NONE]);
            e[3] = nt;
            link(&mut links, e[0]).1 = nt;
            link(&mut links, e[1]).2 = nt;
            if e[2] >= 0 {
                let o = &mut self.t[e[2] as usize];
                for k in 0..3 {
                    if o.v[k] == e[1] {
                        o.n[k] = nt;
                        fl2 = o.f & (1 << k) != 0;
                        fl3 = o.f & (8 << k) != 0;
                        break;
                    }
                }
                if fl2 || fl3 {
                    set_edge(&mut self.t[nt as usize], 0, fl3);
                }
            }
        }
        for e in &edges {
            let right = link(&mut links, e[1]).1;
            let left = link(&mut links, e[0]).2;
            let tr = &mut self.t[e[3] as usize];
            tr.n[1] = right;
            tr.n[2] = left;
        }
        edges
    }

    /// Flag edge `pa`–`pb` of triangle `t` and its twin in the neighbour. Native's lookup
    /// answers edge 2 when neither edge 0 nor edge 1 matches (D-7, [`crate::tin_rules`]): that
    /// edge is then flagged on both sides instead.
    fn set_edge_type(&mut self, t: i32, pa: i32, pb: i32, perim: bool) {
        let is = |v: &[i32; 3], k: usize, pa: i32, pb: i32| {
            let (a, b) = (v[k], v[(k + 1) % 3]);
            (a == pa && b == pb) || (a == pb && b == pa)
        };
        let tr = &mut self.t[t as usize];
        let mut nb = 0;
        let (mut qa, mut qb) = (pa, pb);
        let k = match self.spokes {
            Some(rule) => crate::tin_rules::edge_lookup(&tr.v, pa, pb, rule),
            None => (0..3).find(|&k| is(&tr.v, k, pa, pb)),
        };
        if let Some(k) = k {
            set_edge(tr, k, perim);
            nb = tr.n[k];
            (qa, qb) = (tr.v[k], tr.v[(k + 1) % 3]);
        }
        if nb != NONE {
            let tr = &mut self.t[nb as usize];
            if let Some(k) = (0..3).find(|&k| is(&tr.v, k, qa, qb)) {
                set_edge(tr, k, perim);
            }
        }
    }

    fn insert(&mut self, x: f64, y: f64, z: f64, m: f64) -> Result<(), TinError> {
        let (t, p) = self.find_tp(x, y);
        if t == NONE {
            return Err(TinError("point outside the TIN"));
        }
        if p >= 0 {
            self.update_zm(p, z, m);
            return Ok(());
        }
        let p = self.add_point(x, y, z, m);
        let mut stack = vec![t];
        while let Some(t) = stack.pop() {
            self.ds.push(t);
            self.mark(t);
            for a in self.tri(t).n {
                if self.in_hole(a, x, y)? {
                    stack.push(a);
                }
            }
        }
        self.fill_hole(p);
        Ok(())
    }

    /// Rotate around vertex `p` of `t` to the triangle whose opposite edge
    /// faces (`bx`, `by`); returns it, that edge and a copy of it.
    fn wedge(&self, mut t: i32, p: i32, bx: f64, by: f64) -> Result<(i32, usize, Tri), TinError> {
        let (px, py) = self.xy(p);
        for _ in 0..100_000 {
            if t < 0 {
                return Err(TinError("wedge walk left the TIN"));
            }
            let tr = self.tri(t);
            let (e, n1, n2) = if p == tr.v[0] {
                (1, tr.n[0], tr.n[2])
            } else if p == tr.v[1] {
                (2, tr.n[1], tr.n[0])
            } else {
                (0, tr.n[2], tr.n[1])
            };
            let (ea, eb) = (self.xy(tr.v[e]), self.xy(tr.v[(e + 1) % 3]));
            if cross(px, py, ea.0, ea.1, bx, by) < 0.0 {
                t = n1;
                continue;
            }
            let c = cross(px, py, eb.0, eb.1, bx, by);
            // Not strictly left of p->eb (NaN included).
            if c <= 0.0 || c.is_nan() {
                return Ok((t, e, tr));
            }
            t = n2;
        }
        Err(TinError("wedge walk did not end"))
    }

    /// Make segment A->B a constraint edge, splitting crossed edges.
    fn enforce(&mut self, seg: &Seg, off: (f64, f64)) -> Result<(), TinError> {
        self.enforce_edge(seg, off, false)
    }

    /// `enforce` with the edges marked as perimeter (`perim`) or breakline.
    fn enforce_edge(&mut self, seg: &Seg, off: (f64, f64), perim: bool) -> Result<(), TinError> {
        let (mut ax, mut ay) = (seg.a[0] + off.0, seg.a[1] + off.1);
        let (bx, by) = (seg.b[0] + off.0, seg.b[1] + off.1);
        let (t, p) = self.find_nearest(bx, by);
        if t == NONE {
            return Err(TinError("constraint end outside the TIN"));
        }
        let (bx, by, bz, bm) = (
            self.x[p as usize],
            self.y[p as usize],
            self.z[p as usize],
            self.m[p as usize],
        );
        let mut t3 = 0.0;
        for _ in 0..10_000 {
            let (t2, p2) = self.find_nearest(ax, ay);
            if t2 == NONE {
                return Err(TinError("constraint start outside the TIN"));
            }
            ax = self.x[p2 as usize];
            ay = self.y[p2 as usize];
            let (az, am) = (self.z[p2 as usize], self.m[p2 as usize]);
            let (t2, e, tr) = self.wedge(t2, p2, bx, by)?;
            if tr.v.contains(&p) {
                self.set_edge_type(t2, p2, p, perim);
                return Ok(());
            }
            self.crossings += 1;
            let (ea, eb) = (tr.v[e], tr.v[(e + 1) % 3]);
            let ((sax, say), (sbx, sby)) = (self.xy(ea), self.xy(eb));
            if !(ax.max(bx) + 0.0 < sax.min(sbx)
                || ax.min(bx) - 0.0 > sax.max(sbx)
                || ay.max(by) + 0.0 < say.min(sby)
                || ay.min(by) - 0.0 > say.max(sby))
            {
                let (n1, n2, n3, n4) = (bx - ax, by - ay, sbx - sax, sby - say);
                let n5 = n4 * n1 - n3 * n2;
                if n5 != 0.0 {
                    let (n6, n7) = (ay - say, ax - sax);
                    t3 = (n3 * n6 - n4 * n7) / n5;
                }
            }
            let px = ax + t3 * (bx - ax);
            let py = ay + t3 * (by - ay);
            let pz = if !az.is_nan() && !bz.is_nan() {
                az + t3 * (bz - az)
            } else {
                f64::NAN
            };
            let pm = if !am.is_nan() && !bm.is_nan() {
                am + t3 * (bm - am)
            } else {
                f64::NAN
            };
            let tol = self.tol;
            let snap = if close_to(px, py, sax, say, tol) {
                Some(ea)
            } else if close_to(px, py, sbx, sby, tol) {
                Some(eb)
            } else {
                None
            };
            if let Some(q) = snap {
                self.set_edge_type(t2, p2, q, perim);
                self.update_zm(q, pz, pm);
                (ax, ay) = self.xy(q);
                continue;
            }
            let cnt = self.add_point(px, py, pz, pm);
            let n6t = tr.n[e];
            if n6t < 0 {
                return Err(TinError("constraint crosses the TIN hull"));
            }
            let fl = tr.f & (1 << e) != 0;
            let fl2 = tr.f & (8 << e) != 0;
            self.ds.push(t2);
            self.ds.push(n6t);
            self.mark(t2);
            self.mark(n6t);
            let edges = self.fill_hole(cnt);
            if fl || fl2 {
                for it in &edges {
                    self.set_edge_type(it[3], cnt, ea, fl2);
                    self.set_edge_type(it[3], cnt, eb, fl2);
                }
            }
            let t5 = (self.t.len() - 1) as i32;
            self.set_edge_type(t5, p2, cnt, perim);
            ax = px;
            ay = py;
        }
        Err(TinError("constraint enforcement did not end"))
    }

    /// Delete the fan around `pt` from `t0`: one way until a breakline, the
    /// hull, the start or a super triangle, then the other way from there.
    fn rotate_delete_pt(&mut self, t0: i32, pt: i32) -> Result<(), TinError> {
        let mut cur = t0;
        self.mark(cur);
        let limit = self.t.len() + 1;
        let mut steps = 0;
        let mut bl;
        loop {
            let tr = self.tri(cur);
            let nx;
            if tr.v[0] == pt {
                bl = tr.f & 9 != 0;
                nx = tr.n[0];
            } else if tr.v[1] == pt {
                bl = tr.f & 18 != 0;
                nx = tr.n[1];
            } else if tr.v[2] == pt {
                bl = tr.f & 36 != 0;
                nx = tr.n[2];
            } else {
                bl = false;
                nx = NONE;
            }
            if bl || nx == NONE || nx == t0 || self.is_super(nx) {
                break;
            }
            cur = nx;
            self.mark(cur);
            steps += 1;
            if steps > limit {
                return Err(TinError("fan deletion did not end"));
            }
        }
        loop {
            let tr = self.tri(cur);
            let nx;
            if tr.v[0] == pt {
                bl = tr.f & 36 != 0;
                nx = tr.n[2];
            } else if tr.v[1] == pt {
                bl = tr.f & 9 != 0;
                nx = tr.n[0];
            } else if tr.v[2] == pt {
                bl = tr.f & 18 != 0;
                nx = tr.n[1];
            } else {
                nx = NONE;
            }
            if !bl && nx != NONE && nx != t0 && !self.is_super(nx) {
                cur = nx;
                self.mark(cur);
                steps += 1;
                if steps > 2 * limit {
                    return Err(TinError("fan deletion did not end"));
                }
                continue;
            }
            return Ok(());
        }
    }

    fn rotate_delete(&mut self, t0: i32) -> Result<(), TinError> {
        for p in self.tri(t0).v {
            self.rotate_delete_pt(t0, p)?;
        }
        Ok(())
    }

    /// Delete the triangles on the right of A->B (the block interior).
    fn delete_right_of(&mut self, seg: &Seg, off: (f64, f64)) -> Result<(), TinError> {
        let (ax, ay) = (seg.a[0] + off.0, seg.a[1] + off.1);
        let (bx, by) = (seg.b[0] + off.0, seg.b[1] + off.1);
        let (mut t, mut p) = self.find_tp(ax, ay);
        if t == NONE {
            return Err(TinError("deletion start outside the TIN"));
        }
        if p == NONE {
            p = self.tri(t).v[1];
        }
        let mut seen: Vec<i32> = Vec::new();
        loop {
            let (t2, e, tr) = self.wedge(t, p, bx, by)?;
            t = t2;
            if seen.contains(&t) {
                return Ok(());
            }
            seen.push(t);
            let (ea, eb) = (tr.v[e], tr.v[(e + 1) % 3]);
            let d3 = seg_dist(ax, ay, bx, by, self.xy(ea));
            let d4 = seg_dist(ax, ay, bx, by, self.xy(eb));
            if d3 < d4 {
                p = ea;
                let n5 = tr.n[(e + 2) % 3];
                if n5 < 0 {
                    return Err(TinError("deletion crosses the TIN hull"));
                }
                self.mark(n5);
                self.rotate_delete(n5)?;
            } else {
                p = eb;
                self.mark(t);
                self.rotate_delete(t)?;
            }
            let (px, py) = self.xy(p);
            if close_to(px, py, bx, by, self.tol) {
                return Ok(());
            }
        }
    }
}

fn set_edge(tr: &mut Tri, e: usize, perim: bool) {
    tr.f |= if perim { 8 << e } else { 1 << e };
}

/// Distance from `p` to segment A-B.
fn seg_dist(ax: f64, ay: f64, bx: f64, by: f64, (px, py): (f64, f64)) -> f64 {
    let l = dist(ax, ay, bx, by);
    if l == 0.0 {
        return dist(ax, ay, px, py);
    }
    let (n1, n2) = (px - ax, py - ay);
    let n3 = ((bx - ax) * n1 + (by - ay) * n2) / l;
    if n3 < 0.0 {
        return dist(ax, ay, px, py);
    }
    if n3 > l {
        return dist(bx, by, px, py);
    }
    let n4 = dist(ax, ay, px, py);
    let n5 = n4 * n4 - n3 * n3;
    if n5 > 0.0 { n5.sqrt() } else { 0.0 }
}

/// A clean TIN: points (x, y, z) and live triangles in slot order.
#[derive(Debug, Clone)]
pub struct CleanTin {
    pub points: Vec<[f64; 3]>,
    pub triangles: Vec<[i32; 3]>,
    pub crossings: u64,
}

fn bbox(segs: &[Seg]) -> (f64, f64, f64, f64) {
    let mut e = (
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
    );
    for s in segs {
        for p in [&s.a, &s.b] {
            e = (e.0.max(p[0]), e.1.min(p[0]), e.2.max(p[1]), e.3.min(p[1]));
        }
    }
    e
}

fn widen(e: (f64, f64, f64, f64), w: f64, h: f64) -> (f64, f64, f64, f64) {
    let (mut mx_x, mut mn_x, mut mx_y, mut mn_y) = e;
    if w > 0.0 && (mx_x - mn_x) < w {
        let c = (mx_x + mn_x) * 0.5;
        (mx_x, mn_x) = (c + w / 2.0, c - w / 2.0);
    }
    if h > 0.0 && (mx_y - mn_y) < h {
        let c = (mx_y + mn_y) * 0.5;
        (mx_y, mn_y) = (c + h / 2.0, c - h / 2.0);
    }
    (mx_x, mn_x, mx_y, mn_y)
}

/// An empty TIN over the extent (`max x, min x, max y, min y`): the
/// octagonal super polygon in coordinates offset by the lower-left corner.
fn octagon(tol: f64, mx_x: f64, mn_x: f64, mx_y: f64, mn_y: f64) -> (Factory, (f64, f64)) {
    let off = (-mn_x, -mn_y);
    let (ex1, ex0, ey1, ey0) = (mx_x + off.0, mn_x + off.0, mx_y + off.1, mn_y + off.1);
    let num = (ex1 - ex0).max(ey1 - ey0) * 0.05;
    let (midx, midy) = ((ex0 + ex1) * 0.5, (ey1 + ey0) * 0.5);
    let mut f = Factory::new(tol);
    for (x, y) in [
        (midx + 0.0, ey1 + num * 2.0),
        (ex1 + num, ey1 + num),
        (ex1 + num * 2.0, midy + 0.0),
        (ex1 + num, ey0 + (0.0 - num)),
        (midx + 0.0, ey0 + (0.0 - num) * 2.0),
        (ex0 + (0.0 - num), ey0 + (0.0 - num)),
        (ex0 + (0.0 - num) * 2.0, midy + 0.0),
        (ex0 + (0.0 - num), ey1 + num),
    ] {
        f.add_point(x, y, f64::NAN, f64::NAN);
    }
    let start: [([i32; 3], [i32; 3]); 6] = if (mx_x - mn_x) > (mx_y - mn_y) {
        [
            ([0, 7, 6], [-1, -1, 4]),
            ([6, 5, 4], [-1, -1, 4]),
            ([4, 3, 2], [-1, -1, 5]),
            ([2, 1, 0], [-1, -1, 5]),
            ([0, 6, 4], [0, 1, 5]),
            ([0, 4, 2], [4, 2, 3]),
        ]
    } else {
        [
            ([0, 7, 6], [-1, -1, 4]),
            ([6, 5, 4], [-1, -1, 5]),
            ([4, 3, 2], [-1, -1, 5]),
            ([2, 1, 0], [-1, -1, 4]),
            ([0, 6, 2], [0, 5, 3]),
            ([6, 4, 2], [1, 2, 4]),
        ]
    };
    for (v, n) in start {
        f.add_tri(v, n);
    }
    (f, off)
}

/// Triangulate `segs` (non-empty), enforce them, delete and clean.
/// RAS Mapper's perimeter-constrained TIN (polygon modifications): extent of
/// the perimeter and mass points (at least 10 x `tol` and 1:8), widened to
/// three times the perimeter's extent; perimeter points, then mass points;
/// perimeter edges enforced (a failing edge stops the enforcement, as RAS
/// Mapper swallows the error); triangles touching the super polygon deleted
/// and the deletion flooded across every non-perimeter edge.
pub fn perimeter_tin(
    perim: &[[f64; 3]],
    mass: &[[f64; 3]],
    tol: f64,
) -> Result<CleanTin, TinError> {
    let ext = |pts: &mut dyn Iterator<Item = &[f64; 3]>| {
        let mut e = (
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
        );
        for p in pts {
            e = (e.0.max(p[0]), e.1.min(p[0]), e.2.max(p[1]), e.3.min(p[1]));
        }
        e
    };
    let pe = ext(&mut perim.iter());
    let all = ext(&mut perim.iter().chain(mass.iter()));
    let mut e = widen(all, tol * 10.0, tol * 10.0);
    let (dx, dy) = (e.0 - e.1, e.2 - e.3);
    if dx > dy {
        let nn = dx * 0.125;
        if dy < nn {
            e = widen(e, 0.0, nn);
        }
    } else {
        let nn = dy * 0.125;
        if dx < nn {
            e = widen(e, nn, 0.0);
        }
    }
    let (cx, cy) = ((pe.0 + pe.1) * 0.5, (pe.2 + pe.3) * 0.5);
    let (hx, hy) = ((pe.0 - pe.1) * 3.0, (pe.2 - pe.3) * 3.0);
    let mbr = (cx + hx * 0.5, cx - hx * 0.5, cy + hy * 0.5, cy - hy * 0.5);
    let (mx_x, mn_x, mx_y, mn_y) = (
        e.0.max(mbr.0),
        e.1.min(mbr.1),
        e.2.max(mbr.2),
        e.3.min(mbr.3),
    );
    let (mut f, off) = octagon(tol, mx_x, mn_x, mx_y, mn_y);
    for p in perim.iter().chain(mass.iter()) {
        f.insert(p[0] + off.0, p[1] + off.1, p[2] + 0.0, f64::NAN)?;
    }
    for w in perim.windows(2) {
        let seg = Seg {
            a: [w[0][0], w[0][1], w[0][2], f64::NAN],
            b: [w[1][0], w[1][1], w[1][2], f64::NAN],
        };
        if f.enforce_edge(&seg, off, true).is_err() {
            break;
        }
    }
    let mut stack = Vec::new();
    for i in 0..f.t.len() {
        if f.t[i].v.iter().any(|&p| p < 8) {
            f.t[i].f |= DEL;
            stack.push(i as i32);
        }
    }
    if perim.len() > 3 {
        while let Some(t) = stack.pop() {
            f.t[t as usize].f |= DEL;
            let tr = f.t[t as usize];
            for k in 0..3 {
                let a = tr.n[k];
                if a != NONE && f.t[a as usize].f & DEL == 0 && tr.f & (8 << k) == 0 {
                    stack.push(a);
                }
            }
        }
    }
    let points = (0..f.x.len())
        .map(|i| [f.x[i] + mn_x, f.y[i] + mn_y, f.z[i] + 0.0])
        .collect();
    let triangles = f.t.iter().filter(|t| t.f & DEL == 0).map(|t| t.v).collect();
    Ok(CleanTin {
        points,
        triangles,
        crossings: f.crossings,
    })
}

/// Rasterize `tin` over tile `ras` into `buf` (256 x 256, NaN = not
/// written); returns the number of writes.

/// Rasterize `tin` over `ras` into `buf` (row-major over the grid, NaN = not written): the
/// export / Stage 4 rasterizer. Edge functions stepped by repeated binary64 addition, inclusive
/// `>= 0` test (clockwise triangles therefore draw nothing), `z = ((w0 z0 + w1 z1) + w2 z2) / S`
/// rounded to binary32, later triangles overwriting earlier ones. Returns the number of writes.
pub fn rasterize(tin: &CleanTin, ras: &RasterGrid, buf: &mut [f32]) -> u64 {
    rasterize_triangles(tin, tin.triangles.iter(), ras, buf)
}

/// [`rasterize`] over a subset of the triangles, in the given (ascending) order.
pub fn rasterize_subset(tin: &CleanTin, ids: &[u32], ras: &RasterGrid, buf: &mut [f32]) -> u64 {
    rasterize_triangles(
        tin,
        ids.iter().map(|&t| &tin.triangles[t as usize]),
        ras,
        buf,
    )
}

fn rasterize_triangles<'a>(
    tin: &CleanTin,
    tris: impl Iterator<Item = &'a [i32; 3]>,
    ras: &RasterGrid,
    buf: &mut [f32],
) -> u64 {
    let (rows, cols) = (ras.rows as i64, ras.cols as i64);
    let cs = ras.cell_size;
    let col = |x: f64| ((x - ras.min_x) / cs).floor() as i64;
    let row = |y: f64| ((ras.max_y - y) / cs).floor() as i64;
    let ccx = |c: i64| ras.min_x + cs * (c as f64 + 0.5);
    let ccy = |r: i64| ras.max_y - cs * (r as f64 + 0.5);
    let mut writes = 0;
    for tri in tris {
        let [p0, p1, p2] = tri.map(|i| tin.points[i as usize]);
        let ([x0, y0, z0], [x1, y1, z1], [x2, y2, z2]) = (p0, p1, p2);
        if (y0 == y1 && y1 == y2) || (x0 == x1 && x1 == x2) {
            continue;
        }
        let mnx = x0.min(x1).min(x2);
        let mxx = x0.max(x1).max(x2);
        let mny = y0.min(y1).min(y2);
        let mxy = y0.max(y1).max(y2);
        if mnx > ras.max_x || mxx < ras.min_x || mny > ras.max_y || mxy < ras.min_y {
            continue;
        }
        let c0 = if mnx < ras.min_x { 0 } else { col(mnx) };
        let rb = if mny < ras.min_y { rows - 1 } else { row(mny) };
        let c1 = if mxx > ras.max_x { cols - 1 } else { col(mxx) };
        let rt = if mxy > ras.max_y { 0 } else { row(mxy) };
        let (vx, vy) = (ccx(c0), ccy(rb));
        let (q0x, q0y) = (x0 - vx, y0 - vy);
        let (q1x, q1y) = (x1 - vx, y1 - vy);
        let (q2x, q2y) = (x2 - vx, y2 - vy);
        let (a_dx, a_dy) = (q1y - q2y, q2x - q1x);
        let mut a_s = (a_dx * 0.0 + a_dy * 0.0) + (q1x * q2y - q1y * q2x);
        let (b_dx, b_dy) = (q2y - q0y, q0x - q2x);
        let mut b_s = (b_dx * 0.0 + b_dy * 0.0) + (q2x * q0y - q2y * q0x);
        let (c_dx, c_dy) = (q0y - q1y, q1x - q0x);
        let mut c_s = (c_dx * 0.0 + c_dy * 0.0) + (q0x * q1y - q0y * q1x);
        let (sx0, sx1, sx2) = (a_dx * cs, b_dx * cs, c_dx * cs);
        let (sy0, sy1, sy2) = (a_dy * cs, b_dy * cs, c_dy * cs);
        let s = a_s + b_s + c_s;
        let mut i = rb;
        while i >= rt {
            let (mut w0, mut w1, mut w2) = (a_s, b_s, c_s);
            for j in c0..=c1 {
                if w0 >= 0.0 && w1 >= 0.0 && w2 >= 0.0 {
                    let z = ((w0 * z0 + w1 * z1) + w2 * z2) / s;
                    if (0..rows).contains(&i) && (0..cols).contains(&j) && !z.is_nan() {
                        buf[(i * cols + j) as usize] = z as f32;
                        writes += 1;
                    }
                }
                w0 += sx0;
                w1 += sx1;
                w2 += sx2;
            }
            a_s += sy0;
            b_s += sy1;
            c_s += sy2;
            i -= 1;
        }
    }
    writes
}

/// The containment TIN of a polygon: the polygon's single
/// converted ring triangulated by the same factory, every ring segment (the implicit closing
/// segment included) enforced as a perimeter edge, triangles flooded from the super polygon
/// across non-perimeter edges deleted (the single-part deletion), and the deleted triangles
/// kept for the point-location walk.
#[derive(Debug, Clone, PartialEq)]
pub struct DevTin {
    x: Vec<f64>,
    y: Vec<f64>,
    v: Vec<[i32; 3]>,
    n: Vec<[i32; 3]>,
    deleted: Vec<bool>,
    /// Perimeter flags per triangle edge (bit k: edge k), kept for diagnostics.
    perim: Vec<u8>,
    /// Extent of the clean TIN (its live triangles' vertices): `min x, max x, min y, max y`.
    extent: [f64; 4],
    /// Extent of the whole TIN (super polygon included), in original coordinates.
    tin_extent: [f64; 4],
}

/// The result of one point-location walk.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Located {
    /// Triangle the walk returned (`-1` off the mesh or after too many steps).
    pub triangle: i32,
    /// Whether the walk ended on a two-cycle (the returned triangle may not contain the point).
    pub two_cycle: bool,
}

impl DevTin {
    /// Build the containment TIN of `ring` (implicitly closed: the last point connects back to
    /// point 0). Errors where native's untrapped enforcement would throw.
    pub fn new(ring: &[[f64; 2]]) -> Result<Self, TinError> {
        if ring.len() < 3 {
            return Err(TinError("containment ring has fewer than 3 points"));
        }
        let (mut mn_x, mut mx_x, mut mn_y, mut mx_y) =
            (ring[0][0], ring[0][0], ring[0][1], ring[0][1]);
        for p in ring {
            mn_x = mn_x.min(p[0]);
            mx_x = mx_x.max(p[0]);
            mn_y = mn_y.min(p[1]);
            mx_y = mx_y.max(p[1]);
        }
        // Signed trapezoid area of the implicitly closed ring (matches native binary64 rounding).
        let mut area = 0.0f64;
        for i in 0..ring.len() {
            let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
            area += (b[0] - a[0]) * (a[1] + b[1]);
        }
        let tol = (area * 0.5).abs().sqrt() / 1e6;
        let mut e = widen((mx_x, mn_x, mx_y, mn_y), tol * 10.0, tol * 10.0);
        let (dx, dy) = (e.0 - e.1, e.2 - e.3);
        if dx > dy {
            let nn = dx * 0.125;
            if dy < nn {
                e = widen(e, 0.0, nn);
            }
        } else {
            let nn = dy * 0.125;
            if dx < nn {
                e = widen(e, nn, 0.0);
            }
        }
        let (mut f, off) = octagon(tol, e.0, e.1, e.2, e.3);
        f.spokes = Some(crate::tin_rules::split_spoke_rule());
        for p in ring {
            f.insert(p[0] + off.0, p[1] + off.1, f64::NAN, f64::NAN)?;
        }
        let k = ring.len();
        for i in 0..k {
            let (a, b) = (ring[i], ring[(i + 1) % k]);
            let seg = Seg {
                a: [a[0], a[1], f64::NAN, f64::NAN],
                b: [b[0], b[1], f64::NAN, f64::NAN],
            };
            f.enforce_edge(&seg, off, true)?;
        }
        let mut stack = Vec::new();
        for i in 0..f.t.len() {
            if f.t[i].v.iter().any(|&p| p < 8) {
                f.t[i].f |= DEL;
                stack.push(i as i32);
            }
        }
        if k > 3 {
            while let Some(t) = stack.pop() {
                f.t[t as usize].f |= DEL;
                let tr = f.t[t as usize];
                for e in 0..3 {
                    let a = tr.n[e];
                    if a != NONE && f.t[a as usize].f & DEL == 0 && tr.f & (8 << e) == 0 {
                        stack.push(a);
                    }
                }
            }
        }
        // Native restores triangulation vertices to world coordinates before sampling.
        let x: Vec<f64> = f.x.iter().map(|&v| v - off.0).collect();
        let y: Vec<f64> = f.y.iter().map(|&v| v - off.1).collect();
        let mut extent = [
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ];
        for t in f.t.iter().filter(|t| t.f & DEL == 0) {
            for &p in &t.v {
                let (px, py) = (x[p as usize], y[p as usize]);
                extent = [
                    extent[0].min(px),
                    extent[1].max(px),
                    extent[2].min(py),
                    extent[3].max(py),
                ];
            }
        }
        let mut tin_extent = [
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ];
        for t in &f.t {
            for &p in &t.v {
                let (px, py) = (x[p as usize], y[p as usize]);
                tin_extent = [
                    tin_extent[0].min(px),
                    tin_extent[1].max(px),
                    tin_extent[2].min(py),
                    tin_extent[3].max(py),
                ];
            }
        }
        Ok(DevTin {
            tin_extent,
            v: f.t.iter().map(|t| t.v).collect(),
            n: f.t.iter().map(|t| t.n).collect(),
            deleted: f.t.iter().map(|t| t.f & DEL != 0).collect(),
            perim: f.t.iter().map(|t| ((t.f >> 3) & 7) as u8).collect(),
            x,
            y,
            extent,
        })
    }

    /// Points of the TIN: the 8 super points, the ring, then the inserted crossings.
    pub fn point_count(&self) -> usize {
        self.x.len()
    }

    pub fn triangle_count(&self) -> usize {
        self.v.len()
    }

    /// The native remembered walk from `start` (reset to 0 when out of range) towards (`x`,
    /// `y`) in original coordinates: step across the edge of minimum cross product, stop when
    /// it is `>= 0`, return the smaller of the two triangle indices on a two-cycle.
    pub fn locate(&self, start: i32, x: f64, y: f64) -> Located {
        let n = self.v.len() as i64;
        let mut t = start.max(0);
        if t as i64 > n - 1 {
            t = 0;
        }
        let (mut num, mut prev) = (0_i64, NONE);
        loop {
            let v = self.v[t as usize];
            let p = v.map(|i| (self.x[i as usize], self.y[i as usize]));
            let c = [
                cross(p[0].0, p[0].1, p[1].0, p[1].1, x, y),
                cross(p[1].0, p[1].1, p[2].0, p[2].1, x, y),
                cross(p[2].0, p[2].1, p[0].0, p[0].1, x, y),
            ];
            let k = if c[0] < c[1] {
                if c[0] < c[2] { 0 } else { 2 }
            } else if c[1] < c[2] {
                1
            } else {
                2
            };
            if c[k] >= 0.0 {
                return Located {
                    triangle: t,
                    two_cycle: false,
                };
            }
            let nx = self.n[t as usize][k];
            if prev == nx {
                return Located {
                    triangle: t.min(prev),
                    two_cycle: true,
                };
            }
            prev = t;
            t = nx;
            num += 1;
            if t == NONE || num == n {
                return Located {
                    triangle: NONE,
                    two_cycle: false,
                };
            }
        }
    }

    /// Whether (`x`, `y`) lies in the clean TIN's extent (inclusive).
    pub fn in_extent(&self, x: f64, y: f64) -> bool {
        x >= self.extent[0] && x <= self.extent[1] && y >= self.extent[2] && y <= self.extent[3]
    }

    /// `Contains`: the half-open TIN extent check, then the walk from `*start` (updated to
    /// the triangle found on a successful location, as native's remembered start), then
    /// "triangle not deleted" (on a two-cycle, of the smaller of the two triangle indices).
    pub fn contains_from(&self, start: &mut i32, x: f64, y: f64) -> bool {
        // The extent test is the whole TIN's (super polygon included), not the clean TIN's:
        // points between the two still walk and move the remembered start. With the clean
        // extent, Bald Eagle g03 face 53034 (on the `Main Channel n` ring) differs (workstream S).
        let e = self.tin_extent;
        if !(x >= e[0] && x < e[1] && y > e[2] && y <= e[3]) {
            return false;
        }
        let l = self.locate(*start, x, y);
        // Native remembers the triangle only after a successful location: a
        // two-cycle exit or a walk off the mesh leaves the start unchanged.
        if l.triangle != NONE && !l.two_cycle {
            *start = l.triangle;
        }
        l.triangle != NONE && !self.deleted[l.triangle as usize]
    }

    /// Reuse a nearby triangle for independent points. Replay from triangle 0 near TIN
    /// edges and on failed walks, where the starting triangle can affect containment.
    pub(crate) fn contains_with_seed(&self, start: &mut i32, x: f64, y: f64) -> bool {
        let e = self.tin_extent;
        if !(x >= e[0] && x < e[1] && y > e[2] && y <= e[3]) {
            return false;
        }
        let found = self.locate(*start, x, y);
        if found.triangle < 0 || found.two_cycle {
            return self.contains_from(&mut 0, x, y);
        }
        *start = found.triangle;
        let p = self.v[found.triangle as usize].map(|i| (self.x[i as usize], self.y[i as usize]));
        for i in 0..3 {
            let ((ax, ay), (bx, by)) = (p[i], p[(i + 1) % 3]);
            let (dx, dy) = (bx - ax, by - ay);
            let (a, b) = (dx * (y - ay), dy * (x - ax));
            // Include roundoff in the cross product evaluated from either end of the edge.
            let edge_scale = dx.abs().max(dy.abs());
            if (a - b).abs() <= 16.0 * f64::EPSILON * (a.abs() + b.abs() + edge_scale * edge_scale)
            {
                return self.contains_from(&mut 0, x, y);
            }
        }
        !self.deleted[found.triangle as usize]
    }

    /// Whether triangle `t` is deleted.
    pub fn is_deleted(&self, t: i32) -> bool {
        t < 0 || self.deleted[t as usize]
    }

    /// Diagnostics: the shortest path of unflagged edges from the triangle holding (`x`, `y`)
    /// to a super triangle, as the crossed edges' end points in original coordinates. Empty
    /// when the point's triangle survives the deletion flood.
    pub fn flood_path(&self, x: f64, y: f64) -> Vec<([f64; 2], [f64; 2])> {
        let t0 = self.brute_locate(x, y);
        if t0 < 0 {
            return Vec::new();
        }
        let mut from = vec![(NONE, 0usize); self.v.len()];
        let mut seen = vec![false; self.v.len()];
        let mut q = std::collections::VecDeque::from([t0]);
        seen[t0 as usize] = true;
        let mut end = NONE;
        while let Some(t) = q.pop_front() {
            if self.v[t as usize].iter().any(|&p| p < 8) {
                end = t;
                break;
            }
            for e in 0..3 {
                let a = self.n[t as usize][e];
                if a != NONE && !seen[a as usize] && self.perim[t as usize] & (1 << e) == 0 {
                    seen[a as usize] = true;
                    from[a as usize] = (t, e);
                    q.push_back(a);
                }
            }
        }
        let mut path = Vec::new();
        while end != NONE && end != t0 {
            let (t, e) = from[end as usize];
            let v = self.v[t as usize];
            let (a, b) = (v[e] as usize, v[(e + 1) % 3] as usize);
            path.push(([self.x[a], self.y[a]], [self.x[b], self.y[b]]));
            end = t;
        }
        path.reverse();
        path
    }

    /// Diagnostics: every perimeter-flagged edge once, in original coordinates.
    pub fn flagged_edges(&self) -> Vec<([f64; 2], [f64; 2])> {
        let mut out = Vec::new();
        for (t, v) in self.v.iter().enumerate() {
            for e in 0..3 {
                let (a, b) = (v[e] as usize, v[(e + 1) % 3] as usize);
                let nb = self.n[t][e];
                if self.perim[t] & (1 << e) != 0
                    && (nb == NONE || (nb as usize) > t || self.perim[nb as usize] == 0)
                {
                    out.push(([self.x[a], self.y[a]], [self.x[b], self.y[b]]));
                }
            }
        }
        out
    }

    /// The triangle that truly contains the point, by exhaustive search (diagnostics only).
    pub fn brute_locate(&self, x: f64, y: f64) -> i32 {
        for (t, v) in self.v.iter().enumerate() {
            let p = v.map(|i| (self.x[i as usize], self.y[i as usize]));
            if cross(p[0].0, p[0].1, p[1].0, p[1].1, x, y) >= 0.0
                && cross(p[1].0, p[1].1, p[2].0, p[2].1, x, y) >= 0.0
                && cross(p[2].0, p[2].1, p[0].0, p[0].1, x, y) >= 0.0
            {
                return t as i32;
            }
        }
        NONE
    }
}

/// the native routine: every part's stored points (each keeping its own closing
/// point) concatenated in part order, with only the final point removed; the result closes
/// implicitly from its last point back to point 0.
pub fn convert_parts(parts: &[Vec<[f64; 2]>]) -> Vec<[f64; 2]> {
    let mut ring: Vec<[f64; 2]> = parts.iter().flatten().copied().collect();
    ring.pop();
    ring
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::landcover::RegionPolygon;

    fn sq(x0: f64, y0: f64, s: f64) -> Vec<[f64; 2]> {
        vec![
            [x0, y0],
            [x0, y0 + s],
            [x0 + s, y0 + s],
            [x0 + s, y0],
            [x0, y0],
        ]
    }

    #[test]
    fn conversion_keeps_part_closures_and_drops_only_the_final_point() {
        let ring = convert_parts(&[sq(0.0, 0.0, 1.0), sq(3.0, 0.0, 1.0)]);
        assert_eq!(ring.len(), 9);
        assert_eq!(ring[4], [0.0, 0.0]);
        assert_eq!(ring[5], [3.0, 0.0]);
        assert_eq!(ring[8], [4.0, 0.0]);
    }

    #[test]
    fn single_part_containment_matches_the_ring() {
        let p = RegionPolygon::native(&[sq(0.0, 0.0, 10.0)]);
        assert!(p.dev.is_some());
        assert!(p.contains(5.0, 5.0));
        assert!(p.contains(0.5, 9.5));
        assert!(!p.contains(11.0, 5.0));
        assert!(!p.contains(-0.5, 5.0));
    }

    #[test]
    fn a_hole_counts_as_inside() {
        let hole = vec![[4.0, 4.0], [6.0, 4.0], [6.0, 6.0], [4.0, 6.0], [4.0, 4.0]];
        let parts = vec![sq(0.0, 0.0, 10.0), hole];
        let p = RegionPolygon::native(&parts);
        assert!(
            p.contains(5.0, 5.0),
            "the hole is enclosed by perimeter edges"
        );
        assert!(
            !RegionPolygon::new(parts).contains(5.0, 5.0),
            "even-odd on the stored rings"
        );
    }

    #[test]
    fn the_bridge_loop_counts_as_inside() {
        // Part 2 starts at (3, 1); its last real vertex is (3, 0). The loop through the parts'
        // first vertices is (0, 0) -> (3, 1) ->... -> (3, 0) -> (0, 0).
        let b = vec![[3.0, 1.0], [4.0, 1.0], [4.0, 0.0], [3.0, 0.0], [3.0, 1.0]];
        let parts = vec![sq(0.0, 0.0, 1.0), b];
        let p = RegionPolygon::native(&parts);
        assert!(p.contains(2.5, 0.4));
        assert!(!p.contains(2.5, 0.95));
        assert!(!RegionPolygon::new(parts).contains(2.5, 0.4));
    }

    #[test]
    fn a_pocket_sealed_by_crossing_constraints_counts_as_inside() {
        // A pentagram: every edge crosses two others. The central pentagon has winding number 2
        // (even-odd outside) but is enclosed by flagged constraint pieces, so it survives the
        // deletion flood.
        let ring: Vec<[f64; 2]> = (0..5)
            .map(|k| {
                let a = (k * 2) as f64 * std::f64::consts::TAU / 5.0 + 0.3;
                [10.0 * a.cos(), 10.0 * a.sin()]
            })
            .collect();
        let p = RegionPolygon::native(&[{
            let mut r = ring.clone();
            r.push(ring[0]);
            r
        }]);
        assert!(p.contains(0.1, 0.2), "central pentagon");
        assert!(p.contains(0.0, 6.0) || p.contains(6.0, 0.0), "a star point");
        assert!(!p.contains(20.0, 0.0));
    }

    #[test]
    fn the_walk_finds_every_live_triangle_from_any_start() {
        let ring: Vec<[f64; 2]> = (0..40)
            .map(|k| {
                let a = k as f64 * std::f64::consts::TAU / 40.0;
                let r = if k % 2 == 0 { 10.0 } else { 6.0 };
                [r * a.cos(), r * a.sin()]
            })
            .collect();
        let tin = DevTin::new(&ring).unwrap();
        let star = RegionPolygon::new(vec![{
            let mut r = ring.clone();
            r.push(ring[0]);
            r
        }]);
        for i in -12..=12 {
            for j in -12..=12 {
                let (x, y) = (i as f64 * 0.83 + 0.01, j as f64 * 0.79 + 0.02);
                for start in [0, 7, (tin.triangle_count() - 1) as i32] {
                    let mut s = start;
                    assert_eq!(
                        tin.contains_from(&mut s, x, y),
                        star.contains(x, y),
                        "({x}, {y}) from {start}"
                    );
                }
            }
        }
    }

    #[test]
    fn containment_tin_widens_bounds_and_restores_world_coordinates() {
        // A 100 x 1 ft strip widens its shorter Y dimension to 12.5 ft (1:8 aspect)
        // before placing the octagonal super polygon, giving Y super extent [-15.75, 16.75].
        let strip = [[0.0, 0.0], [100.0, 0.0], [100.0, 1.0], [0.0, 1.0]];
        let tin = DevTin::new(&strip).unwrap();
        assert!((tin.tin_extent[2] - (-15.75)).abs() < 1e-12);
        assert!((tin.tin_extent[3] - 16.75).abs() < 1e-12);
        // Query at (50, -12) is inside the widened super extent and enters the walk
        // (updating the remembered seed even though the located triangle is deleted).
        let mut start = -1;
        assert!(!tin.contains_from(&mut start, 50.0, -12.0));
        assert!(start >= 0);

        // Vertices are restored to world coordinates so east-offset queries evaluate
        // edge cross products directly in world coordinates.
        let shifted = [
            [1_000_000.0, 0.0],
            [1_000_010.0, 0.0],
            [1_000_010.0, 10.0],
            [1_000_000.0, 10.0],
        ];
        let shifted_tin = DevTin::new(&shifted).unwrap();
        assert!(
            shifted_tin
                .x
                .iter()
                .any(|&v| (v - 1_000_000.0).abs() < 1e-9)
        );
        let mut s = 0;
        assert!(shifted_tin.contains_from(&mut s, 1_000_005.0, 5.0));

        // Signed trapezoid area keeps full precision for small polygons at large world offsets
        // (0.01 x 0.01 ft square at 1,000,000 ft gives area 1e-4 ft^2 -> tol 1e-8 ft).
        let tiny = [
            [1_000_000.0, 1_000_000.0],
            [1_000_000.01, 1_000_000.0],
            [1_000_000.01, 1_000_000.01],
            [1_000_000.0, 1_000_000.01],
        ];
        let mut area = 0.0f64;
        for i in 0..tiny.len() {
            let (a, b) = (tiny[i], tiny[(i + 1) % tiny.len()]);
            area += (b[0] - a[0]) * (a[1] + b[1]);
        }
        let tol = (area * 0.5).abs().sqrt() / 1e6;
        assert!((tol - 1.0e-8).abs() < 1.0e-15, "tol={tol:e}");
    }

    #[test]
    fn stage2_factory_walk_two_cycle_returns_min_and_preserves_seed() {
        let mut f = Factory::new(1e-6);
        f.spokes = Some(crate::tin_rules::SplitSpokeRule::Native);
        // Opposing edge A-B at P yields negative binary64 cross products on both sides.
        let a = (22.793065828096896, 33.340587862609446);
        let b = (58.32305851408398, 91.7460276398919);
        let p = (40.55806217109044, 62.54330775125068);
        let left_v = (0.0, 100.0);
        let right_v = (100.0, 0.0);
        for &(x, y) in &[a, b, left_v, right_v] {
            f.add_point(x, y, 0.0, 0.0);
        }
        let dummy = Tri {
            v: [0, 1, 2],
            n: [NONE, NONE, NONE],
            f: 0,
        };
        // Place the two CCW opposing triangles at indices 3 and 5.
        f.t = vec![dummy; 6];
        f.t[3] = Tri {
            v: [0, 1, 2],
            n: [5, NONE, NONE],
            f: 0,
        };
        f.t[5] = Tri {
            v: [1, 0, 3],
            n: [3, NONE, NONE],
            f: 0,
        };
        f.wt = 3;
        assert_eq!(f.find(p.0, p.1), 3);
        assert_eq!(f.wt, 3);

        // Recheck #4 Finding 3: failed Stage 2 construction walk preserves wt rather than
        // storing NONE (-1), so a subsequent shared-edge query starts from the preserved seed.
        let mut g = Factory::new(1e-6);
        g.spokes = Some(crate::tin_rules::SplitSpokeRule::Native);
        for &(x, y) in &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
            g.add_point(x, y, 0.0, 0.0);
        }
        g.t = vec![
            Tri {
                v: [0, 1, 2],
                n: [NONE, NONE, 1],
                f: 0,
            },
            Tri {
                v: [0, 2, 3],
                n: [0, NONE, NONE],
                f: 0,
            },
        ];
        g.wt = 1;
        assert_eq!(g.find(3.0, -0.25), NONE);
        assert_eq!(g.wt, 1);
        assert_eq!(g.find(0.5, 0.5), 1);
    }
}

#[cfg(test)]
mod seed_boundary_tests {
    use super::*;

    fn two_triangles() -> DevTin {
        DevTin {
            x: vec![0., 1., 1., 0.],
            y: vec![0., 0., 1., 1.],
            v: vec![[0, 1, 2], [0, 2, 3]],
            n: vec![[NONE, NONE, 1], [0, NONE, NONE]],
            deleted: vec![false, true],
            perim: vec![0, 0],
            extent: [0., 1., 0., 1.],
            tin_extent: [0., 1., 0., 1.],
        }
    }

    #[test]
    fn out_of_range_seeds_restart_but_deleted_triangles_are_remembered() {
        let tin = two_triangles();
        for mut seed in [-1, 2, i32::MAX] {
            assert!(tin.contains_from(&mut seed, 0.5, 0.5));
            assert_eq!(seed, 0);
        }
        let mut seed = 0;
        assert!(!tin.contains_from(&mut seed, 0.25, 0.75));
        assert_eq!(seed, 1);
        assert!(!tin.contains_from(&mut seed, 0.5, 0.5));
        assert_eq!(seed, 1);
    }

    #[test]
    fn fewer_than_three_points_cannot_build_a_containment_tin() {
        assert!(DevTin::new(&[[0., 0.], [1., 0.]]).is_err());
        assert!(DevTin::new(&[[0., 0.], [1., 0.], [1., 1.]]).is_ok());
    }
}

#[cfg(test)]
mod orientation_boundary_tests {
    use super::*;

    #[test]
    fn tiny_offset_square_contains_its_center_in_both_orientations() {
        let (a, b) = (1_000_000., 1_000_000.01);
        let mut ring = [[a, a], [b, a], [b, b], [a, b]];
        let first = DevTin::new(&ring).unwrap();
        ring.reverse();
        let second = DevTin::new(&ring).unwrap();
        let center = 0.5 * (a + b);
        for tin in [first, second] {
            assert!(tin.contains_from(&mut 0, center, center));
            assert!(!tin.contains_from(&mut 0, a - 1., center));
        }
    }
}
