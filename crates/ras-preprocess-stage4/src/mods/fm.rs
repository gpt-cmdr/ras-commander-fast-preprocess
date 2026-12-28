//! Ground-line, ground-line system and polygon-perimeter geometry of RAS Mapper's terrain
//! modifications, ported from `ras-commander-fast-map` `src/terrain_mods.rs` (branch
//! `fix/refuse-shape-z-polygons` at `cd0939e`, gpt-cmdr, MIT). fast-map checked the ribbon TINs
//! point for point against RAS Mapper. The preprocessor uses the same cached TIN.
//!
//! Changes from fast-map: the serde layer model is replaced by plain structs, export-only code
//! (output tiles, 1/32 rounding, the 6.6 rules) is dropped, and errors are strings.
#![allow(dead_code, clippy::too_many_arguments)]

use super::tin::{self as export_tin, CleanTin};

pub const NODATA: f32 = -9999.0;

/// Mirrors fast-map's `MapError` for the ported code.
#[derive(Debug, Clone)]
pub enum MapError {
    Unsupported(String),
    Invalid(String),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ElevationType {
    SetValue,
    SetIfHigher,
    SetIfLower,
    /// Terrain plus the modification value (binary32, unrounded terrain).
    Add,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GroundLineSubtype {
    Levee,
    Channel,
}

/// Project length units (RAS Mapper's unit system): sets the 100 ft / 100 m
/// / 3.281 profile densification spacing.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum LengthUnits {
    #[default]
    Feet,
    Meters,
}

impl LengthUnits {
    pub fn profile_spacing(self) -> f64 {
        match self {
            LengthUnits::Feet => 100.0,
            LengthUnits::Meters => 100.0 / 3.281,
        }
    }
}

#[derive(Clone, Debug)]
pub struct GroundLine {
    pub elevation_type: ElevationType,
    /// Template values; `null` = NaN (a NaN slope is read as 3, a NaN Max
    /// Reach draws nothing).
    pub top_width: f64,
    pub left_slope: f64,
    pub right_slope: f64,
    pub max_reach: f64,
    /// Centerline vertices `[x, y]` (one part).
    pub points: Vec<[f64; 2]>,
    /// Stored `[station, elevation]` pairs.
    pub profile: Vec<[f64; 2]>,
    /// The feature's `System Name` attribute (optional). Named features are
    /// joined into systems and built through RAS Mapper's system path.
    pub system_name: String,
    /// `Transition Percent` (optional, default 0; `null` = NaN). Used by
    /// named features only.
    pub transition_percent: f64,
    /// `Elev Pt Tolerance` (optional, default 0; `null` = NaN). Named
    /// features join only with equal tolerances.
    pub elev_pt_tolerance: f64,
}

#[derive(Clone, Debug)]
pub struct Polygon {
    pub elevation_type: ElevationType,
    pub elevation: f64,
    /// Rings of `[x, y]`; inside is even-odd over all rings.
    pub rings: Vec<Vec<[f64; 2]>>,
    /// `Generate Boundary Elevations` (optional, default false).
    pub generate_boundary: bool,
    /// `Use ShapeFile Z Elevations` (optional, default false).
    pub use_shape_z: bool,
    /// Stored perimeter profile `[station, elevation]` (optional).
    pub profile: Vec<[f64; 2]>,
    /// Vertex z of the (single) ring, one per ring vertex (shape Z).
    pub vertex_z: Vec<f64>,
    /// `Elev Pt Tolerance` (optional, default 0; `null` = NaN).
    pub elev_pt_tolerance: f64,
}

/// A point of a layer's `Control Points` group.
#[derive(Clone, Copy, Debug)]
pub struct ControlPoint {
    pub x: f64,
    pub y: f64,
    /// `null` = NaN (ignored, as RAS Mapper does).
    pub elevation: f64,
}

#[derive(Clone, Debug)]
pub struct Ellipse {
    pub elevation_type: ElevationType,
    pub elevation: f64,
    pub center: [f64; 2],
    pub radius_x: f64,
    pub radius_y: f64,
    /// Rotation in degrees as stored (`Circles` column 5). Default 0.
    pub rotation: f64,
}

// ---------------------------------------------------------------------------
// Ground-line geometry
// ---------------------------------------------------------------------------

/// A point with z and m (NaN when absent).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pm {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub m: f64,
}

impl Pm {
    fn xy(x: f64, y: f64) -> Pm {
        Pm {
            x,
            y,
            z: f64::NAN,
            m: f64::NAN,
        }
    }
}

#[inline]
pub fn dist(a: Pm, b: Pm) -> f64 {
    let (dx, dy) = (a.x - b.x, a.y - b.y);
    (dx * dx + dy * dy).sqrt()
}

/// `a + t (b - a)` on every ordinate.
#[inline]
pub fn lerp(a: Pm, b: Pm, t: f64) -> Pm {
    Pm {
        x: a.x + t * (b.x - a.x),
        y: a.y + t * (b.y - a.y),
        z: a.z + t * (b.z - a.z),
        m: a.m + t * (b.m - a.m),
    }
}

pub fn length(p: &[Pm]) -> f64 {
    let mut l = 0.0;
    for w in p.windows(2) {
        l += dist(w[0], w[1]);
    }
    l
}

/// Segment intersection with a 1e-6 slack on the bounding boxes and on the
/// parameters (clamped into [0, 1] when only the slack admits them). Returns
/// the point on the first segment at the unclamped parameter, and both
/// parameters.
pub fn intersect(a0: Pm, a1: Pm, b0: Pm, b1: Pm) -> Option<(f64, f64, f64, f64)> {
    const EPS: f64 = 1e-6;
    if a0.x.max(a1.x) + EPS < b0.x.min(b1.x)
        || a0.x.min(a1.x) - EPS > b0.x.max(b1.x)
        || a0.y.min(a1.y) - EPS > b0.y.max(b1.y)
        || a0.y.max(a1.y) + EPS < b0.y.min(b1.y)
    {
        return None;
    }
    let (dx, dy) = (a1.x - a0.x, a1.y - a0.y);
    let (ex, ey) = (b1.x - b0.x, b1.y - b0.y);
    let den = ey * dx - ex * dy;
    if den == 0.0 {
        return None;
    }
    let (oy, ox) = (a0.y - b0.y, a0.x - b0.x);
    let t1 = (ex * oy - ey * ox) / den;
    let t2 = (dx * oy - dy * ox) / den;
    let (x, y) = (a0.x + t1 * dx, a0.y + t1 * dy);
    let unit = |t: f64| (0.0..=1.0).contains(&t);
    if unit(t1) && unit(t2) {
        return Some((x, y, t1, t2));
    }
    let slack = |t: f64| t > -EPS && t < 1.0 + EPS;
    if slack(t1) && slack(t2) {
        return Some((x, y, t1.clamp(0.0, 1.0), t2.clamp(0.0, 1.0)));
    }
    None
}

pub fn sign(v: f64) -> f64 {
    if v > 0.0 {
        1.0
    } else if v < 0.0 {
        -1.0
    } else {
        0.0
    }
}

/// Left unit normal of `a -> b`.
pub fn left_normal(a: Pm, b: Pm) -> (f64, f64) {
    left_normal_pow(a, b, false)
}

/// [`left_normal`]; with `pow`, the length is the native routine (`Math.Pow(Pow(x,2) + Pow(y,2), 0.5)`).
pub fn left_normal_pow(a: Pm, b: Pm, pow: bool) -> (f64, f64) {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    if dx == 0.0 {
        (sign(-dy), 0.0)
    } else if dy != 0.0 {
        let l = if pow {
            ras_commander_fast_preprocess_core::dotnet::math_pow(
                ras_commander_fast_preprocess_core::dotnet::math_pow(dx, 2.0)
                    + ras_commander_fast_preprocess_core::dotnet::math_pow(dy, 2.0),
                0.5,
            )
        } else {
            (dy * dy + dx * dx).sqrt()
        };
        (-dy / l, dx / l)
    } else {
        (0.0, sign(dx))
    }
}

/// Arc points from `s` to `e` around `c` (radius `r`), chord split while the
/// chord midpoint is within `tol * r` of the centre; `e` is emitted at every
/// level of the split.
pub fn arc(r: f64, c: Pm, s: Pm, e: Pm, out: &mut Vec<Pm>, tol: f64, last: f64) {
    let mid = lerp(s, e, 0.5);
    let ratio = dist(c, mid) / r;
    if ratio != 0.0 && last != ratio {
        if ratio < tol {
            let on = lerp(c, mid, 1.0 / ratio);
            let p = Pm {
                z: mid.z,
                m: mid.m,
                ..on
            };
            arc(r, c, s, p, out, tol, ratio);
            arc(r, c, p, e, out, tol, ratio);
        }
        out.push(e);
    }
}

/// Removes loops: for each segment, the farthest later (non-adjacent) segment
/// that crosses it is joined at the crossing (M averaged).
pub fn trim_self_intersections(p: &mut Vec<Pm>) {
    if p.len() <= 3 {
        return;
    }
    let mut i = 0;
    while i + 2 < p.len() {
        let (a0, a1) = (p[i], p[i + 1]);
        let nseg = p.len() - 1;
        for k in (i + 2..nseg).rev() {
            let (b0, b1) = (p[k], p[k + 1]);
            if let Some((x, y, t1, t2)) = intersect(a0, a1, b0, b1) {
                let (pa, pb) = (lerp(a0, a1, t1), lerp(b0, b1, t2));
                p[i + 1] = Pm {
                    x,
                    y,
                    z: (pa.z + pb.z) * 0.5,
                    m: (pa.m + pb.m) * 0.5,
                };
                p.drain(i + 2..=k);
                break;
            }
        }
        i += 1;
    }
}

/// Left and right offset lines at `width / 2`, M = cumulative centerline
/// distance.
pub fn simple_offset(stream: &[Pm], width: f64) -> (Vec<Pm>, Vec<Pm>) {
    simple_offset_pow(stream, width, false)
}

/// [`simple_offset`]; with `pow`, the perpendicular uses [`left_normal_pow`].
pub fn simple_offset_pow(stream: &[Pm], width: f64, pow: bool) -> (Vec<Pm>, Vec<Pm>) {
    let r = width * 0.5;
    let (mut left, mut right) = (Vec::new(), Vec::new());
    let mut m = 0.0;
    let mut prev: [[Pm; 2]; 2] = [[Pm::xy(0.0, 0.0); 2]; 2];
    let mut cur = prev;
    for i in 0..stream.len() - 1 {
        let (a, b) = (stream[i], stream[i + 1]);
        let (nx, ny) = left_normal_pow(a, b, pow);
        let (dx, dy) = (nx * r, ny * r);
        let len = dist(a, b);
        let m0 = m;
        m += len;
        let at = |p: Pm, sx: f64, sy: f64, mm: f64| Pm {
            x: p.x + sx,
            y: p.y + sy,
            z: p.z,
            m: mm,
        };
        cur = [
            [at(a, dx, dy, m0), at(b, dx, dy, m)],
            [at(a, -dx, -dy, m0), at(b, -dx, -dy, m)],
        ];
        if i == 0 {
            left.push(cur[0][0]);
            right.push(cur[1][0]);
        } else if len != 0.0 {
            for (side, out) in [&mut left, &mut right].into_iter().enumerate() {
                let (p, c) = (prev[side], cur[side]);
                if let Some((x, y, t1, t2)) = intersect(p[0], p[1], c[0], c[1]) {
                    let (pa, pb) = (lerp(p[0], p[1], t1), lerp(c[0], c[1], t2));
                    out.push(Pm {
                        x,
                        y,
                        z: (pa.z + pb.z) * 0.5,
                        m: (pa.m + pb.m) * 0.5,
                    });
                } else {
                    out.push(p[1]);
                    arc(r, a, p[1], c[0], out, 0.95, 0.0);
                }
            }
        }
        prev = cur;
    }
    left.push(cur[0][1]);
    right.push(cur[1][1]);
    trim_self_intersections(&mut left);
    trim_self_intersections(&mut right);
    (left, right)
}

/// Binary32 profile `(station, value)`, sorted.
type Profile = Vec<(f32, f32)>;

/// Linear in binary32, clamped at both ends (the first station above `x`
/// bounds the interval).
pub fn query(p: &[(f32, f32)], x: f32) -> f32 {
    for (i, s) in p.iter().enumerate() {
        if x < s.0 {
            if i == 0 {
                return s.1;
            }
            let a = p[i - 1];
            let slope = (s.1 - a.1) / (s.0 - a.0);
            return a.1 + slope * (x - a.0);
        }
    }
    p[p.len() - 1].1
}

pub fn sort_stations(p: &mut Profile) {
    p.sort_by(|a, b| a.0.total_cmp(&b.0));
}

/// The centre profile RAS Mapper derives from the stored profile (no control
/// points).
pub fn levee_profile(
    stored: &[[f64; 2]],
    line: &[Pm],
    len: f64,
    spacing: f64,
    cps: Option<(&[ControlPoint], f32)>,
) -> Profile {
    let stored: Profile = stored.iter().map(|s| (s[0] as f32, s[1] as f32)).collect();
    seeded_profile(&[], &stored, line, len, spacing, cps)
}

/// `seed` stations (control cross sections) are entered first; then the
/// stored stations, shifted so the first is 0 and clamped to the length; the
/// first value per station wins. Then the long-segment densification and the
/// appended length.
pub fn seeded_profile(
    seed: &[(f32, f32)],
    stored: &[(f32, f32)],
    line: &[Pm],
    len: f64,
    spacing: f64,
    cps: Option<(&[ControlPoint], f32)>,
) -> Profile {
    let mut keys: Profile = Vec::with_capacity(seed.len() + stored.len());
    let put = |keys: &mut Profile, x: f32, y: f32| {
        if !keys.iter().any(|k| k.0 == x) {
            keys.push((x, y));
        }
    };
    for &(x, y) in seed {
        put(&mut keys, x, y);
    }
    if let Some(&(first, _)) = stored.first() {
        let shift = if first != 0.0 { -first } else { 0.0 };
        for &(x0, y) in stored {
            let x = if x0 as f64 > len {
                len as f32
            } else {
                x0 + shift
            };
            put(&mut keys, x, y);
        }
    }
    if let Some((cps, tol)) = cps {
        control_point_stations(&mut keys, stored.is_empty(), cps, tol, line, len);
    }
    let mut prof = keys.clone();
    sort_stations(&mut prof);
    let mut extra = Vec::new();
    let mut start = 0.0;
    for w in line.windows(2) {
        let l = dist(w[0], w[1]);
        if l <= spacing {
            continue;
        }
        let n = (l / spacing).floor() as i64 - 1;
        for k in 0..=n {
            let s = (start + (k + 1) as f64 * spacing) as f32;
            if !keys.iter().any(|q| q.0 == s) {
                extra.push((s, query(&prof, s)));
            }
        }
        // Advances only over long segments (as RAS Mapper does).
        start += l;
    }
    prof.extend(extra);
    sort_stations(&mut prof);
    let last = prof[prof.len() - 1];
    if (last.0 as f64 - len).abs() > 0.01 {
        prof.push((len as f32, last.1));
    }
    prof
}

/// Running position for repeated distance queries along a polyline.
pub struct Walk {
    seg: usize,
    sum: f64,
}

pub fn point_at_distance(p: &[Pm], total: f64, d: f64, w: &mut Walk) -> Pm {
    let nseg = p.len() - 1;
    if d <= 0.0 {
        w.seg = 0;
        return p[0];
    }
    if d >= total {
        w.seg = nseg - 1;
        return p[nseg];
    }
    for i in w.seg..nseg {
        let start = w.sum;
        let l = dist(p[i], p[i + 1]);
        w.sum += l;
        if w.sum >= d {
            w.sum = start;
            w.seg = i;
            return lerp(p[i], p[i + 1], (d - start) / l);
        }
    }
    w.seg = nseg - 1;
    p[nseg]
}

/// Centerline with the interior profile stations injected; z from the
/// profile.
pub fn centre_line(line: &[Pm], prof: &[(f32, f32)], total: f64) -> Vec<Pm> {
    let nseg = line.len() - 1;
    let mut out = vec![Pm {
        z: query(prof, 0.0) as f64,
        m: 0.0,
        ..line[0]
    }];
    let (mut k, mut seg, mut cum) = (1, 0, 0.0);
    let mut walk = Walk { seg: 0, sum: 0.0 };
    loop {
        let rel = if k < prof.len() - 1 {
            (prof[k].0 as f64 - cum) as f32
        } else {
            f32::MAX
        };
        let l = dist(line[seg], line[seg + 1]);
        let vertex = |cum: f64| {
            let s = (l + cum) as f32;
            Pm {
                z: query(prof, s) as f64,
                m: s as f64 / total,
                ..line[seg + 1]
            }
        };
        if (rel as f64 - l).abs() < 1e-5 {
            out.push(vertex(cum));
            cum += l;
            k += 1;
            seg += 1;
            if seg == nseg {
                break;
            }
        } else if (rel as f64) < l {
            let q = point_at_distance(line, total, rel as f64 + cum, &mut walk);
            out.push(Pm {
                x: q.x,
                y: q.y,
                z: prof[k].1 as f64,
                m: prof[k].0 as f64 / total,
            });
            k += 1;
        } else {
            out.push(vertex(cum));
            cum += l;
            seg += 1;
            if seg == nseg {
                break;
            }
        }
    }
    out
}

/// Injects a point wherever the offset line's M crosses one of the interior
/// `fractions` (segments of constant M, such as arcs, are skipped).
pub fn inject_fractions(p: &[Pm], fr: &[f64]) -> Vec<Pm> {
    if fr.len() < 2 || p.len() < 2 {
        return p.to_vec();
    }
    let nseg = p.len() - 1;
    let total = length(p);
    let seg_len = |k: usize| dist(p[k], p[k + 1]);
    let mut out = vec![Pm { m: 0.0, ..p[0] }];
    let (mut k, mut mseg, mut gseg) = (1, 0, 0);
    let (mut gcum, mut mcum) = (0.0, 0.0);
    let mut walk = Walk { seg: 0, sum: 0.0 };
    let advance = |mseg: &mut usize, mcum: &mut f64, f: f64| {
        while *mseg + 1 < nseg && !(p[*mseg].m <= f && f < p[*mseg + 1].m) {
            *mcum += seg_len(*mseg);
            *mseg += 1;
        }
    };
    loop {
        let mut at = f32::MAX;
        if k < fr.len() - 1 {
            while mseg < nseg && p[mseg].m == p[mseg + 1].m {
                mcum += seg_len(mseg);
                mseg += 1;
            }
            if mseg < nseg {
                let (a, b) = (p[mseg], p[mseg + 1]);
                let t = (fr[k] - a.m) / (b.m - a.m);
                at = (mcum + dist(a, lerp(a, b, t))) as f32;
            }
        }
        let end = gcum + seg_len(gseg);
        if (at as f64 - end).abs() < 1e-5 {
            out.push(p[gseg + 1]);
            gcum = end;
            k += 1;
            gseg += 1;
            advance(&mut mseg, &mut mcum, fr[k]);
            if gseg == nseg {
                break;
            }
        } else if (at as f64) < end {
            let q = point_at_distance(p, total, at as f64, &mut walk);
            out.push(Pm {
                x: q.x,
                y: q.y,
                z: f64::NAN,
                m: fr[k],
            });
            k += 1;
            advance(&mut mseg, &mut mcum, fr[k]);
        } else {
            out.push(p[gseg + 1]);
            gcum = end;
            gseg += 1;
            if gseg == nseg {
                break;
            }
        }
    }
    out
}

pub fn dedupe_xy(line: &[Pm], tol: f64) -> Vec<Pm> {
    let mut out = vec![line[0]];
    for &p in &line[1..] {
        if dist(p, *out.last().unwrap()) >= tol {
            out.push(p);
        }
    }
    out
}

/// Zips adjacent ribbons into triangles (shorter diagonal; ties advance the
/// right ribbon; fan when one ribbon is exhausted).
pub fn ribbon_tin(ribbons: &[Vec<Pm>], tol: f64) -> CleanTin {
    let mut pts: Vec<[f64; 3]> = Vec::new();
    let mut spans = Vec::with_capacity(ribbons.len());
    for rb in ribbons {
        let start = pts.len();
        for (i, p) in rb.iter().enumerate() {
            let keep = i == 0 || {
                let q = pts[pts.len() - 1];
                !export_tin::close_to(q[0], q[1], p.x, p.y, tol)
            };
            if keep {
                pts.push([p.x, p.y, p.z]);
            }
        }
        spans.push((start, pts.len() - start));
    }
    let d = |a: usize, b: usize| {
        let (p, q) = (pts[a], pts[b]);
        ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2)).sqrt()
    };
    let mut tris = Vec::new();
    for w in spans.windows(2) {
        let ((a0, na), (b0, nb)) = (w[0], w[1]);
        let (mut i, mut j) = (a0, b0);
        while i - a0 != na - 1 || j - b0 != nb - 1 {
            let (i1, j1) = (i + 1, j + 1);
            if i1 - a0 >= na {
                tris.push([i, j, j1]);
                j += 1;
            } else if j1 - b0 >= nb || d(i, j1) > d(j, i1) {
                tris.push([i, j, i1]);
                i += 1;
            } else {
                tris.push([i, j, j1]);
                j += 1;
            }
        }
    }
    CleanTin {
        points: pts,
        triangles: tris.into_iter().map(|t| t.map(|v| v as i32)).collect(),
        crossings: 0,
    }
}

/// The ribbon TIN of one ground-line feature; `None` when RAS Mapper builds
/// none (Top Width or Max Reach not positive).
pub fn ground_line_tin(
    f: &GroundLine,
    subtype: GroundLineSubtype,
    units: LengthUnits,
    cps: &[ControlPoint],
    default_profile: Option<&[(f32, f32)]>,
) -> Option<CleanTin> {
    ground_line_tin_for_release(f, subtype, units, cps, default_profile, false)
}

pub(super) fn ground_line_tin_for_release(
    f: &GroundLine,
    subtype: GroundLineSubtype,
    units: LengthUnits,
    cps: &[ControlPoint],
    default_profile: Option<&[(f32, f32)]>,
    legacy_66: bool,
) -> Option<CleanTin> {
    let reach = f.max_reach as f32;
    let top = f.top_width as f32;
    // RAS Mapper's `<= 0` skips; a NaN Max Reach draws nothing (measured).
    if reach.is_nan() || reach <= 0.0 || top <= 0.0 {
        return None;
    }
    let line: Vec<Pm> = f.points.iter().map(|p| Pm::xy(p[0], p[1])).collect();
    let total = length(&line);
    let cp = if cps.is_empty() {
        None
    } else {
        Some((cps, f.elev_pt_tolerance as f32))
    };
    // A feature without a stored profile in a layer without control points takes the terrain
    // at its end points. Native 7.0.1 densifies this profile
    // like a stored one (case c0t: the ribbon diagonal follows the 100 ft split).
    let prof = match default_profile {
        // Only generated endpoint pairs bypass densification in 6.6. Authored
        // profiles keep their normal stationing, including the 100 ft splits.
        Some(p) if legacy_66 => p.to_vec(),
        Some(p) => {
            let stored: Vec<[f64; 2]> = p.iter().map(|q| [q.0 as f64, q.1 as f64]).collect();
            levee_profile(&stored, &line, total, units.profile_spacing(), None)
        }
        None => levee_profile(&f.profile, &line, total, units.profile_spacing(), cp),
    };
    let stream = dedupe_xy(&line, 0.001_f32 as f64);
    if stream.len() < 2 {
        return None;
    }
    let scale = |v: Vec<Pm>| -> Vec<Pm> {
        v.into_iter()
            .map(|p| Pm {
                m: if p.m.is_nan() { p.m } else { p.m / total },
                ..p
            })
            .collect()
    };
    let (lt, rt) = simple_offset(&stream, reach as f64);
    let (lr, rr) = simple_offset(&stream, top as f64);
    let (lt, rt, lr, rr) = (scale(lt), scale(rt), scale(lr), scale(rr));
    if [&lt, &rt, &lr, &rr].iter().any(|v| v.len() < 2) {
        return None;
    }
    let centre = centre_line(&line, &prof, total);
    let centre_len = length(&centre);
    let fractions: Vec<f64> = prof.iter().map(|p| p.0 as f64 / total).collect();
    let station = |p: &Pm| query(&prof, (p.m * centre_len) as f32);
    let ridge = |v: &[Pm]| -> Vec<Pm> {
        inject_fractions(v, &fractions)
            .into_iter()
            .map(|p| Pm {
                z: station(&p) as f64,
                ..p
            })
            .collect()
    };
    let usable = |s: f64| {
        let s = s as f32;
        if s.is_nan() {
            3.0_f32
        } else if s == 0.0 {
            0.001_f32
        } else {
            s
        }
    };
    let (mut ls, mut rs) = (usable(f.left_slope), usable(f.right_slope));
    match subtype {
        GroundLineSubtype::Channel => ls = -ls,
        GroundLineSubtype::Levee => rs = -rs,
    }
    let run = reach / 2.0 - top / 2.0;
    let toe = |v: &[Pm], slope: f32, side: f64| -> Vec<Pm> {
        inject_fractions(v, &fractions)
            .into_iter()
            .map(|p| Pm {
                z: station(&p) as f64 + side * (run as f64 * (1.0 / slope as f64)),
                ..p
            })
            .collect()
    };
    let ribbons = [
        toe(&lt, ls, -1.0),
        ridge(&lr),
        centre,
        ridge(&rr),
        toe(&rt, rs, 1.0),
    ];
    Some(ribbon_tin(&ribbons, 0.01))
}

// ---------------------------------------------------------------------------
// Named ground lines (RAS Mapper's system path)
// ---------------------------------------------------------------------------

/// Joining radius between a feature end and the next feature's start.
const SYSTEM_SEARCH_RADIUS: f64 = 60.0;

/// A position on a polyline: point, segment index and fraction.
#[derive(Clone, Copy, Debug)]
pub struct Pop {
    p: Pm,
    seg: usize,
    frac: f64,
}

pub fn pop_less(a: &Pop, b: &Pop) -> bool {
    a.seg < b.seg || (a.seg == b.seg && a.frac < b.frac)
}

pub fn first_pop(p: &[Pm]) -> Pop {
    Pop {
        p: p[0],
        seg: 0,
        frac: 0.0,
    }
}

pub fn last_pop(p: &[Pm]) -> Pop {
    Pop {
        p: p[p.len() - 1],
        seg: p.len().saturating_sub(2),
        frac: 1.0,
    }
}

/// Position at distance `d` from the start (clamped to the ends).
pub fn pop_at_distance(p: &[Pm], total: f64, d: f64) -> Pop {
    if d <= 0.0 {
        return first_pop(p);
    }
    if d >= total {
        return last_pop(p);
    }
    let mut sum = 0.0;
    for i in 0..p.len() - 1 {
        let start = sum;
        let l = dist(p[i], p[i + 1]);
        sum += l;
        if sum >= d {
            let t = (d - start) / l;
            return Pop {
                p: lerp(p[i], p[i + 1], t),
                seg: i,
                frac: t,
            };
        }
    }
    last_pop(p)
}

/// Position at a fraction of the length (point-list variant).
pub fn pop_at_fraction(p: &[Pm], f: f64) -> Pop {
    if f <= 0.0 {
        return first_pop(p);
    }
    if f >= 1.0 {
        return last_pop(p);
    }
    let target = length(p) * f.clamp(0.0, 1.0);
    if target == 0.0 {
        return first_pop(p);
    }
    let mut sum = 0.0;
    for i in 0..p.len() - 1 {
        let start = sum;
        let l = dist(p[i], p[i + 1]);
        sum += l;
        if sum >= target {
            let t = (target - start) / l;
            return Pop {
                p: lerp(p[i], p[i + 1], t),
                seg: i,
                frac: t,
            };
        }
    }
    last_pop(p)
}

/// Start point, the vertices after it up to the end segment, and the end
/// point unless it sits at the start of its segment.
pub fn point_subsection(p: &[Pm], a: &Pop, b: &Pop) -> Vec<Pm> {
    let mut out = vec![a.p];
    for v in p.iter().take(b.seg + 1).skip(a.seg + 1) {
        out.push(*v);
    }
    if b.frac > 0.0 {
        out.push(b.p);
    }
    out
}

pub fn is_ring(p: &[Pm], tol: f64) -> bool {
    p.len() >= 2 && {
        let (a, b) = (p[0], p[p.len() - 1]);
        (a.x - b.x).abs() < tol && (a.y - b.y).abs() < tol
    }
}

/// Infinite-line intersection, as a point on the first line.
pub fn line_point(a0: Pm, a1: Pm, b0: Pm, b1: Pm) -> (f64, f64) {
    let (dx, dy) = (a1.x - a0.x, a1.y - a0.y);
    let (ex, ey) = (b1.x - b0.x, b1.y - b0.y);
    let den = ey * dx - ex * dy;
    if den == 0.0 {
        return (0.0, 0.0);
    }
    let (oy, ox) = (a0.y - b0.y, a0.x - b0.x);
    let t1 = (ex * oy - ey * ox) / den;
    (a0.x + t1 * dx, a0.y + t1 * dy)
}

/// A trapezoidal control cross section of a system.
#[derive(Clone, Copy, Debug)]
pub struct ControlXs {
    pub(super) station: f32,
    pub(super) elevation: f32,
    pub(super) width: f32,
    pub(super) left_slope: f32,
    pub(super) right_slope: f32,
    pub(super) reach: f32,
    pub(super) transition: f32,
}

/// Cross-section line across `center` at `station`: perpendicular to the
/// chord between the points half a reach up and down the centerline,
/// centred on the centerline point.
pub fn xs_line(center: &[Pm], station: f32, width: f32, reach: f32) -> Vec<Pm> {
    let mut num = reach;
    if num.is_nan() || num < width {
        num = width;
    }
    if num.is_nan() {
        num = 100.0;
    }
    let total = length(center);
    let at = pop_at_distance(center, total, station as f64);
    let half = num as f64 / 2.0;
    let (mut up, mut down) = (station as f64 + half, station as f64 - half);
    if is_ring(center, half) {
        if up > total {
            up -= total;
        }
        if down < 0.0 {
            down += total;
        }
    }
    let b = pop_at_distance(center, total, up).p;
    let a = pop_at_distance(center, total, down).p;
    let mid = lerp(a, b, 0.5);
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let (hx, hy) = (dx * 0.5, dy * 0.5);
    let mut p0 = Pm::xy(mid.x - hy, mid.y + hx);
    let mut p1 = Pm::xy(mid.x + hy, mid.y - hx);
    let w = (num / 2.0) as f64;
    // Offset chords at +w and -w.
    let (nx, ny) = left_normal(a, b);
    let off = |d: f64| {
        (
            Pm::xy(a.x + nx * d, a.y + ny * d),
            Pm::xy(b.x + nx * d, b.y + ny * d),
        )
    };
    let (s1, s2) = (off(w), off(-w));
    // Extend the perpendicular by w / 2 at each end.
    let l = dist(p0, p1);
    let (ux, uy) = ((p1.x - p0.x) / l, (p1.y - p0.y) / l);
    let e = w / 2.0;
    (p0, p1) = (
        Pm::xy(p0.x - ux * e, p0.y - uy * e),
        Pm::xy(p1.x + ux * e, p1.y + uy * e),
    );
    let (x, y) = line_point(p0, p1, s1.0, s1.1);
    let (x2, y2) = line_point(p0, p1, s2.0, s2.1);
    let (tx, ty) = (at.p.x - mid.x, at.p.y - mid.y);
    vec![Pm::xy(x + tx, y + ty), Pm::xy(x2 + tx, y2 + ty)]
}

/// Cross-section profile: left toe, left ridge, right ridge, right toe.
pub fn xs_profile(
    subtype: GroundLineSubtype,
    elevation: f32,
    width: f32,
    ls: f32,
    rs: f32,
    reach: f32,
) -> Profile {
    let mut w = width;
    if w == reach && w != 0.0 {
        let mut k = 2;
        loop {
            w = (width as f64 - 10f64.powi(-k)) as f32;
            if w > 0.0 {
                break;
            }
            k += 1;
        }
    }
    let (mut l, mut r) = (ls, rs);
    match subtype {
        GroundLineSubtype::Channel => l = -l,
        GroundLineSubtype::Levee => r = -r,
    }
    let half = reach / 2.0;
    let run = half - w / 2.0;
    let toe = elevation - run / l;
    let ridge = toe + run / l;
    let x1 = run;
    let x2 = x1 + w;
    vec![
        (0.0, toe),
        (x1, ridge),
        (x2, ridge),
        (2.0 * half, ridge + run / r),
    ]
}

/// Polyline with z from `prof` by station; interior profile stations are
/// injected. `m_station`: M = station (else station / `total`).
pub fn z_from_profile(line: &[Pm], prof: &[(f32, f32)], total: f64, m_station: bool) -> Vec<Pm> {
    if prof.len() < 2 {
        return line.to_vec();
    }
    let mval = |s: f32| {
        if m_station {
            s as f64
        } else {
            s as f64 / total
        }
    };
    let nseg = line.len() - 1;
    let mut out = vec![Pm {
        z: query(prof, 0.0) as f64,
        m: 0.0,
        ..line[0]
    }];
    let (mut k, mut seg, mut cum) = (1, 0, 0.0);
    let mut walk = Walk { seg: 0, sum: 0.0 };
    loop {
        let rel = if k < prof.len() - 1 {
            (prof[k].0 as f64 - cum) as f32
        } else {
            f32::MAX
        };
        let l = dist(line[seg], line[seg + 1]);
        let vertex = |cum: f64| {
            let s = (l + cum) as f32;
            Pm {
                z: query(prof, s) as f64,
                m: mval(s),
                ..line[seg + 1]
            }
        };
        if (rel as f64 - l).abs() < 1e-5 {
            out.push(vertex(cum));
            cum += l;
            k += 1;
            seg += 1;
            if seg == nseg {
                break;
            }
        } else if (rel as f64) < l {
            let q = point_at_distance(line, total, rel as f64 + cum, &mut walk);
            out.push(Pm {
                x: q.x,
                y: q.y,
                z: prof[k].1 as f64,
                m: mval(prof[k].0),
            });
            k += 1;
        } else {
            out.push(vertex(cum));
            cum += l;
            seg += 1;
            if seg == nseg {
                break;
            }
        }
    }
    out
}

/// M = cumulative binary32 station / length.
pub fn m_fraction(line: &[Pm]) -> Vec<Pm> {
    let total = length(line);
    let mut s = 0.0_f32;
    let mut out = Vec::with_capacity(line.len());
    for (i, p) in line.iter().enumerate() {
        if i > 0 {
            s += dist(line[i - 1], *p) as f32;
        }
        out.push(Pm {
            m: s as f64 / total,
            ..*p
        });
    }
    out
}

/// Crossings of `xs` (by its segment order) with the centerline:
/// `(point, centerline segment, fraction, xs segment, fraction)`.
pub fn xs_crossings(center: &[Pm], xs: &[Pm]) -> Vec<(f64, f64, usize, f64, usize, f64)> {
    let mut out: Vec<(f64, f64, usize, f64, usize, f64)> = Vec::new();
    for i in 0..xs.len().saturating_sub(1) {
        for c in 0..center.len() - 1 {
            if let Some((x, y, t1, t2)) = intersect(center[c], center[c + 1], xs[i], xs[i + 1]) {
                if out.last().is_some_and(|l| l.0 == x && l.1 == y) {
                    continue;
                }
                out.push((x, y, c, t1, i, t2));
            }
        }
    }
    out
}

pub fn compute_length(p: &[Pm]) -> f64 {
    let mut s = 0.0;
    for i in 1..p.len() {
        s += dist(p[i], p[i - 1]);
    }
    s
}

/// Douglas-Peucker filter keeping the first and last points.
pub fn filter_xy(p: &mut Vec<Pm>, tol: f64) {
    if tol.is_nan() || p.len() <= 2 {
        return;
    }
    let last = p.len() - 1;
    let mut keep = vec![0, last];
    let mut last_unique = last;
    for j in (0..=last).rev() {
        if !(p[0].x == p[j].x && p[0].y == p[j].y) {
            last_unique = j;
            break;
        }
    }
    let tol = tol.max(1e-12);
    fn dp(p: &[Pm], first: usize, lu: usize, tl: usize, tol: f64, keep: &mut Vec<usize>) {
        if tl - first <= 1 {
            return;
        }
        let (mut best, mut at) = (0.0, 0);
        let (ax, ay) = (p[lu].x - p[first].x, p[lu].y - p[first].y);
        for (i, q) in p.iter().enumerate().take(tl + 1).skip(first + 1) {
            let v = (ax * (q.y - p[first].y) - ay * (q.x - p[first].x)).abs();
            if v > best {
                best = v;
                at = i;
            }
        }
        let n = (ax.powf(2.0) + ay.powf(2.0)).sqrt();
        if best / n > tol {
            keep.push(at);
            dp(p, first, at, at, tol, keep);
            dp(p, at, lu, tl, tol, keep);
        }
    }
    dp(p, 0, last_unique, last, tol, &mut keep);
    keep.sort_unstable();
    keep.dedup();
    if keep.len() >= p.len() {
        return;
    }
    let kept: Vec<Pm> = keep.iter().map(|&i| p[i]).collect();
    *p = kept;
}

/// Even resampling at about `spacing`, keeping both ends.
pub fn resample(p: &[Pm], spacing: f64) -> Vec<Pm> {
    if p.is_empty() {
        return Vec::new();
    }
    let total = compute_length(p);
    if p.len() == 1 || total == 0.0 {
        return vec![p[0]];
    }
    let n = (total / spacing).ceil() as usize;
    let step = total / n as f64;
    let mut out = vec![p[0]];
    let (mut at, mut start) = (step, 0.0);
    for i in 0..p.len() - 1 {
        let l = dist(p[i], p[i + 1]);
        while at <= start + l {
            if out.len() < n {
                out.push(lerp(p[i], p[i + 1], (at - start) / l));
            }
            at += step;
        }
        start += l;
    }
    out.push(p[p.len() - 1]);
    out
}

pub fn close_xy(a: Pm, b: Pm, d: f64) -> bool {
    export_tin::close_to(a.x, a.y, b.x, b.y, d)
}

/// Distance from `q` to segment `a b`.
pub fn seg_distance(a: Pm, b: Pm, q: Pm) -> f64 {
    let l = dist(a, b);
    let to = |u: Pm| ((u.x - q.x).powi(2) + (u.y - q.y).powi(2)).sqrt();
    if l == 0.0 {
        return to(a);
    }
    let along = ((b.x - a.x) * (q.x - a.x) + (b.y - a.y) * (q.y - a.y)) / l;
    if along < 0.0 {
        return to(a);
    }
    if along > l {
        return to(b);
    }
    let h = to(a);
    let v = h * h - along * along;
    if v > 0.0 { v.sqrt() } else { 0.0 }
}

/// Appends `q`, replacing the last point when `q` is within `tol` of it or
/// the last point is within `tol` of the new last segment.
pub fn push_colinear(v: &mut Vec<Pm>, q: Pm, tol: f64) {
    if v.len() <= 1 {
        v.push(q);
        return;
    }
    let n = v.len();
    if close_xy(v[n - 1], q, tol) || seg_distance(v[n - 2], q, v[n - 1]) < tol {
        v[n - 1] = q;
    } else {
        v.push(q);
    }
}

pub fn trim_beginning(v: &mut Vec<Pm>, at: &Pop) {
    if v.len() <= 1 {
        return;
    }
    if at.seg == 0 {
        if at.frac > 0.0 {
            v[0] = at.p;
        }
    } else {
        v[0] = at.p;
        v.drain(1..1 + at.seg);
    }
}

pub fn trim_end(v: &mut Vec<Pm>, at: &Pop) {
    if at.seg + 2 == v.len() {
        if at.frac < 1.0 {
            let n = v.len();
            v[n - 1] = at.p;
        }
    } else {
        v.truncate(at.seg + 1);
        v.push(at.p);
    }
}

/// All crossings of `a` with `b`: `(A position on a, B position on b)`.
pub fn crossings(a: &[Pm], b: &[Pm]) -> Vec<(Pop, Pop)> {
    let mut out = Vec::new();
    for i in 0..a.len().saturating_sub(1) {
        for j in 0..b.len().saturating_sub(1) {
            if let Some((x, y, t1, t2)) = intersect(a[i], a[i + 1], b[j], b[j + 1]) {
                let p = Pm::xy(x, y);
                out.push((
                    Pop {
                        p,
                        seg: i,
                        frac: t1,
                    },
                    Pop {
                        p,
                        seg: j,
                        frac: t2,
                    },
                ));
            }
        }
    }
    out
}

pub fn last_by_b(mut v: Vec<(Pop, Pop)>) -> (Pop, Pop) {
    v.sort_by(|x, y| {
        (x.1.seg, x.1.frac)
            .partial_cmp(&(y.1.seg, y.1.frac))
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    v[v.len() - 1]
}

/// Stream line between two cross-section parts: the centerline part is
/// moved laterally in steps towards the cross-section points, smoothly from
/// the upstream to the downstream offset.
pub fn stream_offset(stream: &[Pm], usxs: &[Pm], dsxs: &[Pm]) -> Vec<Pm> {
    let mut st = stream.to_vec();
    let mut us = usxs.to_vec();
    let mut ds = dsxs.to_vec();
    if us.is_empty() {
        us.push(st[0]);
    }
    if ds.is_empty() {
        ds.push(st[st.len() - 1]);
    }
    let n = compute_length(&st);
    let (n2, n3) = (compute_length(&us), compute_length(&ds));
    let mean = 0.5 * (n2 + n3);
    if n2 < 0.1 && n3 < 0.1 {
        return st;
    }
    let mut steps = 4_usize;
    let mut cnt = (n / (mean / steps as f64)).round_ties_even();
    while !(cnt >= 8.0 || steps == 16) {
        steps += 1;
        cnt = (n / (mean / steps as f64)).round_ties_even();
    }
    let tol = (mean / 64.0).max(0.001);
    filter_xy(&mut st, tol);
    filter_xy(&mut us, tol);
    filter_xy(&mut ds, tol);
    let mut offset = Vec::new();
    for i in 1..=steps {
        let f = 1.0 / (steps - i + 1) as f64;
        let pu = pop_at_fraction(&us, f);
        let pd = pop_at_fraction(&ds, f);
        let d0 = dist(pu.p, st[0]);
        let d1 = dist(pd.p, st[st.len() - 1]);
        let rs = resample(&st, (d0 + d1) * 0.5);
        let (mut a, mut b) = (d0, d1);
        if rs.len() >= 2 {
            let k = rs.len();
            a = perp_signed(rs[0], rs[1], pu.p);
            b = perp_signed(rs[k - 2], rs[k - 1], pd.p);
        }
        let delta = b - a;
        offset.clear();
        offset.push(pu.p);
        let k = rs.len() as i64;
        for j in 2..=(k - 3) {
            let (s0, s1) = (rs[(j - 1) as usize], rs[(j + 1) as usize]);
            let fa = j as f64 / k as f64;
            let factor = a + delta * (-2.0 * fa.powf(3.0) + 3.0 * fa.powf(2.0));
            let (nx, ny) = left_normal(s0, s1);
            let mid = lerp(s0, s1, 0.5);
            let q = Pm {
                x: mid.x + nx * factor,
                y: mid.y + ny * factor,
                z: mid.z + 0.0 * factor,
                m: mid.m + 0.0 * factor,
            };
            push_colinear(&mut offset, q, 1e-6);
        }
        push_colinear(&mut offset, pd.p, 1e-6);
        trim_beginning(&mut us, &pu);
        trim_beginning(&mut ds, &pd);
        trim_self_intersections(&mut offset);
        let hits = crossings(&offset, &us);
        if hits.len() > 1 {
            let (pa, pb) = last_by_b(hits);
            trim_beginning(&mut offset, &pa);
            trim_beginning(&mut us, &pb);
        }
        let hits = crossings(&offset, &ds);
        if hits.len() > 1 {
            let (pa, pb) = last_by_b(hits);
            trim_end(&mut offset, &pa);
            trim_beginning(&mut ds, &pb);
        }
        if i == steps {
            filter_xy(&mut offset, tol);
        } else {
            st = offset.clone();
        }
    }
    offset
}

pub fn perp_signed(a: Pm, b: Pm, p: Pm) -> f64 {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let l = (dx * dx + dy * dy).sqrt();
    if l == 0.0 {
        return ((a.x - p.x).powi(2) + (a.y - p.y).powi(2)).sqrt();
    }
    ((0.0 - (p.x - a.x)) * dy + (p.y - a.y) * dx) / l
}

/// Offset between the upstream and downstream cross sections towards the
/// given cross-section points.
#[allow(clippy::too_many_arguments)]
pub fn section_offset(
    stream: &[Pm],
    us_at: &Pop,
    ds_at: &Pop,
    us_line: &[Pm],
    us_pt: &Pop,
    ds_line: &[Pm],
    ds_pt: &Pop,
) -> Vec<Pm> {
    let part = |line: &[Pm], at: &Pop, pt: &Pop| {
        if pop_less(at, pt) {
            point_subsection(line, at, pt)
        } else {
            let mut v = point_subsection(line, pt, at);
            v.reverse();
            v
        }
    };
    stream_offset(
        stream,
        &part(us_line, us_at, us_pt),
        &part(ds_line, ds_at, ds_pt),
    )
}

/// Missing or zero values: zeros become `zero_as`; NaNs take the previous
/// value, leading NaNs the first value (or `default`).
#[allow(clippy::needless_range_loop)]
pub fn fill_values(v: &mut [f32], default: f32, zero_as: f32) {
    let f = |x: f32| if x == 0.0 { zero_as } else { x };
    let mut prev = f32::NAN;
    let mut found = false;
    for i in 0..v.len() {
        v[i] = f(v[i]);
        if v[i].is_nan() && prev.is_nan() {
            for j in i + 1..v.len() {
                v[j] = f(v[j]);
                if !v[j].is_nan() {
                    prev = v[j];
                    found = true;
                    break;
                }
            }
            if !found {
                prev = default;
            }
            v[i] = prev;
        } else if v[i].is_nan() {
            v[i] = prev;
        } else {
            found = true;
            prev = v[i];
        }
    }
}

/// One system: its centerline, the joined profile and the control cross
/// sections (one per feature, at the feature's first station).
pub struct System {
    line: Vec<Pm>,
    profile: Profile,
    xs: Vec<ControlXs>,
}

pub fn build_system(features: &[&GroundLine]) -> System {
    let mut profile: Profile = Vec::new();
    let mut xs = Vec::new();
    let mut line = Vec::new();
    for f in features {
        let prof: Profile = f
            .profile
            .iter()
            .map(|p| (p[0] as f32, p[1] as f32))
            .collect();
        if profile.is_empty() {
            profile.push(prof[0]);
        }
        let base = profile[profile.len() - 1].0;
        let top = f.top_width as f32;
        let reach = f.max_reach as f32;
        xs.push(ControlXs {
            station: base + prof[0].0,
            elevation: prof[0].1,
            width: top,
            left_slope: f.left_slope as f32,
            right_slope: f.right_slope as f32,
            reach: if reach.is_nan() || reach <= 0.0 {
                top * 2.0
            } else {
                reach
            },
            transition: f.transition_percent as f32,
        });
        for p in &prof[1..] {
            profile.push((base + p.0, p.1));
        }
        line.extend(f.points.iter().map(|p| Pm::xy(p[0], p[1])));
    }
    System { line, profile, xs }
}

/// The five ribbons of a system (left toe, left ridge, centre, right ridge,
/// right toe), or `None` where RAS Mapper builds no TIN.
// Negated comparisons keep RAS Mapper's NaN behaviour (a NaN Transition
// Percent passes `!(tp <= 0)`).
#[allow(clippy::neg_cmp_op_on_partial_ord)]
pub fn system_ribbons(
    sys: &System,
    subtype: GroundLineSubtype,
    units: LengthUnits,
) -> Option<[Vec<Pm>; 5]> {
    section_ribbons(sys, subtype, units, None)
}

fn section_ribbons(
    sys: &System,
    subtype: GroundLineSubtype,
    units: LengthUnits,
    authored_sections: Option<&[[[f64; 2]; 2]]>,
) -> Option<[Vec<Pm>; 5]> {
    let legacy = authored_sections.is_some();
    let line = &sys.line;
    if line.len() < 2 {
        return None;
    }
    let total = length(line);
    let spacing = match units {
        LengthUnits::Feet => 100.0,
        LengthUnits::Meters => 100.0 * 0.3048,
    };
    let seed: Profile = sys.xs.iter().map(|x| (x.station, x.elevation)).collect();
    let profile = seeded_profile(&seed, &sys.profile, line, total, spacing, None);
    // Control cross sections by station (stable), lines at their stations.
    let mut xs: Vec<(ControlXs, Vec<Pm>)> = sys
        .xs
        .iter()
        .enumerate()
        .map(|(i, x)| {
            let l = if let Some(sections) = authored_sections {
                sections[i].iter().map(|&[x, y]| Pm::xy(x, y)).collect()
            } else if x.reach > 0.0 {
                xs_line(line, x.station, x.width, x.reach)
            } else {
                Vec::new()
            };
            (*x, l)
        })
        .collect();
    xs.sort_by(|a, b| {
        a.0.station
            .partial_cmp(&b.0.station)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    if let Some(last) = xs.last().cloned()
        && (last.0.station as f64) < total
    {
        let at = total as f32;
        let mut x = last.0;
        x.station = at;
        x.elevation = profile[profile.len() - 1].1;
        xs.push((x, xs_line(line, at, last.0.width, last.0.reach)));
    }
    // Merge the profile and the cross sections (a cross section's elevation
    // replaces the profile at its station).
    let mut cp: Profile = Vec::new();
    let mut p2: Profile = Vec::new();
    let mut sel: Vec<&(ControlXs, Vec<Pm>)> = Vec::new();
    let (mut i, mut j) = (0, 0);
    while i < profile.len() || j < xs.len() {
        if i < profile.len() && (j == xs.len() || profile[i].0 < xs[j].0.station) {
            cp.push(profile[i]);
            i += 1;
        } else {
            let x = &xs[j];
            cp.push((x.0.station, x.0.elevation));
            p2.push((x.0.station, x.0.elevation));
            sel.push(x);
            j += 1;
        }
        let last = cp[cp.len() - 1].0;
        while i < profile.len() && profile[i].0 <= last {
            i += 1;
        }
        while j < xs.len() && xs[j].0.station <= last {
            j += 1;
        }
    }
    let n = sel.len();
    let mut tw: Vec<f32> = sel.iter().map(|x| x.0.width).collect();
    let mut mr: Vec<f32> = sel.iter().map(|x| x.0.reach).collect();
    let mut ls: Vec<f32> = sel.iter().map(|x| x.0.left_slope).collect();
    let mut rs: Vec<f32> = sel.iter().map(|x| x.0.right_slope).collect();
    let tp: Vec<f32> = sel.iter().map(|x| x.0.transition).collect();
    fill_values(&mut tw, 0.0, 0.0);
    fill_values(&mut mr, 0.0, 0.0);
    fill_values(&mut ls, 3.0, 0.001);
    fill_values(&mut rs, 3.0, 0.001);
    for k in 0..n {
        if mr[k] == 0.0 {
            mr[k] = tw[k];
        } else if tw[k] > mr[k] {
            tw[k] = mr[k];
        }
    }
    // Transition stations: a cross section that changes the template ends
    // its section Top Width x Transition Percent before the next one.
    // Modern systems add a station for the width-based transition. Legacy sections
    // with a positive transition connect their respective templates directly.
    if !legacy && n >= 2 {
        for k in 0..=(n - 2).min(p2.len() - 2) {
            if !(tp[k] <= 0.0) && (tw[k] != tw[k + 1] || mr[k] != mr[k + 1]) {
                let (x, x2) = (p2[k].0, p2[k + 1].0);
                let s = f32_max(x, x2 - tw[k] * tp[k]);
                if !(s <= x) && !(s >= x2) && !cp.iter().any(|q| (q.0 - s).abs() <= 0.01) {
                    let v = query(&cp, s);
                    cp.push((s, v));
                }
            }
        }
    }
    sort_stations(&mut cp);
    if sel.iter().any(|x| x.1.len() < 2) {
        return None;
    }
    let mut xprof = Vec::with_capacity(n);
    for k in 0..n {
        if tw[k].is_nan() || (tw[k] == 0.0 && mr[k] == 0.0) {
            return None;
        }
        xprof.push(xs_profile(subtype, p2[k].1, tw[k], ls[k], rs[k], mr[k]));
    }
    match subtype {
        GroundLineSubtype::Channel => ls.iter_mut().for_each(|v| *v = -*v),
        GroundLineSubtype::Levee => rs.iter_mut().for_each(|v| *v = -*v),
    }
    let mm = m_fraction(line);
    let mut out: [Vec<Pm>; 4] = Default::default();
    let with_z = |l: &[Pm], prof: &Profile| -> Option<Vec<Pm>> {
        let len = length(l);
        let plen = (prof[prof.len() - 1].0 - prof[0].0) as f64;
        if (len - plen).abs() > 0.01 && plen > len {
            return None;
        }
        Some(z_from_profile(l, prof, len, true))
    };
    let set_m = |v: Vec<Pm>, m: f64| -> Vec<Pm> { v.into_iter().map(|p| Pm { m, ..p }).collect() };
    for m in 0..n.saturating_sub(1) {
        let x = p2[m].0;
        let us = set_m(with_z(&sel[m].1, &xprof[m])?, x as f64 / total);
        let x2 = p2[m + 1].0;
        let mut s2 = x2;
        let downstream = if legacy && tp[m] > 0.0 { m + 1 } else { m };
        if !legacy && tp[m] > 0.0 && (tw[m] != tw[m + 1] || mr[m] != mr[m + 1]) {
            s2 = f32_max(x, x2 - tw[m] * tp[m]);
        }
        let ds_line = if legacy && downstream != m {
            sel[downstream].1.clone()
        } else {
            xs_line(&mm, s2, tw[downstream], mr[downstream])
        };
        let ds = set_m(with_z(&ds_line, &xprof[downstream])?, s2 as f64 / total);
        let at = |hit: (f64, f64, usize, f64, usize, f64), st: f32| {
            let p = Pm {
                x: hit.0,
                y: hit.1,
                z: f64::NAN,
                m: st as f64 / total,
            };
            (
                Pop {
                    p,
                    seg: hit.2,
                    frac: hit.3,
                },
                Pop {
                    p,
                    seg: hit.4,
                    frac: hit.5,
                },
            )
        };
        let h0 = if m == 0 && x == 0.0 {
            (mm[0].x, mm[0].y, 0, 0.0, 0, 0.5)
        } else {
            *xs_crossings(&mm, &us).first()?
        };
        let (a0, b0) = at(h0, x);
        let h1 = if m == n - 2 {
            let k = mm.len() - 1;
            (mm[k].x, mm[k].y, k - 1, 1.0, 0, 0.5)
        } else {
            *xs_crossings(&mm, &ds).first()?
        };
        let (a1, b1) = at(h1, s2);
        let stream = point_subsection(&mm, &a0, &a1);
        let us_tot = length(&us);
        let ds_tot = length(&ds);
        let targets = [
            (first_pop(&us), first_pop(&ds)),
            (last_pop(&us), last_pop(&ds)),
            (
                pop_at_distance(&us, us_tot, xprof[m][1].0 as f64),
                pop_at_distance(&ds, ds_tot, xprof[downstream][1].0 as f64),
            ),
            (
                pop_at_distance(&us, us_tot, xprof[m][2].0 as f64),
                pop_at_distance(&ds, ds_tot, xprof[downstream][2].0 as f64),
            ),
        ];
        for (k, (up, dn)) in targets.iter().enumerate() {
            let o = if legacy && tp[m] > 0.0 {
                vec![up.p, dn.p]
            } else {
                section_offset(&stream, &b0, &b1, &us, up, &ds, dn)
            };
            if o.len() > 1 {
                out[k].extend(o);
            }
        }
    }
    let [mut lt, mut rt, mut lr, mut rr] = out;
    for v in [&mut lt, &mut lr, &mut rr, &mut rt] {
        let closed = v.len() >= 2 && is_ring(v, 0.01);
        let tail = if closed { v.pop() } else { None };
        trim_self_intersections(v);
        if let Some(t) = tail {
            v.push(t);
        }
    }
    let fr: Vec<f64> = cp.iter().map(|p| p.0 as f64 / total).collect();
    let station = |p: &Pm| (p.m * total) as f32;
    let ridge = |v: &[Pm]| -> Vec<Pm> {
        inject_fractions(v, &fr)
            .into_iter()
            .map(|p| Pm {
                z: query(&cp, station(&p)) as f64,
                ..p
            })
            .collect()
    };
    let along = |vals: &[f32]| -> Profile { p2.iter().zip(vals).map(|(a, &v)| (a.0, v)).collect() };
    let slope_at = |slopes: &Profile, s: f32| -> f64 {
        if !legacy {
            return query(slopes, s) as f64;
        }
        let i = slopes.partition_point(|p| p.0 <= s);
        if i == 0 || i == slopes.len() {
            return f64::from(slopes[i.saturating_sub(1)].1);
        }
        let (a, b) = (slopes[i - 1], slopes[i]);
        f64::from(a.1) + f64::from(b.1 - a.1) / f64::from(b.0 - a.0) * f64::from(s - a.0)
    };
    let (pmr, ptw, pls, prs) = (along(&mr), along(&tw), along(&ls), along(&rs));
    let toe = |v: &[Pm], slopes: &Profile, side: f64| -> Vec<Pm> {
        inject_fractions(v, &fr)
            .into_iter()
            .map(|p| {
                let s = station(&p);
                let q = query(&cp, s);
                let run = query(&pmr, s) / 2.0 - query(&ptw, s) / 2.0;
                Pm {
                    z: q as f64 + side * (run as f64 * (1.0 / slope_at(slopes, s))),
                    ..p
                }
            })
            .collect()
    };
    let centre = z_from_profile(&mm, &cp, total, false);
    Some([
        toe(&lt, &pls, -1.0),
        ridge(&lr),
        centre,
        ridge(&rr),
        toe(&rt, &prs, 1.0),
    ])
}

/// .NET `Math.Max` on binary32: NaN when either is NaN.
pub fn f32_max(a: f32, b: f32) -> f32 {
    if a > b || a.is_nan() { a } else { b }
}

/// Systems of a ground-line layer: named features joined end to start
/// (within 60 ft, same name, elevation type and Elev Pt Tolerance), in
/// joined order. Returns the system of each feature.
pub fn ground_line_systems(features: &[GroundLine]) -> (Vec<Option<usize>>, Vec<Vec<usize>>) {
    let n = features.len();
    let mut of: Vec<Option<usize>> = vec![None; n];
    let mut systems: Vec<Vec<usize>> = Vec::new();
    let first = |k: usize| Pm::xy(features[k].points[0][0], features[k].points[0][1]);
    let last = |k: usize| {
        let p = features[k].points[features[k].points.len() - 1];
        Pm::xy(p[0], p[1])
    };
    for i in 0..n {
        let name = features[i].system_name.trim();
        if of[i].is_some() || name.is_empty() {
            continue;
        }
        let id = systems.len();
        let mut chain = std::collections::VecDeque::from([i]);
        of[i] = Some(id);
        let joins = |k: usize, of: &[Option<usize>]| {
            k != i
                && of[k].is_none()
                && features[k].system_name.trim() == name
                && features[k].elevation_type == features[i].elevation_type
                && features[k].elev_pt_tolerance.to_bits()
                    == features[i].elev_pt_tolerance.to_bits()
        };
        for forward in [false, true] {
            let mut pt = if forward { last(i) } else { first(i) };
            loop {
                let mut best: Option<(usize, f64)> = None;
                for k in 0..n {
                    if !joins(k, &of) {
                        continue;
                    }
                    let d = dist(pt, if forward { first(k) } else { last(k) });
                    if d < SYSTEM_SEARCH_RADIUS && best.is_none_or(|b| d < b.1) {
                        best = Some((k, d));
                    }
                }
                let Some((k, _)) = best else { break };
                of[k] = Some(id);
                if forward {
                    chain.push_back(k);
                    pt = last(k);
                } else {
                    chain.push_front(k);
                    pt = first(k);
                }
            }
        }
        systems.push(chain.into_iter().collect());
    }
    (of, systems)
}

/// Build the five ribbons of a legacy levee from its authored cross sections.
pub(super) fn legacy_levee_tin(
    points: &[[f64; 2]],
    profile: Profile,
    sections: Vec<ControlXs>,
    section_lines: &[[[f64; 2]; 2]],
    units: LengthUnits,
) -> Option<CleanTin> {
    let system = System {
        line: points.iter().map(|&[x, y]| Pm::xy(x, y)).collect(),
        profile,
        xs: sections,
    };
    let ribbons = section_ribbons(
        &system,
        GroundLineSubtype::Levee,
        units,
        Some(section_lines),
    )?;
    if ribbons.iter().any(|line| line.len() < 2) {
        return None;
    }
    let mut tin = ribbon_tin(&ribbons, 0.01);
    // At an abrupt template change the ribbons can turn back on themselves.
    // Keep the diagonal and normalize the winding for TIN evaluation.
    for triangle in &mut tin.triangles {
        let [a, b, c] = triangle.map(|i| tin.points[i as usize]);
        let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        if area < 0.0 {
            triangle.swap(1, 2);
        }
    }
    Some(tin)
}

/// The ribbon TIN of one system.
pub fn system_tin(
    features: &[GroundLine],
    members: &[usize],
    subtype: GroundLineSubtype,
    units: LengthUnits,
) -> Option<CleanTin> {
    let fs: Vec<&GroundLine> = members.iter().map(|&k| &features[k]).collect();
    let sys = build_system(&fs);
    let ribbons = system_ribbons(&sys, subtype, units)?;
    Some(ribbon_tin(&ribbons, 0.01))
}

// ---------------------------------------------------------------------------
// Control points and polygon TINs
// ---------------------------------------------------------------------------

/// Nearest position on `line` (first segment at the smallest distance) and
/// that distance.
pub fn nearest_on(line: &[Pm], q: Pm) -> (Pop, f64) {
    let (mut best, mut seg) = (f64::MAX, 0);
    for i in 0..line.len() - 1 {
        let d = seg_distance(line[i], line[i + 1], q);
        if d < best {
            best = d;
            seg = i;
        }
    }
    let (a, b) = (line[seg], line[seg + 1]);
    let l = dist(a, b);
    let (p, t) = if l == 0.0 {
        (a, 0.0)
    } else {
        let along = ((b.x - a.x) * (q.x - a.x) + (b.y - a.y) * (q.y - a.y)) / l;
        if along < 0.0 {
            (a, 0.0)
        } else if along > l {
            (b, 1.0)
        } else {
            let t = along / dist(a, b);
            (lerp(a, b, t), t)
        }
    };
    (Pop { p, seg, frac: t }, best)
}

/// Distance along `line` to `at` (segment lengths summed in order).
pub fn distance_along(line: &[Pm], at: &Pop) -> f64 {
    let mut s = 0.0;
    for i in 0..at.seg {
        s += dist(line[i], line[i + 1]);
    }
    s + dist(line[at.seg], line[at.seg + 1]) * at.frac
}

/// Cumulative segment ends.
pub fn cumulative(line: &[Pm]) -> Vec<f64> {
    let mut out = Vec::with_capacity(line.len().saturating_sub(1));
    let mut s = 0.0;
    for w in line.windows(2) {
        s += dist(w[0], w[1]);
        out.push(s);
    }
    out
}

/// Distance along with precomputed cumulative lengths.
pub fn distance_along_fast(line: &[Pm], cum: &[f64], at: &Pop) -> f64 {
    let base = if at.seg > 0 { cum[at.seg - 1] } else { 0.0 };
    base + dist(line[at.seg], line[at.seg + 1]) * at.frac
}

/// Vertex `i` as RAS Mapper lists polyline vertices: the first at the start
/// of segment 0, the others at the end of the previous segment.
pub fn vertex_pop(line: &[Pm], i: usize) -> Pop {
    if i == 0 {
        Pop {
            p: line[0],
            seg: 0,
            frac: 0.0,
        }
    } else {
        Pop {
            p: line[i],
            seg: i - 1,
            frac: 1.0,
        }
    }
}

/// Control-point stations of a ground line: points within the Elev Pt
/// Tolerance of the centerline set the profile at their nearest station
/// (overriding stored stations); with no stored profile the ends take the
/// elevations of the first and last such point.
pub fn control_point_stations(
    keys: &mut Profile,
    stored_empty: bool,
    cps: &[ControlPoint],
    tol: f32,
    line: &[Pm],
    len: f64,
) {
    let has = |keys: &Profile, x: f32| keys.iter().any(|k| k.0 == x);
    let mut at_start = has(keys, 0.0);
    let mut at_end = has(keys, len as f32);
    let (mut lo_v, mut lo_s, mut hi_v, mut hi_s) = (0.0_f32, f64::MAX, 0.0_f32, f64::MIN);
    let (first, last) = (line[0], line[line.len() - 1]);
    for cp in control_point_query_order(cps, tol, line)
        .into_iter()
        .map(|i| &cps[i as usize])
    {
        if cp.elevation.is_nan() {
            continue;
        }
        let e = cp.elevation as f32;
        let (at, d) = nearest_on(line, Pm::xy(cp.x, cp.y));
        if d <= tol as f64 {
            let s = distance_along(line, &at);
            let k = s as f32;
            match keys.iter_mut().find(|q| q.0 == k) {
                Some(q) => q.1 = e,
                None => keys.push((k, e)),
            }
            if s < lo_s {
                lo_s = s;
                lo_v = e;
            }
            if s > hi_s {
                hi_s = s;
                hi_v = e;
            }
            if at.p.x == first.x && at.p.y == first.y {
                at_start = true;
            }
            if at.p.x == last.x && at.p.y == last.y {
                at_end = true;
            }
        }
    }
    if !cps.is_empty() && stored_empty {
        if !at_start && !has(keys, 0.0) {
            keys.push((0.0, lo_v));
        }
        if !at_end {
            let (at, _) = nearest_on(line, last);
            let s = distance_along(line, &at) as f32;
            if !has(keys, s) {
                keys.push((s, hi_v));
            }
        }
    }
}

/// The control points a ground line considers, in native order: the layer's
/// quadtree queried with the line's extent grown by 2 x Elev Pt Tolerance on every side. Later
/// points overwrite earlier ones at a shared station, so this order picks the winner.
pub fn control_point_query_order(cps: &[ControlPoint], tol: f32, line: &[Pm]) -> Vec<u32> {
    let (mut x0, mut x1, mut y0, mut y1) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for p in line {
        x0 = x0.min(p.x);
        x1 = x1.max(p.x);
        y0 = y0.min(p.y);
        y1 = y1.max(p.y);
    }
    let g = 2.0 * tol as f64;
    let tree = super::quadtree::QuadTree::new(cps.iter().map(|c| [c.x, c.y]).collect());
    tree.query(x0 - g, x1 + g, y0 - g, y1 + g)
}

/// Douglas-Peucker filter of a profile in binary32 (first and last kept). 7.0.1 preprocessing
/// evaluates the cross product in binary32; fast-map's RAS Mapper exports need binary64.
/// The two disagree near 1,650 ft (see `profile_filter_is_binary32_in_preprocessing`).
pub fn profile_filter(p: &Profile, tol: f32) -> Profile {
    let n = p.len();
    let mut keep = Vec::new();
    if n > 0 {
        keep.push(0);
    }
    if n > 1 {
        keep.push(n - 1);
    }
    fn dp(p: &Profile, first: usize, last: usize, tol: f32, keep: &mut Vec<usize>) {
        if last - first <= 1 {
            return;
        }
        let (a, b) = (p[first], p[last]);
        let d3 = (((b.0 - a.0) as f64).powi(2) + ((b.1 - a.1) as f64).powi(2)).sqrt() as f32;
        let (mut best, mut at) = (0.0_f32, 0);
        for (i, q) in p.iter().enumerate().take(last).skip(first + 1) {
            let v =
                (a.0 * b.1 + b.0 * q.1 + q.0 * a.1 - b.0 * a.1 - q.0 * b.1 - a.0 * q.1).abs() / d3;
            if v > best {
                best = v;
                at = i;
            }
        }
        if best > tol {
            keep.push(at);
            dp(p, first, at, tol, keep);
            dp(p, at, last, tol, keep);
        }
    }
    if n > 1 {
        dp(p, 0, n - 1, tol, &mut keep);
    }
    keep.sort_unstable();
    keep.iter().map(|&i| p[i]).collect()
}

/// Sample elevations from a station-elevation profile over an explicit segment list
/// (supports both single-part rings and multi-part polygons without inter-part jumps).
fn z_from_profile_segments(segs: &[(Pm, Pm)], prof: &[(f32, f32)], total: f64) -> Vec<Pm> {
    if segs.is_empty() {
        return Vec::new();
    }
    if prof.len() < 2 {
        let mut out = vec![segs[0].0];
        out.extend(segs.iter().map(|s| s.1));
        return out;
    }
    let nseg = segs.len();
    let mut out = vec![Pm {
        z: query(prof, 0.0) as f64,
        m: 0.0,
        ..segs[0].0
    }];
    let (mut k, mut seg, mut cum) = (1usize, 0usize, 0.0f64);
    let mut walk_seg = 0usize;
    let mut walk_sum = 0.0f64;
    loop {
        let rel = if k < prof.len() - 1 {
            (prof[k].0 as f64 - cum) as f32
        } else {
            f32::MAX
        };
        let (a, b) = segs[seg];
        let l = dist(a, b);
        let vertex = |cum: f64| {
            let s = (l + cum) as f32;
            Pm {
                z: query(prof, s) as f64,
                m: s as f64,
                ..b
            }
        };
        if (rel as f64 - l).abs() < 1e-5 {
            out.push(vertex(cum));
            cum += l;
            k += 1;
            seg += 1;
            if seg == nseg {
                break;
            }
        } else if (rel as f64) < l {
            let target = rel as f64 + cum;
            let q = if target <= 0.0 {
                segs[0].0
            } else if target >= total {
                segs[nseg - 1].1
            } else {
                while walk_seg < nseg {
                    let sl = dist(segs[walk_seg].0, segs[walk_seg].1);
                    if target <= walk_sum + sl || walk_seg + 1 == nseg {
                        break;
                    }
                    walk_sum += sl;
                    walk_seg += 1;
                }
                let (wa, wb) = segs[walk_seg];
                let sl = dist(wa, wb);
                let f = if sl > 0.0 {
                    (target - walk_sum) / sl
                } else {
                    0.0
                };
                Pm::xy(wa.x + (wb.x - wa.x) * f, wa.y + (wb.y - wa.y) * f)
            };
            out.push(Pm {
                x: q.x,
                y: q.y,
                z: prof[k].1 as f64,
                m: prof[k].0 as f64,
            });
            k += 1;
        } else {
            out.push(vertex(cum));
            cum += l;
            seg += 1;
            if seg == nseg {
                break;
            }
        }
    }
    out
}

/// Nearest point on an explicit segment list.
fn nearest_on_segments(segs: &[(Pm, Pm)], p: Pm) -> (Pop, f64) {
    let mut best_d = f64::MAX;
    let mut best_seg = 0usize;
    let mut best_frac = 0.0f64;
    let mut best_pt = segs[0].0;
    for (i, &(a, b)) in segs.iter().enumerate() {
        let (dx, dy) = (b.x - a.x, b.y - a.y);
        let l2 = dx * dx + dy * dy;
        let f = if l2 > 0.0 {
            (((p.x - a.x) * dx + (p.y - a.y) * dy) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let q = Pm::xy(a.x + f * dx, a.y + f * dy);
        let d = dist(p, q);
        if d < best_d {
            best_d = d;
            best_seg = i;
            best_frac = f;
            best_pt = q;
        }
    }
    (
        Pop {
            p: best_pt,
            seg: best_seg,
            frac: best_frac,
        },
        best_d,
    )
}

/// The perimeter's points with z from the perimeter profile; vertices before
/// the first or after the last station interpolate across the ring's start.
pub fn perimeter_points_segments(segs: &[(Pm, Pm)], prof: &Profile) -> Option<Vec<Pm>> {
    let len0: f64 = segs.iter().map(|&(a, b)| dist(a, b)).sum();
    if prof.len() >= 2 {
        let plen = (prof[prof.len() - 1].0 - prof[0].0) as f64;
        if (len0 - plen).abs() > 0.01 && plen > len0 {
            return None;
        }
    }
    let line = z_from_profile_segments(segs, prof, len0);
    let total = length(&line);
    let cum = cumulative(&line);
    let key = |p: &Pm| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits(), p.m.to_bits()];
    let mut map = std::collections::HashMap::new();
    for i in 0..line.len() {
        map.insert(key(&line[i]), vertex_pop(&line, i));
    }
    let (p0, pn) = (prof[0], prof[prof.len() - 1]);
    let wrap: Profile = vec![pn, (total as f32 + p0.0, p0.1)];
    let mut out = line.clone();
    for (j, p) in line.iter().enumerate() {
        let at = map[&key(p)];
        let s = distance_along_fast(&line, &cum, &at) as f32;
        if s <= p0.0 {
            out[j].z = query(&wrap, (total + s as f64) as f32) as f64;
        } else if s > pn.0 {
            out[j].z = query(&wrap, s) as f64;
        } else {
            out[j].z = query(prof, s) as f64;
        }
    }
    Some(out)
}

/// The perimeter's points with z from the perimeter profile (single ring convenience wrapper).
pub fn perimeter_points(ring: &[Pm], prof: &Profile) -> Option<Vec<Pm>> {
    let segs: Vec<(Pm, Pm)> = ring.windows(2).map(|w| (w[0], w[1])).collect();
    perimeter_points_segments(&segs, prof)
}

/// Whether a polygon needs RAS Mapper's perimeter TIN rather than the
/// constant fill: boundary elevations, shape Z, or a control point inside.
pub fn polygon_needs_tin(f: &Polygon, cps: &[ControlPoint]) -> bool {
    f.generate_boundary
        || f.use_shape_z
        || cps
            .iter()
            .any(|c| !c.elevation.is_nan() && point_in_rings(&f.rings, c.x, c.y))
}

/// The perimeter TIN of a polygon (single-part or multi-part).
pub fn polygon_tin(
    f: &Polygon,
    cps: &[ControlPoint],
    units: LengthUnits,
    name: &str,
    v66: bool,
) -> Result<Option<CleanTin>, MapError> {
    if f.rings.is_empty() {
        return Ok(None);
    }
    // Build per-part rings (closing a single-part ring if unclosed, and leaving
    // multi-part rings as stored).
    let mut parts: Vec<Vec<Pm>> = Vec::with_capacity(f.rings.len());
    if f.rings.len() == 1 {
        let mut ring: Vec<Pm> = f.rings[0].iter().map(|p| Pm::xy(p[0], p[1])).collect();
        if f.use_shape_z && !f.generate_boundary {
            if f.vertex_z.len() != ring.len() {
                return Err(MapError::Unsupported(format!(
                    "polygon layer {name:?}: shape Z needs one vertex_z per ring vertex"
                )));
            }
            if f.vertex_z.iter().any(|z| !z.is_finite()) {
                return Err(MapError::Unsupported(format!(
                    "polygon layer {name:?}: shape Z requires finite vertex_z coordinates"
                )));
            }
            for (p, z) in ring.iter_mut().zip(&f.vertex_z) {
                p.z = *z;
            }
        }
        if ring.is_empty() {
            return Ok(None);
        }
        let (a, b) = (ring[0], ring[ring.len() - 1]);
        if !(a.x == b.x && a.y == b.y) {
            ring.push(a);
        }
        // A valid closed ring needs at least 4 points.
        if ring.len() < 4 {
            return Ok(None);
        }
        parts.push(ring);
    } else {
        if f.use_shape_z {
            return Err(MapError::Unsupported(format!(
                "polygon layer {name:?}: multi-part polygon with shape-file Z elevations (native throws IndexOutOfRangeException)"
            )));
        }
        for r in &f.rings {
            parts.push(r.iter().map(|p| Pm::xy(p[0], p[1])).collect());
        }
        let total_pts: usize = parts.iter().map(Vec::len).sum();
        if total_pts < 4 {
            return Ok(None);
        }
    }

    // Native `Polyline` segment list across parts (`_segmentPointAIndex` omits inter-part jumps).
    let mut segs: Vec<(Pm, Pm)> = Vec::new();
    for part in &parts {
        for w in part.windows(2) {
            segs.push((w[0], w[1]));
        }
    }
    if segs.is_empty() {
        return Ok(None);
    }
    let mut cum: Vec<f64> = Vec::with_capacity(segs.len());
    let mut total = 0.0f64;
    for &(a, b) in &segs {
        total += dist(a, b);
        cum.push(total);
    }
    let seg_dist_along = |at: &Pop| -> f64 {
        let base = if at.seg > 0 { cum[at.seg - 1] } else { 0.0 };
        base + dist(segs[at.seg].0, segs[at.seg].1) * at.frac
    };

    let si = units == LengthUnits::Meters;
    let tol = f.elev_pt_tolerance as f32;
    let mut pf: Profile = Vec::new();
    let mut stations: Vec<f64> = Vec::new();
    let mut mass: Vec<[f64; 3]> = Vec::new();
    let mut on_perimeter = 0;
    for c in cps {
        if c.elevation.is_nan() {
            continue;
        }
        let e = c.elevation as f32;
        if point_in_rings(&f.rings, c.x, c.y) {
            mass.push([c.x, c.y, e as f64]);
            continue;
        }
        let (at, d) = nearest_on_segments(&segs, Pm::xy(c.x, c.y));
        if f.generate_boundary && !f.use_shape_z && d <= tol as f64 {
            let s = seg_dist_along(&at);
            if !stations.contains(&s) {
                pf.push((s as f32, e));
                stations.push(s);
                on_perimeter += 1;
            }
        }
    }
    if f.use_shape_z && !f.generate_boundary {
        let ring = &parts[0];
        for i in 0..ring.len() {
            let s = seg_dist_along(&vertex_pop(ring, i));
            if !stations.contains(&s) {
                pf.push((s as f32, ring[i].z as f32));
                stations.push(s);
            }
        }
    } else if f.generate_boundary && on_perimeter == 0 {
        if v66 {
            return Err(MapError::Unsupported(format!(
                "polygon layer {name:?}: HEC-RAS 6.6 samples boundary elevations from the terrain (not qualified)"
            )));
        }
        if f.profile.is_empty() {
            return Err(MapError::Unsupported(format!(
                "polygon layer {name:?}: boundary elevations sampled from the terrain (no stored profile, no perimeter control point) are not qualified"
            )));
        }
        for p in &f.profile {
            let x = p[0] as f32;
            if !stations.contains(&(x as f64)) {
                pf.push((x, p[1] as f32));
                stations.push(x as f64);
            }
        }
    }
    if pf.is_empty() {
        if f.elevation.is_nan() {
            return Ok(None);
        }
        let v = f.elevation as f32;
        pf.push((0.0, v));
        pf.push((total as f32, v));
    }
    sort_stations(&mut pf);
    let ftol = if si { 0.01_f32 * 0.3048 } else { 0.01_f32 };
    let pf = profile_filter(&pf, ftol);
    let Some(pts) = perimeter_points_segments(&segs, &pf) else {
        return Err(MapError::Unsupported(format!(
            "polygon layer {name:?}: a perimeter profile longer than the perimeter is not qualified"
        )));
    };
    let mut perim: Vec<[f64; 3]> = pts.iter().map(|p| [p.x, p.y, p.z]).collect();
    // Close the flattened perimeter ring by repeating the first vertex if the endpoints differ.
    if let (Some(&first), Some(&last)) = (perim.first(), perim.last())
        && (first[0] != last[0] || first[1] != last[1])
    {
        perim.push(first);
    }
    let ttol = if si { 0.1_f32 * 0.3048 } else { 0.1_f32 } as f64;
    Ok(export_tin::perimeter_tin(&perim, &mass, ttol).ok())
}

// ---------------------------------------------------------------------------
// Application
// ---------------------------------------------------------------------------

pub fn point_in_rings(rings: &[Vec<[f64; 2]>], x: f64, y: f64) -> bool {
    let mut inside = false;
    for ring in rings {
        let n = ring.len();
        let mut j = n - 1;
        for i in 0..n {
            let (xi, yi) = (ring[i][0], ring[i][1]);
            let (xj, yj) = (ring[j][0], ring[j][1]);
            if (yi > y) != (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi {
                inside = !inside;
            }
            j = i;
        }
    }
    inside
}

pub fn ellipse_contains(f: &Ellipse, x: f64, y: f64) -> bool {
    let (dx, dy) = (x - f.center[0], y - f.center[1]);
    if f.radius_x == f.radius_y {
        return (dx * dx + dy * dy).sqrt() <= f.radius_x;
    }
    let a = (0.0 - f.rotation) * std::f64::consts::PI / 180.0;
    let (c, s) = (a.cos(), a.sin());
    let u = (c * dx + s * dy).powi(2);
    let v = (s * dx - c * dy).powi(2);
    u / (f.radius_x * f.radius_x) + v / (f.radius_y * f.radius_y) <= 1.0
}

/// The Stage 1 footprint of a ground line: the
/// centreline de-duplicated and filtered at the maximum reach / 32, offset to both sides at
/// the maximum reach / 2, square ends, closed. Not buffered.
pub fn ground_line_footprint(points: &[[f64; 2]], max_reach: f64) -> Option<Vec<[f64; 2]>> {
    let line: Vec<Pm> = points.iter().map(|p| Pm::xy(p[0], p[1])).collect();
    let mut stream = dedupe_xy(&line, 0.001_f32 as f64);
    if stream.len() < 2 {
        return None;
    }
    filter_xy(&mut stream, max_reach / 32.0);
    // the native routine: the perpendicular is divided by the native routine, Math.Pow based.
    let (left, right) = simple_offset_pow(&stream, max_reach, true);
    if left.len() < 2 || right.len() < 2 {
        return None;
    }
    let mut ring: Vec<[f64; 2]> = left.iter().map(|p| [p.x, p.y]).collect();
    ring.extend(right.iter().rev().map(|p| [p.x, p.y]));
    ring.push(ring[0]);
    Some(ring)
}

/// The centreline length as fast-map computes it.
pub fn centerline_length(points: &[[f64; 2]]) -> f64 {
    let line: Vec<Pm> = points.iter().map(|p| Pm::xy(p[0], p[1])).collect();
    length(&line)
}

#[cfg(test)]
mod profile_filter_tests {
    use super::profile_filter;

    #[test]
    fn profile_filter_is_binary32_in_preprocessing() {
        // fast-map round 2's Bald Eagle stations: 0.0112 off the chord in binary32 cross
        // products (kept), 0.0008 in binary64 (dropped by RAS Mapper's exports). The workstream L
        // preprocessing oracles reproduce only with binary32.
        let p = vec![
            (1331.081_f32, 1654.9594_f32),
            (1345.6074, 1654.344),
            (1353.357, 1654.0145),
        ];
        assert_eq!(profile_filter(&p, 0.01), p);
    }
}

#[cfg(test)]
#[test]
fn legacy_66_only_omits_splits_for_generated_channel_profiles() {
    let f = GroundLine {
        elevation_type: ElevationType::SetIfLower,
        top_width: 4.0,
        left_slope: 3.0,
        right_slope: 3.0,
        max_reach: 20.0,
        points: vec![[0.0, 0.0], [250.0, 0.0]],
        profile: vec![[0.0, 10.0], [250.0, 12.0]],
        system_name: String::new(),
        transition_percent: 0.0,
        elev_pt_tolerance: 0.0,
    };
    let endpoints = [(0.0, 10.0), (250.0, 12.0)];
    let stations = |legacy, default| {
        let tin = ground_line_tin_for_release(
            &f,
            GroundLineSubtype::Channel,
            LengthUnits::Feet,
            &[],
            default,
            legacy,
        )
        .unwrap();
        let mut xs: Vec<_> = tin.points.iter().map(|p| p[0]).collect();
        xs.sort_by(f64::total_cmp);
        xs.dedup();
        xs
    };
    assert_eq!(stations(true, Some(&endpoints)), [0.0, 250.0]);
    let modern = stations(false, Some(&endpoints));
    assert!(modern.len() > 2);
    assert_eq!(stations(true, None), modern);
    assert_eq!(stations(false, None), modern);
}

#[cfg(test)]
#[test]
fn legacy_levee_uses_authored_sections_and_ribbon_winding() {
    let start = ControlXs {
        station: 20.0,
        elevation: 100.0,
        width: 8.0,
        left_slope: 3.0,
        right_slope: 2.0,
        reach: 20.0,
        transition: 20.0,
    };
    let downstream = ControlXs {
        station: 60.0,
        elevation: 104.0,
        width: 12.0,
        reach: 24.0,
        ..start
    };
    let tin = legacy_levee_tin(
        &[[0.0, 0.0], [80.0, 0.0]],
        vec![(0.0, 98.0), (40.0, 102.0), (80.0, 106.0)],
        vec![start, downstream],
        &[[[20.0, 10.0], [20.0, -10.0]], [[60.0, 12.0], [60.0, -12.0]]],
        LengthUnits::Feet,
    )
    .unwrap();
    // The crest extends to the ends, while the side ribbons start at the
    // first cross section and transition to the next template.
    for p in [
        [0.0, 0.0, 98.0],
        [20.0, 10.0, 96.0],
        [40.0, 11.0, 100.0],
        [80.0, 0.0, 106.0],
    ] {
        assert!(
            tin.points.iter().any(|v| {
                (v[0] - p[0]).abs() < 1e-5 && (v[1] - p[1]).abs() < 1e-5 && v[2] == p[2]
            }),
            "missing {p:?}: {:?}",
            tin.points
        );
    }
    assert!(!tin.triangles.is_empty());
    for triangle in tin.triangles {
        let [a, b, c] = triangle.map(|i| tin.points[i as usize]);
        assert!((b[0] - a[0]) * (c[1] - a[1]) > (b[1] - a[1]) * (c[0] - a[0]));
    }
}
