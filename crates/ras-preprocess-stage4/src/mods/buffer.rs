//! The Stage 1 footprint of a polygon modification: the polygon buffered outward by 1e-5
//! through Clipper on an integer grid of 1e-5.
//!
//! 1. The stored vertices, in reverse order, become Clipper integers by truncation toward zero
//!    of `x * 1e5` and `y * 1e5`.
//! 2. Clipper 6's `ClipperOffset` (closed polygon, square joins, arc tolerance 0.25) offsets the
//!    ring by one integer unit. This is written here from Clipper 6.4.2's published algorithm
//!    (Angus Johnson, Boost Software License 1.0).
//! 3. The offset paths are unioned with fill rule Positive ([`super::clipper`]).
//! 4. The result is multiplied by the binary64 reciprocal 1 / 1e5 and each ring
//!    is reversed and closed.

use super::clipper::{ClipType, Clipper, IntPoint, Path, Paths, PolyFillType, PolyType, area};

/// The precision shift of the buffer (1 integer unit = 1e-5).
pub const SHIFT: f64 = 1e5;

/// `ClipperOffset.Round`: half away from zero.
#[inline]
fn round(v: f64) -> i64 {
    if v < 0.0 {
        (v - 0.5) as i64
    } else {
        (v + 0.5) as i64
    }
}

#[derive(Clone, Copy, Debug)]
struct DPoint {
    x: f64,
    y: f64,
}

/// `ClipperOffset.GetUnitNormal`.
fn unit_normal(a: IntPoint, b: IntPoint) -> DPoint {
    let mut dx = (b.x - a.x) as f64;
    let mut dy = (b.y - a.y) as f64;
    if dx == 0.0 && dy == 0.0 {
        return DPoint { x: 0.0, y: 0.0 };
    }
    let f = 1.0 / (dx * dx + dy * dy).sqrt();
    dx *= f;
    dy *= f;
    DPoint { x: dy, y: -dx }
}

/// One closed polygon offset by `delta` with square joins (`ClipperOffset.DoOffset` for a
/// single `etClosedPolygon` node).
fn offset_closed_square(src: &[IntPoint], delta: f64) -> Path {
    let len = src.len();
    let mut normals = Vec::with_capacity(len);
    for j in 0..len - 1 {
        normals.push(unit_normal(src[j], src[j + 1]));
    }
    normals.push(unit_normal(src[len - 1], src[0]));
    let mut dest: Path = Vec::with_capacity(len * 2);
    // Clipper 6.4.2 returns early at a near-straight vertex without updating the previous-edge
    // index `k`; updating it breaks 10 faces of case p7t.
    let mut k = len - 1;
    for j in 0..len {
        let (nk, nj) = (normals[k], normals[j]);
        let mut sin_a = nk.x * nj.y - nj.x * nk.y;
        if (sin_a * delta).abs() < 1.0 {
            let cos_a = nk.x * nj.x + nj.y * nk.y;
            if cos_a > 0.0 {
                dest.push(IntPoint::new(
                    round(src[j].x as f64 + nk.x * delta),
                    round(src[j].y as f64 + nk.y * delta),
                ));
                continue;
            }
        } else if sin_a > 1.0 {
            sin_a = 1.0;
        } else if sin_a < -1.0 {
            sin_a = -1.0;
        }
        if sin_a * delta < 0.0 {
            dest.push(IntPoint::new(
                round(src[j].x as f64 + nk.x * delta),
                round(src[j].y as f64 + nk.y * delta),
            ));
            dest.push(src[j]);
            dest.push(IntPoint::new(
                round(src[j].x as f64 + nj.x * delta),
                round(src[j].y as f64 + nj.y * delta),
            ));
        } else {
            // DoSquare.
            let dx = (sin_a.atan2(nk.x * nj.x + nk.y * nj.y) / 4.0).tan();
            dest.push(IntPoint::new(
                round(src[j].x as f64 + delta * (nk.x - nk.y * dx)),
                round(src[j].y as f64 + delta * (nk.y + nk.x * dx)),
            ));
            dest.push(IntPoint::new(
                round(src[j].x as f64 + delta * (nj.x + nj.y * dx)),
                round(src[j].y as f64 + delta * (nj.y - nj.x * dx)),
            ));
        }
        k = j;
    }
    dest
}

/// `ClipperOffset.AddPath` for a closed polygon: closing and consecutive duplicates dropped.
/// Also returns the index of its lowest vertex (max Y, then min X).
fn add_path(path: &[IntPoint]) -> Option<(Path, usize)> {
    if path.is_empty() {
        return None;
    }
    let mut high = path.len() - 1;
    while high > 0 && path[0] == path[high] {
        high -= 1;
    }
    let mut poly: Path = vec![path[0]];
    let (mut j, mut k) = (0usize, 0usize);
    for &p in &path[1..=high] {
        if poly[j] != p {
            j += 1;
            poly.push(p);
            if p.y > poly[k].y || (p.y == poly[k].y && p.x < poly[k].x) {
                k = j;
            }
        }
    }
    if j < 2 {
        return None;
    }
    Some((poly, k))
}

/// Buffer `rings` (each a list of stored vertices, closed or not) outward by `delta` integer
/// units. Returns the buffered rings in model coordinates, each closed (first point repeated).
pub fn buffer_polygon(rings: &[Vec<[f64; 2]>], delta: f64) -> Vec<Vec<[f64; 2]>> {
    // Native `GeoProcessing::BufferPolygon` calls `ConvertSimplePolygonToClipperPoints`, which
    // iterates `MultiPoint` from `Count - 1` down to `0` across ALL parts flattened into one
    // single path, and passes that single path to `ClipperOffset.AddPath(..., jtSquare, etClosedPolygon)`.
    let ints: Path = rings
        .iter()
        .flatten()
        .rev()
        .map(|p| IntPoint::new((p[0] * SHIFT) as i64, (p[1] * SHIFT) as i64))
        .collect();
    let Some((mut poly, _)) = add_path(&ints) else {
        return Vec::new();
    };
    if area(&poly) < 0.0 {
        poly.reverse();
    }
    let dest: Paths = if poly.len() >= 3 {
        vec![offset_closed_square(&poly, delta)]
    } else {
        Vec::new()
    };
    let mut c = Clipper::new();
    for d in &dest {
        let _ = c.add_path(d, PolyType::Subject, true);
    }
    let mut sol: Paths = Vec::new();
    if c.execute(
        ClipType::Union,
        &mut sol,
        PolyFillType::Positive,
        PolyFillType::Positive,
    )
    .is_err()
    {
        return Vec::new();
    }
    sol.into_iter()
        .map(|p| {
            // Integer × (1 / 1e5) in binary64, not integer / 1e5: the two differ
            // by one ulp on some coordinates (workstream R, o_g4t face 32).
            let inv = 1.0 / SHIFT;
            let mut r: Vec<[f64; 2]> = p
                .iter()
                .rev()
                .map(|q| [q.x as f64 * inv, q.y as f64 * inv])
                .collect();
            if let Some(&f) = r.first() {
                r.push(f);
            }
            r
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn square_grows_by_one_unit() {
        let sq = vec![vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 0.0],
        ]];
        let b = buffer_polygon(&sq, 1.0);
        assert_eq!(b.len(), 1);
        let (mut mnx, mut mxx) = (f64::MAX, f64::MIN);
        for p in &b[0] {
            mnx = mnx.min(p[0]);
            mxx = mxx.max(p[0]);
        }
        assert_eq!(mnx, -1e-5);
        // Integer × (1 / 1e5), one ulp above the quotient 1000001 / 1e5.
        assert_eq!(mxx, 1_000_001.0 * (1.0 / SHIFT));
        assert_eq!(mxx, 10.000010000000001);
        assert_ne!(mxx, 1_000_001.0 / SHIFT);
    }

    #[test]
    fn multipart_flattens_into_single_buffered_path() {
        // Native `GeoProcessing::BufferPolygon` flattens all parts into a single Clipper path,
        // producing a zero-width bridge that buffers to a 2e-5 strip connecting the parts.
        let islands = vec![
            vec![
                [0.0, 0.0],
                [10.0, 0.0],
                [10.0, 10.0],
                [0.0, 10.0],
                [0.0, 0.0],
            ],
            vec![
                [20.0, 0.0],
                [30.0, 0.0],
                [30.0, 10.0],
                [20.0, 10.0],
                [20.0, 0.0],
            ],
        ];
        let b = buffer_polygon(&islands, 1.0);
        assert_eq!(b.len(), 1);
        let (mut mnx, mut mxx) = (f64::MAX, f64::MIN);
        for p in &b[0] {
            mnx = mnx.min(p[0]);
            mxx = mxx.max(p[0]);
        }
        assert_eq!(mnx, -1e-5);
        assert_eq!(mxx, 3_000_001.0 * (1.0 / SHIFT));
    }
}
