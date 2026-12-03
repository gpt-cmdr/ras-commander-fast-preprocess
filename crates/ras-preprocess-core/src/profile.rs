//! Station–elevation profile primitives with the native float semantics.

/// One profile vertex: `x` is the station along the face, `y` the elevation (or, for a
/// face Manning's *n* profile, the roughness value). Layout matches one row of the
/// packed `Faces Profile Values` dataset, so `&[[f32; 2]]` can be reinterpreted cheaply.
#[derive(Clone, Copy, Debug, PartialEq, Default)]
#[repr(C)]
pub struct Point {
    pub x: f32,
    pub y: f32,
}

impl Point {
    #[inline]
    pub const fn new(x: f32, y: f32) -> Self {
        Self { x, y }
    }

    /// A vertex is undefined when either coordinate is NaN.
    #[inline]
    pub fn is_undefined(&self) -> bool {
        self.x.is_nan() || self.y.is_nan()
    }

    /// Native segment length: the coordinate differences are taken in binary32, squared
    /// and summed in binary64 (`Pow(d, 2.0)` is exact for a binary32 `d`), square-rooted
    /// in binary64, then rounded once to binary32.
    #[inline]
    pub fn distance_to(&self, other: &Point) -> f32 {
        let dx = (other.x - self.x) as f64;
        let dy = (other.y - self.y) as f64;
        (dx * dx + dy * dy).sqrt() as f32
    }

    #[inline]
    fn bit_equal(&self, x: f32, y: f32) -> bool {
        self.x == x && self.y == y
    }
}

/// Converts packed `[station, elevation]` rows into points.
pub fn points_from_rows(rows: &[[f32; 2]]) -> Vec<Point> {
    rows.iter().map(|r| Point::new(r[0], r[1])).collect()
}

/// Minimum `y` over defined vertices; NaN when there are none (or when every value is
/// `f32::MAX`, which the native sentinel test also treats as "none").
pub fn min_y(points: &[Point]) -> f32 {
    let mut m = f32::MAX;
    for p in points {
        if !p.is_undefined() && p.y < m {
            m = p.y;
        }
    }
    if m < f32::MAX { m } else { f32::NAN }
}

/// Maximum `y` over defined vertices. The native sentinel check compares against
/// `f32::MAX` (not `f32::MIN`), so an empty profile returns `f32::MIN`, as natively.
pub fn max_y(points: &[Point]) -> f32 {
    let mut m = f32::MIN;
    for p in points {
        if !p.is_undefined() && p.y > m {
            m = p.y;
        }
    }
    if m < f32::MAX { m } else { f32::NAN }
}

/// Appends a vertex unless it repeats the previous one exactly.
fn add_new(out: &mut Vec<Point>, x: f32, y: f32) {
    match out.last() {
        Some(last) if last.bit_equal(x, y) => {}
        _ => out.push(Point::new(x, y)),
    }
}

/// Clips one profile segment to `[left, right]` and appends it. Returns `false` when the
/// segment is a vertical wall sitting on the right bound (the native walk stops there).
fn clip_segment(out: &mut Vec<Point>, a: Point, b: Point, left: f32, right: f32) -> bool {
    if a.x == b.x {
        // Vertical wall. On the left bound only a falling wall is kept and anything
        // collected before it is discarded; on the right bound only a rising wall is kept.
        if a.x == left {
            out.clear();
            if a.y > b.y {
                add_new(out, a.x, a.y);
                add_new(out, b.x, b.y);
            }
        } else {
            if a.x == right {
                if a.y < b.y {
                    add_new(out, a.x, a.y);
                    add_new(out, b.x, b.y);
                }
                return false;
            }
            add_new(out, a.x, a.y);
            add_new(out, b.x, b.y);
        }
    } else if a.x >= left && b.x <= right {
        add_new(out, a.x, a.y);
        add_new(out, b.x, b.y);
    } else {
        // Partially inside: interpolate the end(s) that cross a bound, using the binary32
        // slope from the left vertex.
        let slope = (b.y - a.y) / (b.x - a.x);
        if a.x < left {
            add_new(out, left, a.y + slope * (left - a.x));
        } else {
            add_new(out, a.x, a.y);
        }
        if b.x > right {
            add_new(out, right, a.y + slope * (right - a.x));
        } else {
            add_new(out, b.x, b.y);
        }
    }
    true
}

/// The part of a profile between stations `left` and `right`, with interpolated end
/// vertices (native the native routine).
pub fn subsection(points: &[Point], left: f32, right: f32) -> Vec<Point> {
    let mut out = Vec::new();
    for w in points.windows(2) {
        let (a, b) = (w[0], w[1]);
        if !(a.x > right) && !(b.x < left) && !clip_segment(&mut out, a, b, left, right) {
            break;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn subsection_interpolates_bounds() {
        let p = [
            Point::new(0.0, 10.0),
            Point::new(10.0, 0.0),
            Point::new(20.0, 10.0),
        ];
        let s = subsection(&p, 5.0, 15.0);
        assert_eq!(
            s,
            vec![
                Point::new(5.0, 5.0),
                Point::new(10.0, 0.0),
                Point::new(15.0, 5.0)
            ]
        );
    }

    #[test]
    fn distance_is_euclidean() {
        assert_eq!(Point::new(0.0, 0.0).distance_to(&Point::new(3.0, 4.0)), 5.0);
    }
}
