//! Native Stage 4 cell elevation–volume curve ("Processing 2D Cells (4/4)").
//!
//! Given a cell's resampled terrain grid (`-9999` = no data), the cell polygon's pixel mask and
//! area, this reproduces HEC-RAS 7.0.1's per-cell steps:
//!
//! 1. Minimum and maximum elevation over the masked, valid pixels.
//! 2. A 256-bin area histogram filled in runs of equal consecutive values (the native loop adds
//!    a run's area once, `pixel_area * run_length`, when the value changes).
//! 3. The cumulative area at each bin's lower edge, scaled so the last cumulative area equals
//!    the polygon area (binary32 ratio).
//! 4. Trapezoidal volume integration in binary32 from the minimum elevation.
//! 5. Douglas–Peucker thinning of the `(volume, elevation)` curve by `Cell Volume Tolerance`.
//! 6. The `Cell Minimum Area Fraction` trim of the lowest segment.
//! 7. Lowering the first elevation to the lowest neighbouring `Faces Minimum Elevation`.
//!
//! The mix of binary32 and binary64 operations follows the native code; see the inline notes.

use crate::histogram::{CELL_HISTOGRAM_BINS, Histogram};
use crate::polygon_raster::RasterGrid;
use crate::profile::Point;

/// The terrain no-data sentinel in resampled grids.
pub const NODATA: f32 = -9999.0;

/// Per-area Stage 4 tolerances (`Cell Volume Tolerance`, `Cell Minimum Area Fraction`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CellTableParams {
    pub volume_tolerance: f32,
    pub min_area_fraction: f32,
}

/// One cell's curve: `x` is volume, `y` elevation, as stored (`[Elevation, Volume]` rows are
/// written as `(y, x)`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CellTable {
    pub points: Vec<Point>,
}

impl CellTable {
    /// `Cells Minimum Elevation`: the first elevation, NaN for an empty curve.
    pub fn minimum_elevation(&self) -> f32 {
        self.points.first().map_or(f32::NAN, |p| p.y)
    }
}

/// Reusable working storage for [`compute_cell_table`].
#[derive(Debug)]
pub struct CellScratch {
    histogram: Histogram,
    cumulative: Vec<Point>,
    curve: Vec<Point>,
    keep: Vec<usize>,
}

impl Default for CellScratch {
    fn default() -> Self {
        Self {
            histogram: Histogram::new(CELL_HISTOGRAM_BINS),
            cumulative: Vec::with_capacity(CELL_HISTOGRAM_BINS),
            curve: Vec::with_capacity(CELL_HISTOGRAM_BINS),
            keep: Vec::with_capacity(CELL_HISTOGRAM_BINS),
        }
    }
}

/// .NET `Math.Min(float, float)`: NaN in either operand propagates.
#[inline]
pub fn dotnet_min_f32(a: f32, b: f32) -> f32 {
    if a < b {
        a
    } else if a.is_nan() {
        a
    } else {
        b
    }
}

/// The curve of one real (non-ghost) cell. `values`/`mask` cover `grid.cell_count()` pixels.
/// `face_minimum_elevations` are the stored `Faces Minimum Elevation` of the cell's faces, in
/// the cell's face order.
///
/// This is [`compute_cell_curve`] followed by [`clamp_to_face_minimum`]. The clamp is the only
/// step that depends on Stage 3, so a caller may run the two halves at different times
/// (`ras-preprocess all` does, to resample cells while Stage 1 holds the same terrain tiles).
#[allow(clippy::too_many_arguments)]
pub fn compute_cell_table(
    grid: &RasterGrid,
    values: &[f32],
    mask: &[bool],
    polygon_area: f64,
    params: CellTableParams,
    face_minimum_elevations: impl IntoIterator<Item = f32>,
    scratch: &mut CellScratch,
    out: &mut CellTable,
) {
    compute_cell_curve(grid, values, mask, polygon_area, params, scratch, out);
    clamp_to_face_minimum(&mut out.points, face_minimum_elevations);
}

/// Native step 8, the base clamp: lower the curve's first elevation to the lowest of the cell's
/// face minimum elevations (`Math.Min` from `float.MaxValue`, so a NaN never clamps). Returns
/// whether the first elevation changed.
pub fn clamp_to_face_minimum(
    curve: &mut [Point],
    face_minimum_elevations: impl IntoIterator<Item = f32>,
) -> bool {
    let mut lowest_face = f32::MAX;
    for z in face_minimum_elevations {
        lowest_face = dotnet_min_f32(lowest_face, z);
    }
    if let Some(first) = curve.first_mut()
        && lowest_face < first.y
    {
        first.y = lowest_face;
        return true;
    }
    false
}

/// Native steps 1-7 of one real cell: the elevation–volume curve before the base clamp
/// ([`clamp_to_face_minimum`]). It depends only on the terrain samples, the polygon and the
/// tolerances.
pub fn compute_cell_curve(
    grid: &RasterGrid,
    values: &[f32],
    mask: &[bool],
    polygon_area: f64,
    params: CellTableParams,
    scratch: &mut CellScratch,
    out: &mut CellTable,
) {
    let n = grid.cell_count();
    let (values, mask) = (&values[..n], &mask[..n]);
    let mut max = f32::MIN;
    let mut min = f32::MAX;
    for (v, m) in values.iter().zip(mask) {
        if !*m {
            continue;
        }
        let v = *v;
        if v != NODATA {
            if v > max {
                max = v;
            }
            if v < min {
                min = v;
            }
        }
    }

    let curve = &mut out.points;
    curve.clear();
    if max > min {
        let h = &mut scratch.histogram;
        h.reset(min as f64, max as f64);
        let pixel_area = grid.cell_size * grid.cell_size;
        let mut run_value = f32::MIN;
        let mut run_length: i32 = 0;
        for (v, m) in values.iter().zip(mask) {
            let v = *v;
            if *m && v != NODATA {
                if v == run_value {
                    run_length += 1;
                    continue;
                }
                h.add_area(run_value as f64, pixel_area * run_length as f64);
                run_value = v;
                run_length = 1;
            }
        }
        h.add_area(run_value as f64, pixel_area * run_length as f64);

        let cum = &mut scratch.cumulative;
        h.cumulative_values(cum);
        let ratio = (polygon_area / cum.last().map_or(0.0, |p| p.x) as f64) as f32;
        for p in cum.iter_mut() {
            p.x *= ratio;
        }

        // Volume: trapezoids in binary32; the mean area is formed in binary64 from a
        // binary32 sum.
        let v = &mut scratch.curve;
        v.clear();
        v.push(Point::new(0.0, min));
        let mut volume = 0f32;
        for i in 1..cum.len() {
            let mean_area = (0.5 * (cum[i - 1].x + cum[i].x) as f64) as f32;
            let dz = cum[i].y - cum[i - 1].y;
            volume += dz * mean_area;
            v.push(Point::new(volume, cum[i].y));
        }

        if params.volume_tolerance > 0.0 {
            filter_keep(v, params.volume_tolerance, &mut scratch.keep);
            curve.extend(scratch.keep.iter().map(|&i| v[i]));
        } else {
            curve.extend_from_slice(v);
        }

        if params.min_area_fraction > 0.0 {
            trim_min_area(curve, polygon_area, params);
        }
    } else {
        // Flat (or empty) cell: a single row at the minimum, float.MaxValue when no pixel had
        // data.
        curve.push(Point::new(0.0, min));
    }
}

/// The `Cell Minimum Area Fraction` rule: find the first point whose mean area over its depth
/// exceeds `area * fraction`; when it is not the second point, replace the points before it by
/// the intersection of the curve with the line of that mean area (dropping the intersection when
/// it is within the volume tolerance of the next elevation).
fn trim_min_area(curve: &mut Vec<Point>, polygon_area: f64, params: CellTableParams) {
    let limit = polygon_area * params.min_area_fraction as f64;
    for i in 1..curve.len() {
        let mean_area = (curve[i].x / (curve[i].y - curve[0].y)) as f64;
        if !(mean_area > limit) {
            continue;
        }
        if i == 1 {
            break;
        }
        let s1 = Segment {
            ax: curve[i - 1].x as f64,
            ay: curve[i - 1].y as f64,
            bx: curve[i].x as f64,
            by: curve[i].y as f64,
        };
        let s2 = Segment {
            ax: 0.0,
            ay: curve[0].y as f64,
            bx: (curve[i].y - curve[0].y) as f64 * limit,
            by: curve[i].y as f64,
        };
        if let Some((x, y)) = s1.intersect(&s2) {
            if i > 2 {
                curve.drain(1..1 + (i - 2));
            }
            if curve[2].y as f64 - y > params.volume_tolerance as f64 {
                curve[1] = Point::new(x as f32, y as f32);
            } else {
                curve.remove(1);
            }
        }
        break;
    }
}

/// Native the native routine: Douglas–Peucker in binary32, the indexes kept in
/// ascending order.
pub fn filter_keep(points: &[Point], tolerance: f32, keep: &mut Vec<usize>) {
    keep.clear();
    if points.is_empty() {
        return;
    }
    let last = points.len() - 1;
    keep.push(0);
    if points.len() > 1 {
        keep.push(last);
    }
    douglas_peucker(points, 0, last, tolerance, keep);
    keep.sort_unstable();
}

fn douglas_peucker(
    points: &[Point],
    first: usize,
    last: usize,
    tolerance: f32,
    keep: &mut Vec<usize>,
) {
    if last <= first + 1 {
        return;
    }
    let (f, l) = (points[first], points[last]);
    let length = f.distance_to(&l);
    let mut max = 0f32;
    let mut index = 0usize;
    for (i, p) in points.iter().enumerate().take(last).skip(first + 1) {
        // Twice the triangle area over the base length; binary32 in the native order.
        let twice_area = f.x * l.y + l.x * p.y + p.x * f.y - l.x * f.y - p.x * l.y - f.x * p.y;
        let d = twice_area.abs() / length;
        if d > max {
            max = d;
            index = i;
        }
    }
    if max > tolerance {
        keep.push(index);
        douglas_peucker(points, first, index, tolerance, keep);
        douglas_peucker(points, index, last, tolerance, keep);
    }
}

/// Native the native routine (tolerance 1e-6 on the parameters, binary64). The returned
/// point is computed before the parameters are clamped, as native.
#[derive(Clone, Copy, Debug)]
struct Segment {
    ax: f64,
    ay: f64,
    bx: f64,
    by: f64,
}

impl Segment {
    fn intersect(&self, other: &Segment) -> Option<(f64, f64)> {
        const EPS: f64 = 1e-6;
        let (min_x, max_x) = (self.ax.min(self.bx), self.ax.max(self.bx));
        let (min_y, max_y) = (self.ay.min(self.by), self.ay.max(self.by));
        let (o_min_x, o_max_x) = (other.ax.min(other.bx), other.ax.max(other.bx));
        let (o_min_y, o_max_y) = (other.ay.min(other.by), other.ay.max(other.by));
        if max_x + EPS < o_min_x
            || min_x - EPS > o_max_x
            || min_y - EPS > o_max_y
            || max_y + EPS < o_min_y
        {
            return None;
        }
        let dx = self.bx - self.ax;
        let dy = self.by - self.ay;
        let odx = other.bx - other.ax;
        let ody = other.by - other.ay;
        let den = ody * dx - odx * dy;
        if den == 0.0 {
            return None;
        }
        let ey = self.ay - other.ay;
        let ex = self.ax - other.ax;
        let t1 = (odx * ey - ody * ex) / den;
        let t2 = (dx * ey - dy * ex) / den;
        let x = self.ax + t1 * dx;
        let y = self.ay + t1 * dy;
        let inside = |t: f64| (0.0..=1.0).contains(&t);
        let near = |t: f64| t > -EPS && t < 1.0 + EPS;
        (inside(t1) && inside(t2) || near(t1) && near(t2)).then_some((x, y))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params() -> CellTableParams {
        CellTableParams {
            volume_tolerance: 0.01,
            min_area_fraction: 0.0,
        }
    }

    #[test]
    fn flat_cell_has_one_row_clamped_to_face_minimum() {
        let g = RasterGrid::fit(10_000, 10.0, 0.0, 10.0, 0.0);
        let n = g.cell_count();
        let values = vec![5.0f32; n];
        let mask = vec![true; n];
        let mut out = CellTable::default();
        compute_cell_table(
            &g,
            &values,
            &mask,
            100.0,
            params(),
            [6.0, 4.5],
            &mut CellScratch::default(),
            &mut out,
        );
        assert_eq!(out.points, vec![Point::new(0.0, 4.5)]);
    }

    #[test]
    fn nan_face_minimum_disables_clamp() {
        let g = RasterGrid::fit(100, 10.0, 0.0, 10.0, 0.0);
        let n = g.cell_count();
        let mut out = CellTable::default();
        compute_cell_table(
            &g,
            &vec![5.0; n],
            &vec![true; n],
            100.0,
            params(),
            [4.0, f32::NAN],
            &mut CellScratch::default(),
            &mut out,
        );
        assert_eq!(out.points, vec![Point::new(0.0, 5.0)]);
    }

    #[test]
    fn sloped_cell_volume_is_monotone_and_ends_near_analytic() {
        // A plane rising 1 unit across the cell: final volume ≈ area * (max - mean).
        let g = RasterGrid::fit(10_000, 10.0, 0.0, 10.0, 0.0);
        let n = g.cell_count();
        let mut values = vec![0f32; n];
        for r in 0..g.rows {
            for c in 0..g.cols {
                values[g.cell_index(r, c) as usize] = (g.cell_center_x(c) / 10.0) as f32;
            }
        }
        let mask = vec![true; n];
        let mut out = CellTable::default();
        let p = CellTableParams {
            volume_tolerance: 0.0,
            min_area_fraction: 0.0,
        };
        compute_cell_table(
            &g,
            &values,
            &mask,
            100.0,
            p,
            [],
            &mut CellScratch::default(),
            &mut out,
        );
        assert_eq!(out.points.len(), 256);
        assert!(
            out.points
                .windows(2)
                .all(|w| w[1].x >= w[0].x && w[1].y > w[0].y)
        );
        let last = out.points.last().unwrap();
        assert!((last.x - 50.0).abs() < 1.5, "{last:?}");
    }

    #[test]
    fn douglas_peucker_keeps_corner() {
        let pts = [
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(2.0, 0.0),
            Point::new(2.0, 1.0),
            Point::new(2.0, 2.0),
        ];
        let mut keep = Vec::new();
        filter_keep(&pts, 0.1, &mut keep);
        assert_eq!(keep, vec![0, 2, 4]);
    }
}
