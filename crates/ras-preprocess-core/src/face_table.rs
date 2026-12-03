//! Stage 3: face hydraulic property tables (native the native routine).
//!
//! For each mesh face, HEC-RAS turns the face's terrain profile into a table of
//! water-surface elevation vs. flow area, wetted perimeter, and Manning's *n*. The native
//! steps, in order, are:
//!
//! 1. **Flat fast path** — a profile with no relief yields one row (or two with a laminar
//!    depth) without integration.
//! 2. **Sample elevations** — sorted profile elevations, thinned so successive knots are at
//!    least `max(laminar_depth, 0.001)` apart, each kept knot followed by a knot that
//!    much higher, plus a laminar knot above the invert and a cap above the crest.
//! 3. **Profile integration** — every profile segment adds area, top width, wetted
//!    perimeter, and first moment of area to every sample elevation that wets it.
//! 4. **Conveyance refinement** — bisect any knot interval whose midpoint conveyance
//!    departs from the interval mean by more than the conveyance ratio tolerance.
//! 5. **Monotonic conveyance projection** — keep only rows whose conveyance beats the
//!    conveyance projected (vertical-wall extrapolation) from the last kept row, inserting
//!    a bisected crossover row in between.
//! 6. **Douglas–Peucker conveyance filter** — drop rows whose conveyance is within the
//!    tolerance of linear interpolation between kept neighbors.
//! 7. **Top-width extension** — when filtering lost the full top width, march up in 1-unit
//!    vertical-wall steps until conveyance overtakes the projection, then bisect.
//!
//! The low-elevation centroid is the centroid station at 5% of the final table's maximum
//! area, and the minimum elevation is the first row's elevation.
//!
//! Numerical contract: every intermediate is binary32 unless the native code widens it to
//! binary64, in which case the widening point and the single narrowing back are mirrored.
//! Rust never contracts `a * b + c` into a fused multiply-add, matching the.NET JIT.

use crate::dotnet::{binary_search_by, math_pow, single_compare_to, sort_singles};
use crate::profile::{Point, max_y, min_y, subsection};

/// Faces whose profile has more than this many points are integrated by native 7.0.1 in
/// a parallel loop (the native routine) whose chunks add into
/// shared rows without synchronization, so native can lose additions and is not
/// repeatable run to run. That is a native defect; this crate deliberately integrates
/// such faces serially (decision 2026-11-23). These "long faces" are excluded from native
/// bitwise parity, qualified instead against an independent f64 serial reference and
/// across thread counts, and listed in every receipt.
pub const NATIVE_PARALLEL_PROFILE_POINTS: usize = 1000;

/// Whether native 7.0.1 integrates a profile of `points` points in its racy parallel loop.
#[inline]
pub fn is_long_face(points: usize) -> bool {
    points > NATIVE_PARALLEL_PROFILE_POINTS
}

/// Fraction of the final maximum area at which the low-elevation centroid is taken.
pub const LOW_ELEVATION_AREA_FRACTION: f32 = 0.05;

/// The binary32 value of 2/3 widened to binary64, which is the exponent the native
/// Manning conveyance uses (`0.6666666865348816`).
const TWO_THIRDS_F32_AS_F64: f64 = 0.666_666_686_534_881_6;

/// Manning's *n* substituted when a row carries no positive roughness.
const DEFAULT_CONVEYANCE_N: f32 = 0.03;

/// Maximum bisection steps when locating a conveyance crossover.
const MAX_BISECTIONS: u32 = 8;

/// Safety bound on the top-width extension march. The native loop is unbounded; real
/// profiles terminate in a handful of steps, so this only turns a native hang into an
/// error.
const MAX_EXTENSION_STEPS: u32 = 1_000_000;

/// Selects the Manning constant used in conveyance (1.486 vs 1.0).
///
/// Natively the native routine reads RAS Mapper's process-global
/// the native routine, not the geometry file. That global defaults to US Customary and is
/// set only by callers that know the project units: the native routine (the `.rasmap`
/// `Options/Units`, i.e. the RASMapper GUI), the RasProcess the native routine /
/// the native routine commands (plan compute), the native routine and the native routine.
/// The scripted `ComputePropertyTables` command (RAS Commander's
/// `RasMap.recompute_property_tables`) sets nothing, so it applies 1.486 even to SI
/// geometries. Observed: Cummins2D (SI, `ComputePropertyTables`) is bit-exact only with
/// [`Units::UsCustomary`]; Weise (SI, plan compute) only with [`Units::Si`].
/// The constant only rescales both sides of conveyance comparisons, so it changes
/// results solely through rounding at near-ties (rare bisected-row differences).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Units {
    UsCustomary,
    Si,
}

impl Units {
    /// Native the native routine: the Manning-equation unit constant.
    #[inline]
    pub fn conveyance_ratio(self) -> f32 {
        match self {
            Units::UsCustomary => 1.486,
            Units::Si => 1.0,
        }
    }
}

/// Per-2D-area tolerances (geometry HDF area attributes).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FaceTableParams {
    /// `Face Area Elevation Tolerance` (`filterTolFaceElevArea`).
    pub elev_tol: f32,
    /// `Face Area Conveyance Ratio` (`faceAreaConveyanceRatioTol`). `<= 0` or NaN disables
    /// steps 4–7.
    pub conveyance_ratio_tol: f32,
    /// `Laminar Depth` (`faceLaminarDepth`); 0 disables the laminar knot.
    pub laminar_depth: f32,
    pub units: Units,
}

#[derive(Debug, Clone, PartialEq)]
pub enum FaceTableError {
    /// The face has no profile points (natively: terrain does not cover the face).
    EmptyProfile,
    /// The top-width extension march did not terminate (native would hang).
    ExtensionDidNotConverge,
    /// The centroid lookup fell outside the table (native would throw).
    CentroidOutOfRange,
}

impl std::fmt::Display for FaceTableError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::EmptyProfile => write!(f, "face profile has no points"),
            Self::ExtensionDidNotConverge => write!(f, "top-width extension did not converge"),
            Self::CentroidOutOfRange => write!(f, "low-elevation centroid lookup out of range"),
        }
    }
}

impl std::error::Error for FaceTableError {}

/// One row of a face property table at a given water-surface elevation.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HydraulicProperties {
    pub elevation: f32,
    pub area: f32,
    pub top_width: f32,
    pub wetted_perimeter: f32,
    /// First moment of area during integration; centroid station afterwards.
    pub centroid_x: f32,
    pub mann_n: f32,
    /// Number of sloped profile segments the water surface crosses (wall count for the
    /// projected-conveyance extrapolation).
    pub gr_intersects: i32,
}

impl HydraulicProperties {
    fn new(
        elevation: f32,
        area: f32,
        top_width: f32,
        wetted_perimeter: f32,
        centroid_x: f32,
        mann_n: f32,
    ) -> Self {
        Self {
            elevation,
            area,
            top_width,
            wetted_perimeter,
            centroid_x,
            mann_n,
            gr_intersects: 0,
        }
    }

    #[inline]
    fn hydraulic_radius(&self) -> f32 {
        if self.wetted_perimeter as f64 == 0.0 {
            0.0
        } else {
            self.area / self.wetted_perimeter
        }
    }

    #[inline]
    fn conveyance_n(&self) -> f32 {
        if self.mann_n > 0.0 {
            self.mann_n
        } else {
            DEFAULT_CONVEYANCE_N
        }
    }

    /// Manning conveyance `k * A * R^(2/3) / n`: `k*A` in binary32, the rest in binary64.
    #[inline]
    pub fn conveyance(&self, units: Units) -> f32 {
        let ka = units.conveyance_ratio() * self.area;
        (ka as f64 * math_pow(self.hydraulic_radius() as f64, TWO_THIRDS_F32_AS_F64)
            / self.conveyance_n() as f64) as f32
    }

    /// Conveyance at `elev_above` if the section were extended upward with vertical walls
    /// from this row: area grows by `top_width * dz`, wetted perimeter by `dz` per wall
    /// (two walls unless the row recorded more surface crossings).
    #[inline]
    pub fn projected_conveyance(&self, elev_above: f32, units: Units) -> f32 {
        let dz = elev_above - self.elevation;
        let area = self.area + self.top_width * dz;
        let wp = if self.gr_intersects < 2 {
            self.wetted_perimeter + dz * 2.0
        } else {
            self.wetted_perimeter + dz * self.gr_intersects as f32
        };
        let r = area / wp;
        let ka = units.conveyance_ratio() * area;
        (ka as f64 * math_pow(r as f64, TWO_THIRDS_F32_AS_F64) / self.conveyance_n() as f64) as f32
    }

    /// Row halfway in elevation between `self` and `hp`, with trapezoidal area growth from
    /// the lower row. Averages are formed as a binary32 sum then halved in binary64.
    fn midpoint_trapezoidal(&self, hp: &HydraulicProperties) -> HydraulicProperties {
        let half = |a: f32, b: f32| ((a + b) as f64 * 0.5) as f32;
        let mut r = HydraulicProperties {
            elevation: half(self.elevation, hp.elevation),
            top_width: half(self.top_width, hp.top_width),
            wetted_perimeter: half(self.wetted_perimeter, hp.wetted_perimeter),
            centroid_x: half(self.centroid_x, hp.centroid_x),
            mann_n: half(self.mann_n, hp.mann_n),
            ..Default::default()
        };
        let (low, _) = if self.elevation < hp.elevation {
            (self, hp)
        } else {
            (hp, self)
        };
        let dz = r.elevation - low.elevation;
        r.area = (low.area as f64 + (low.top_width + r.top_width) as f64 * 0.5 * dz as f64) as f32;
        r
    }
}

/// Linear interpolation weights at `elev` between two rows (native the native routine).
struct Interpolation {
    above_frac: f32,
    below_frac: f32,
}

impl Interpolation {
    fn new(elev: f32, below: &HydraulicProperties, above: &HydraulicProperties) -> Self {
        let elev_delta = elev - below.elevation;
        let above_frac = elev_delta / (above.elevation - below.elevation);
        let below_frac = (1.0 - above_frac as f64) as f32;
        Self {
            above_frac,
            below_frac,
        }
    }

    #[inline]
    fn value(&self, below: f32, above: f32) -> f32 {
        below * self.below_frac + above * self.above_frac
    }
}

/// Relative conveyance difference `|base - compare| / base`, in binary32.
#[inline]
fn conveyance_tol_ratio(base: f32, compare: f32) -> f32 {
    (base - compare).abs() / base
}

/// The computed property table for one face.
#[derive(Clone, Debug, PartialEq)]
pub struct FaceTable {
    /// Raw integrated rows at the sample elevations (before conveyance refinement).
    pub geom_prop: Vec<HydraulicProperties>,
    /// Final rows written to `Faces Area Elevation Values`.
    pub hydr_prop: Vec<HydraulicProperties>,
}

impl FaceTable {
    /// `Faces Minimum Elevation`: the first final row's elevation.
    pub fn minimum_elevation(&self) -> f32 {
        self.hydr_prop[0].elevation
    }

    /// `Faces Low Elevation Centroid` ("centroid station for bottom 5% of the face area").
    pub fn low_elevation_centroid(&self) -> Result<f32, FaceTableError> {
        self.centroid_at_area(LOW_ELEVATION_AREA_FRACTION)
    }

    /// Centroid station at `area_fraction` of the final maximum area: exact row match by
    /// binary search on area, otherwise linear interpolation between the bracketing rows.
    pub fn centroid_at_area(&self, area_fraction: f32) -> Result<f32, FaceTableError> {
        let hp = &self.hydr_prop;
        let first = hp[0];
        let target = hp[hp.len() - 1].area * area_fraction;
        if target <= first.area {
            return Ok(first.centroid_x);
        }
        match binary_search_by(hp, |row| single_compare_to(row.area, target)) {
            Ok(i) => Ok(hp[i].centroid_x),
            Err(i) => {
                if i == 0 || i >= hp.len() {
                    return Err(FaceTableError::CentroidOutOfRange);
                }
                let (lo, hi) = (hp[i - 1], hp[i]);
                let frac_hi = (target - lo.area) / (hi.area - lo.area);
                let frac_lo = 1.0 - frac_hi;
                Ok(hi.centroid_x * frac_hi + lo.centroid_x * frac_lo)
            }
        }
    }

    /// Packed output rows `(Z, Area, Wetted Perimeter, Manning's n)`. The native writer
    /// uses the row's own *n* only for multi-*n* faces with a nonzero row value; otherwise
    /// it writes the face's single *n*.
    pub fn output_rows(&self, face_n: f32, multi_n: bool) -> impl Iterator<Item = [f32; 4]> + '_ {
        self.hydr_prop.iter().map(move |h| {
            let n = if multi_n && h.mann_n != 0.0 {
                h.mann_n
            } else {
                face_n
            };
            [h.elevation, h.area, h.wetted_perimeter, n]
        })
    }
}

/// Step 2: sorted, thinned sample elevations.
fn sample_elevations(profile: &[Point], laminar_depth: f32, elev_tol: f32) -> Vec<f32> {
    // All vertex elevations, including undefined ones (NaN sorts first, as natively).
    let mut sorted: Vec<f32> = profile.iter().map(|p| p.y).collect();
    sort_singles(&mut sorted);

    let mut out = Vec::with_capacity(sorted.len() * 2);
    out.push(sorted[0]);
    if laminar_depth > 0.0 {
        out.push(sorted[0] + laminar_depth);
    }
    let step = if (laminar_depth as f64) < 0.001 {
        0.001f32
    } else {
        laminar_depth
    };
    for &z in &sorted[1..] {
        if z > *out.last().unwrap() + step {
            out.push(z);
            out.push(z + step);
        }
    }
    let top = sorted[sorted.len() - 1];
    if *out.last().unwrap() < top {
        out.push(top + elev_tol);
    }
    out
}

/// Step 3: integrate each profile segment into every sample elevation.
///
/// Serial, ascending segment order. Natively this loop runs as 1,000-segment chunks in
/// parallel for longer profiles, with unsynchronized `+=` on shared rows; the serial order
/// is the race-free schedule.
fn integrate_profile(profile: &[Point], elevations: &[f32]) -> Vec<HydraulicProperties> {
    let mut hp: Vec<HydraulicProperties> = elevations
        .iter()
        .map(|&e| HydraulicProperties {
            elevation: e,
            ..Default::default()
        })
        .collect();

    for j in 1..profile.len() {
        let a = profile[j - 1];
        let b = profile[j];
        if a.is_undefined() || b.is_undefined() {
            continue;
        }
        let x1 = a.x;
        let x2 = b.x;
        let dx = x2 - x1;
        let mid_x = (x1 as f64 + dx as f64 * 0.5) as f32;

        if a.y == b.y {
            // Horizontal segment: wetted once the surface reaches it; the first sample row
            // (the invert) counts a segment lying exactly at its elevation.
            let y = a.y;
            for (k, row) in hp.iter_mut().enumerate() {
                let e = row.elevation;
                if !(e < y) && (e > y || k == 0) {
                    let area = (e - y) * dx;
                    let moment = area * mid_x;
                    row.area += area;
                    row.top_width += dx;
                    row.wetted_perimeter += dx;
                    row.centroid_x += moment;
                }
            }
            continue;
        }

        // Sloped segment between low elevation `y_lo` and high `y_hi`. `rising` means the
        // low end is the left vertex.
        let (y_lo, y_hi, rising) = if a.y < b.y {
            (a.y, b.y, true)
        } else {
            (b.y, a.y, false)
        };
        let seg_len = a.distance_to(&b);
        let rise = y_hi - y_lo;
        let tri_area = dx * (y_hi - y_lo) * 0.5;
        for row in hp.iter_mut() {
            let e = row.elevation;
            if !(e <= y_lo) {
                if e >= y_hi {
                    // Fully submerged: triangle plus rectangle above the high end.
                    let rect = (e - y_hi) * dx;
                    row.area += tri_area + rect;
                    row.top_width += dx;
                    row.wetted_perimeter += seg_len;
                    let tri_cx = if rising { x1 + dx / 3.0 } else { x2 - dx / 3.0 };
                    row.centroid_x += rect * mid_x + tri_area * tri_cx;
                } else {
                    // Partially wetted: similar triangle from the low end.
                    let depth = e - y_lo;
                    let frac = depth / rise;
                    let width = dx * frac;
                    let area = width * depth * 0.5;
                    row.area += area;
                    row.top_width += width;
                    row.wetted_perimeter += frac * seg_len;
                    let cx = if rising {
                        x1 + width / 3.0
                    } else {
                        x2 - width / 3.0
                    };
                    row.centroid_x += area * cx;
                }
            }
            if e > y_lo && e <= y_hi {
                row.gr_intersects += 1;
            }
        }
    }

    // Convert moments to centroid stations from the top down; dry rows inherit the
    // centroid of the next wetted row above (0 if none).
    let mut carry = 0.0f32;
    for row in hp.iter_mut().rev() {
        if row.area > 0.0 {
            row.centroid_x /= row.area;
            carry = row.centroid_x;
        } else {
            row.centroid_x = carry;
        }
    }
    hp
}

/// Step 4: recursively bisect `[min_hp, max_hp]` while the midpoint conveyance deviates
/// from the interval-mean conveyance by more than `k_tol`; appends the refined rows in
/// ascending elevation, ending with `max_hp`.
fn ensure_interpolation_tolerance(
    elev_tol: f32,
    k_tol: f32,
    min_hp: &HydraulicProperties,
    max_hp: &HydraulicProperties,
    units: Units,
    out: &mut Vec<HydraulicProperties>,
) {
    let k_min = min_hp.conveyance(units);
    let k_max = max_hp.conveyance(units);
    let dz = max_hp.elevation - min_hp.elevation;
    if k_min < k_max && dz > elev_tol {
        let base_k = ((k_min + k_max) as f64 * 0.5) as f32;
        let mid = min_hp.midpoint_trapezoidal(max_hp);
        if conveyance_tol_ratio(base_k, mid.conveyance(units)) > k_tol {
            ensure_interpolation_tolerance(elev_tol, k_tol, min_hp, &mid, units, out);
        }
    }
    out.push(*max_hp);
}

/// Bisects between `lo` and `hi` for the elevation where conveyance overtakes the
/// projection from `reference`, stopping at `elev_tol` or after eight midpoints.
fn bisect_crossover(
    mut lo: HydraulicProperties,
    mut hi: HydraulicProperties,
    reference: &HydraulicProperties,
    elev_tol: f32,
    units: Units,
) -> HydraulicProperties {
    let mut mid = lo.midpoint_trapezoidal(&hi);
    let mut count = 1u32;
    while !(hi.elevation - lo.elevation < elev_tol) {
        if mid.conveyance(units) < reference.projected_conveyance(mid.elevation, units) {
            lo = mid;
        } else {
            hi = mid;
        }
        mid = lo.midpoint_trapezoidal(&hi);
        count += 1;
        if count > MAX_BISECTIONS {
            break;
        }
    }
    mid
}

/// Step 5: keep rows whose conveyance exceeds the projection from the last kept row.
fn monotonic_projection(
    refined: &[HydraulicProperties],
    elev_tol: f32,
    units: Units,
) -> Vec<HydraulicProperties> {
    let mut kept = vec![refined[0]];
    for l in 1..refined.len() {
        let item = refined[l];
        let last = *kept.last().unwrap();
        if !(item.conveyance(units) > last.projected_conveyance(item.elevation, units)) {
            continue;
        }
        if last.elevation != refined[l - 1].elevation {
            kept.push(bisect_crossover(
                refined[l - 1],
                refined[l],
                &last,
                elev_tol,
                units,
            ));
        }
        kept.push(item);
    }
    kept
}

/// Step 6: Douglas–Peucker on conveyance vs. elevation.
fn filter_on_conveyance(k_tol: f32, rows: &mut Vec<HydraulicProperties>, units: Units) {
    let n = rows.len();
    let mut keep = vec![false; n];
    keep[0] = true;
    keep[n - 1] = true;
    douglas_peucker(0, n - 1, k_tol, rows, &mut keep, units);
    let mut i = 0;
    rows.retain(|_| {
        let k = keep[i];
        i += 1;
        k
    });
}

fn douglas_peucker(
    first: usize,
    last: usize,
    k_tol: f32,
    rows: &[HydraulicProperties],
    keep: &mut [bool],
    units: Units,
) {
    if last - first <= 1 {
        return;
    }
    let mut worst = 0.0f32;
    let mut worst_i = 0usize;
    for i in first + 1..last {
        let row = &rows[i];
        let interp = Interpolation::new(row.elevation, &rows[first], &rows[last]);
        let compare_k = interp.value(rows[first].conveyance(units), rows[last].conveyance(units));
        let ratio = conveyance_tol_ratio(row.conveyance(units), compare_k);
        if ratio > worst {
            worst = ratio;
            worst_i = i;
        }
    }
    if worst > k_tol {
        keep[worst_i] = true;
        douglas_peucker(first, worst_i, k_tol, rows, keep, units);
        douglas_peucker(worst_i, last, k_tol, rows, keep, units);
    }
}

/// Step 7: march up from `top` in 1-unit vertical-wall steps until conveyance overtakes
/// the projection from the last kept row, then bisect the final step.
fn extend_top(
    top: HydraulicProperties,
    reference: &HydraulicProperties,
    width: f32,
    elev_tol: f32,
    units: Units,
) -> Result<HydraulicProperties, FaceTableError> {
    let step = 1.0f32;
    let area_step = step * width;
    let mut hi = top;
    let mut lo;
    let mut steps = 0u32;
    loop {
        lo = hi;
        hi.elevation += step;
        hi.area += area_step;
        if hi.conveyance(units) > reference.projected_conveyance(hi.elevation, units) {
            break;
        }
        steps += 1;
        if steps > MAX_EXTENSION_STEPS {
            return Err(FaceTableError::ExtensionDidNotConverge);
        }
    }
    Ok(bisect_crossover(lo, hi, reference, elev_tol, units))
}

/// Step 1: rows for a profile with zero relief — the invert row (dry, full width, centroid
/// at mid-width) and optionally a laminar row `laminar_depth` above it whose area is the
/// full-width rectangle. The two native constructors compute the laminar row's half width
/// in binary64 and binary32 respectively (`laminar_half_f64`).
fn flat_rows(
    min_elev: f32,
    width: f32,
    laminar_depth: Option<f32>,
    n: f32,
    laminar_half_f64: bool,
) -> Vec<HydraulicProperties> {
    let half = (width as f64 * 0.5) as f32;
    let mut rows = vec![HydraulicProperties::new(
        min_elev, 0.0, width, width, half, n,
    )];
    if let Some(d) = laminar_depth {
        let half_lam = if laminar_half_f64 { half } else { width * 0.5 };
        rows.push(HydraulicProperties::new(
            min_elev + d,
            width * d,
            width,
            width,
            half_lam,
            n,
        ));
    }
    rows
}

/// Steps 4–7 shared by both constructors.
fn refine(
    geom: &[HydraulicProperties],
    params: &FaceTableParams,
    width: f32,
    extend_below_crest: Option<f32>,
) -> Result<Vec<HydraulicProperties>, FaceTableError> {
    let units = params.units;
    let (elev_tol, k_tol) = (params.elev_tol, params.conveyance_ratio_tol);

    let mut refined = vec![geom[0]];
    let start = if params.laminar_depth > 0.0 {
        refined.push(geom[1]);
        2
    } else {
        1
    };
    for j in start..geom.len() {
        ensure_interpolation_tolerance(
            elev_tol,
            k_tol,
            &geom[j - 1],
            &geom[j],
            units,
            &mut refined,
        );
    }

    let mut kept = monotonic_projection(&refined, elev_tol, units);
    filter_on_conveyance(k_tol, &mut kept, units);

    let refined_top = *refined.last().unwrap();
    let kept_top = *kept.last().unwrap();
    let below_crest = extend_below_crest.is_some_and(|crest| kept_top.elevation < crest);
    if kept_top.top_width < refined_top.top_width || below_crest {
        kept.push(extend_top(refined_top, &kept_top, width, elev_tol, units)?);
    }
    Ok(kept)
}

#[inline]
fn tolerance_disabled(k_tol: f32) -> bool {
    (k_tol as f64) <= 0.0 || k_tol.is_nan()
}

/// Face table for a face with one Manning's *n* (native constant-roughness constructor).
pub fn compute_face_table(
    profile: &[Point],
    mannings_n: f32,
    params: &FaceTableParams,
) -> Result<FaceTable, FaceTableError> {
    if profile.is_empty() {
        return Err(FaceTableError::EmptyProfile);
    }
    let min_elev = min_y(profile);
    let relief = max_y(profile) - min_elev;
    let width = profile[profile.len() - 1].x - profile[0].x;

    if relief <= 0.0 {
        // The constant-n constructor adds the laminar row for any nonzero laminar depth.
        let lam = (params.laminar_depth != 0.0).then_some(params.laminar_depth);
        let rows = flat_rows(min_elev, width, lam, mannings_n, true);
        return Ok(FaceTable {
            geom_prop: rows.clone(),
            hydr_prop: rows,
        });
    }

    let elevations = sample_elevations(profile, params.laminar_depth, params.elev_tol);
    let mut geom = integrate_profile(profile, &elevations);
    for row in &mut geom {
        row.mann_n = mannings_n;
    }
    if tolerance_disabled(params.conveyance_ratio_tol) {
        return Ok(FaceTable {
            hydr_prop: geom.clone(),
            geom_prop: geom,
        });
    }
    let hydr = refine(&geom, params, width, None)?;
    Ok(FaceTable {
        geom_prop: geom,
        hydr_prop: hydr,
    })
}

/// Face table for a face with a station-varying Manning's *n* profile (native multi-*n*
/// constructor, `Multiple Face Mann n = True`).
///
/// `face_mann_profile` holds `(start station, n)` breakpoints along the face; each value
/// applies until the next breakpoint (the last until the face end). Missing or
/// non-positive values take `mesh_mann_n`.
pub fn compute_face_table_multi_n(
    profile: &[Point],
    face_mann_profile: &[Point],
    mesh_mann_n: f32,
    params: &FaceTableParams,
) -> Result<FaceTable, FaceTableError> {
    if profile.is_empty() {
        return Err(FaceTableError::EmptyProfile);
    }
    let min_elev = min_y(profile);
    let max_elev = max_y(profile);
    let relief = max_elev - min_elev;
    let width = profile[profile.len() - 1].x - profile[0].x;
    let last_station = profile[profile.len() - 1].x;

    // Split the face into roughness subsections.
    let mut subsections: Option<Vec<(Vec<Point>, f32)>> = None;
    let (mut n_min, mut n_max) = (0.0f32, 0.0f32);
    if face_mann_profile.len() > 1 {
        let mut fmp = face_mann_profile.to_vec();
        for p in &mut fmp {
            if p.y.is_nan() || p.y <= 0.0 {
                p.y = mesh_mann_n;
            }
        }
        // Drop breakpoints whose span is shorter than 1/1000 of the face width, scanning
        // from the end so spans are measured against the surviving next breakpoint.
        let min_span = width / 1000.0;
        let mut j = fmp.len();
        while j > 0 {
            j -= 1;
            let x = fmp[j].x;
            let next = if j >= fmp.len() - 1 {
                last_station
            } else {
                fmp[j + 1].x
            };
            if next - x < min_span {
                fmp.remove(j);
            }
        }
        if fmp.len() > 1 {
            fmp[0].x = 0.0;
            let mut subs = Vec::new();
            for k in 0..fmp.len() {
                let x = fmp[k].x;
                let next = if k >= fmp.len() - 1 {
                    last_station
                } else {
                    fmp[k + 1].x
                };
                let sub = subsection(profile, x, next);
                if sub.len() <= 1 || !(sub[sub.len() - 1].x > sub[0].x) {
                    continue;
                }
                subs.push((sub, fmp[k].y));
            }
            if subs.len() > 1 {
                n_min = min_y(&fmp);
                n_max = max_y(&fmp);
                subsections = Some(subs);
            }
        }
    }

    if relief as f64 <= 0.0 {
        // Flat face: length-weighted composite n, `(Σ L n^1.5 / Σ L)^(2/3)`.
        let n = match &subsections {
            Some(subs) => {
                let mut len_sum = 0.0f32;
                let mut acc = 0.0f64;
                for (sub, n) in subs {
                    let len = sub[sub.len() - 1].x - sub[0].x;
                    acc += len as f64 * math_pow(*n as f64, 1.5);
                    len_sum += len;
                }
                math_pow(acc / len_sum as f64, 2.0 / 3.0) as f32
            }
            None => 0.0,
        };
        // The multi-n constructor adds the laminar row only for a positive depth.
        let lam = (params.laminar_depth > 0.0).then_some(params.laminar_depth);
        let rows = flat_rows(min_elev, width, lam, n, false);
        return Ok(FaceTable {
            geom_prop: rows.clone(),
            hydr_prop: rows,
        });
    }

    let elevations = sample_elevations(profile, params.laminar_depth, params.elev_tol);
    let geom = match &subsections {
        Some(subs) => composite_subsections(subs, &elevations, n_min, n_max),
        // Without subsections the rows keep n = 0, so conveyance uses the 0.03 default
        // and the writer falls back to the face's single n, as natively.
        None => integrate_profile(profile, &elevations),
    };
    if tolerance_disabled(params.conveyance_ratio_tol) {
        return Ok(FaceTable {
            hydr_prop: geom.clone(),
            geom_prop: geom,
        });
    }
    let hydr = refine(&geom, params, width, Some(max_elev))?;
    Ok(FaceTable {
        geom_prop: geom,
        hydr_prop: hydr,
    })
}

/// Integrates each roughness subsection separately and combines them per elevation:
/// areas, top widths, and wetted perimeters sum; the centroid is area-weighted; *n* is the
/// Horton/Einstein composite `(Σ P n^1.5 / P)^(2/3)` clamped to the breakpoint range.
/// Dry rows inherit the centroid and *n* of the next wetted row above.
fn composite_subsections(
    subs: &[(Vec<Point>, f32)],
    elevations: &[f32],
    n_min: f32,
    n_max: f32,
) -> Vec<HydraulicProperties> {
    let sub_geom: Vec<Vec<HydraulicProperties>> = subs
        .iter()
        .map(|(p, _)| integrate_profile(p, elevations))
        .collect();
    let mut geom = vec![HydraulicProperties::default(); elevations.len()];
    let mut centroid = 0.0f32;
    let mut n_comp = 0.0f32;
    for i in (0..geom.len()).rev() {
        let mut moment = 0.0f64;
        let mut pn = 0.0f64;
        for ((_, n), sg) in subs.iter().zip(&sub_geom) {
            let s = sg[i];
            geom[i].elevation = s.elevation;
            geom[i].area += s.area;
            geom[i].top_width += s.top_width;
            geom[i].wetted_perimeter += s.wetted_perimeter;
            moment += (s.area * s.centroid_x) as f64;
            pn += s.wetted_perimeter as f64 * math_pow(*n as f64, 1.5);
        }
        if geom[i].area as f64 > 0.0 {
            centroid = (moment / geom[i].area as f64) as f32;
            n_comp = math_pow(pn / geom[i].wetted_perimeter as f64, TWO_THIRDS_F32_AS_F64) as f32;
            if n_comp < n_min {
                n_comp = n_min;
            } else if n_comp > n_max {
                n_comp = n_max;
            }
        }
        geom[i].centroid_x = centroid;
        geom[i].mann_n = n_comp;
    }
    geom
}
