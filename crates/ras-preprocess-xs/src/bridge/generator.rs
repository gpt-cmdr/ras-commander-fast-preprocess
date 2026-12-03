//! Family-of-curves grid arithmetic (bridge-methods specification Sections
//! 6, 22 and 26, rounds 1 and 2, question 5),
//! checked against native 7.0.2 tables of Beaver Creek, Bald Eagle Creek,
//! Junction Hydraulics and West Fork Calcasieu (50- and 100-point requests).
//!
//! N is `HTAB FF Points`. Point 1 is Q = 0 and point N is Qmax.
//!
//! - **Qmax <= Qlow** (branch A): fixed fractions of Qmax, then equal steps
//!   from 0.01 Qmax to Qmax.
//! - **Qmax > Qlow** (branch B): a five-point transition cluster from Qlow
//!   to Qt only when Qlow < Qt < Qmax (iT = int(0.6 N), c = max(3,
//!   int(0.1 N)), iL = iT - c); otherwise Qlow sits at iL = int(0.7 N).
//!   Points 5 to iL - 1 are ((i - 3) / (iL - 3)) Qlow; points 2 to 4 are
//!   0.1, 0.25 and 0.6 of point 5. The rest is a binary64 geometric series
//!   to Qmax.
//! - The solve stops at the first point whose headwater reaches
//!   `HTAB HW Max`; cleanup makes the headwater non-decreasing; one
//!   extension point at `HTAB HW Max` follows a curve that ends below it.
//! - Submerged tailwaters are (i/n) x (TWmax - lower) + lower, with
//!   lower = 0.5 x (S2 - z) + z raised to the other sections' beds.

use anyhow::{Result, ensure};

/// Index (1-based) of Qlow and, with the cluster, of Qt.
pub fn grid_indices(requested: u32, low: f32, transition: f32, maximum: f32) -> (u32, Option<u32>) {
    let n = requested as f32;
    if low < transition && transition < maximum {
        let it = (n * 0.6) as u32;
        let c = ((n * 0.1) as u32).max(3);
        (it - c, Some(it))
    } else {
        ((n * 0.7) as u32, None)
    }
}

/// Native free-flow discharges at points 1..=N.
/// `transition` is Qt (word 0x14), `low` Qlow (word 0x2a), `maximum` Qmax.
/// The extension point is not included (see [`extension_flow`]).
pub fn free_flow_grid(requested: u32, low: f32, transition: f32, maximum: f32) -> Result<Vec<f32>> {
    let n = requested as usize;
    ensure!(n >= 7, "too few free-flow points requested");
    ensure!(maximum.is_finite() && maximum > 0.0, "invalid Qmax");
    let mut q = vec![0.0f32];
    if maximum <= low {
        let (fractions, head): (&[f32], usize) = if n >= 15 {
            (
                &[
                    2e-5, 5e-5, 1e-4, 2e-4, 4e-4, 8e-4, 0.0016, 0.0032, 0.005, 0.01,
                ],
                11,
            )
        } else {
            (&[2e-5, 1e-4, 4e-4, 0.0032, 0.01], 6)
        };
        q.extend(fractions.iter().map(|&f| maximum * f));
        let base = 0.01 * maximum;
        let steps = (n - head) as f32;
        for k in 1..(n - head) {
            q.push((k as f32 / steps) * (maximum - base) + base);
        }
        q.push(maximum);
        return Ok(q);
    }
    ensure!(low > 0.0, "invalid Qlow");
    let (il, it) = grid_indices(requested, low, transition, maximum);
    let il = il as usize;
    let mut points = vec![0.0f32; n + 1];
    for i in 5..il {
        points[i] = ((i - 3) as f32 / (il - 3) as f32) * low;
    }
    points[il] = low;
    let mut last = il;
    if let Some(it) = it {
        let it = it as usize;
        let span = (it - il) as f32;
        for j in 1..(it - il) {
            points[il + j] = (j as f32 / span) * (transition - low) + low;
        }
        points[it] = transition;
        last = it;
    }
    let p5 = points[5];
    points[4] = 0.6 * p5;
    points[3] = 0.25 * p5;
    points[2] = p5 * 0.1;
    q.extend_from_slice(&points[2..=last]);
    ensure!(points[last] < maximum, "linear points reach Qmax");
    let m = n - last;
    let ratio = f64::from(maximum / points[last]).powf(1.0 / m as f64);
    let mut d = f64::from(points[last]);
    for _ in 1..m {
        d *= ratio;
        q.push(d as f32);
    }
    q.push(maximum);
    Ok(q)
}

/// Discharge of the extension point appended when the curve ends below
/// `HTAB HW Max`: Q + min(max(0.01 Q, 0.01), 1000).
pub fn extension_flow(last: f32) -> f32 {
    last + (0.01 * last).max(0.01).min(1000.0)
}

/// Native headwater cleanup: a dip that a later value closes is
/// flattened to the pre-dip value; a dip still open at the end is closed
/// by a running maximum over the whole array.
pub fn cleanup_headwater(headwater: &mut [f32]) {
    let mut i = 1;
    while i < headwater.len() {
        if headwater[i] < headwater[i - 1] {
            let level = headwater[i - 1];
            match (i..headwater.len()).find(|&j| headwater[j] >= level) {
                Some(end) => {
                    for value in &mut headwater[i..end] {
                        *value = level;
                    }
                    i = end;
                }
                None => {
                    let mut top = f32::NEG_INFINITY;
                    for value in headwater.iter_mut() {
                        top = top.max(*value);
                        *value = top;
                    }
                    return;
                }
            }
        }
        i += 1;
    }
}

/// Native free-flow discharges for 50 requested points with the given Qlow,
/// Qt and Qmax, plus the extension point (51 values).
pub fn free_flow_discharges(
    low: f32,
    transition: Option<f32>,
    maximum: f32,
    requested: u32,
) -> Result<Vec<f32>> {
    let mut q = free_flow_grid(requested, low, transition.unwrap_or(f32::NAN), maximum)?;
    q.push(extension_flow(maximum));
    Ok(q)
}

/// Lower tailwater of the submerged curves: half way from the bed of the
/// downstream section `bed` to the downstream stage of the first solved
/// free-flow point, raised to the beds of the other three sections.
pub fn lower_tailwater(first_downstream: f32, bed: f32, other_beds: [f32; 3]) -> f32 {
    let mut lower = 0.5 * (first_downstream - bed) + bed;
    for cutoff in other_beds {
        if cutoff >= lower {
            lower = cutoff;
        }
    }
    lower
}

/// Native submerged-curve tailwaters for `count` curves.
pub fn tailwaters(lower: f32, maximum: f32, count: u32) -> Vec<f32> {
    let n = count as f32;
    (1..=count)
        .map(|i| (i as f32 / n) * (maximum - lower) + lower)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cleanup_flattens_closed_and_open_dips() {
        let mut closed = [1.0, 3.0, 2.0, 2.5, 3.5, 4.0];
        cleanup_headwater(&mut closed);
        assert_eq!(closed, [1.0, 3.0, 3.0, 3.0, 3.5, 4.0]);
        let mut open = [1.0, 3.0, 2.0, 2.5];
        cleanup_headwater(&mut open);
        assert_eq!(open, [1.0, 3.0, 3.0, 3.0]);
    }

    #[test]
    fn extension_steps() {
        assert_eq!(extension_flow(352_565.06), 352_565.06 + 1000.0);
        assert_eq!(extension_flow(0.5), 0.5 + 0.01);
        assert_eq!(extension_flow(500.0), 500.0 + 5.0);
    }

    #[test]
    fn grid_indices_follow_request_size() {
        assert_eq!(grid_indices(50, 1.0, 2.0, 3.0), (25, Some(30)));
        assert_eq!(grid_indices(50, 1.0, 4.0, 3.0), (35, None));
        assert_eq!(grid_indices(100, 1.0, 2.0, 3.0), (50, Some(60)));
        assert_eq!(grid_indices(100, 1.0, 0.5, 3.0), (70, None));
    }
}
