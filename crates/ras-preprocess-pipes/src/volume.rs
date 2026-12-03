//! Pipe cell discretization and volume-depth tables.

use anyhow::{Result, ensure};

pub type VolumeRow = [f32; 2];

/// Face stations use binary32 arithmetic even though the centerline is measured in binary64.
pub fn stations(
    length: f64,
    max_cell: f32,
    radii: [f32; 2],
    counts: [usize; 2],
) -> Result<Vec<f32>> {
    let length = length as f32;
    ensure!(length.is_finite() && length > 0.0, "invalid conduit length");
    ensure!(
        max_cell.is_finite() && max_cell > 0.0,
        "invalid maximum pipe cell length"
    );
    ensure!(
        counts.iter().all(|&n| n > 0),
        "conduit endpoint has no connections"
    );
    let mut offsets = [0.0; 2];
    let mut weights = [0.0; 2];
    let mut remaining = length;
    for end in 0..2 {
        let count = counts[end].min(2) as f32;
        if radii[end] > max_cell / count {
            offsets[end] = radii[end];
            remaining -= radii[end].min(remaining);
        } else {
            weights[end] = 1.0 / count;
        }
    }
    let weight = weights[0] + weights[1];
    let interior = ((remaining - weight * max_cell) / max_cell)
        .round_ties_even()
        .max(0.0);
    ensure!(
        interior < i32::MAX as f32,
        "pipe face count exceeds HDF index range"
    );
    let count = interior as usize;
    let spacing = remaining * (1.0 / (weight + interior));
    for end in 0..2 {
        if weights[end] > 0.0 {
            offsets[end] = (spacing * weights[end]).max(radii[end]);
        }
    }
    let mut result = Vec::with_capacity(count + 1);
    result.push(offsets[0]);
    if count > 0 {
        let mut station = offsets[0];
        for _ in 1..count {
            station += spacing;
            result.push(station);
        }
        result.push(length - offsets[1]);
    }
    ensure!(
        result.windows(2).all(|pair| pair[0] <= pair[1]),
        "pipe faces are out of station order"
    );
    Ok(result)
}

/// Evaluate the conduit invert between the two node footprints.
pub fn elevation(station: f64, length: f64, radii: [f64; 2], inverts: [f32; 2]) -> f32 {
    if station < radii[0] {
        inverts[0]
    } else if station > length - radii[1] {
        inverts[1]
    } else {
        let fraction = (station - radii[0]) / (length - radii[0] - radii[1]);
        ((1.0 - fraction) * f64::from(inverts[0]) + fraction * f64::from(inverts[1])) as f32
    }
}

/// Integrate 100 equal-length cross sections at each of ten depths.
pub fn link(
    rise: f32,
    upstream: f32,
    downstream: f32,
    length: f64,
    profile: &[[f32; 6]],
) -> [VolumeRow; 10] {
    let drop = (upstream - downstream).abs();
    let base = f64::from(upstream.min(downstream));
    let top = f64::from(upstream.max(downstream)) + f64::from(rise);
    let increment = (top - base) / 9.0;
    let step = drop / 99.0;
    let width = length / 100.0;
    let full_area = profile[profile.len() - 1][1];
    std::array::from_fn(|row| {
        let depth = increment * row as f64;
        let mut volume = 0.0;
        for slice in 0..100 {
            let offset = step * slice as f32;
            if depth <= f64::from(offset) {
                continue;
            }
            let area = if depth < f64::from(offset) + f64::from(rise) {
                interpolate(profile, (depth - f64::from(offset)) as f32)
            } else {
                full_area
            };
            volume += f64::from(area) * width;
        }
        [volume as f32, depth as f32]
    })
}

fn interpolate(profile: &[[f32; 6]], depth: f32) -> f32 {
    let upper = profile.partition_point(|row| row[0] <= depth);
    if upper == 0 || upper == profile.len() {
        return profile[upper.saturating_sub(1)][1];
    }
    let [x0, y0, ..] = profile[upper - 1];
    let [x1, y1, ..] = profile[upper];
    let slope = (y1 - y0) / (x1 - x0);
    y0 + slope * (depth - x0)
}

pub fn junction_box(height: f32, radius: f64) -> [VolumeRow; 10] {
    let increment = f64::from(height) / 9.0;
    let area = std::f64::consts::PI * (radius * radius);
    std::array::from_fn(|row| {
        let depth = increment * row as f64;
        [(area * depth) as f32, depth as f32]
    })
}

/// Shift the component curves to a common invert and thin near-duplicate depths.
pub fn combine(tables: &[(f32, [VolumeRow; 10])]) -> Option<(f32, Vec<VolumeRow>)> {
    let invert = tables.iter().map(|(invert, _)| *invert).reduce(f32::min)?;
    let shifted: Vec<_> = tables
        .iter()
        .map(|(base, rows)| {
            let offset = f64::from(*base) - f64::from(invert);
            rows.map(|[volume, depth]| (f64::from(depth) + offset, volume))
        })
        .collect();

    let mut depths: Vec<_> = shifted.iter().flatten().map(|&(depth, _)| depth).collect();
    depths.sort_by(f64::total_cmp);
    let mut last_depth = f64::NEG_INFINITY;
    let mut carried = vec![0.0; shifted.len()];
    let mut combined = Vec::new();
    for depth in depths {
        if depth - last_depth < 0.01 {
            continue;
        }
        last_depth = depth;
        let mut volume = 0.0;
        for (rows, last) in shifted.iter().zip(&mut carried) {
            let upper = rows.partition_point(|&(station, _)| station < depth);
            if upper < rows.len() {
                let (x1, y1) = rows[upper];
                *last = if depth == x1 {
                    f64::from(y1)
                } else if upper == 0 {
                    0.0
                } else {
                    let (x0, y0) = rows[upper - 1];
                    let slope = ((f64::from(y1) - f64::from(y0)) / (x1 - x0)) as f32;
                    f64::from(y0) + f64::from(slope * (depth - x0) as f32)
                };
            }
            volume += *last;
        }
        combined.push([volume as f32, depth as f32]);
    }
    Some((invert, combined))
}
