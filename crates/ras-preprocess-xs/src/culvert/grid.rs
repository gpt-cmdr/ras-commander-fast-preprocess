//! Culvert discharge grid and free-flow stopping rules from the bridge
//! round 3, question 5.

use anyhow::{Result, ensure};

use crate::bridge::{cleanup_headwater, extension_flow};

/// Discharges at the requested points, before solving and appending any extension.
pub fn discharge_grid(requested: u32, low: f32, maximum: f32, perched: bool) -> Result<Vec<f32>> {
    let n = requested as usize;
    ensure!(n >= 8, "too few culvert free-flow points requested");
    ensure!(maximum.is_finite() && maximum > 0.0, "invalid culvert Qmax");
    ensure!(
        perched || (low.is_finite() && low >= 0.0),
        "invalid culvert Qlow"
    );

    let mut flow = vec![0.0; n];
    flow[n - 1] = maximum;
    if perched {
        let log_max = f64::from(maximum).ln() as f32;
        for (i, value) in flow.iter_mut().enumerate().take(n - 1).skip(1) {
            let exponent = ((i + 1) as f32 / n as f32) * log_max;
            *value = f64::from(exponent).exp() as f32;
        }
        return Ok(flow);
    }

    let linear_only = maximum <= low || (low < 0.1 && 10.0 * low < maximum);
    let (linear_end, linear_max) = if linear_only {
        (n, maximum)
    } else {
        ((requested as f32 * 0.7) as usize, low)
    };
    flow[linear_end - 1] = linear_max;
    for (i, value) in flow.iter_mut().enumerate().take(linear_end - 1).skip(4) {
        *value = ((i - 2) as f32 / (linear_end - 3) as f32) * linear_max;
    }
    flow[1] = flow[4] * 0.1;
    flow[2] = 0.25 * flow[4];
    flow[3] = 0.6 * flow[4];

    if !linear_only {
        let ratio = f64::from(maximum / low).powf(1.0 / (n - linear_end) as f64);
        let mut next = f64::from(low);
        for value in &mut flow[linear_end..n - 1] {
            next *= ratio;
            *value = next as f32;
        }
    }
    Ok(flow)
}

#[derive(Clone, Copy, Debug)]
pub struct FreeFlowPoint {
    pub flow: f32,
    pub headwater: f32,
    pub tailwater: f32,
}

/// Solve the free-flow grid in order. Seed the final and geometric hinge points
/// with their range-search stages, which survive if the loop truncates there.
pub fn free_flow_curve(
    mut points: Vec<FreeFlowPoint>,
    maximum_headwater: f32,
    mut solve: impl FnMut(f32) -> Result<[f32; 2]>,
) -> Result<Vec<FreeFlowPoint>> {
    ensure!(
        points.len() >= 2 && maximum_headwater.is_finite(),
        "invalid culvert curve"
    );
    let mut count = points.len();
    for (i, point) in points.iter_mut().enumerate().skip(1) {
        let [headwater, tailwater] = solve(point.flow)?;
        ensure!(
            headwater.is_finite() && tailwater.is_finite(),
            "non-finite culvert stages"
        );
        if headwater >= maximum_headwater {
            count = i + 1;
            break;
        }
        point.headwater = headwater;
        point.tailwater = tailwater;
    }
    points.truncate(count);
    let mut headwater: Vec<f32> = points.iter().map(|point| point.headwater).collect();
    cleanup_headwater(&mut headwater);
    for (point, stage) in points.iter_mut().zip(headwater) {
        point.headwater = stage;
    }
    let last = points[count - 1];
    if last.headwater < maximum_headwater {
        points.push(FreeFlowPoint {
            flow: extension_flow(last.flow),
            headwater: maximum_headwater,
            tailwater: last.tailwater,
        });
    }
    Ok(points)
}

/// Generate free flow from the structure range, preserving any initialized
/// stages at the last point and geometric hinge.
pub fn generate_free_flow(
    requested: u32,
    first: FreeFlowPoint,
    range: super::Range,
    maximum_headwater: f32,
    perched: bool,
    solve: impl FnMut(f32) -> Result<[f32; 2]>,
) -> Result<Vec<FreeFlowPoint>> {
    let low = range.low.map_or(0.0, |point| point.flow);
    let flow = discharge_grid(requested, low, range.maximum.flow, perched)?;
    let mut points: Vec<_> = flow
        .into_iter()
        .map(|flow| FreeFlowPoint {
            flow,
            headwater: f32::MIN,
            tailwater: first.tailwater,
        })
        .collect();
    points[0] = FreeFlowPoint { flow: 0.0, ..first };
    points[requested as usize - 1] = range.maximum;
    if let Some(point) = range.low {
        let hinge = ((requested as f32 * 0.7) as usize) - 1;
        if !perched && points[hinge].flow.to_bits() == point.flow.to_bits() {
            points[hinge] = point;
        }
    }
    free_flow_curve(points, maximum_headwater, solve)
}

/// The tailwater grid starts above its lower reference and reaches the
/// maximum on the final curve. The log selector is independent of free flow.
pub fn submerged_tailwaters(
    lower: f32,
    maximum: f32,
    count: u32,
    logarithmic: bool,
) -> Result<Vec<f32>> {
    ensure!(
        count > 0 && lower.is_finite() && maximum.is_finite() && maximum >= lower,
        "invalid culvert tailwater range"
    );
    if !logarithmic {
        return Ok(crate::bridge::tailwaters(lower, maximum, count));
    }
    let log_span = f64::from((maximum - lower) + 1.0).ln() as f32;
    Ok((1..=count)
        .map(|i| {
            let exponent = (i as f32 * log_span) / count as f32;
            ((f64::from(exponent).exp() as f32) + lower) - 1.0
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn west_fork_discharge_anchors() {
        let linear = discharge_grid(100, 700., 700., false).unwrap();
        assert_eq!(linear[4].to_bits(), ((2.0f32 / 97.0) * 700.0).to_bits());
        assert_eq!(extension_flow(linear[99]), 707.);
        let geometric = discharge_grid(100, 1_184.963_6, 38_664.344, false).unwrap();
        assert_eq!(geometric[69], 1_184.963_6);
        assert_eq!(extension_flow(geometric[98]), 34_767.902);
        let perched = discharge_grid(100, 0., 40_677.36, true).unwrap();
        assert!((perched[1] - 1.23648).abs() < 5.0e-6);
        assert_eq!(extension_flow(perched[99]), 41_084.133);
    }

    #[test]
    fn keeps_truncating_discharge_and_extends_after_cleanup() {
        let points = (0..8)
            .map(|i| FreeFlowPoint {
                flow: i as f32,
                headwater: 0.0,
                tailwater: 0.0,
            })
            .collect();
        let curve = free_flow_curve(points, 3.0, |q| Ok([q, q / 2.0])).unwrap();
        assert_eq!(curve.len(), 5);
        assert_eq!(curve[3].flow, 3.0);
        assert_eq!(curve[3].headwater, 2.0);
        assert_eq!(curve[4].flow, 3.03);
        assert_eq!(curve[4].headwater, 3.0);
    }
}
