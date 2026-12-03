//! Read-only diagnostics of native culvert HTAB output.

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::GeometryHdf;

use super::discharge_grid;
use crate::bridge::{HtabRequest, extension_flow};

pub struct NativeFamily {
    pub info: Vec<[i32; 2]>,
    pub values: Vec<[f32; 2]>,
}

impl NativeFamily {
    pub fn read(hdf: &GeometryHdf, name: &str) -> Result<Self> {
        let path = format!("Geometry/Structures/Property Tables/{name}");
        let info_dataset = hdf.file().dataset(&format!("{path}/Info"))?;
        let values_dataset = hdf.file().dataset(&format!("{path}/Values"))?;
        for dataset in [&info_dataset, &values_dataset] {
            let shape = dataset.shape();
            ensure!(
                shape.len() == 2 && shape[1] == 2,
                "bad culvert dataset shape at {path}"
            );
        }
        let info: Vec<[i32; 2]> = info_dataset
            .read_array::<i32>()?
            .as_slice()
            .context("noncontiguous culvert Info")?
            .chunks_exact(2)
            .map(|r| [r[0], r[1]])
            .collect();
        let values: Vec<[f32; 2]> = values_dataset
            .read_array::<f32>()?
            .as_slice()
            .context("noncontiguous culvert Values")?
            .chunks_exact(2)
            .map(|r| [r[0], r[1]])
            .collect();
        for &[start, count] in &info {
            let end = i64::from(start) + i64::from(count);
            ensure!(
                start >= 0 && count > 0 && end <= values.len() as i64,
                "bad culvert curve range at {path}"
            );
        }
        ensure!(!info.is_empty(), "empty culvert Info at {path}");
        Ok(Self { info, values })
    }

    pub fn free_flow(&self) -> &[[f32; 2]] {
        let [start, count] = self.info[0];
        &self.values[start as usize..start as usize + count as usize]
    }
}

#[derive(Clone, Copy, Debug)]
pub struct GridReplay {
    pub branch: &'static str,
    pub low: f32,
    pub maximum: f32,
    pub matched: usize,
    pub points: usize,
}

fn nearby(value: f32) -> impl Iterator<Item = f32> {
    let bits = value.to_bits();
    std::iter::once(bits)
        .chain(
            (1..=96)
                .flat_map(move |offset| [bits.saturating_sub(offset), bits.saturating_add(offset)]),
        )
        .map(f32::from_bits)
        .filter(|v| v.is_finite() && *v > 0.0)
}

/// Fit the range anchors from the observed discharge column and check every
/// stored discharge, including the extension. This only checks grid arithmetic.
pub fn replay_grid(request: &HtabRequest, free: &[[f32; 2]]) -> Result<GridReplay> {
    let n = request.free_flow_points as usize;
    ensure!(
        n >= 8 && free.len() >= 6 && free.len() <= n + 1,
        "unsupported request or free-flow point count"
    );
    let last = free.len() - 1;
    let extended = free.len() == n + 1
        || free[last][0].to_bits() == extension_flow(free[last - 1][0]).to_bits();
    let observed = if extended { last } else { free.len() };
    let q = |one_based: usize| free[one_based - 1][0];
    let k = observed.min(n - 1);
    let mut best = GridReplay {
        branch: "unresolved",
        low: 0.0,
        maximum: 0.0,
        matched: 0,
        points: free.len(),
    };
    let mut try_grid = |branch, low, maximum, perched| {
        let Ok(grid) = discharge_grid(request.free_flow_points, low, maximum, perched) else {
            return false;
        };
        let mut matched = grid
            .iter()
            .zip(&free[..observed])
            .filter(|(a, b)| a.to_bits() == b[0].to_bits())
            .count();
        if extended && extension_flow(grid[observed - 1]).to_bits() == free[last][0].to_bits() {
            matched += 1;
        }
        if matched > best.matched {
            best = GridReplay {
                branch,
                low,
                maximum,
                matched,
                points: free.len(),
            };
        }
        matched == free.len()
    };
    let geometric_hinge = (request.free_flow_points as f32 * 0.7) as usize;
    let linear_estimate = q(k) / ((k - 3) as f32 / (n - 3) as f32);
    let log_estimate = f64::from(q(k)).powf(n as f64 / k as f64) as f32;
    let terminal = (observed == n).then(|| q(n));
    for estimate in [terminal, Some(request.max_flow), Some(linear_estimate)]
        .into_iter()
        .flatten()
    {
        if nearby(estimate).any(|qmax| try_grid("linear", qmax, qmax, false)) {
            return Ok(best);
        }
    }
    for estimate in [terminal, Some(log_estimate)].into_iter().flatten() {
        if nearby(estimate).any(|qmax| try_grid("logarithmic", 0.0, qmax, true)) {
            return Ok(best);
        }
    }
    if observed > geometric_hinge {
        let low = q(geometric_hinge);
        let estimated_ratio = (f64::from(q(k)) / f64::from(low))
            .powf((n - geometric_hinge) as f64 / (k - geometric_hinge) as f64);
        let estimate = (f64::from(low) * estimated_ratio) as f32;
        for estimate in [terminal, Some(estimate)].into_iter().flatten() {
            if nearby(estimate).any(|qmax| try_grid("geometric", low, qmax, false)) {
                return Ok(best);
            }
        }
    }
    Ok(best)
}
