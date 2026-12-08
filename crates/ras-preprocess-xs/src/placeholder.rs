//! Hydraulic tables for the generated 1D placeholder in an all-2D geometry.

use anyhow::Result;

use crate::{
    ElevationGrid, FLOW_DISTRIBUTION, Geometry, PROPERTY_TABLES, SLICE_DATASETS, Section, Tables,
    Values, XSEC_PROPERTIES, tables,
};

const METRES: f32 = 0.3048;
const SQUARE_METRES: f32 = 0.09290304;
const CONVEYANCE_FACTOR: f32 = 0.02831684;
const FLOW_FACTOR: f32 = 0.028316846;

/// Build the two identical 100-foot rectangular sections used by the 7.0.2
/// solver for all-2D geometry. Metric exports convert the generated English
/// tables after computing them.
pub fn pure_2d_tables(metric: bool) -> Result<Tables> {
    let (start, increment, count) = if metric {
        (0.15, 0.30, 33)
    } else {
        (0.5, 0.47, 20)
    };
    let section = |station: &str, length| Section {
        id: format!("Fake River/Fake Reach/{station}"),
        reach: ["Fake River".to_string(), "Fake Reach".to_string()],
        rs: station.to_string(),
        points: vec![[0.0, 10.0], [0.0, 0.0], [100.0, 0.0], [100.0, 10.0]],
        manning: vec![[0.0, 0.03]],
        banks: [0.0, 100.0],
        flow_slices: [1; 3],
        levees: [None; 2],
        grid: ElevationGrid {
            start,
            increment,
            count,
        },
        lengths: [0.0, length, 0.0],
        ineffective: vec![],
        obstructions: vec![],
        unsupported: vec![],
        manning_irregular: None,
        pilot: None,
        inline_auxiliary: false,
        lid: None,
        walls_above_both_ends: false,
    };
    let geometry = Geometry {
        sections: vec![section("100", 100.0), section("0", 0.0)],
        unsupported: vec![],
        reaches: vec![],
        junctions: vec![],
        inline: vec![],
    };
    let mut result = tables(&geometry, None)?;
    let metric_factors = if metric {
        let raw = |name: &str| -> Result<Vec<f32>> {
            let path = format!("{FLOW_DISTRIBUTION}/{name}");
            match &result
                .get(&path)
                .ok_or_else(|| anyhow::anyhow!("missing {path}"))?
                .values
            {
                Values::F32(values) => Ok(values.clone()),
                _ => anyhow::bail!("{path} is not floating point"),
            }
        };
        let area = raw("Area")?;
        let perimeter = raw("Wetted Perimeter")?;
        let conveyance = raw("Conveyance")?;
        let mut velocity = Vec::new();
        let mut shear = Vec::new();
        for ((a, p), k) in area.into_iter().zip(perimeter).zip(conveyance) {
            if a == 0.0 {
                velocity.push(0.0);
                shear.push(0.0);
            } else {
                velocity.push(1.0 / (a * SQUARE_METRES));
                let radius = (a / p) * METRES;
                let k = k * CONVEYANCE_FACTOR;
                shear.push((9800.0 * radius) / (k * k));
            }
        }
        Some((velocity, shear))
    } else {
        None
    };
    for table in &mut result.datasets {
        if table.path.strip_prefix(PROPERTY_TABLES) == Some("/Cell Info") {
            table.shape = vec![0, 2];
            table.values = Values::I32(Vec::new());
        }
        let Values::F32(values) = &mut table.values else {
            continue;
        };
        if let Some(name) = table
            .path
            .strip_prefix(FLOW_DISTRIBUTION)
            .and_then(|p| p.strip_prefix('/'))
        {
            if let Some((velocity, shear)) = &metric_factors {
                match name {
                    "Flow Normalized Velocity Factor" => values.clone_from(velocity),
                    "Flow Normalized Shear Factor" => values.clone_from(shear),
                    _ => {}
                }
            }
            if name == "Stations" || SLICE_DATASETS.contains(&name) {
                let old_width = table.shape[1];
                let new_width = if name == "Stations" { 5 } else { 4 };
                *values = values
                    .chunks_exact(old_width)
                    .flat_map(|row| row[..new_width].iter().copied())
                    .collect();
                table.shape[1] = new_width;
            }
            if metric {
                match name {
                    "Stations" | "Water Surface" | "Top Width" | "Wetted Perimeter" => {
                        scale(values, METRES)
                    }
                    "Area" => scale(values, SQUARE_METRES),
                    "Conveyance" => scale(values, CONVEYANCE_FACTOR),
                    _ => {}
                }
            }
        } else if table.path.strip_prefix(PROPERTY_TABLES) == Some("/Cell Value") {
            table.shape = vec![1, 3];
            *values = vec![0.0; 3];
        } else if metric && table.path.strip_prefix(PROPERTY_TABLES) == Some("/XSEC Value") {
            for row in values.as_chunks_mut::<{ crate::VALUE_COLUMNS }>().0 {
                row[0] *= METRES;
                scale(&mut row[1..=6], SQUARE_METRES);
                scale(&mut row[7..=9], CONVEYANCE_FACTOR);
                scale(&mut row[10..=12], METRES);
                scale(&mut row[16..=19], METRES);
                if row[0] > 0.0 {
                    row[21] = 100.0 * FLOW_FACTOR;
                }
            }
        } else if metric && table.path.starts_with(XSEC_PROPERTIES) {
            scale(values, METRES);
        }
    }
    result.slice_width = 4;
    Ok(result)
}

fn scale(values: &mut [f32], factor: f32) {
    for value in values {
        *value *= factor;
    }
}
