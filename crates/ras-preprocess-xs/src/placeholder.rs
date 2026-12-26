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
    placeholder_tables(metric, false)
}

/// The 6.6 English-unit placeholder has a zero-depth pilot and a real reach
/// cell. Only the normalized factors and station/water-surface grids persist.
pub fn pure_2d_legacy_66_tables() -> Result<Tables> {
    placeholder_tables(false, true)
}

fn placeholder_tables(metric: bool, legacy: bool) -> Result<Tables> {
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
        // The generated pilot is flush with the bed. Its width and roughness
        // never contribute a slot term. Use the rectangular channel's values.
        pilot: legacy.then_some(crate::Pilot {
            invert: 0.0,
            width: 100.0,
            mann: 0.03,
        }),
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
    if legacy {
        result.datasets.retain(|t| {
            !matches!(
                t.path.strip_prefix(FLOW_DISTRIBUTION),
                Some("/Area" | "/Conveyance" | "/Top Width" | "/Wetted Perimeter")
            )
        });
    }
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
        if !legacy && table.path.strip_prefix(PROPERTY_TABLES) == Some("/Cell Info") {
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
        } else if !legacy && table.path.strip_prefix(PROPERTY_TABLES) == Some("/Cell Value") {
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

#[cfg(test)]
mod release_layout_tests {
    use super::*;

    #[test]
    fn legacy_66_has_a_flush_pilot_and_reach_cell() -> Result<()> {
        let old = pure_2d_legacy_66_tables()?;
        let modern = pure_2d_tables(false)?;
        for (key, legacy_shape, modern_shape) in [
            ("XSEC Value", [46, 23], [44, 23]),
            ("Cell Info", [1, 2], [0, 2]),
            ("Cell Value", [22, 3], [1, 3]),
        ] {
            let name = format!("{PROPERTY_TABLES}/{key}");
            assert_eq!(old.get(&name).unwrap().shape, legacy_shape);
            assert_eq!(modern.get(&name).unwrap().shape, modern_shape);
        }
        let flow = format!("{FLOW_DISTRIBUTION}/Water Surface");
        assert_eq!(old.get(&flow).unwrap().shape, [45, 3]);
        let Values::F32(values) = &old.get(&flow).unwrap().values else {
            panic!("expected water surfaces");
        };
        assert_eq!(&values[..6], &[0.01, 0., 100., 0.5, 0., 100.]);
        for key in ["Area", "Top Width", "Wetted Perimeter", "Conveyance"] {
            let name = format!("{FLOW_DISTRIBUTION}/{key}");
            assert!(old.get(&name).is_none());
            assert!(modern.get(&name).is_some());
        }
        Ok(())
    }
}
