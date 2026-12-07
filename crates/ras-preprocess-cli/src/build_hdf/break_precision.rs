//! Recover an authored breakline point's full binary coordinates when the mesh
//! independently retains that same point.

use anyhow::{Result, ensure};
use ras_commander_fast_preprocess_hdf::{AreaParts, GeometryHdf};
use ras_commander_fast_preprocess_stage4::h5write::File;
use std::collections::BTreeMap;

const BREAK_POINTS: &str = "Geometry/2D Flow Area Break Lines/Polyline Points";

pub(super) fn preserve(file: &mut File, geometry: &GeometryHdf, areas: &[String]) -> Result<()> {
    let Some(dataset) = file.datasets.iter_mut().find(|d| d.name == BREAK_POINTS) else {
        return Ok(());
    };
    let mut retained = BTreeMap::new();
    for name in areas {
        let area = geometry.read_area_parts(Some(name), AreaParts::TOPOLOGY)?;
        if let Some(perimeter) = area.faces_perimeter {
            for point in perimeter.values {
                let key = decimal_key(point);
                let bits = point.map(f64::to_bits);
                retained
                    .entry(key)
                    .and_modify(|entry: &mut Option<[u64; 2]>| {
                        if *entry != Some(bits) {
                            *entry = None;
                        }
                    })
                    .or_insert(Some(bits));
            }
        }
    }
    for point in dataset.data.as_chunks_mut::<16>().0 {
        let x = f64::from_le_bytes(point[..8].try_into().unwrap());
        let y = f64::from_le_bytes(point[8..].try_into().unwrap());
        if let Some(candidate) = retained.get(&decimal_key([x, y])) {
            ensure!(
                candidate.is_some(),
                "ambiguous mesh coordinates for breakline point [{x}, {y}]"
            );
            let [x, y] = candidate.unwrap();
            point[..8].copy_from_slice(&x.to_le_bytes());
            point[8..].copy_from_slice(&y.to_le_bytes());
        }
    }
    Ok(())
}

fn decimal_key(point: [f64; 2]) -> [String; 2] {
    // The legacy 16-character authored coordinate field preserves 15 significant
    // digits. A retained mesh vertex can keep the binary precision lost there.
    point.map(|coord| format!("{coord:.14e}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn projected_decimal_text_can_round_adjacent_binary_values_together() {
        let x = 89_431.050_602_544_4_f64;
        assert_eq!(decimal_key([x, 423.0]), decimal_key([x.next_down(), 423.0]));
        assert_ne!(decimal_key([x, 423.0]), decimal_key([x + 0.1, 423.0]));
    }
}
