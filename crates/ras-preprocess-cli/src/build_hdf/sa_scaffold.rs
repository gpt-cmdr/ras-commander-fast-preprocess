//! Authored storage-area polygon and elevation/volume tables.

use anyhow::{Result, ensure};
use ras_commander_fast_preprocess_hdf::authored_geometry::storage_area::StorageArea;
use ras_commander_fast_preprocess_stage4::h5write::{Attr, Dataset, Field, File, H5Type};
use ras_commander_fast_preprocess_xs::{STORAGE_AREAS, polygon_area};

use super::placeholder;

const F32: H5Type = H5Type::Float { size: 4 };
const F64: H5Type = H5Type::Float { size: 8 };
const I32: H5Type = H5Type::Int {
    size: 4,
    signed: true,
};
const NAME: H5Type = H5Type::Str { len: 16 };
const MISSING: [u8; 4] = 0xffc0_0000_u32.to_le_bytes();

fn table(name: &str, kind: H5Type, shape: Vec<u64>, bytes: Vec<u8>, attrs: Vec<Attr>) -> Dataset {
    let mut dataset = placeholder::raw(format!("{STORAGE_AREAS}/{name}"), kind, shape, bytes);
    dataset.attrs = attrs;
    dataset
}

fn index(
    name: &str,
    values: &[i32],
    columns: &[&str],
    feature: Option<&str>,
    row: &str,
) -> Dataset {
    let mut attrs = vec![column(columns), Attr::text("Row", row)];
    if let Some(feature) = feature {
        attrs.push(Attr::text("Feature Type", feature));
    }
    table(
        name,
        I32,
        vec![1, values.len() as u64],
        values.iter().flat_map(|v| v.to_le_bytes()).collect(),
        attrs,
    )
}

fn column(names: &[&str]) -> Attr {
    let width = names.iter().map(|name| name.len()).max().unwrap_or(1);
    placeholder::strings("Column", width as u32, &[names.len() as u64], names)
}

pub(super) fn append(file: &mut File, area: StorageArea) -> Result<()> {
    let points = i32::try_from(area.ring.len())?;
    let count = i32::try_from(area.volume_elevation.len())?;
    let geometry_area = polygon_area(&area.ring, &[[0, points]])?;
    ensure!(
        geometry_area.is_finite() && geometry_area > 0.0,
        "storage-area polygon must have positive native signed area"
    );
    let schema = H5Type::Compound {
        size: 44,
        fields: [
            ("Name", 0, NAME),
            ("Mode", 16, NAME),
            ("Avg Area", 32, F32),
            ("Min Elev", 36, F32),
            ("Elev Vol Count", 40, I32),
        ]
        .into_iter()
        .map(|(name, offset, dtype)| Field {
            name: name.into(),
            offset,
            dtype,
        })
        .collect(),
    };
    let mut attributes = vec![0; 32];
    attributes[..area.name.len()].copy_from_slice(area.name.as_bytes());
    attributes[16..27].copy_from_slice(b"Elev Vol RC");
    attributes.extend_from_slice(&MISSING);
    attributes.extend_from_slice(&MISSING);
    attributes.extend_from_slice(&count.to_le_bytes());

    let point_columns = ["Point Starting Index", "Point Count"];
    file.datasets.extend([
        table("Attributes", schema, vec![1], attributes, vec![]),
        table(
            "Polygon Area",
            F64,
            vec![1],
            geometry_area.to_le_bytes().to_vec(),
            vec![],
        ),
        index(
            "Polygon Info",
            &[0, points, 0, 1],
            &[
                "Point Starting Index",
                "Point Count",
                "Part Starting Index",
                "Part Count",
            ],
            Some("Polygon"),
            "Feature",
        ),
        index("Polygon Parts", &[0, points], &point_columns, None, "Part"),
        table(
            "Polygon Points",
            F64,
            vec![points as u64, 2],
            area.ring
                .into_iter()
                .flatten()
                .flat_map(f64::to_le_bytes)
                .collect(),
            vec![column(&["X", "Y"]), Attr::text("Row", "Points")],
        ),
        index(
            "Volume Elevation Info",
            &[0, count],
            &["Starting Index", "Count"],
            None,
            "Feature",
        ),
        table(
            "Volume Elevation Values",
            F32,
            vec![count as u64, 2],
            area.volume_elevation
                .into_iter()
                .flatten()
                .flat_map(f32::to_le_bytes)
                .collect(),
            vec![
                column(&["Volume", "Elevation"]),
                Attr::text("Row", "Values"),
            ],
        ),
    ]);
    Ok(())
}
