use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_stage4::h5write::{Dataset, File, Storage};

const UNLIMITED: u64 = u64::MAX;
const CHUNK_BYTES: u64 = 64 * 1024;
const FLOW_CHUNK_ELEMENTS: u64 = 50_000;
const CELL_POINT_CHUNK_ROWS: u64 = 65_536;

struct ChunkDimensions {
    chunks: Vec<u64>,
    maximum: Vec<u64>,
}

pub(super) fn apply(file: &mut File) -> Result<()> {
    let flow_sections = file
        .datasets
        .iter()
        .find(|dataset| dataset.name == "Geometry/Cross Sections/Flow Distribution/Info")
        .and_then(|dataset| dataset.shape.as_deref())
        .and_then(|shape| shape.first().copied());
    for dataset in &mut file.datasets {
        if let Some(ChunkDimensions { chunks, maximum }) = chunk_dimensions(dataset, flow_sections)?
        {
            dataset.max_shape = Some(maximum);
            dataset.storage = Storage {
                chunks: Some(chunks),
                deflate: Some(1),
            };
        }
    }
    Ok(())
}

fn chunk_dimensions(
    dataset: &Dataset,
    flow_sections: Option<u64>,
) -> Result<Option<ChunkDimensions>> {
    let path = dataset.name.split('/').collect::<Vec<_>>();
    let shape = dataset
        .shape
        .as_deref()
        .filter(|shape| !shape.is_empty())
        .with_context(|| format!("unsupported geometry dataset rank for {}", dataset.name))?;
    let mut maximum = shape.to_vec();
    let mut chunk = shape.to_vec();
    let mut unlimited_rows = false;

    match path.as_slice() {
        ["Geometry", "GeomPreprocess", ..]
        | [
            "Geometry",
            "Cross Sections",
            "Property Tables",
            "Cell Info" | "XSEC Info",
        ] => {
            // Solver indexing and fixed property table indexes use contiguous storage.
            return Ok(None);
        }
        ["Geometry", "2D Flow Areas" | "Storage Areas", "Attributes"]
        | [
            "Geometry",
            "2D Flow Area Break Lines"
            | "Structures"
            | "Land Cover (Manning's n)"
            | "River Centerlines",
            ..,
            "Attributes",
        ]
        | [
            "Geometry",
            "Structures",
            "Bridge Coefficient Attributes"
            | "Default Weir Connectivity"
            | "Table Info"
            | "User Defined Weir Connectivity",
        ]
        | [
            "Geometry",
            "Boundary Condition Lines",
            "External Faces" | "Internal Cells" | "Internal Faces",
        ]
        | [
            "Geometry",
            "Cross Sections",
            "Attributes" | "Ineffective Blocks",
        ]
        | [
            "Geometry",
            "Land Cover (Manning's n)",
            "Calibration Table" | "External Faces" | "Internal Cells" | "Internal Faces",
        ] => {
            unlimited_rows = true;
        }
        ["Geometry", "Boundary Condition Lines", "Attributes"] => {
            chunk[0] = 1024;
            unlimited_rows = true;
        }
        ["Geometry", "2D Flow Areas", _, "Infiltration", "Properties"] => {
            chunk[0] = 100;
            unlimited_rows = true;
        }
        [
            "Geometry",
            "Land Cover (Manning's n)",
            leaf @ ("Polygon Info" | "Polygon Parts" | "Polygon Points"),
        ] => {
            maximum.fill(UNLIMITED);
            if *leaf != "Polygon Info" {
                chunk[0] = row_capacity(dataset)?;
            }
        }
        ["Geometry", "2D Flow Areas", "Cell Points"] => {
            chunk[0] = chunk[0].min(CELL_POINT_CHUNK_ROWS);
        }
        [
            "Geometry",
            "2D Flow Areas",
            "Cell Info" | "Polygon Info" | "Polygon Parts" | "Polygon Points",
        ] => {}
        ["Geometry", "2D Flow Areas", _, "FacePoints Elevation"]
        | [
            "Geometry",
            "2D Flow Areas",
            _,
            "Infiltration" | "Percent Impervious" | "Sediment Bed Material",
            _,
        ]
        | [
            "Geometry",
            "Boundary Condition Lines" | "2D Flow Area Break Lines",
            "Polyline Info" | "Polyline Parts" | "Polyline Points",
        ]
        | [
            "Geometry",
            "Structures",
            ..,
            "Centerline Info" | "Centerline Parts" | "Centerline Points" | "Profile Data",
        ]
        | [
            "Geometry",
            "River Centerlines",
            "Polyline Info" | "Polyline Parts" | "Polyline Points",
        ]
        | [
            "Geometry",
            "Cross Sections",
            "Ineffective Info"
            | "Manning's n Info"
            | "Manning's n Values"
            | "Orthogonal Vectors"
            | "Polyline Info"
            | "Polyline Parts"
            | "Polyline Points"
            | "Station Elevation Info"
            | "Station Elevation Values",
        ]
        | [
            "Geometry",
            "Cross Section Interpolation Surfaces",
            "Orthogonal Vectors",
        ] => {
            // Authored coordinates, elevation/classification arrays, and station rows are fixed.
        }
        [
            "Geometry",
            "Storage Areas",
            "Polygon Area"
            | "Polygon Info"
            | "Polygon Parts"
            | "Polygon Points"
            | "Volume Elevation Info"
            | "Volume Elevation Values",
        ] => {}
        ["Geometry", "2D Flow Areas", _, leaf] => {
            maximum.fill(UNLIMITED);
            let limit = row_capacity(dataset)?;
            chunk[0] = match *leaf {
                "Cells Face and Orientation Values"
                | "Cells Volume Elevation Values"
                | "FacePoints Cell Index Values"
                | "FacePoints Face and Orientation Values"
                | "Faces Area Elevation Values"
                | "Faces Perimeter Values"
                | "Faces Profile Values" => limit,
                _ => chunk[0].min(limit),
            };
        }
        [
            "Geometry",
            "Cross Section Interpolation Surfaces",
            "XSIDs" | "Bounding Lines",
        ] => {
            maximum.fill(UNLIMITED);
        }
        [
            "Geometry",
            "River Bank Lines" | "River Edge Lines",
            leaf @ ("Polyline Info" | "Polyline Parts" | "Polyline Points"),
        ]
        | [
            "Geometry",
            "Cross Section Interpolation Surfaces",
            leaf @ ("TIN Info" | "TIN Points" | "TIN Triangles"),
        ] => {
            maximum.fill(UNLIMITED);
            if !matches!(*leaf, "Polyline Info" | "TIN Info") {
                chunk[0] = row_capacity(dataset)?;
            }
        }
        ["Geometry", "Cross Section Interpolation Surfaces", "Areas"] => {}
        ["Geometry", "Cross Sections", "Flow Distribution", leaf] => {
            let width = *shape.get(1).context("missing flow distribution width")?;
            ensure!(width > 0, "empty flow distribution width");
            let sections = flow_sections.context("missing flow distribution section count")?;
            unlimited_rows = *leaf != "Stations";
            let requested = match *leaf {
                "Info" | "Stations" => shape[0],
                "Water Surface" => sections.saturating_mul(100),
                _ => sections.saturating_mul(120),
            };
            chunk[0] = requested.min(FLOW_CHUNK_ELEMENTS / width).max(1);
        }
        [
            "Geometry",
            "Cross Sections",
            "Property Tables",
            "Cell Value" | "XSEC Value",
        ] => {
            unlimited_rows = true;
            chunk[0] = 1;
        }
        _ => anyhow::bail!("unsupported native dataset storage for {}", dataset.name),
    }
    if unlimited_rows {
        maximum[0] = UNLIMITED;
    }
    ensure!(
        chunk
            .iter()
            .all(|dimension| (1..=u64::from(u32::MAX)).contains(dimension))
            && chunk
                .iter()
                .try_fold(u64::from(dataset.dtype.size()), |bytes, dim| {
                    bytes.checked_mul(*dim)
                })
                .is_some_and(|bytes| u32::try_from(bytes).is_ok()),
        "invalid native chunk extents for {}",
        dataset.name
    );
    Ok(Some(ChunkDimensions {
        chunks: chunk,
        maximum,
    }))
}

fn row_capacity(dataset: &Dataset) -> Result<u64> {
    let dimensions = dataset
        .shape
        .as_deref()
        .context("missing geometry dimensions")?;
    let row = dimensions[1..]
        .iter()
        .try_fold(u64::from(dataset.dtype.size()), |bytes, dim| {
            bytes.checked_mul(*dim)
        })
        .filter(|bytes| (1..=CHUNK_BYTES).contains(bytes))
        .with_context(|| format!("unsupported native row width for {}", dataset.name))?;
    Ok(CHUNK_BYTES / row)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ras_commander_fast_preprocess_stage4::h5write::H5Type;

    #[test]
    fn cell_point_chunks_cap_rows_without_extending_the_dataspace() -> Result<()> {
        for (rows, expected) in [(2, 2), (65_536, 65_536), (80_000, 65_536)] {
            let table = super::super::placeholder::raw(
                "Geometry/2D Flow Areas/Cell Points".to_string(),
                H5Type::Float { size: 8 },
                vec![rows, 2],
                Vec::new(),
            );
            let storage = chunk_dimensions(&table, None)?.context("missing cell-point layout")?;
            assert_eq!(storage.chunks, [expected, 2]);
            assert_eq!(storage.maximum, [rows, 2]);
        }
        Ok(())
    }

    #[test]
    fn boundary_line_internal_tables_use_unlimited_deflated_chunks() -> Result<()> {
        for (name, rows) in [
            ("Geometry/Boundary Condition Lines/External Faces", 4),
            ("Geometry/Boundary Condition Lines/Internal Cells", 12),
            ("Geometry/Boundary Condition Lines/Internal Faces", 13),
        ] {
            let table = super::super::placeholder::raw(
                name.to_string(),
                H5Type::Int {
                    size: 4,
                    signed: true,
                },
                vec![rows],
                Vec::new(),
            );
            let storage = chunk_dimensions(&table, None)?.context("missing boundary layout")?;
            assert_eq!(storage.chunks, [rows], "{name}");
            assert_eq!(storage.maximum, [UNLIMITED], "{name}");
        }
        Ok(())
    }
}
