use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_stage4::h5write::{Dataset, File, Storage};

const UNLIMITED: u64 = u64::MAX;
const CHUNK_BYTES: u64 = 64 * 1024;

struct ChunkDimensions {
    chunks: Vec<u64>,
    maximum: Vec<u64>,
}

pub(super) fn apply(file: &mut File) -> Result<()> {
    for dataset in &mut file.datasets {
        if let Some(ChunkDimensions { chunks, maximum }) = chunk_dimensions(dataset)? {
            dataset.max_shape = Some(maximum);
            dataset.storage = Storage {
                chunks: Some(chunks),
                deflate: Some(1),
            };
        }
    }
    Ok(())
}

fn chunk_dimensions(dataset: &Dataset) -> Result<Option<ChunkDimensions>> {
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
        ["Geometry", "2D Flow Areas", "Attributes"]
        | [
            "Geometry",
            "2D Flow Area Break Lines" | "Structures" | "Land Cover (Manning's n)",
            ..,
            "Attributes",
        ]
        | [
            "Geometry",
            "Structures",
            "Bridge Coefficient Attributes" | "Default Weir Connectivity" | "Table Info",
        ]
        | ["Geometry", "Boundary Condition Lines", "External Faces"]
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
        ["Geometry", "2D Flow Areas", leaf]
            if matches!(
                *leaf,
                "Cell Info" | "Cell Points" | "Polygon Info" | "Polygon Parts" | "Polygon Points"
            ) => {}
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
            "Cross Sections",
            "Flow Distribution",
            "Stations",
        ] => {
            // Authored coordinates, elevation/classification arrays, and station rows are fixed.
        }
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
        ["Geometry", "Cross Sections", "Flow Distribution", leaf] => {
            unlimited_rows = true;
            chunk[0] = match *leaf {
                "Info" => shape[0],
                "Water Surface" => 200,
                _ => 240,
            };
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
