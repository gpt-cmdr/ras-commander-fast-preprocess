//! Import the shared all-stage pipeline's products into the new HDF.

use std::{fs, path::Path};

use anyhow::{Context, Result, bail, ensure};
use ras_commander_fast_preprocess_hdf::{FLOW_AREAS_GROUP, landcover::LAND_COVER_GROUP};
use ras_commander_fast_preprocess_stage4::h5write::{Attr, Field, File, H5Type};
use serde::Deserialize;

use super::placeholder::{raw, strings};

const I32: H5Type = H5Type::Int {
    size: 4,
    signed: true,
};
const F32: H5Type = H5Type::Float { size: 4 };
const F64: H5Type = H5Type::Float { size: 8 };

#[derive(Deserialize)]
struct Manifest {
    datasets: Vec<Product>,
    geometry_datasets: Vec<Product>,
    report: serde_json::Value,
}
#[derive(Deserialize)]
struct Product {
    area: Option<String>,
    dataset: String,
    dtype: String,
    shape: Vec<u64>,
    file: String,
}

pub(super) fn append(
    file: &mut File,
    directory: &Path,
    metric: bool,
    region_names: &[String],
) -> Result<()> {
    let manifest: Manifest = serde_json::from_slice(&fs::read(directory.join("manifest.json"))?)?;
    if let Some(error) = manifest
        .report
        .pointer("/land_cover_regions/error")
        .and_then(|v| v.as_str())
    {
        bail!("land-cover region preprocessing failed: {error}");
    }
    ensure!(
        !manifest.datasets.is_empty(),
        "2D preprocessing produced no mesh tables"
    );
    for table in manifest
        .datasets
        .into_iter()
        .chain(manifest.geometry_datasets)
    {
        let Product {
            area,
            dataset,
            dtype,
            shape,
            file: bytes_file,
        } = table;
        ensure!(
            Path::new(&bytes_file).components().count() == 1,
            "invalid intermediate dataset filename"
        );
        let data = fs::read(directory.join(bytes_file))?;
        if area.is_none() && dataset == "Geometry/Storage Areas/Polygon Area" {
            let authored = file
                .datasets
                .iter()
                .find(|value| value.name == dataset)
                .context("storage polygon area is absent from the authored scaffold")?;
            ensure!(
                dtype == "<f8"
                    && authored.dtype == F64
                    && authored.shape.as_deref() == Some(&shape)
                    && authored.data == data,
                "storage polygon area differs from the authored scaffold"
            );
            continue;
        }
        let (path, attrs) = if let Some(area) = area {
            (
                format!("{FLOW_AREAS_GROUP}/{area}/{dataset}"),
                area_attrs(&dataset, metric),
            )
        } else {
            ensure!(
                dataset.starts_with(&format!("{LAND_COVER_GROUP}/")),
                "unsupported geometry-level product {dataset}"
            );
            let attrs = polygon_attrs(&dataset);
            (dataset, attrs)
        };
        let (element, width) = match dtype.as_str() {
            "<i4" => (I32, 4),
            "<f4" => (F32, 4),
            "<f8" => (F64, 8),
            _ => region_type(&path, &dtype, &shape, data.len(), region_names)?,
        };
        let size = shape
            .iter()
            .try_fold(width, |n, &d| n.checked_mul(d))
            .context("dataset byte count overflow")?;
        ensure!(
            size == data.len() as u64,
            "{path}: intermediate dataset size differs from its shape"
        );
        let mut value = raw(path, element, shape, data);
        value.attrs = attrs;
        if let Some(index) = file.datasets.iter().position(|d| d.name == value.name) {
            file.datasets[index] = value;
        } else {
            file.datasets.push(value);
        }
    }
    set_geometry_fill_values(file)?;
    Ok(())
}

// The Windows 7.0.2 writer sets sentinel fill values on these mesh,
// property-table and calibration polygon arrays. Other datasets use the
// HDF5 library default, even when they have the same numeric type.
fn set_geometry_fill_values(file: &mut File) -> Result<()> {
    for dataset in &mut file.datasets {
        let area_dataset = dataset
            .name
            .strip_prefix(FLOW_AREAS_GROUP)
            .and_then(|name| name.strip_prefix('/'))
            .and_then(|relative| relative.split_once('/'))
            .is_some_and(|(_, name)| {
                matches!(
                    name,
                    "Cells Center Coordinate"
                        | "Cells Center Manning's n"
                        | "Cells Face and Orientation Info"
                        | "Cells Face and Orientation Values"
                        | "Cells FacePoint Indexes"
                        | "Cells Minimum Elevation"
                        | "Cells Surface Area"
                        | "Cells Volume Elevation Info"
                        | "Cells Volume Elevation Values"
                        | "FacePoints Cell Index Values"
                        | "FacePoints Cell Info"
                        | "FacePoints Coordinate"
                        | "FacePoints Face and Orientation Info"
                        | "FacePoints Face and Orientation Values"
                        | "FacePoints Is Perimeter"
                        | "Faces Area Elevation Info"
                        | "Faces Area Elevation Values"
                        | "Faces Cell Indexes"
                        | "Faces FacePoint Indexes"
                        | "Faces Low Elevation Centroid"
                        | "Faces Minimum Elevation"
                        | "Faces NormalUnitVector and Length"
                        | "Faces Perimeter Info"
                        | "Faces Perimeter Values"
                        | "Faces Profile Info"
                        | "Faces Profile Values"
                        | "Perimeter"
                )
            });
        let calibration_polygon = dataset
            .name
            .strip_prefix(LAND_COVER_GROUP)
            .and_then(|name| name.strip_prefix('/'))
            .is_some_and(|name| {
                matches!(name, "Polygon Info" | "Polygon Parts" | "Polygon Points")
            });
        if area_dataset || calibration_polygon {
            dataset.fill = match dataset.dtype {
                I32 => i32::MIN.to_le_bytes().to_vec(),
                F32 => 0xffc0_0000_u32.to_le_bytes().to_vec(),
                F64 => 0xfff8_0000_0000_0000_u64.to_le_bytes().to_vec(),
                _ => bail!("{}: unsupported geometry fill datatype", dataset.name),
            };
        }
    }
    Ok(())
}

fn region_type(
    path: &str,
    dtype: &str,
    shape: &[u64],
    data_len: usize,
    region_names: &[String],
) -> Result<(H5Type, u64)> {
    let mut fields = Vec::new();
    let mut offset = 0u32;
    let mut push = |name: &str, dtype: H5Type, width| {
        fields.push(Field {
            name: name.to_string(),
            offset,
            dtype,
        });
        offset += width;
    };
    let name = path
        .strip_prefix(LAND_COVER_GROUP)
        .and_then(|name| name.strip_prefix('/'));
    match name {
        Some("Attributes") => {
            let (name, area) = dtype
                .split_once("('Name', 'S")
                .and_then(|(_, t)| t.split_once("'), ('2D Area Name', 'S"))
                .context("unrecognized calibration region attribute fields")?;
            let name: u32 = name.parse()?;
            let area: u32 = area
                .strip_suffix("')]")
                .context("unrecognized calibration area field")?
                .parse()?;
            push("Name", H5Type::Str { len: name }, name);
            push("2D Area Name", H5Type::Str { len: area }, area);
        }
        Some("Calibration Table") => {
            let [rows] = shape else {
                bail!("calibration table must be one-dimensional")
            };
            let stride = data_len
                .checked_div(usize::try_from(*rows)?)
                .context("calibration table has no rows")?;
            let name = stride
                .checked_sub(4 * (1 + region_names.len()))
                .context("invalid calibration table width")?;
            let name = u32::try_from(name)?;
            ensure!(name > 0, "missing land-cover name field");
            push("Land Cover Name", H5Type::Str { len: name }, name);
            push("Base Manning's n Value", F32, 4);
            for region in region_names {
                ensure!(
                    !region.is_empty() && !region.as_bytes().contains(&0),
                    "invalid region field name"
                );
                push(region, F32, 4);
            }
        }
        Some("Internal Cells" | "Internal Faces" | "External Faces") => {
            push("Region ID", I32, 4);
            push(
                if name == Some("Internal Cells") {
                    "Cell Index"
                } else {
                    "Face Index"
                },
                I32,
                4,
            );
        }
        _ => bail!("unsupported compound product {path}: {dtype}"),
    }
    Ok((
        H5Type::Compound {
            size: offset,
            fields,
        },
        u64::from(offset),
    ))
}

pub(super) fn column(name: &str, labels: &[&str]) -> Attr {
    let width = labels.iter().map(|n| n.len()).max().unwrap_or(1) as u32;
    strings(name, width, &[labels.len() as u64], labels)
}

fn area_attrs(dataset: &str, metric: bool) -> Vec<Attr> {
    let (length, area, volume, manning) = if metric {
        ("m", "m^2", "m^3", "s/m^(1/3)")
    } else {
        ("ft", "ft^2", "ft^3", "s/m^(1/3)")
    };
    let info = &["Starting Index", "Count"];
    let (row, labels, units, plot) = match dataset {
        "FacePoints Elevation" => return vec![Attr::text("Can Plot", "False")],
        "Faces Profile Info" => ("Face", &info[..], &[][..], false),
        "Faces Profile Values" => (
            "row",
            &["Station", "Elevation"][..],
            &[length, length][..],
            false,
        ),
        "Cells Center Manning's n" => ("Cell", &["Index"][..], &[][..], false),
        "Faces Area Elevation Info" => ("Face", &info[..], &[][..], true),
        "Faces Area Elevation Values" => (
            "row",
            &["Z", "Area", "Wetted Perimeter", "Manning's n"][..],
            &[length, area, length, manning][..],
            true,
        ),
        "Faces Minimum Elevation" => ("Face", &["Minimum Elevation"][..], &[][..], false),
        "Faces Low Elevation Centroid" => (
            "Face",
            &["Centroid station for bottom 5% of the face area"][..],
            &[][..],
            false,
        ),
        "Cells Volume Elevation Info" => ("Cell", &info[..], &[][..], true),
        "Cells Volume Elevation Values" => (
            "row",
            &["Elevation", "Volume"][..],
            &[length, volume][..],
            true,
        ),
        "Cells Surface Area" => ("Cell", &["Surface Area"][..], &[][..], false),
        "Cells Minimum Elevation" => ("Cell", &["Minimum Elevation"][..], &[][..], false),
        _ => return vec![],
    };
    let mut attrs = vec![
        Attr::text("Can Plot", if plot { "True" } else { "False" }),
        column("Column", labels),
        Attr::text("Row", row),
    ];
    if !units.is_empty() {
        attrs.push(column("Units", units));
    }
    attrs
}

fn polygon_attrs(path: &str) -> Vec<Attr> {
    match path.rsplit('/').next() {
        Some("Polygon Info") => vec![
            column(
                "Column",
                &[
                    "Point Starting Index",
                    "Point Count",
                    "Part Starting Index",
                    "Part Count",
                ],
            ),
            Attr::text("Feature Type", "Polygon"),
            Attr::text("Row", "Feature"),
        ],
        Some("Polygon Parts") => vec![
            column("Column", &["Point Starting Index", "Point Count"]),
            Attr::text("Row", "Part"),
        ],
        Some("Polygon Points") => vec![column("Column", &["X", "Y"]), Attr::text("Row", "Points")],
        _ => vec![],
    }
}

pub(super) fn add_authored_regions(
    file: &mut File,
    regions: &ras_commander_fast_preprocess_terrain::regions::LandCoverRegions,
) -> Result<()> {
    let names: Vec<_> = regions
        .attributes
        .iter()
        .map(|(name, _)| name.clone())
        .collect();
    for (name, dtype, shape, bytes) in regions.datasets() {
        if !matches!(
            name.as_str(),
            "Attributes"
                | "Calibration Table"
                | "Polygon Info"
                | "Polygon Parts"
                | "Polygon Points"
        ) {
            continue;
        }
        let path = format!("{LAND_COVER_GROUP}/{name}");
        let shape = shape.into_iter().map(|n| n as u64).collect::<Vec<_>>();
        let element = match dtype.as_str() {
            "<i4" => I32,
            "<f8" => F64,
            _ => region_type(&path, &dtype, &shape, bytes.len(), &names)?.0,
        };
        let attrs = polygon_attrs(&path);
        let mut table = raw(path, element, shape, bytes);
        table.attrs = attrs;
        file.datasets.push(table);
    }
    Ok(())
}

pub(super) fn add_base_calibration(
    file: &mut File,
    rows: &[(String, f32)],
    classes: &[String],
) -> Result<()> {
    if classes.is_empty() {
        return Ok(());
    }
    let mut bytes = Vec::with_capacity(classes.len() * 36);
    for class in classes {
        ensure!(
            class.is_ascii() && class.len() <= 32,
            "invalid calibration class {class:?}"
        );
        bytes.extend(class.as_bytes());
        bytes.resize(bytes.len() + 32 - class.len(), 0);
        let value = rows
            .iter()
            .find(|(name, _)| name == class)
            .map_or(f32::from_bits(0xffc0_0000), |row| row.1);
        bytes.extend(value.to_le_bytes());
    }
    file.datasets.push(raw(
        format!("{LAND_COVER_GROUP}/Calibration Table"),
        H5Type::Compound {
            size: 36,
            fields: vec![
                Field {
                    name: "Land Cover Name".to_string(),
                    offset: 0,
                    dtype: H5Type::Str { len: 32 },
                },
                Field {
                    name: "Base Manning's n Value".to_string(),
                    offset: 32,
                    dtype: F32,
                },
            ],
        },
        vec![classes.len() as u64],
        bytes,
    ));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn geometry_fill_values_are_scoped_to_native_tables() {
        let mut file = File::default();
        for (path, dtype) in [
            (format!("{FLOW_AREAS_GROUP}/Area/Faces Profile Info"), I32),
            (format!("{FLOW_AREAS_GROUP}/Area/Faces Profile Values"), F32),
            (format!("{FLOW_AREAS_GROUP}/Area/Perimeter"), F64),
            (format!("{LAND_COVER_GROUP}/Polygon Info"), I32),
            (format!("{LAND_COVER_GROUP}/Polygon Points"), F64),
            (format!("{FLOW_AREAS_GROUP}/Polygon Points"), F64),
            (format!("{FLOW_AREAS_GROUP}/Area/FacePoints Elevation"), F32),
            (
                format!("{FLOW_AREAS_GROUP}/Area/Sediment Bed Material/Cells"),
                I32,
            ),
        ] {
            file.datasets.push(raw(path, dtype, vec![0], Vec::new()));
        }
        set_geometry_fill_values(&mut file).unwrap();
        let expected = [
            vec![0, 0, 0, 0x80],
            vec![0, 0, 0xc0, 0xff],
            vec![0, 0, 0, 0, 0, 0, 0xf8, 0xff],
            vec![0, 0, 0, 0x80],
            vec![0, 0, 0, 0, 0, 0, 0xf8, 0xff],
            vec![],
            vec![],
            vec![],
        ];
        for (dataset, fill) in file.datasets.iter().zip(expected) {
            assert_eq!(dataset.fill, fill, "{}", dataset.name);
        }
    }
}
