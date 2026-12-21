//! Fingerprints of authored HDF inputs used to build a 1D table bundle.

use std::collections::BTreeMap;

use anyhow::{Context, Result, bail};
use hdf5_reader::{Datatype, StringPadding, StringSize};
use serde::Serialize;
use sha2::{Digest, Sha256};

use crate::{GeometryHdf, attrs::dtype_name};

// Keep this inventory in sync with AUTHORED in scripts/xs_tables/write_back.py.
// Include absent datasets so adding optional inputs invalidates the bundle.
const AUTHORED: &[&str] = &[
    "Geometry/Cross Sections/Attributes",
    "Geometry/Cross Sections/Station Elevation Info",
    "Geometry/Cross Sections/Station Elevation Values",
    "Geometry/Cross Sections/Manning's n Info",
    "Geometry/Cross Sections/Manning's n Values",
    "Geometry/Cross Sections/Ineffective Info",
    "Geometry/Cross Sections/Ineffective Blocks",
    "Geometry/Cross Sections/Obstruction Info",
    "Geometry/Cross Sections/Obstruction Blocks",
    "Geometry/Cross Sections/Deck Low Info",
    "Geometry/Cross Sections/Deck Low Values",
    "Geometry/Cross Sections/Deck High Info",
    "Geometry/Cross Sections/Deck High Values",
    "Geometry/River Centerlines/Attributes",
    "Geometry/Junctions/Attributes",
    "Geometry/Structures/Attributes",
    "Geometry/Structures/Table Info",
    "Geometry/Structures/Profile Data",
    "Geometry/Structures/Culvert Groups/Attributes",
    "Geometry/Storage Areas/Attributes",
    "Geometry/Storage Areas/Polygon Info",
    "Geometry/Storage Areas/Polygon Parts",
    "Geometry/Storage Areas/Polygon Points",
    "Geometry/2D Flow Areas/Attributes",
    "Geometry/Pump Stations/Attributes",
    "Geometry/Pumps/Attributes",
    "Geometry/SA Connections/Attributes",
    "Geometry/Pipe Networks/Attributes",
];

// Separate inventory so existing non-bridge bundles keep their input contract.
const BRIDGE_AUTHORED: &[&str] = &[
    "Geometry/Structures/Bridge Coefficient Attributes",
    "Geometry/Structures/Abutment Attributes",
    "Geometry/Structures/Abutment Data",
    "Geometry/Structures/Pier Attributes",
    "Geometry/Structures/Pier Data",
];

#[derive(Clone, PartialEq, Eq, Serialize)]
pub struct SourceInputs {
    units_system: Option<String>,
    datasets: BTreeMap<&'static str, Option<DatasetInput>>,
}

#[derive(Clone, PartialEq, Eq, Serialize)]
struct DatasetInput {
    shape: Vec<u64>,
    datatype: InputDatatype,
    sha256: String,
}

#[derive(Clone, PartialEq, Eq, Serialize)]
#[serde(untagged)]
enum InputDatatype {
    Scalar(String),
    Text {
        size: u64,
        padding: &'static str,
    },
    Compound {
        size: u64,
        fields: BTreeMap<String, (u64, InputDatatype)>,
    },
    Array {
        dimensions: Vec<u64>,
        base: Box<InputDatatype>,
    },
}

impl InputDatatype {
    fn from_hdf(dtype: &Datatype) -> Result<Self> {
        Ok(match dtype {
            Datatype::FixedPoint { .. } | Datatype::FloatingPoint { .. } => {
                Self::Scalar(dtype_name(dtype))
            }
            Datatype::String {
                size: StringSize::Fixed(size),
                padding,
                ..
            } => Self::Text {
                size: u64::from(*size),
                padding: match padding {
                    StringPadding::NullTerminate => "null-terminate",
                    StringPadding::NullPad => "null-pad",
                    StringPadding::SpacePad => "space-pad",
                },
            },
            Datatype::Compound { size, fields } => Self::Compound {
                size: u64::from(*size),
                fields: fields
                    .iter()
                    .map(|field| {
                        Ok((
                            field.name.clone(),
                            (
                                u64::from(field.byte_offset),
                                Self::from_hdf(&field.datatype)?,
                            ),
                        ))
                    })
                    .collect::<Result<_>>()?,
            },
            Datatype::Array { dims, base } => Self::Array {
                dimensions: dims.to_vec(),
                base: Box::new(Self::from_hdf(base)?),
            },
            _ => bail!("unsupported authored HDF datatype: {}", dtype_name(dtype)),
        })
    }
}

impl SourceInputs {
    /// Capture the authored inputs from the same HDF view used by the engine.
    pub fn capture(hdf: &GeometryHdf) -> Result<Self> {
        Self::capture_datasets(hdf, &[])
    }

    pub fn capture_with_bridge(hdf: &GeometryHdf) -> Result<Self> {
        Self::capture_datasets(hdf, BRIDGE_AUTHORED)
    }

    fn capture_datasets(hdf: &GeometryHdf, extra: &[&'static str]) -> Result<Self> {
        let units_system = hdf
            .root_attributes()?
            .units_system
            .map(|units| units.trim().to_owned());
        let mut datasets = BTreeMap::new();
        for &path in AUTHORED.iter().chain(extra) {
            let input = if let Ok(dataset) = hdf.file().dataset(path) {
                let datatype = InputDatatype::from_hdf(dataset.dtype())
                    .with_context(|| format!("fingerprinting {path}"))?;
                let bytes = dataset
                    .read_raw_bytes()
                    .with_context(|| format!("reading authored input {path}"))?;
                Some(DatasetInput {
                    datatype,
                    shape: dataset.shape().to_vec(),
                    sha256: format!("{:x}", Sha256::digest(bytes)),
                })
            } else {
                None
            };
            datasets.insert(path, input);
        }
        Ok(Self {
            units_system,
            datasets,
        })
    }
}
