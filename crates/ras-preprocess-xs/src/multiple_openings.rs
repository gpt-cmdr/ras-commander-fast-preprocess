//! Authored HDF geometry for a 1D multiple-opening crossing.
//!
//! Each row is one conveyance opening, culvert opening, or bridge opening.
//! The four stations bound the search for stagnation points on the two
//! approach sections. Adjacent openings may have overlapping search limits.

use anyhow::{Context, Result, bail, ensure};
use ras_commander_fast_preprocess_hdf::GeometryHdf;

use crate::geometry::{Record, floats, integer, records, text};

const STRUCTURES: &str = "Geometry/Structures";
const ATTRIBUTES: &str = "Geometry/Structures/Attributes";
const OPENINGS: &str = "Geometry/Structures/Multiple Opening Attributes";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OpeningKind {
    Conveyance,
    Culvert,
    Bridge,
}

/// Authored stagnation-search bounds in the source cross section's stations.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StagnationLimits {
    pub left: f32,
    pub right: f32,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Opening {
    pub kind: OpeningKind,
    pub upstream: StagnationLimits,
    pub downstream: StagnationLimits,
}

/// A crossing and its openings in authored order. The structure index is
/// the row in the parent Attributes table and the foreign key used by the
/// bridge coefficient and culvert group tables.
#[derive(Clone, Debug, PartialEq)]
pub struct MultipleOpening {
    pub structure_index: usize,
    pub name: String,
    pub openings: Vec<Opening>,
}

/// Read authored opening geometry. This only reads geometry inputs and can
/// be used with HDFs that have no computed hydraulic property tables.
pub fn read_multiple_openings(hdf: &GeometryHdf) -> Result<Vec<MultipleOpening>> {
    let file = hdf.file();
    let Ok(structures) = file.group(STRUCTURES) else {
        return Ok(Vec::new());
    };
    let (_, datasets) = structures.member_names()?;
    let has_openings = datasets
        .iter()
        .any(|name| name == "Multiple Opening Attributes");
    if !datasets.iter().any(|name| name == "Attributes") {
        ensure!(
            !has_openings,
            "multiple-opening table has no structure attributes"
        );
        return Ok(Vec::new());
    }
    let attributes = records(&file.dataset(ATTRIBUTES)?)?;
    let openings = if has_openings {
        records(&file.dataset(OPENINGS)?)?
    } else {
        Vec::new()
    };
    decode(&attributes, &openings)
}

fn decode(structures: &[Record], openings: &[Record]) -> Result<Vec<MultipleOpening>> {
    let mut crossings = structures
        .iter()
        .enumerate()
        .map(|(structure_index, record)| {
            if text(record, "Type")? != "Multiple Opening" {
                return Ok(None);
            }
            Ok(Some(MultipleOpening {
                structure_index,
                name: text(record, "Groupname")?.to_owned(),
                openings: Vec::new(),
            }))
        })
        .collect::<Result<Vec<_>>>()?;
    for row in openings {
        let owner = usize::try_from(integer(row, "Structure ID")?)?;
        let crossing = crossings
            .get_mut(owner)
            .and_then(Option::as_mut)
            .with_context(|| {
                format!("multiple-opening row references invalid structure {owner}")
            })?;
        let opening = read_opening(row).with_context(|| {
            format!("{}: opening {}", crossing.name, crossing.openings.len() + 1)
        })?;
        crossing.openings.push(opening);
    }
    let crossings: Vec<_> = crossings.into_iter().flatten().collect();
    for crossing in &crossings {
        ensure!(
            (1..=7).contains(&crossing.openings.len()),
            "{}: expected 1 to 7 opening records, found {}",
            crossing.name,
            crossing.openings.len(),
        );
    }
    Ok(crossings)
}

fn read_opening(row: &Record) -> Result<Opening> {
    let kind = match integer(row, "Type")? {
        1 => OpeningKind::Conveyance,
        2 => OpeningKind::Culvert,
        3 => OpeningKind::Bridge,
        kind => bail!("unknown opening type {kind}"),
    };
    let limits = |end, left, right| {
        let left = floats(row, left)?;
        let right = floats(row, right)?;
        ensure!(
            left.is_finite() && right.is_finite() && left <= right,
            "{end} stagnation limits are invalid: {left}, {right}",
        );
        Ok(StagnationLimits { left, right })
    };
    Ok(Opening {
        kind,
        upstream: limits("upstream", "US Sta L", "US Sta R")?,
        downstream: limits("downstream", "DS Sta L", "DS Sta R")?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use ras_commander_fast_preprocess_hdf::AttrValue::{F32, I64, Text};

    fn structure(kind: &str) -> Record {
        [
            ("Type".into(), Text(kind.into())),
            ("Groupname".into(), Text("crossing".into())),
        ]
        .into_iter()
        .collect()
    }

    fn opening(owner: i64, kind: i64, stations: [f32; 4]) -> Record {
        [
            ("Structure ID".into(), I64(owner)),
            ("Type".into(), I64(kind)),
            ("US Sta L".into(), F32(stations[0])),
            ("US Sta R".into(), F32(stations[1])),
            ("DS Sta L".into(), F32(stations[2])),
            ("DS Sta R".into(), F32(stations[3])),
        ]
        .into_iter()
        .collect()
    }

    #[test]
    fn retains_authored_opening_order_and_independent_face_limits() {
        let crossings = decode(
            &[structure("Bridge"), structure("Multiple Opening")],
            &[
                opening(1, 2, [0.0, 50.0, 1.0, 50.0]),
                opening(1, 3, [40.0, 90.0, 45.0, 95.0]),
                opening(1, 3, [85.0, 130.0, 80.0, 125.0]),
            ],
        )
        .unwrap();
        assert_eq!(crossings.len(), 1);
        let crossing = &crossings[0];
        assert_eq!(crossing.structure_index, 1);
        assert_eq!(crossing.openings[0].kind, OpeningKind::Culvert);
        assert_eq!(crossing.openings[1].kind, OpeningKind::Bridge);
        assert_eq!(
            crossing.openings[1].upstream,
            StagnationLimits {
                left: 40.0,
                right: 90.0
            }
        );
        assert_eq!(
            crossing.openings[1].downstream,
            StagnationLimits {
                left: 45.0,
                right: 95.0
            }
        );
        assert_eq!(crossing.openings[2].upstream.left, 85.0);
    }

    #[test]
    fn refuses_missing_or_malformed_opening_records() {
        let structures = [structure("Multiple Opening"), structure("Bridge")];
        assert!(decode(&structures, &[]).is_err());
        assert!(decode(&structures, &[opening(1, 2, [0.0, 1.0, 0.0, 1.0])]).is_err());
        assert!(decode(&structures, &[opening(0, 99, [0.0, 1.0, 0.0, 1.0])]).is_err());
        assert!(decode(&structures, &[opening(0, 2, [1.0, 0.0, 0.0, 1.0])]).is_err());
        assert!(decode(&structures, &[opening(0, 2, [0.0, 1.0, f32::NAN, 1.0])]).is_err());
    }
}
