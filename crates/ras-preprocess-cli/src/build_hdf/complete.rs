//! Assemble a complete geometry from in-memory scaffold and computed products.

use std::{io::Write, path::Path};

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::{FLOW_AREAS_GROUP, authored_geometry::Units};
use ras_commander_fast_preprocess_stage4::h5write::{self, Attr, File, H5Type, Values};
use ras_commander_fast_preprocess_xs::PROPERTY_TABLES;

use super::{Args, directory, placeholder, prepare, products, refusal, stages};
use crate::Common;

pub(super) fn run(args: &Args, common: &Common) -> Result<()> {
    ensure!(
        !args.out_hdf.exists(),
        "{} already exists",
        args.out_hdf.display()
    );
    let candidate = build(args, common)?;
    write_new(&args.out_hdf, &candidate)?;
    println!(
        "{}",
        serde_json::json!({"status": "complete", "wrote": true, "geometry": args.out_hdf})
    );
    Ok(())
}

fn build(args: &Args, common: &Common) -> Result<File> {
    // Reject authored reaches/connections before allocating any temporary files.
    let text = std::fs::read_to_string(&args.geom)?;
    let counts =
        ras_commander_fast_preprocess_hdf::features::parse_text(&text, &Default::default());
    let unsupported = counts
        .counts
        .keys()
        .filter(|c| **c != ras_commander_fast_preprocess_hdf::Component::TwoDConnections)
        .collect::<Vec<_>>();
    if !unsupported.is_empty() {
        return Err(refusal(format!(
            "unsupported authored geometry components {unsupported:?}"
        )));
    }
    let timestamp = completion_time(args.timestamp.as_deref())
        .map_err(|error| refusal(format!("{error:#}")))?;
    let mut input = prepare(args).map_err(|error| refusal(format!("{error:#}")))?;
    let scratch = tempfile::Builder::new()
        .prefix(".ras-preprocess-")
        .tempdir_in(directory(&args.out_hdf))?;
    let bundle = scratch.path().join("products");
    let strict = Common {
        storage_association_replay: false,
        require_supported_version: true,
        allow_unqualified: vec![],
    };
    // The standalone command never inherits an opt-in that bypasses "all" scope.
    let _ = common;
    stages(&input, args, &strict, &bundle)?;
    let metric = input.units == Units::Si;
    let areas = input
        .geometry
        .areas
        .iter()
        .map(|a| a.name.clone())
        .collect::<Vec<_>>();
    let regions = input
        .geometry
        .land_cover
        .regions
        .iter()
        .map(|r| r.name.clone())
        .collect::<Vec<_>>();
    products::append(&mut input.hdf, &bundle, metric, &regions)?;
    placeholder::append(&mut input.hdf, &areas, &input.geometry.connections, metric)?;
    append_metadata(
        &mut input.hdf,
        &areas,
        input.geometry.connections.len(),
        &input.calibration_hashes,
        &timestamp,
    )?;
    Ok(input.hdf)
}

const PROPERTY_TABLES_ALIAS: &str = "Geometry/GeomPreprocess/Property Tables";

fn write_new(path: &Path, file: &File) -> Result<()> {
    // Native exposes the same group and its tables through both paths.
    let data = h5write::encode_with_group_link(file, PROPERTY_TABLES_ALIAS, PROPERTY_TABLES)
        .context("linking geometry property tables")?;
    // Check the candidate is readable before a temporary output is created.
    ras_commander_fast_preprocess_hdf::GeometryHdf::from_bytes(path, &data)
        .context("reading reconstructed geometry")?;
    let mut temp = tempfile::Builder::new()
        .prefix(".ras-preprocess-")
        .tempfile_in(directory(path))?;
    temp.write_all(&data)?;
    temp.as_file().sync_all()?;
    temp.persist_noclobber(path).map_err(|error| error.error)?;
    Ok(())
}

fn append_metadata(
    file: &mut File,
    areas: &[String],
    connections: usize,
    calibration_hashes: &[[u8; 32]],
    timestamp: &str,
) -> Result<()> {
    let mut groups = Vec::new();
    for (path, attrs) in &mut file.group_attrs {
        if path == "Geometry" {
            attrs.push(Attr::text("Geometry Time", timestamp));
            attrs.push(Attr::text("Complete Geometry", "True"));
            if attrs
                .iter()
                .any(|a| a.name == "Sediment Bed Material Filename")
                && !attrs.iter().any(|a| a.name == "Soil Filename")
            {
                for field in ["File Date", "Filename", "Layername"] {
                    attrs.push(Attr::text(&format!("Soil {field}"), ""));
                }
            }
        }
        let area_index = path
            .strip_prefix(FLOW_AREAS_GROUP)
            .and_then(|name| name.strip_prefix('/'))
            .and_then(|name| areas.iter().position(|area| name == area));
        if let Some(index) = area_index {
            attrs.push(Attr::text(
                "Property Tables Last Computed",
                &timestamp.to_ascii_uppercase(),
            ));
            if let Some(hash) = calibration_hashes.get(index) {
                attrs.push(Attr::numbers(
                    "Property Tables LC Hash",
                    H5Type::Bitfield8,
                    32,
                    hash.to_vec(),
                ));
            }
            for key in [
                "Connection Profile Hash",
                "Infiltration Override Table Hash",
                "Percent Impervious Override Table Hash",
            ] {
                attrs.push(empty_hash(key));
            }
        }
        if path == "Geometry" || area_index.is_some() {
            for layer in [
                "Terrain",
                "Land Cover",
                "Infiltration",
                "Percent Impervious",
                "Sediment Bed Material",
                "Soil",
            ] {
                if !attrs.iter().any(|a| {
                    a.name == format!("{layer} Filename")
                        && !matches!(&a.values, Values::Bytes(bytes) if bytes.is_empty())
                }) {
                    continue;
                }
                if layer != "Terrain" {
                    attrs.push(Attr::text(
                        &format!("{layer} Date Last Modified"),
                        &timestamp.to_ascii_uppercase(),
                    ));
                }
                attrs.push(Attr::text(
                    &format!("{layer} File Date"),
                    &timestamp.to_ascii_uppercase(),
                ));
                let assoc_path = format!("{path}/{layer}");
                if area_index.is_some()
                    && layer != "Land Cover"
                    && layer != "Terrain"
                    && file
                        .datasets
                        .iter()
                        .any(|d| d.name.starts_with(&format!("{assoc_path}/")))
                {
                    let assoc_attrs = attrs
                        .iter()
                        .filter(|a| {
                            a.name.starts_with(&format!("{layer} ")) && !a.name.ends_with(" Hash")
                        })
                        .cloned()
                        .collect::<Vec<_>>();
                    groups.push((assoc_path, assoc_attrs));
                }
            }
        }
    }
    file.group_attrs.extend(groups);
    file.group_attrs.extend([
        (
            "Geometry/Structures".to_string(),
            [
                "Bridge/Culvert Count",
                "Connection Count",
                "Inline Structure Count",
                "Lateral Structure Count",
            ]
            .into_iter()
            .map(|key| {
                placeholder::i32_attr(
                    key,
                    if key == "Connection Count" {
                        connections as i32
                    } else {
                        0
                    },
                )
            })
            .chain([Attr {
                name: "Has Bridge Opening (2D)".to_string(),
                dtype: H5Type::Int {
                    size: 1,
                    signed: false,
                },
                shape: None,
                values: Values::Bytes(vec![0]),
            }])
            .collect(),
        ),
        (
            "Geometry/Structures/Property Tables".to_string(),
            vec![placeholder::i32_attr("NRCF", 0)],
        ),
    ]);
    Ok(())
}

fn empty_hash(name: &str) -> Attr {
    Attr::numbers(
        name,
        H5Type::Bitfield8,
        32,
        // SHA-256 of the empty native stream.
        vec![
            0xe3, 0xb0, 0xc4, 0x42, 0x98, 0xfc, 0x1c, 0x14, 0x9a, 0xfb, 0xf4, 0xc8, 0x99, 0x6f,
            0xb9, 0x24, 0x27, 0xae, 0x41, 0xe4, 0x64, 0x9b, 0x93, 0x4c, 0xa4, 0x95, 0x99, 0x1b,
            0x78, 0x52, 0xb8, 0x55,
        ],
    )
}

fn completion_time(value: Option<&str>) -> Result<String> {
    let Some(value) = value else {
        return native_utc();
    };
    ensure!(
        value.is_ascii() && value.len() == 18,
        "invalid completion timestamp"
    );
    let parse = |range: std::ops::Range<usize>| -> Result<u64> {
        let digits = &value[range];
        ensure!(
            digits.bytes().all(|b| b.is_ascii_digit()),
            "invalid completion timestamp"
        );
        Ok(digits.parse()?)
    };
    let day = parse(0..2)?;
    let year = parse(5..9)?;
    let month = month_days(year)
        .into_iter()
        .find(|(month, _)| month.eq_ignore_ascii_case(&value[2..5]))
        .context("invalid completion timestamp month")?;
    ensure!(
        year > 0
            && (1..=month.1).contains(&day)
            && value.as_bytes()[9] == b' '
            && value.as_bytes()[12] == b':'
            && value.as_bytes()[15] == b':'
            && parse(10..12)? < 24
            && parse(13..15)? < 60
            && parse(16..18)? < 60,
        "invalid completion timestamp"
    );
    Ok(format!("{day:02}{}{year:04} {}", month.0, &value[10..]))
}

fn is_leap(year: u64) -> bool {
    year.is_multiple_of(4) && (!year.is_multiple_of(100) || year.is_multiple_of(400))
}

fn month_days(year: u64) -> [(&'static str, u64); 12] {
    [
        ("Jan", 31),
        ("Feb", 28 + u64::from(is_leap(year))),
        ("Mar", 31),
        ("Apr", 30),
        ("May", 31),
        ("Jun", 30),
        ("Jul", 31),
        ("Aug", 31),
        ("Sep", 30),
        ("Oct", 31),
        ("Nov", 30),
        ("Dec", 31),
    ]
}

fn native_utc() -> Result<String> {
    use std::time::{SystemTime, UNIX_EPOCH};
    let seconds = SystemTime::now().duration_since(UNIX_EPOCH)?.as_secs();
    let mut days = seconds / 86400;
    let mut year = 1970;
    while days >= 365 + u64::from(is_leap(year)) {
        days -= 365 + u64::from(is_leap(year));
        year += 1;
    }
    let mut month = "";
    for (name, count) in month_days(year) {
        if days < count {
            month = name;
            break;
        }
        days -= count;
    }
    Ok(format!(
        "{:02}{month}{year:04} {:02}:{:02}:{:02}",
        days + 1,
        seconds / 3600 % 24,
        seconds / 60 % 60,
        seconds % 60
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn timestamp_normalizes_month_and_checks_the_calendar() -> Result<()> {
        assert_eq!(
            completion_time(Some("29FEB2024 23:59:59"))?,
            "29Feb2024 23:59:59"
        );
        assert!(completion_time(Some("29FEB2025 23:59:59")).is_err());
        assert!(completion_time(Some("29FEB2024 24:00:00")).is_err());
        assert!(completion_time(Some("29FEB2024Z23:59:59")).is_err());
        Ok(())
    }

    #[test]
    fn atomic_output_preserves_an_existing_file() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let destination = directory.path().join("example.g01.hdf");
        std::fs::write(&destination, b"existing geometry")?;
        let candidate = File {
            attrs: vec![Attr::text("File Type", "HEC-RAS Results")],
            group_attrs: vec![
                (PROPERTY_TABLES.to_owned(), Vec::new()),
                ("Geometry/GeomPreprocess".to_owned(), Vec::new()),
            ],
            ..File::default()
        };
        let error = write_new(&destination, &candidate).unwrap_err();
        assert_eq!(
            error
                .downcast_ref::<std::io::Error>()
                .map(std::io::Error::kind),
            Some(std::io::ErrorKind::AlreadyExists)
        );
        assert_eq!(std::fs::read(&destination)?, b"existing geometry");
        assert_eq!(std::fs::read_dir(directory.path())?.count(), 1);
        Ok(())
    }
}
