//! Assemble a complete geometry from in-memory scaffold and computed products.

use std::{io::Write, path::Path};

use anyhow::{Context, Result, ensure};
use jiff::{Timestamp, tz::TimeZone};
use ras_commander_fast_preprocess_hdf::{
    Component, FLOW_AREAS_GROUP,
    authored_geometry::{
        Project, Units, authored_text, native_timestamp_month, storage_area::StorageArea,
    },
    features,
    one_d_writeback::{BUILD_HDF_PRODUCER_ATTR, BUILD_HDF_PRODUCER_VALUE},
};
use ras_commander_fast_preprocess_stage4::h5write::{self, Attr, File, H5Type, Values};
use ras_commander_fast_preprocess_xs::PROPERTY_TABLES;

use super::dates::{DATE_FORMAT, RASTER_LAYERS, RasterDates, local_zone};
use super::{
    Args, AutoDiscoveredInfiltration, directory, mixed, one_d, placeholder, prepare_geometry,
    products, refusal, stages, storage,
};
use crate::Common;

struct BuiltGeometry {
    file: File,
    auto_discovered_infiltration: Option<AutoDiscoveredInfiltration>,
}

pub(super) fn run(args: &Args, common: &Common) -> Result<()> {
    let zone =
        local_zone(args.local_tz.as_deref()).map_err(|error| refusal(format!("{error:#}")))?;
    let anchored = args
        .anchored_to_cwd()
        .map_err(|error| refusal(format!("{error:#}")))?;
    ensure!(
        !anchored.out_hdf.exists(),
        "{} already exists",
        args.out_hdf.display()
    );
    let built = build(&anchored, common, &zone)?;
    write_new(&anchored.out_hdf, &built.file)?;
    if let Some(infil) = &built.auto_discovered_infiltration {
        eprintln!(
            "warning: auto-discovered infiltration layer {:?} ({}) from .rasmap; pass --infiltration {:?} to pin explicitly or --no-infiltration to omit",
            infil.name, infil.filename, infil.name
        );
    }
    println!(
        "{}",
        success_receipt(
            &args.out_hdf,
            &zone,
            built.auto_discovered_infiltration.as_ref()
        )
    );
    Ok(())
}

fn success_receipt(
    path: &Path,
    zone: &TimeZone,
    auto_discovered_infiltration: Option<&AutoDiscoveredInfiltration>,
) -> serde_json::Value {
    let mut receipt = serde_json::json!({
        "status": "complete",
        "wrote": true,
        "geometry": path,
        "local_tz": zone.iana_name(),
    });
    if let Some(infil) = auto_discovered_infiltration {
        receipt["infiltration_auto_discovered"] = serde_json::json!({
            "name": infil.name,
            "filename": infil.filename,
        });
    }
    receipt
}

fn build(args: &Args, common: &Common, zone: &TimeZone) -> Result<BuiltGeometry> {
    // Classify the exact authored text that will be compiled.
    let text = authored_text(&args.geom)?;
    let scope = authored_scope(&text)?;
    if args.target_ras_version == super::Target::Legacy66
        && !matches!(scope, Scope::Mesh | Scope::Storage2d)
    {
        return Err(refusal(
            "HEC-RAS 6.6 cold builds support only qualified 2D geometry without river reaches"
                .into(),
        ));
    }
    let now = Timestamp::now();
    let timestamp = completion_time(args.timestamp.as_deref(), now)
        .map_err(|error| refusal(format!("{error:#}")))?;
    match scope {
        Scope::River => {
            return one_d::compile(args, &text, &timestamp)
                .map(|file| BuiltGeometry {
                    file,
                    auto_discovered_infiltration: None,
                })
                .map_err(|error| refusal(format!("{error:#}")));
        }
        Scope::FreeLateralRiver => {
            return one_d::compile_free_lateral(args, &text, &timestamp)
                .map(|file| BuiltGeometry {
                    file,
                    auto_discovered_infiltration: None,
                })
                .map_err(|error| refusal(format!("{error:#}")));
        }
        Scope::InlineRiver => {
            return one_d::compile_inline(args, &text, &timestamp)
                .map(|file| BuiltGeometry {
                    file,
                    auto_discovered_infiltration: None,
                })
                .map_err(|error| refusal(format!("{error:#}")));
        }
        Scope::Mixed | Scope::Mesh | Scope::Storage2d => {}
    }
    let river = if scope == Scope::Mixed {
        Some(
            mixed::read_river(args, &text, zone, now)
                .map_err(|error| refusal(format!("{error:#}")))?,
        )
    } else {
        None
    };
    let assemble = || {
        let (input, storage_name) = if scope == Scope::Storage2d {
            let area = StorageArea::parse(&text, Project::read(&args.prj)?.units)?;
            let name = area.name.clone();
            (
                prepare_geometry(args, &text, Some(area), false, zone, now)?,
                Some(name),
            )
        } else {
            (
                prepare_geometry(args, &text, None, river.is_some(), zone, now)?,
                None,
            )
        };
        Ok::<_, anyhow::Error>((input, storage_name))
    };
    let (input, storage_name) = assemble().map_err(|error| refusal(format!("{error:#}")))?;
    let auto_discovered_infiltration = input.auto_discovered_infiltration.clone();
    let raster_dates = RasterDates::read(&input.hdf, &args.out_hdf, zone, args.timestamp.is_some())
        .map_err(|error| refusal(format!("{error:#}")))?;
    let result = finish(
        args,
        common,
        input,
        storage_name.as_deref(),
        river.as_ref().map(|river| (river, text.as_str())),
        &timestamp,
        &raster_dates,
    );
    result
        .map(|file| BuiltGeometry {
            file,
            auto_discovered_infiltration,
        })
        .map_err(|error| {
            if river.is_some() && !error.is::<crate::scope::Refused>() {
                refusal(format!("{error:#}"))
            } else {
                error
            }
        })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Scope {
    River,
    FreeLateralRiver,
    InlineRiver,
    Mixed,
    Mesh,
    Storage2d,
}

fn authored_scope(text: &str) -> Result<Scope> {
    let counts = features::parse_text(text, &Default::default()).counts;
    let has_river = counts.contains_key(&Component::RiverReaches)
        || counts.contains_key(&Component::CrossSections);
    if has_river {
        let area_count = text
            .lines()
            .filter_map(|line| line.split_once('='))
            .filter(|(key, val)| key.trim() == "Storage Area Is2D" && val.trim() == "-1")
            .count();
        let single_reach = counts.get(&Component::RiverReaches) == Some(&1)
            && counts
                .get(&Component::CrossSections)
                .is_some_and(|&n| n >= 2);
        if area_count != 0 {
            if area_count == 1
                && single_reach
                && counts.len() == 3
                && counts.contains_key(&Component::LateralStructures)
            {
                return Ok(Scope::Mixed);
            }
            return Err(refusal(format!(
                "mixed 1D river and 2D geometry requires one reach, one 2D area, and only lateral weirs: {counts:?}"
            )));
        }
        if single_reach {
            if counts.len() == 2 {
                return Ok(Scope::River);
            }
            if counts.len() == 3 && counts.get(&Component::LateralStructures) == Some(&1) {
                return Ok(Scope::FreeLateralRiver);
            }
            if counts.len() == 3 && counts.get(&Component::InlineStructures) == Some(&1) {
                return Ok(Scope::InlineRiver);
            }
        }
        return Err(refusal(format!(
            "standalone 1D geometry requires one reach with cross sections and no other components: {counts:?}"
        )));
    }
    let storage_pair = counts.get(&Component::StorageAreas) == Some(&1)
        && counts.get(&Component::StorageAreaConnections) == Some(&1)
        && counts.keys().all(|component| {
            matches!(
                component,
                Component::StorageAreas
                    | Component::StorageAreaConnections
                    | Component::TwoDConnections
            )
        });
    if storage_pair {
        return Ok(Scope::Storage2d);
    }
    let unsupported = counts
        .keys()
        .filter(|&&component| component != Component::TwoDConnections)
        .collect::<Vec<_>>();
    if !unsupported.is_empty() {
        return Err(refusal(format!(
            "unsupported authored geometry components {unsupported:?}"
        )));
    }
    Ok(Scope::Mesh)
}

fn finish(
    args: &Args,
    common: &Common,
    mut input: super::Input,
    storage_name: Option<&str>,
    river: Option<(
        &ras_commander_fast_preprocess_hdf::authored_geometry::river::River,
        &str,
    )>,
    timestamp: &str,
    raster_dates: &RasterDates,
) -> Result<File> {
    let scratch = tempfile::Builder::new()
        .prefix(".ras-preprocess-")
        .tempdir_in(directory(&args.out_hdf))?;
    let bundle = scratch.path().join("products");
    let strict = Common {
        storage_association_replay: false,
        require_supported_version: true,
        allow_unqualified: vec![],
        allow_unqualified_from_env: false,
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
    if let Some((river, authored)) = river {
        mixed::append(&mut input.hdf, &args.out_hdf, &areas, river, authored)?;
    } else {
        placeholder::append(
            &mut input.hdf,
            &areas,
            &input.geometry.connections,
            metric,
            storage_name,
        )?;
    }
    append_metadata(
        &mut input.hdf,
        &areas,
        input.geometry.connections.len(),
        river.map_or(0, |(river, _)| river.laterals.len()),
        &input.calibration_hashes,
        timestamp,
        raster_dates,
    )?;
    storage::apply(&mut input.hdf).map_err(|error| refusal(format!("{error:#}")))?;
    Ok(input.hdf)
}

const PROPERTY_TABLES_ALIAS: &str = "Geometry/GeomPreprocess/Property Tables";

pub(super) fn write_new(path: &Path, file: &File) -> Result<()> {
    // Native exposes the same group and its tables through both paths.
    let data = h5write::encode_native_geometry_with_group_link(
        file,
        PROPERTY_TABLES_ALIAS,
        PROPERTY_TABLES,
    )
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

pub(super) fn append_metadata(
    file: &mut File,
    areas: &[String],
    connections: usize,
    laterals: usize,
    calibration_hashes: &[[u8; 32]],
    timestamp: &str,
    raster_dates: &RasterDates,
) -> Result<()> {
    if !file
        .attrs
        .iter()
        .any(|attr| attr.name == BUILD_HDF_PRODUCER_ATTR)
    {
        file.attrs.push(Attr::text(
            BUILD_HDF_PRODUCER_ATTR,
            BUILD_HDF_PRODUCER_VALUE,
        ));
    }
    let legacy = ras_commander_fast_preprocess_stage4::scaffold::is_legacy_66(file);
    let upper_timestamp = timestamp.to_ascii_uppercase();
    let mut groups = Vec::new();
    for (path, attrs) in &mut file.group_attrs {
        if path == "Geometry" {
            attrs.push(Attr::text("Geometry Time", timestamp));
            attrs.push(Attr::text("Complete Geometry", "True"));
            if !legacy
                && attrs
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
                &upper_timestamp,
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
                if !legacy || key != "Percent Impervious Override Table Hash" {
                    attrs.push(empty_hash(key));
                }
            }
        }
        if path == "Geometry" || area_index.is_some() {
            for layer in RASTER_LAYERS {
                if !attrs.iter().any(|a| {
                    a.name == format!("{layer} Filename")
                        && !matches!(&a.values, Values::Bytes(bytes) if bytes.is_empty())
                }) {
                    continue;
                }
                let date = raster_dates.get(layer).unwrap_or(&upper_timestamp);
                if layer != "Terrain" {
                    attrs.push(Attr::text(&format!("{layer} Date Last Modified"), date));
                }
                attrs.push(Attr::text(&format!("{layer} File Date"), date));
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
                ("Bridge/Culvert Count", 0),
                ("Connection Count", i32::try_from(connections)?),
                ("Inline Structure Count", 0),
                ("Lateral Structure Count", i32::try_from(laterals)?),
            ]
            .into_iter()
            .map(|(key, count)| placeholder::i32_attr(key, count))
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

fn completion_time(value: Option<&str>, now: Timestamp) -> Result<String> {
    let Some(value) = value else {
        return Ok(now.strftime(DATE_FORMAT).to_string());
    };
    let month = native_timestamp_month(value)?;
    Ok(format!("{}{month}{}", &value[..2], &value[5..]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn timestamp_normalizes_month_and_checks_the_calendar() -> Result<()> {
        let normalize = |value| completion_time(Some(value), Timestamp::UNIX_EPOCH);
        assert_eq!(normalize("29FEB2024 23:59:59")?, "29Feb2024 23:59:59");
        assert!(normalize("29FEB2025 23:59:59").is_err());
        assert!(normalize("29FEB2024 24:00:00").is_err());
        assert!(normalize("29FEB2024Z23:59:59").is_err());
        Ok(())
    }

    fn text_attr<'a>(file: &'a File, group: &str, name: &str) -> Option<&'a str> {
        let (_, attrs) = file.group_attrs.iter().find(|(path, _)| path == group)?;
        let attr = attrs.iter().find(|attr| attr.name == name)?;
        let Values::Bytes(bytes) = &attr.values else {
            panic!("non-text attribute at {group}@{name}");
        };
        Some(std::str::from_utf8(bytes).expect("utf-8 attribute"))
    }

    #[test]
    fn source_file_dates_use_the_mtime_rule_for_each_instant() -> Result<()> {
        use jiff::civil::DateTime;
        use std::fs::{File as FsFile, FileTimes};

        let directory = tempfile::tempdir()?;
        let area = "Floodplain";
        let area_path = format!("{FLOW_AREAS_GROUP}/{area}");
        let layers = [
            (
                "Terrain",
                "terrain.hdf",
                DateTime::new(2024, 2, 12, 8, 26, 58, 999_000_000)?,
                5,
            ),
            (
                "Land Cover",
                "cover.hdf",
                DateTime::new(2024, 9, 20, 14, 57, 15, 999_000_000)?,
                4,
            ),
            (
                "Infiltration",
                "infil.hdf",
                DateTime::new(2024, 9, 20, 14, 57, 15, 871_000_000)?,
                4,
            ),
            (
                "Percent Impervious",
                "imp.hdf",
                DateTime::new(2024, 2, 12, 8, 26, 58, 500_000_000)?,
                5,
            ),
        ];
        for (_, filename, utc, _) in layers {
            let mtime = TimeZone::UTC
                .to_zoned_datetime(utc)?
                .timestamp()
                .try_into()?;
            FsFile::create(directory.path().join(filename))?
                .set_times(FileTimes::new().set_modified(mtime))?;
        }
        let completion = layers[0].2.strftime(DATE_FORMAT).to_string();

        for (name, utc_only, overridden) in [
            ("America/New_York", false, false),
            ("UTC", true, false),
            ("America/New_York", false, true),
        ] {
            let zone = local_zone(Some(name))?;
            let output = directory.path().join("geometry.hdf");
            assert_eq!(success_receipt(&output, &zone, None)["local_tz"], name);
            assert!(
                success_receipt(&output, &zone, None)
                    .get("infiltration_auto_discovered")
                    .is_none()
            );
            let with_auto = success_receipt(
                &output,
                &zone,
                Some(&AutoDiscoveredInfiltration {
                    name: "SCS_CN".into(),
                    filename: r".\Land Classification\SCS_CN.hdf".into(),
                }),
            );
            assert_eq!(with_auto["infiltration_auto_discovered"]["name"], "SCS_CN");
            assert_eq!(
                with_auto["infiltration_auto_discovered"]["filename"],
                r".\Land Classification\SCS_CN.hdf"
            );
            let bindings = || {
                layers
                    .iter()
                    .map(|(layer, filename, _, _)| {
                        Attr::text(&format!("{layer} Filename"), filename)
                    })
                    .collect()
            };
            let mut file = File {
                group_attrs: vec![
                    ("Geometry".into(), bindings()),
                    (area_path.clone(), bindings()),
                ],
                ..File::default()
            };
            let dates = RasterDates::read(&file, &output, &zone, overridden)?;
            append_metadata(&mut file, &[area.into()], 0, 0, &[], &completion, &dates)?;

            for path in ["Geometry", area_path.as_str()] {
                for (layer, _, utc, hours_west) in layers {
                    let local = if utc_only {
                        utc
                    } else {
                        utc.with().hour(utc.hour() - hours_west).build()?
                    };
                    let expected = if overridden {
                        completion.to_ascii_uppercase()
                    } else {
                        local.strftime(DATE_FORMAT).to_string().to_ascii_uppercase()
                    };
                    let mut labels = vec![format!("{layer} File Date")];
                    if layer != "Terrain" {
                        labels.push(format!("{layer} Date Last Modified"));
                    }
                    for label in labels {
                        assert_eq!(
                            text_attr(&file, path, &label),
                            Some(expected.as_str()),
                            "{path}@{label}"
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn baldeagle_g12_fresh_build_writes_identical_local_dates_to_geometry_and_area() -> Result<()> {
        use std::fs::{File as FsFile, FileTimes};

        let directory = tempfile::tempdir()?;
        let area = "BaldEagleCr";
        let area_path = format!("{FLOW_AREAS_GROUP}/{area}");
        let terrain_mtime: Timestamp = "2015-02-09T08:26:58.999000000Z".parse()?;
        let lc_mtime: Timestamp = "2022-03-11T13:45:08.999000000Z".parse()?;
        FsFile::create(directory.path().join("Terrain50.hdf"))?
            .set_times(FileTimes::new().set_modified(terrain_mtime.try_into()?))?;
        FsFile::create(directory.path().join("LandCover.hdf"))?
            .set_times(FileTimes::new().set_modified(lc_mtime.try_into()?))?;
        let output = directory.path().join("BaldEagleDamBrk.g12.hdf");

        for (tz_name, expected_tfd, expected_lcfd) in [
            (
                "America/New_York",
                "09FEB2015 03:26:58",
                "11MAR2022 08:45:08",
            ),
            (
                "America/Chicago",
                "09FEB2015 02:26:58",
                "11MAR2022 07:45:08",
            ),
        ] {
            let zone = local_zone(Some(tz_name))?;
            let bindings = || {
                vec![
                    Attr::text("Terrain Filename", "Terrain50.hdf"),
                    Attr::text("Land Cover Filename", "LandCover.hdf"),
                ]
            };
            let mut file = File {
                group_attrs: vec![
                    ("Geometry".into(), bindings()),
                    (area_path.clone(), bindings()),
                ],
                ..File::default()
            };
            let dates = RasterDates::read(&file, &output, &zone, false)?;
            append_metadata(
                &mut file,
                &[area.into()],
                0,
                0,
                &[],
                "08Dec2026 12:00:00",
                &dates,
            )?;
            assert_eq!(
                text_attr(&file, "Geometry", "Terrain File Date"),
                Some(expected_tfd)
            );
            assert_eq!(
                text_attr(&file, &area_path, "Terrain File Date"),
                Some(expected_tfd)
            );
            assert_eq!(
                text_attr(&file, "Geometry", "Land Cover File Date"),
                Some(expected_lcfd)
            );
            assert_eq!(
                text_attr(&file, &area_path, "Land Cover File Date"),
                Some(expected_lcfd)
            );
            assert_eq!(
                text_attr(&file, "Geometry", "Land Cover Date Last Modified"),
                Some(expected_lcfd)
            );
            assert_eq!(
                text_attr(&file, &area_path, "Land Cover Date Last Modified"),
                Some(expected_lcfd)
            );
        }
        Ok(())
    }

    #[test]
    fn muncie_g02_and_g04_fresh_builds_write_identical_local_dates_to_geometry_and_area()
    -> Result<()> {
        use std::fs::{File as FsFile, FileTimes};

        let directory = tempfile::tempdir()?;
        let area = "2D Interior Area";
        let area_path = format!("{FLOW_AREAS_GROUP}/{area}");
        let terrain_mtime: Timestamp = "2014-05-23T11:58:50.900000000Z".parse()?;
        FsFile::create(directory.path().join("Terrain.hdf"))?
            .set_times(FileTimes::new().set_modified(terrain_mtime.try_into()?))?;

        for geom_name in ["Muncie.g02.hdf", "Muncie.g04.hdf"] {
            let output = directory.path().join(geom_name);
            for (tz_name, expected) in [
                ("America/New_York", "23MAY2014 07:58:50"),
                ("America/Chicago", "23MAY2014 06:58:50"),
            ] {
                let zone = local_zone(Some(tz_name))?;
                let mut file = File {
                    group_attrs: vec![
                        (
                            "Geometry".into(),
                            vec![Attr::text("Terrain Filename", "Terrain.hdf")],
                        ),
                        (
                            area_path.clone(),
                            vec![Attr::text("Terrain Filename", "Terrain.hdf")],
                        ),
                    ],
                    ..File::default()
                };
                let dates = RasterDates::read(&file, &output, &zone, false)?;
                append_metadata(
                    &mut file,
                    &[area.into()],
                    0,
                    0,
                    &[],
                    "08Dec2026 12:00:00",
                    &dates,
                )?;
                assert_eq!(
                    text_attr(&file, "Geometry", "Terrain File Date"),
                    Some(expected),
                    "{geom_name} fresh /Geometry TFD in {tz_name}"
                );
                assert_eq!(
                    text_attr(&file, &area_path, "Terrain File Date"),
                    Some(expected),
                    "{geom_name} fresh area TFD in {tz_name}"
                );
                // Unbound Land Cover emits none of the four LC attributes at either level.
                for attr in [
                    "Land Cover Filename",
                    "Land Cover Layername",
                    "Land Cover File Date",
                    "Land Cover Date Last Modified",
                ] {
                    assert_eq!(text_attr(&file, "Geometry", attr), None);
                    assert_eq!(text_attr(&file, &area_path, attr), None);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bound_land_cover_emits_all_four_attributes_with_geometry_equal_to_area_and_unbound_emits_none()
    -> Result<()> {
        use std::fs::{File as FsFile, FileTimes};

        let directory = tempfile::tempdir()?;
        let area = "BaldEagleCr";
        let area_path = format!("{FLOW_AREAS_GROUP}/{area}");
        let output = directory.path().join("bound_lc.g01.hdf");
        let terrain_mtime: Timestamp = "2015-02-09T08:26:58Z".parse()?;
        let lc_mtime: Timestamp = "2022-03-11T13:45:08Z".parse()?;
        FsFile::create(directory.path().join("Terrain.hdf"))?
            .set_times(FileTimes::new().set_modified(terrain_mtime.try_into()?))?;
        FsFile::create(directory.path().join("LandCover.hdf"))?
            .set_times(FileTimes::new().set_modified(lc_mtime.try_into()?))?;

        let lc_attrs = [
            "Land Cover Filename",
            "Land Cover Layername",
            "Land Cover File Date",
            "Land Cover Date Last Modified",
        ];

        for (tz_name, expected_lc_date) in [
            ("America/New_York", "11MAR2022 08:45:08"),
            ("America/Chicago", "11MAR2022 07:45:08"),
        ] {
            let zone = local_zone(Some(tz_name))?;

            // Bound Land Cover: all four LC attributes appear together with /Geometry == <Area>.
            let mut bound = File {
                group_attrs: vec![
                    (
                        "Geometry".into(),
                        vec![
                            Attr::text("Terrain Filename", "Terrain.hdf"),
                            Attr::text("Land Cover Filename", "LandCover.hdf"),
                            Attr::text("Land Cover Layername", "LandCover"),
                        ],
                    ),
                    (
                        area_path.clone(),
                        vec![
                            Attr::text("Terrain Filename", "Terrain.hdf"),
                            Attr::text("Land Cover Filename", "LandCover.hdf"),
                            Attr::text("Land Cover Layername", "LandCover"),
                        ],
                    ),
                ],
                ..File::default()
            };
            let dates = RasterDates::read(&bound, &output, &zone, false)?;
            append_metadata(
                &mut bound,
                &[area.into()],
                0,
                0,
                &[],
                "08Dec2026 12:00:00",
                &dates,
            )?;
            for attr in lc_attrs {
                let geom_val = text_attr(&bound, "Geometry", attr)
                    .unwrap_or_else(|| panic!("{tz_name} missing /Geometry@{attr}"));
                let area_val = text_attr(&bound, &area_path, attr)
                    .unwrap_or_else(|| panic!("{tz_name} missing {area_path}@{attr}"));
                assert_eq!(geom_val, area_val, "{tz_name} {attr} must match G == A");
            }
            assert_eq!(
                text_attr(&bound, "Geometry", "Land Cover File Date"),
                Some(expected_lc_date)
            );
            assert_eq!(
                text_attr(&bound, "Geometry", "Land Cover Date Last Modified"),
                Some(expected_lc_date)
            );

            // Unbound Land Cover: none of the four LC attributes appear at either level.
            let mut unbound = File {
                group_attrs: vec![
                    (
                        "Geometry".into(),
                        vec![Attr::text("Terrain Filename", "Terrain.hdf")],
                    ),
                    (
                        area_path.clone(),
                        vec![Attr::text("Terrain Filename", "Terrain.hdf")],
                    ),
                ],
                ..File::default()
            };
            let dates = RasterDates::read(&unbound, &output, &zone, false)?;
            append_metadata(
                &mut unbound,
                &[area.into()],
                0,
                0,
                &[],
                "08Dec2026 12:00:00",
                &dates,
            )?;
            for attr in lc_attrs {
                assert_eq!(text_attr(&unbound, "Geometry", attr), None);
                assert_eq!(text_attr(&unbound, &area_path, attr), None);
            }
        }
        Ok(())
    }

    #[test]
    fn no_code_path_emits_utc_under_non_utc_local_tz() -> Result<()> {
        use std::fs::{File as FsFile, FileTimes};

        let directory = tempfile::tempdir()?;
        let area = "BaldEagleCr";
        let area_path = format!("{FLOW_AREAS_GROUP}/{area}");
        let output = directory.path().join("no_utc.g01.hdf");
        let files = [
            (
                "Terrain",
                "terrain.hdf",
                "2015-02-09T08:26:58Z",
                "09FEB2015 08:26:58",
            ),
            (
                "Land Cover",
                "lc.hdf",
                "2022-03-11T13:45:08Z",
                "11MAR2022 13:45:08",
            ),
            (
                "Infiltration",
                "infil.hdf",
                "2024-09-20T14:57:15Z",
                "20SEP2024 14:57:15",
            ),
            (
                "Percent Impervious",
                "imp.hdf",
                "2024-09-20T14:57:15Z",
                "20SEP2024 14:57:15",
            ),
            (
                "Sediment Bed Material",
                "sed.hdf",
                "2023-05-03T11:32:04Z",
                "03MAY2023 11:32:04",
            ),
            (
                "Soil",
                "soil.hdf",
                "2023-05-03T11:32:04Z",
                "03MAY2023 11:32:04",
            ),
        ];
        for (_, filename, ts_str, _) in files {
            let mtime: Timestamp = ts_str.parse()?;
            FsFile::create(directory.path().join(filename))?
                .set_times(FileTimes::new().set_modified(mtime.try_into()?))?;
        }

        for tz_name in ["America/New_York", "America/Chicago", "America/Los_Angeles"] {
            let zone = local_zone(Some(tz_name))?;
            let bindings = || {
                files
                    .iter()
                    .map(|(layer, filename, _, _)| {
                        Attr::text(&format!("{layer} Filename"), filename)
                    })
                    .collect()
            };
            let mut file = File {
                group_attrs: vec![
                    ("Geometry".into(), bindings()),
                    (area_path.clone(), bindings()),
                ],
                ..File::default()
            };
            let dates = RasterDates::read(&file, &output, &zone, false)?;
            append_metadata(
                &mut file,
                &[area.into()],
                0,
                0,
                &[],
                "08Dec2026 12:00:00",
                &dates,
            )?;

            for (layer, _, _, utc_str) in files {
                let mut attr_names = vec![format!("{layer} File Date")];
                if layer != "Terrain" {
                    attr_names.push(format!("{layer} Date Last Modified"));
                }
                for attr_name in attr_names {
                    let geom_val = text_attr(&file, "Geometry", &attr_name).unwrap();
                    let area_val = text_attr(&file, &area_path, &attr_name).unwrap();
                    assert_eq!(
                        geom_val, area_val,
                        "{tz_name} {attr_name} must match between /Geometry and area"
                    );
                    assert_ne!(
                        geom_val, utc_str,
                        "{tz_name} /Geometry@{attr_name} must never emit UTC"
                    );
                    assert_ne!(
                        area_val, utc_str,
                        "{tz_name} area@{attr_name} must never emit UTC"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn dst_boundary_mtime_writes_local_dst_rule_for_both_geometry_and_area() -> Result<()> {
        use std::fs::{File as FsFile, FileTimes};

        let directory = tempfile::tempdir()?;
        let area = "Floodplain";
        let area_path = format!("{FLOW_AREAS_GROUP}/{area}");
        let output = directory.path().join("dst.g01.hdf");
        let zone = local_zone(Some("America/New_York"))?;

        for (filename, utc_str, expected_ny) in [
            (
                "summer_dst.hdf",
                "2024-09-20T14:57:15.999000000Z",
                "20SEP2024 10:57:15",
            ),
            (
                "winter_std.hdf",
                "2024-02-12T08:26:58.999000000Z",
                "12FEB2024 03:26:58",
            ),
            (
                "spring_before.hdf",
                "2024-03-10T06:59:59.999000000Z",
                "10MAR2024 01:59:59",
            ),
            (
                "spring_after.hdf",
                "2024-03-10T07:00:00.999000000Z",
                "10MAR2024 03:00:00",
            ),
        ] {
            let mtime: Timestamp = utc_str.parse()?;
            FsFile::create(directory.path().join(filename))?
                .set_times(FileTimes::new().set_modified(mtime.try_into()?))?;
            let mut file = File {
                group_attrs: vec![
                    (
                        "Geometry".into(),
                        vec![Attr::text("Terrain Filename", filename)],
                    ),
                    (
                        area_path.clone(),
                        vec![Attr::text("Terrain Filename", filename)],
                    ),
                ],
                ..File::default()
            };
            let dates = RasterDates::read(&file, &output, &zone, false)?;
            append_metadata(
                &mut file,
                &[area.into()],
                0,
                0,
                &[],
                "08Dec2026 12:00:00",
                &dates,
            )?;
            assert_eq!(
                text_attr(&file, "Geometry", "Terrain File Date"),
                Some(expected_ny),
                "Geometry TFD for {filename}"
            );
            assert_eq!(
                text_attr(&file, &area_path, "Terrain File Date"),
                Some(expected_ny),
                "Area TFD for {filename}"
            );
        }
        Ok(())
    }

    #[test]
    fn bom_prefixed_unsupported_geometry_is_refused_before_preparation() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let geom = dir.path().join("Model.g01");
        std::fs::write(&geom, "\u{feff}River Reach=River,Reach\n")?;
        let args = super::super::tests::build_args(dir.path(), geom);
        let common = Common {
            storage_association_replay: false,
            require_supported_version: true,
            allow_unqualified: vec![],
            allow_unqualified_from_env: false,
        };
        let Err(error) = build(&args, &common, &TimeZone::UTC) else {
            panic!("accepted authored river reach");
        };
        assert!(error.downcast_ref::<crate::scope::Refused>().is_some());
        assert!(error.to_string().contains("RiverReaches"));
        assert_eq!(std::fs::read_dir(dir.path())?.count(), 1);
        Ok(())
    }

    #[test]
    fn legacy_66_refuses_a_qualified_702_river_before_preparation() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let geom = dir.path().join("Model.g01");
        let river = "River Reach=River,Reach\nType RM Length L Ch R =1,100,10,10,10\nType RM Length L Ch R =1,0,0,0,0\n";
        assert_eq!(authored_scope(river)?, Scope::River);
        std::fs::write(&geom, river)?;
        let mut args = super::super::tests::build_args(dir.path(), geom);
        args.target_ras_version = super::super::Target::Legacy66;
        let common = Common {
            storage_association_replay: false,
            require_supported_version: true,
            allow_unqualified: vec![],
            allow_unqualified_from_env: false,
        };
        let Err(error) = build(&args, &common, &TimeZone::UTC) else {
            panic!("accepted an unqualified 6.6 river");
        };
        assert!(error.downcast_ref::<crate::scope::Refused>().is_some());
        assert!(error.to_string().contains("HEC-RAS 6.6"));
        assert!(!args.out_hdf.exists());
        Ok(())
    }

    #[test]
    fn storage_component_gate_requires_exactly_one_sa_connection() -> Result<()> {
        let storage = "Storage Area=Pond,0,0\nStorage Area Is2D=0\n";
        let flow_area = "Storage Area=Floodplain,0,0\nStorage Area Is2D=-1\n";
        let gated = "Connection=Dam,0,0\nConnection Up SA=Pond\nConnection Dn SA=Floodplain\n";
        let qualified = format!("{storage}{flow_area}{gated}");
        assert_eq!(authored_scope(&qualified)?, Scope::Storage2d);
        let internal =
            "Connection=Levee,0,0\nConnection Up SA=Floodplain\nConnection Dn SA=Floodplain\n";
        assert_eq!(
            authored_scope(&format!("{qualified}{internal}"))?,
            Scope::Storage2d
        );
        for unqualified in [
            format!("{storage}{flow_area}"),
            format!("{qualified}{gated}"),
            format!("{qualified}{internal}{storage}"),
            format!("{qualified}River Reach=River,Reach\n"),
        ] {
            assert!(
                authored_scope(&unqualified)
                    .unwrap_err()
                    .downcast_ref::<crate::scope::Refused>()
                    .is_some()
            );
        }
        assert_eq!(authored_scope(flow_area)?, Scope::Mesh);
        Ok(())
    }

    #[test]
    fn river_scope_requires_a_single_reach_with_only_cross_sections() -> Result<()> {
        let reach = "River Reach=River,Reach\n";
        let cuts = "Type RM Length L Ch R =1,100,10,10,10\nType RM Length L Ch R =1,0,0,0,0\n";
        let qualified = format!("{reach}{cuts}");
        assert_eq!(authored_scope(&qualified)?, Scope::River);
        for extra in [
            reach,
            "Junct Name=Junction\n",
            "Storage Area=Floodplain\nStorage Area Is2D=-1\n",
            "Type RM Length L Ch R =3,50,0,0,0\n",
            "Type RM Length L Ch R =4,50,0,0,0\n",
        ] {
            let error = authored_scope(&format!("{qualified}{extra}")).unwrap_err();
            assert!(
                error.downcast_ref::<crate::scope::Refused>().is_some(),
                "{extra}"
            );
        }
        Ok(())
    }

    #[test]
    fn append_metadata_stamps_build_hdf_producer_attribute() -> Result<()> {
        let mut file = File {
            group_attrs: vec![("Geometry".into(), Vec::new())],
            ..File::default()
        };
        append_metadata(
            &mut file,
            &[],
            0,
            0,
            &[],
            "08Dec2026 12:00:00",
            &RasterDates::default(),
        )?;
        let producer = file
            .attrs
            .iter()
            .find(|attr| attr.name == BUILD_HDF_PRODUCER_ATTR)
            .expect("producer attribute");
        let Values::Bytes(bytes) = &producer.values else {
            panic!("non-text producer attribute");
        };
        assert_eq!(bytes.as_slice(), BUILD_HDF_PRODUCER_VALUE.as_bytes());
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
