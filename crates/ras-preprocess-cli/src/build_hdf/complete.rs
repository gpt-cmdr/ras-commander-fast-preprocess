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
};
use ras_commander_fast_preprocess_stage4::h5write::{self, Attr, File, H5Type, Values};
use ras_commander_fast_preprocess_xs::PROPERTY_TABLES;

use super::dates::{
    DATE_FORMAT, RASTER_LAYERS, RasterDates, local_zone, read_carried_geometry_dates,
};
use super::{
    Args, directory, mixed, one_d, placeholder, prepare_geometry, products, refusal, stages,
    storage,
};
use crate::Common;

pub(super) fn run(args: &Args, common: &Common) -> Result<()> {
    let zone =
        local_zone(args.local_tz.as_deref()).map_err(|error| refusal(format!("{error:#}")))?;
    ensure!(
        !args.out_hdf.exists(),
        "{} already exists",
        args.out_hdf.display()
    );
    let candidate = build(args, common, &zone)?;
    write_new(&args.out_hdf, &candidate)?;
    println!("{}", success_receipt(&args.out_hdf, &zone));
    Ok(())
}

fn success_receipt(path: &Path, zone: &TimeZone) -> serde_json::Value {
    serde_json::json!({
        "status": "complete",
        "wrote": true,
        "geometry": path,
        "local_tz": zone.iana_name(),
    })
}

fn build(args: &Args, common: &Common, zone: &TimeZone) -> Result<File> {
    // Classify the exact authored text that will be compiled.
    let text = authored_text(&args.geom)?;
    let scope = authored_scope(&text)?;
    let now = Timestamp::now();
    let timestamp = completion_time(args.timestamp.as_deref(), now)
        .map_err(|error| refusal(format!("{error:#}")))?;
    match scope {
        Scope::River => {
            if let Some(prior) = args.prior_geometry_hdf.as_deref() {
                read_carried_geometry_dates(prior)
                    .map_err(|error| refusal(format!("{error:#}")))?;
            }
            return one_d::compile(args, &text, &timestamp)
                .map_err(|error| refusal(format!("{error:#}")));
        }
        Scope::FreeLateralRiver => {
            if let Some(prior) = args.prior_geometry_hdf.as_deref() {
                read_carried_geometry_dates(prior)
                    .map_err(|error| refusal(format!("{error:#}")))?;
            }
            return one_d::compile_free_lateral(args, &text, &timestamp)
                .map_err(|error| refusal(format!("{error:#}")));
        }
        Scope::InlineRiver => {
            if let Some(prior) = args.prior_geometry_hdf.as_deref() {
                read_carried_geometry_dates(prior)
                    .map_err(|error| refusal(format!("{error:#}")))?;
            }
            return one_d::compile_inline(args, &text, &timestamp)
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
    let raster_dates = RasterDates::read(
        &input.hdf,
        &args.out_hdf,
        zone,
        args.timestamp.is_some(),
        args.prior_geometry_hdf.as_deref(),
    )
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
    result.map_err(|error| {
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
    let upper_timestamp = timestamp.to_ascii_uppercase();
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
                attrs.push(empty_hash(key));
            }
        }
        if path == "Geometry" || area_index.is_some() {
            let is_area = area_index.is_some();
            for layer in RASTER_LAYERS {
                if !attrs.iter().any(|a| {
                    a.name == format!("{layer} Filename")
                        && !matches!(&a.values, Values::Bytes(bytes) if bytes.is_empty())
                }) {
                    continue;
                }
                if layer != "Terrain" {
                    let modified = raster_dates
                        .get(layer, "Date Last Modified", is_area)
                        .unwrap_or(&upper_timestamp);
                    attrs.push(Attr::text(&format!("{layer} Date Last Modified"), modified));
                }
                let file_date = raster_dates
                    .get(layer, "File Date", is_area)
                    .unwrap_or(&upper_timestamp);
                attrs.push(Attr::text(&format!("{layer} File Date"), file_date));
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

    fn write_prior_hdf(
        path: &Path,
        geometry_attrs: Vec<Attr>,
        area_attrs: Vec<Attr>,
    ) -> Result<()> {
        let mut group_attrs = vec![("Geometry".to_owned(), geometry_attrs)];
        if !area_attrs.is_empty() {
            group_attrs.push((format!("{FLOW_AREAS_GROUP}/BaldEagleCr"), area_attrs));
        }
        let prior = File {
            attrs: vec![Attr::text("File Type", "HEC-RAS Geometry")],
            group_attrs,
            ..File::default()
        };
        std::fs::write(path, h5write::encode(&prior))?;
        Ok(())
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
            assert_eq!(success_receipt(&output, &zone)["local_tz"], name);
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
            let dates = RasterDates::read(&file, &output, &zone, overridden, None)?;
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
    fn muncie_fresh_build_writes_local_mtime_to_geometry_and_area() -> Result<()> {
        use std::fs::{File as FsFile, FileTimes};

        let directory = tempfile::tempdir()?;
        let area = "2D Interior Area";
        let area_path = format!("{FLOW_AREAS_GROUP}/{area}");
        let terrain_mtime: Timestamp = "2014-05-23T11:58:50.900000000Z".parse()?;
        FsFile::create(directory.path().join("Terrain.hdf"))?
            .set_times(FileTimes::new().set_modified(terrain_mtime.try_into()?))?;
        let output = directory.path().join("Muncie.g02.hdf");

        for (tz_name, expected) in [
            ("America/New_York", "23MAY2014 07:58:50"),
            ("America/Chicago", "23MAY2014 06:58:50"),
            ("UTC", "23MAY2014 11:58:50"),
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
            let dates = RasterDates::read(&file, &output, &zone, false, None)?;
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
                "fresh /Geometry TFD in {tz_name}"
            );
            assert_eq!(
                text_attr(&file, &area_path, "Terrain File Date"),
                Some(expected),
                "fresh area TFD in {tz_name}"
            );
            // Unbound Land Cover emits no LCFD at either level.
            assert_eq!(text_attr(&file, "Geometry", "Land Cover File Date"), None);
            assert_eq!(text_attr(&file, &area_path, "Land Cover File Date"), None);
        }
        Ok(())
    }

    #[test]
    fn baldeagle_carry_forward_preserves_prior_geometry_dates_and_rewrites_area_local() -> Result<()>
    {
        use std::fs::{File as FsFile, FileTimes};

        let directory = tempfile::tempdir()?;
        let area = "BaldEagleCr";
        let area_path = format!("{FLOW_AREAS_GROUP}/{area}");
        let terrain_mtime: Timestamp = "2015-02-09T08:26:58Z".parse()?;
        let lc_mtime: Timestamp = "2022-03-11T13:45:08Z".parse()?;
        let infil_mtime: Timestamp = "2026-11-26T10:52:09.871552Z".parse()?;
        for (name, ts) in [
            ("Terrain50.hdf", terrain_mtime),
            ("LandCover.hdf", lc_mtime),
            ("Infiltration.hdf", infil_mtime),
        ] {
            FsFile::create(directory.path().join(name))?
                .set_times(FileTimes::new().set_modified(ts.try_into()?))?;
        }
        let output = directory.path().join("BaldEagleDamBrk.g09.hdf");
        let zone = local_zone(Some("America/New_York"))?;

        // 1) Prior carrier with BaldEagle /Geometry dates (including split Infiltration FD/DLM)
        //    and stale area dates: /Geometry is carried verbatim, <Area> is rewritten to local.
        let prior_be = directory.path().join("prior_be.g09.hdf");
        write_prior_hdf(
            &prior_be,
            vec![
                Attr::text("Terrain File Date", "09FEB2015 08:26:58"),
                Attr::text("Land Cover File Date", "11MAR2022 13:45:08"),
                Attr::text("Land Cover Date Last Modified", "11MAR2022 13:45:08"),
                Attr::text("Infiltration File Date", "24NOV2020 13:24:58"),
                Attr::text("Infiltration Date Last Modified", "11MAR2022 13:52:44"),
            ],
            vec![
                Attr::text("Terrain File Date", "09FEB2015 08:26:58"),
                Attr::text("Land Cover File Date", "11MAR2022 13:45:08"),
            ],
        )?;
        let make_file = || {
            let bindings = || {
                vec![
                    Attr::text("Terrain Filename", "Terrain50.hdf"),
                    Attr::text("Land Cover Filename", "LandCover.hdf"),
                    Attr::text("Infiltration Filename", "Infiltration.hdf"),
                ]
            };
            File {
                group_attrs: vec![
                    ("Geometry".into(), bindings()),
                    (area_path.clone(), bindings()),
                ],
                ..File::default()
            }
        };
        let mut file = make_file();
        let dates = RasterDates::read(&file, &output, &zone, false, Some(&prior_be))?;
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
            Some("09FEB2015 08:26:58")
        );
        assert_eq!(
            text_attr(&file, &area_path, "Terrain File Date"),
            Some("09FEB2015 03:26:58")
        );
        assert_eq!(
            text_attr(&file, "Geometry", "Land Cover File Date"),
            Some("11MAR2022 13:45:08")
        );
        assert_eq!(
            text_attr(&file, "Geometry", "Land Cover Date Last Modified"),
            Some("11MAR2022 13:45:08")
        );
        assert_eq!(
            text_attr(&file, &area_path, "Land Cover File Date"),
            Some("11MAR2022 08:45:08")
        );
        assert_eq!(
            text_attr(&file, "Geometry", "Infiltration File Date"),
            Some("24NOV2020 13:24:58")
        );
        assert_eq!(
            text_attr(&file, "Geometry", "Infiltration Date Last Modified"),
            Some("11MAR2022 13:52:44")
        );
        assert_eq!(
            text_attr(&file, &area_path, "Infiltration File Date"),
            Some("26NOV2026 05:52:09")
        );
        assert_eq!(
            text_attr(&file, &area_path, "Infiltration Date Last Modified"),
            Some("26NOV2026 05:52:09")
        );

        // 2) Mixed-case legacy carrier (e.g. HEC-RAS 5.0.3) is preserved verbatim on /Geometry.
        let prior_legacy = directory.path().join("prior_503.g01.hdf");
        write_prior_hdf(
            &prior_legacy,
            vec![Attr::text("Terrain File Date", "15Feb2018 13:14:51")],
            vec![],
        )?;
        let mut legacy_file = make_file();
        let legacy_dates =
            RasterDates::read(&legacy_file, &output, &zone, false, Some(&prior_legacy))?;
        append_metadata(
            &mut legacy_file,
            &[area.into()],
            0,
            0,
            &[],
            "08Dec2026 12:00:00",
            &legacy_dates,
        )?;
        assert_eq!(
            text_attr(&legacy_file, "Geometry", "Terrain File Date"),
            Some("15Feb2018 13:14:51")
        );
        assert_eq!(
            text_attr(&legacy_file, &area_path, "Terrain File Date"),
            Some("09FEB2015 03:26:58")
        );
        // Missing LCFD in the legacy carrier falls back to fresh local mtime on /Geometry.
        assert_eq!(
            text_attr(&legacy_file, "Geometry", "Land Cover File Date"),
            Some("11MAR2022 08:45:08")
        );

        // 3) Carrier lacking /Geometry@Terrain File Date (stock Muncie/Baxter) falls back to fresh local.
        let prior_no_tfd = directory.path().join("prior_no_tfd.g02.hdf");
        write_prior_hdf(&prior_no_tfd, vec![], vec![])?;
        let mut no_tfd_file = make_file();
        let no_tfd_dates =
            RasterDates::read(&no_tfd_file, &output, &zone, false, Some(&prior_no_tfd))?;
        append_metadata(
            &mut no_tfd_file,
            &[area.into()],
            0,
            0,
            &[],
            "08Dec2026 12:00:00",
            &no_tfd_dates,
        )?;
        assert_eq!(
            text_attr(&no_tfd_file, "Geometry", "Terrain File Date"),
            Some("09FEB2015 03:26:58")
        );
        assert_eq!(
            text_attr(&no_tfd_file, &area_path, "Terrain File Date"),
            Some("09FEB2015 03:26:58")
        );

        // 4) Unreadable or non-text prior HDF fails closed.
        let missing = directory.path().join("missing.g09.hdf");
        assert!(RasterDates::read(&no_tfd_file, &output, &zone, false, Some(&missing)).is_err());
        let bad_attr = directory.path().join("bad_attr.g09.hdf");
        write_prior_hdf(
            &bad_attr,
            vec![placeholder::i32_attr("Terrain File Date", 42)],
            vec![],
        )?;
        assert!(RasterDates::read(&no_tfd_file, &output, &zone, false, Some(&bad_attr)).is_err());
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
            let dates = RasterDates::read(&file, &output, &zone, false, None)?;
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
