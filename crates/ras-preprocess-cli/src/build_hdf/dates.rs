//! File timestamps for a newly built carrier-free geometry.
//!
//! Carrier-free `build-hdf` writes each bound raster layer's modification time
//! in compiling-host local time (using the IANA time-zone rule in force on the
//! file's modification date, with DST, truncated to whole seconds) identically
//! to `/Geometry` and each 2D flow area. Unbound layers emit no binding or
//! timestamp attributes.
//!
//! Evidence classes per attribute family (see `docs/validation.md` and
//! `docs/known-gaps.md`):
//! - `Terrain File Date`: native-proven fresh (`BaldEagleDamBrk.g12.hdf`,
//!   receipt-proven; Muncie `g02` is fresh-form, not receipt-proven).
//! - `Land Cover` (`File Date`, `Date Last Modified`): native-proven when bound
//!   on shipped HEC outputs (`ArkansasPool2`, `FixedBedSed`, `KLW_2D`; not
//!   fresh carrier-free builds, because headless fresh builds drop the land
//!   cover association altogether).
//! - `Sediment Bed Material` (all 3 levels): native-proven when bound on
//!   shipped HEC outputs (`ArkansasPool2`, `FixedBedSed`), same caveat.
//! - `Infiltration`, `Percent Impervious`, `Soil`: native-attested at `<Area>`
//!   and `<Area>/<Layer>` only (`BaldEagleDamBrk.g09.hdf`); the `/Geometry`
//!   level is inferred by analogy and not yet attested by a receipt-proven
//!   7.0.2 build.
//!
//! When native HEC-RAS runs against a pre-existing carrier `.g##.hdf` that
//! already holds `/Geometry` raster file dates, native carries those prior
//! `/Geometry` strings forward verbatim while rewriting area stamps to local
//! time; that in-place carry-forward path is separate from carrier-free
//! `build-hdf`.

use std::collections::BTreeMap;
use std::path::Path;

use anyhow::{Context, Result};
use jiff::{Timestamp, civil::DateTime, tz::TimeZone};
use ras_commander_fast_preprocess_stage4::h5write::File;

use super::{bound_layer, directory, resolve_reference};

pub(super) const DATE_FORMAT: &str = "%d%b%Y %H:%M:%S";

pub(super) const RASTER_LAYERS: [&str; 6] = [
    "Terrain",
    "Land Cover",
    "Infiltration",
    "Percent Impervious",
    "Sediment Bed Material",
    "Soil",
];

pub(super) fn local_zone(value: Option<&str>) -> Result<TimeZone> {
    let zone = match value {
        Some(name) => TimeZone::get(name)
            .with_context(|| format!("invalid --local-tz {name:?}: expected an IANA time zone"))?,
        None => TimeZone::try_system()
            .context("cannot resolve the host time zone; supply --local-tz")?,
    };
    zone.iana_name()
        .context("the time zone has no IANA name; supply --local-tz with an IANA time zone")?;
    Ok(zone)
}

pub(super) fn file_mtime(path: &Path) -> Result<Timestamp> {
    let mtime = std::fs::metadata(path)
        .and_then(|metadata| metadata.modified())
        .with_context(|| format!("reading last modification time of {}", path.display()))?;
    Timestamp::try_from(mtime)
        .with_context(|| format!("converting last modification time of {}", path.display()))
}

pub(super) fn format_local_mtime(timestamp: Timestamp, zone: &TimeZone) -> String {
    // Apply the zone rule in force on the file's mtime date (with DST) and
    // truncate sub-second nanoseconds to whole seconds.
    timestamp
        .to_zoned_datetime(zone.clone())
        .strftime(DATE_FORMAT)
        .to_string()
        .to_ascii_uppercase()
}

pub(super) fn clamp_structure_edit(
    edited: &mut String,
    modified: Timestamp,
    zone: &TimeZone,
    now: Timestamp,
) -> Result<()> {
    let authored = DateTime::strptime(DATE_FORMAT, edited.as_bytes())
        .context("parsing the authored structure edit timestamp")?;
    // The Windows geometry text reader applies the current bias to the file
    // time before comparing it to the authored wall-clock timestamp.
    let local_mtime = zone.to_offset(now).to_datetime(modified);
    if local_mtime < authored {
        *edited = local_mtime.strftime(DATE_FORMAT).to_string();
    }
    Ok(())
}

#[derive(Default)]
pub(super) struct RasterDates {
    local: BTreeMap<String, String>,
}

impl RasterDates {
    pub(super) fn read(
        file: &File,
        output: &Path,
        zone: &TimeZone,
        timestamp_override: bool,
    ) -> Result<Self> {
        if timestamp_override {
            return Ok(Self::default());
        }
        let mut local = BTreeMap::new();
        for layer in RASTER_LAYERS {
            if let Some(reference) = bound_layer(file, layer) {
                let source = resolve_reference(directory(output), reference)?;
                let mtime = file_mtime(&source)?;
                local.insert(layer.to_owned(), format_local_mtime(mtime, zone));
            }
        }
        Ok(Self { local })
    }

    pub(super) fn get(&self, layer: &str) -> Option<&str> {
        self.local.get(layer).map(String::as_str)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn archived_lateral_edit_times_clamp_in_chicago() -> Result<()> {
        let zone = local_zone(Some("America/Chicago"))?;
        let now: Timestamp = "2026-12-01T12:00:00Z".parse()?;
        let archived: Timestamp = "2019-12-26T14:53:42Z".parse()?;
        let staged: Timestamp = "2020-01-01T12:00:00Z".parse()?;
        for authored in ["26Dec2019 14:42:56", "26Dec2019 14:44:23"] {
            let mut edited = authored.to_owned();
            clamp_structure_edit(&mut edited, archived, &zone, now)?;
            assert_eq!(edited.as_bytes(), b"26Dec2019 08:53:42");
            edited = authored.to_owned();
            clamp_structure_edit(&mut edited, staged, &zone, now)?;
            assert_eq!(edited, authored);
        }
        Ok(())
    }

    #[test]
    fn connection_edit_uses_the_earlier_wall_clock_and_current_bias() -> Result<()> {
        let modified_utc = DateTime::new(2024, 9, 20, 14, 37, 10, 0)?;
        let winter_date = DateTime::new(2024, 12, 1, 12, 0, 0, 0)?;
        let to_utc =
            |civil| Ok::<_, jiff::Error>(TimeZone::UTC.to_zoned_datetime(civil)?.timestamp());
        let mtime = to_utc(modified_utc)?;
        let winter = to_utc(winter_date)?;

        for (zone, current_hour) in [("America/New_York", 9), ("America/Chicago", 8)] {
            let zone = local_zone(Some(zone))?;
            let authored_later = modified_utc.strftime(DATE_FORMAT).to_string();
            let mut edited = authored_later;
            clamp_structure_edit(&mut edited, mtime, &zone, winter)?;
            let expected = modified_utc.with().hour(current_hour).build()?;
            assert_eq!(edited, expected.strftime(DATE_FORMAT).to_string());

            let authored_earlier = modified_utc
                .with()
                .day(19)
                .build()?
                .strftime(DATE_FORMAT)
                .to_string();
            let mut edited = authored_earlier.clone();
            clamp_structure_edit(&mut edited, mtime, &zone, winter)?;
            assert_eq!(edited, authored_earlier);
        }
        Ok(())
    }

    #[test]
    fn local_mtime_applies_dst_on_mtime_date_and_truncates_subseconds() -> Result<()> {
        let ny = local_zone(Some("America/New_York"))?;
        let chi = local_zone(Some("America/Chicago"))?;

        // Summer Muncie mtime (DST active: EDT -04:00, CDT -05:00) with .999999999s truncation.
        let summer: Timestamp = "2014-05-23T11:58:50.999999999Z".parse()?;
        assert_eq!(format_local_mtime(summer, &ny), "23MAY2014 07:58:50");
        assert_eq!(format_local_mtime(summer, &chi), "23MAY2014 06:58:50");

        // Winter BaldEagle mtime (standard time: EST -05:00, CST -06:00) with .999999999s truncation.
        let winter: Timestamp = "2015-02-09T08:26:58.999999999Z".parse()?;
        assert_eq!(format_local_mtime(winter, &ny), "09FEB2015 03:26:58");
        assert_eq!(format_local_mtime(winter, &chi), "09FEB2015 02:26:58");

        // Spring-forward DST boundary in America/New_York (2024-03-10 02:00 EST -> 03:00 EDT).
        let before_spring: Timestamp = "2024-03-10T06:59:59.999999999Z".parse()?;
        let at_spring: Timestamp = "2024-03-10T07:00:00.999999999Z".parse()?;
        assert_eq!(format_local_mtime(before_spring, &ny), "10MAR2024 01:59:59");
        assert_eq!(format_local_mtime(at_spring, &ny), "10MAR2024 03:00:00");

        // Fall-back DST boundary in America/New_York (2024-11-03 02:00 EDT -> 01:00 EST).
        let before_fall: Timestamp = "2024-11-03T05:59:59.999999999Z".parse()?;
        let at_fall: Timestamp = "2024-11-03T06:00:00.999999999Z".parse()?;
        assert_eq!(format_local_mtime(before_fall, &ny), "03NOV2024 01:59:59");
        assert_eq!(format_local_mtime(at_fall, &ny), "03NOV2024 01:00:00");
        Ok(())
    }
}
