//! File timestamps for a newly built geometry.

use std::path::Path;

use anyhow::{Context, Result};
use jiff::{Timestamp, civil::DateTime, tz::TimeZone};
use ras_commander_fast_preprocess_stage4::h5write::File;

use super::{bound_layer, directory, resolve_reference};

pub(super) const DATE_FORMAT: &str = "%d%b%Y %H:%M:%S";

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
    terrain: Option<FileDates>,
    land_cover: Option<FileDates>,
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
        let dates = |label| {
            bound_layer(file, label)
                .map(|reference| {
                    let source = resolve_reference(directory(output), reference)?;
                    let mtime = file_mtime(&source)?;
                    Ok::<_, anyhow::Error>(FileDates::new(mtime, zone))
                })
                .transpose()
        };
        Ok(Self {
            terrain: dates("Terrain")?,
            land_cover: dates("Land Cover")?,
        })
    }

    pub(super) fn get(&self, layer: &str, area: bool) -> Option<&str> {
        let dates = match layer {
            "Terrain" => self.terrain.as_ref()?,
            "Land Cover" => self.land_cover.as_ref()?,
            _ => return None,
        };
        Some(if area { &dates.local } else { &dates.utc })
    }
}

struct FileDates {
    utc: String,
    local: String,
}

impl FileDates {
    fn new(timestamp: Timestamp, zone: &TimeZone) -> Self {
        Self {
            utc: timestamp
                .strftime(DATE_FORMAT)
                .to_string()
                .to_ascii_uppercase(),
            local: timestamp
                .to_zoned_datetime(zone.clone())
                .strftime(DATE_FORMAT)
                .to_string()
                .to_ascii_uppercase(),
        }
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
}
