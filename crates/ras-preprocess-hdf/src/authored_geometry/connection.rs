//! Authored records for qualified 2D weir and gated weir connections.

use anyhow::{Context, Result, ensure};

use crate::features::is_connection_culvert_record;

use super::{coords, field, flag, native_timestamp_month, number, optional, required};

#[derive(Debug)]
pub struct Connection {
    pub name: String,
    pub description: String,
    pub upstream: String,
    pub downstream: String,
    pub edited: String,
    pub centerline: Vec<[f64; 2]>,
    pub crest: Vec<[f32; 2]>,
    pub width: f32,
    pub coefficient: f32,
    pub ogee: bool,
    pub design_head: f32,
    pub design_height: f32,
    pub linear_positive: f32,
    pub linear_negative: f32,
    pub use_2d_for_overflow: bool,
    pub near_repeats: i32,
    pub protection_radius: bool,
    pub cell_spacing: [f32; 2],
    pub use_rc_family: bool,
    pub gate: Option<GateGroup>,
}

#[derive(Debug)]
pub struct GateGroup {
    pub name: String,
    pub width: f32,
    pub height: f32,
    pub invert: f32,
    pub sluice: f32,
    pub radial: f32,
    pub trunnion_exponent: f32,
    pub open_exponent: f32,
    pub head_exponent: f32,
    pub orifice: f32,
    pub weir_coefficient: f32,
    pub openings: Vec<(String, f32)>,
}

impl Connection {
    #[cfg(test)]
    pub(super) fn parse(lines: &[&str], heading: &str) -> Result<Self> {
        Self::parse_with_storage(lines, heading, None, false)
    }

    pub(super) fn parse_with_storage(
        lines: &[&str],
        heading: &str,
        storage: Option<&str>,
        legacy: bool,
    ) -> Result<Self> {
        let name = heading
            .split(',')
            .next()
            .unwrap_or_default()
            .trim()
            .to_string();
        let upstream = required(lines, "Connection Up SA=")?.to_string();
        let downstream = required(lines, "Connection Dn SA=")?.to_string();
        let routing: i32 = required(lines, "Conn Routing Type=")?.parse()?;
        let has_storage = storage == Some(upstream.as_str());
        let same_area = upstream == downstream;
        let use_rc = flag(lines, "Conn Use RC Family=")?;
        let eligible = match storage {
            Some(name) if has_storage => downstream != name && routing == 1 && !use_rc,
            Some(name) => downstream != name && same_area && routing == 1,
            None => (same_area && routing == 1) || (!same_area && routing == 2),
        };
        ensure!(
            eligible
                && matches!(
                    field(lines, "Connection Mode="),
                    None | Some("Weir/Gate/Culverts")
                )
                && !lines.iter().any(|line| {
                    is_connection_culvert_record(line)
                        || line.starts_with("Conn Pump")
                        || line.starts_with("Conn Bridge")
                        || line.starts_with("Conn BR")
                }),
            "{name}: connection is outside the authored gated 2D weir layout"
        );
        for record in lines {
            if let Some(value) = record.strip_prefix("Conn Outlet Rating Curve=") {
                let [count, enabled, source, curve] = super::fields(value)?;
                ensure!(
                    count == "0"
                        && enabled.eq_ignore_ascii_case("false")
                        && source.is_empty()
                        && curve.is_empty(),
                    "{name}: authored connection rating curves are unqualified"
                );
            } else {
                ensure!(
                    !record.starts_with("Conn Rating Curve") && !record.starts_with("Conn RC"),
                    "{name}: authored connection rating curves are unqualified"
                );
            }
        }
        let gate = if lines.iter().any(|line| line.starts_with("Conn Gate Name ")) {
            Some(GateGroup::parse(lines)?)
        } else {
            ensure!(
                !lines.iter().any(|line| line.starts_with("Conn Gate")),
                "{name}: gate opening without a gate group"
            );
            None
        };
        let internal_weir = !has_storage && same_area;
        ensure!(
            gate.is_none() == internal_weir
                || (legacy && storage.is_none() && same_area && !use_rc && gate.is_some()),
            "{name}: expected a single gated outlet or an ungated same-area weir"
        );
        let crest = fixed::<8>(lines, "Conn Weir SE=", 2)?
            .as_chunks::<2>()
            .0
            .to_vec();
        ensure!(
            crest.len() >= 2 && crest.windows(2).all(|p| p[0][0] <= p[1][0]),
            "{name}: crest stations are missing or unordered"
        );
        let edited = native_date(required(lines, "Connection Last Edited Time=")?)?;
        Ok(Self {
            name,
            description: field(lines, "Connection Desc=")
                .unwrap_or_default()
                .to_string(),
            upstream,
            downstream,
            edited,
            centerline: coords(lines, "Connection Line=", 2)?,
            crest,
            width: optional(lines, "Conn Weir WD=", super::NET_NAN)?,
            coefficient: number(required(lines, "Conn Weir Coef=")?)?,
            ogee: flag(lines, "Conn Weir Is Ogee=")?,
            design_head: optional(lines, "Conn Weir Design EG=", super::NET_NAN)?,
            design_height: optional(lines, "Conn Weir Design HT=", super::NET_NAN)?,
            linear_positive: optional(lines, "Conn Simple Spill Pos Coef=", 0.05)?,
            linear_negative: optional(lines, "Conn Simple Spill Neg Coef=", 0.05)?,
            use_2d_for_overflow: flag(lines, "Conn OverFlow Method 2D=")?,
            near_repeats: field(lines, "Conn Near Repeats=")
                .map(str::parse)
                .transpose()?
                .unwrap_or(1),
            protection_radius: flag(lines, "Conn Protection Radius=")?,
            cell_spacing: [
                optional(lines, "Conn CellSize Min=", super::NET_NAN)?,
                optional(lines, "Conn CellSize Max=", super::NET_NAN)?,
            ],
            // Same-area weirs retain the authored preference even with no rating data.
            use_rc_family: internal_weir && use_rc,
            gate,
        })
    }
}

impl GateGroup {
    fn parse(lines: &[&str]) -> Result<Self> {
        let header = lines
            .iter()
            .position(|l| l.starts_with("Conn Gate Name "))
            .context("expected a single authored gate group")?;
        let values: Vec<_> = lines
            .get(header + 1)
            .context("missing gate-group row")?
            .split(',')
            .map(str::trim)
            .collect();
        ensure!(
            values.len() >= 23
                && values[8] == "0"
                && values[10] == "0"
                && !lines[header + 2..]
                    .iter()
                    .any(|l| l.starts_with("Conn Gate Name ")),
            "gate group mode is outside the supported sluice layout"
        );
        let count: usize = values[13].parse()?;
        let stations = fixed_data::<8>(&lines[header + 2..], count)?;
        let mut openings: Vec<_> = stations
            .into_iter()
            .enumerate()
            .map(|(i, station)| (format!("Opening #{}", i + 1), station))
            .collect();
        ensure!(!openings.is_empty(), "gate group has no openings");
        for line in lines
            .iter()
            .filter_map(|l| l.strip_prefix("Conn Gate Opening="))
        {
            let [index, name, custom] = super::fields(line)?;
            ensure!(
                custom == "0",
                "custom gate opening centerline is outside writer scope"
            );
            let index = index
                .parse::<usize>()?
                .checked_sub(1)
                .context("invalid gate opening index")?;
            openings
                .get_mut(index)
                .context("gate opening index out of range")?
                .0 = name.to_string();
        }
        Ok(Self {
            name: values[0].to_string(),
            width: number(values[1])?,
            height: number(values[2])?,
            invert: number(values[3])?,
            sluice: number(values[4])?,
            radial: number(values[17])?,
            trunnion_exponent: number(values[5])?,
            open_exponent: number(values[6])?,
            head_exponent: number(values[7])?,
            orifice: number(values[15])?,
            weir_coefficient: number(values[9])?,
            openings,
        })
    }
}

pub(super) fn fixed<const WIDTH: usize>(
    lines: &[&str],
    key: &str,
    values_per_record: usize,
) -> Result<Vec<f32>> {
    let (row, count) = lines
        .iter()
        .enumerate()
        .find_map(|(i, line)| line.strip_prefix(key).map(|s| (i, s.trim())))
        .with_context(|| format!("missing {key}"))?;
    let count = count
        .parse::<usize>()?
        .checked_mul(values_per_record)
        .context("invalid record count")?;
    fixed_data::<WIDTH>(&lines[row + 1..], count)
}

pub(super) fn fixed_data<const WIDTH: usize>(lines: &[&str], count: usize) -> Result<Vec<f32>> {
    Ok(fixed_data_with_end::<WIDTH>(lines, count)?.0)
}

pub(super) fn fixed_data_with_end<const WIDTH: usize>(
    lines: &[&str],
    count: usize,
) -> Result<(Vec<f32>, usize)> {
    ensure!(
        count <= lines.len().saturating_mul(10),
        "fixed-width record count exceeds input"
    );
    let mut out = Vec::with_capacity(count);
    let mut rows = lines.iter();
    while out.len() < count {
        let line = rows.next().context("truncated fixed-width records")?;
        ensure!(line.is_ascii(), "non-ASCII fixed-width row");
        for chunk in line.as_bytes().chunks(WIDTH) {
            let value = std::str::from_utf8(chunk)?.trim();
            if !value.is_empty() {
                out.push(number(value)?);
            }
        }
        ensure!(
            out.len() <= count,
            "fixed-width row contains too many values"
        );
    }
    Ok((out, lines.len() - rows.len()))
}

pub(super) fn native_date(text: &str) -> Result<String> {
    let (date, time) = text
        .split_once(' ')
        .context("invalid connection edit timestamp")?;
    let parts: Vec<_> = date.split('/').collect();
    ensure!(
        parts.len() == 3
            && text.is_ascii()
            && parts[0].len() == 3
            && parts[1].len() == 2
            && parts[2].len() == 4
            && time.len() == 8,
        "invalid connection edit timestamp"
    );
    let formatted = format!("{}{}{} {time}", parts[1], parts[0], parts[2]);
    native_timestamp_month(&formatted).context("invalid connection edit timestamp")?;
    Ok(formatted)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refuses_every_connection_culvert_spelling_and_pumps() {
        for card in [
            "Culvert=C1",
            "Connection Culv=C1",
            "Conn Culv=C1",
            "Conn Pump=P1",
        ] {
            let lines = [
                "Connection Up SA=A",
                "Connection Dn SA=B",
                "Conn Routing Type=2",
                card,
            ];
            let error = Connection::parse(&lines, "Test").unwrap_err();
            assert!(
                error
                    .to_string()
                    .contains("outside the authored gated 2D weir layout"),
                "{card}: {error}"
            );
        }
    }

    #[test]
    fn refuses_active_rating_data_and_bridge_mode_for_same_area_weirs() {
        for (card, message) in [
            (
                "Conn Outlet Rating Curve=1,False,,",
                "rating curves are unqualified",
            ),
            (
                "Conn Outlet Rating Curve=0,True,,",
                "rating curves are unqualified",
            ),
            (
                "Conn Outlet Rating Curve=0,False,External,Curve",
                "rating curves are unqualified",
            ),
            (
                "Connection Mode=Bridge Opening",
                "outside the authored gated 2D weir layout",
            ),
            (
                "Conn BR Deck=5",
                "outside the authored gated 2D weir layout",
            ),
        ] {
            let lines = [
                "Connection Up SA=Area",
                "Connection Dn SA=Area",
                "Conn Routing Type=1",
                "Conn Use RC Family=True",
                card,
            ];
            let error = Connection::parse_with_storage(&lines, "Levee", Some("Storage"), false)
                .unwrap_err();
            assert!(error.to_string().contains(message), "{card}: {error}");
        }
    }

    #[test]
    fn checks_connection_dates_and_clock_times() -> Result<()> {
        assert_eq!(native_date("Feb/29/2024 23:59:59")?, "29Feb2024 23:59:59");
        assert_eq!(native_date("Feb/29/2000 00:00:00")?, "29Feb2000 00:00:00");
        for invalid in [
            "Feb/29/2025 00:00:00",
            "Feb/29/1900 00:00:00",
            "Foo/01/2024 00:00:00",
            "Apr/31/2024 00:00:00",
            "Jan/00/2024 00:00:00",
            "Jan/01/0000 00:00:00",
            "Jan/01/2024 24:00:00",
            "Jan/01/2024 00:60:00",
            "Jan/01/2024 00:00:60",
            "Jan/01/2024 aa:00:00",
        ] {
            assert!(native_date(invalid).is_err(), "{invalid}");
        }
        Ok(())
    }
}
