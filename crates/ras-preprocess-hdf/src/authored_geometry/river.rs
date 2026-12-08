//! Authored cross sections and reach lines for the single-reach mixed layout.

use anyhow::{Context, Result, ensure};

use super::connection::{fixed, fixed_data, native_date};
use super::{coords, fields, flag, number, required};

const NODE: &str = "Type RM Length L Ch R";

#[derive(Debug)]
pub struct River {
    pub names: [String; 2],
    pub centerline: Vec<[f64; 2]>,
    pub sections: Vec<CrossSection>,
    pub laterals: Vec<Lateral>,
}

#[derive(Debug)]
pub struct CrossSection {
    pub station: String,
    pub edited: String,
    pub lengths: [f32; 3],
    pub banks: [f32; 2],
    pub cut_line: Vec<[f64; 2]>,
    pub profile: Vec<[f32; 2]>,
    pub roughness: Vec<[f32; 2]>,
    pub ineffective: Vec<Ineffective>,
    pub expansion_contraction: [f32; 2],
    pub elevation_start: f32,
    pub elevation_step: f32,
    pub elevation_count: i32,
    pub slices: [i32; 3],
}

#[derive(Debug)]
pub struct Ineffective {
    pub left: f32,
    pub right: f32,
    pub elevation: f32,
    pub permanent: bool,
}

#[derive(Debug)]
pub struct Lateral {
    pub station: String,
    pub upstream: String,
    pub area: String,
    pub edited: String,
    pub centerline: Vec<[f64; 2]>,
    pub profile: Vec<[f32; 2]>,
    pub width: f32,
    pub coefficient: f32,
    pub upstream_position: i32,
    pub downstream_position: i32,
    pub upstream_distance: f32,
    pub downstream_distance: Option<f32>,
    pub linear_coefficients: [f32; 2],
    pub linear_elevation: Option<f32>,
    pub water_surface: bool,
    pub default_node: i32,
    pub overrides: [bool; 2],
    pub stations: [Vec<(String, f32)>; 2],
}

impl River {
    /// Read the authored reach and its cross sections. Lateral nodes are
    /// parsed separately when compiling their structure records.
    pub fn parse(text: &str) -> Result<Self> {
        let lines = text.lines().collect::<Vec<_>>();
        let mut reaches = lines
            .iter()
            .enumerate()
            .filter_map(|(i, l)| l.strip_prefix("River Reach=").map(|v| (i, v)));
        let (reach_row, header) = reaches.next().context("missing River Reach")?;
        ensure!(
            reaches.next().is_none(),
            "multiple authored reaches are unqualified"
        );
        let names = fields::<2>(header)?.map(str::to_owned);
        ensure!(
            names.iter().all(|n| !n.is_empty()),
            "empty river or reach name"
        );
        let reach = &lines[reach_row + 1..];
        let centerline = coords(reach, "Reach XY=", 2)?;

        let mut nodes = reach
            .iter()
            .enumerate()
            .filter_map(|(i, l)| {
                let (key, value) = l.split_once('=')?;
                (key.trim_end() == NODE).then_some((i, value))
            })
            .peekable();
        let mut sections: Vec<CrossSection> = Vec::new();
        let mut laterals = Vec::new();
        let mut previous_station = f64::INFINITY;
        let mut node = 2i32;
        while let Some((row, header)) = nodes.next() {
            let stop = nodes.peek().map_or(reach.len(), |(index, _)| *index);
            let block = &reach[row + 1..stop];
            let end = block
                .iter()
                .position(|l| l.starts_with("Storage Area=") || l.starts_with("Junct Name="))
                .unwrap_or(block.len());
            let [kind, station, left, channel, right] = fields(header)?;
            match kind {
                "1" => {
                    let numeric = station
                        .trim_end_matches('*')
                        .trim()
                        .parse::<f64>()
                        .with_context(|| {
                            format!("invalid cross-section river station {station:?}")
                        })?;
                    ensure!(
                        numeric.is_finite(),
                        "invalid cross-section river station {station:?}"
                    );
                    ensure!(
                        numeric < previous_station,
                        "cross-section river stations must be strictly descending"
                    );
                    previous_station = numeric;
                    sections.push(
                        CrossSection::parse(&block[..end], station, [left, channel, right])
                            .with_context(|| format!("cross section {station}"))?,
                    );
                }
                "6" => {
                    let upstream = sections.last().context("lateral has no upstream section")?;
                    laterals.push(
                        Lateral::parse(&block[..end], station, &upstream.station, node)
                            .with_context(|| format!("lateral structure {station}"))?,
                    );
                }
                _ => anyhow::bail!("river node type {kind} is outside the mixed writer scope"),
            }
            node += 1;
        }
        ensure!(sections.len() >= 2, "expected at least two cross sections");
        Ok(Self {
            names,
            centerline,
            sections,
            laterals,
        })
    }
}

impl Lateral {
    fn parse(lines: &[&str], station: &str, upstream: &str, default_node: i32) -> Result<Self> {
        ensure!(
            station.parse::<f64>().is_ok_and(f64::is_finite),
            "invalid lateral station"
        );
        let ["", "", "", area] = fields(required(lines, "Lateral Weir End=")?)? else {
            anyhow::bail!("lateral tailwater must name a 2D area");
        };
        ensure!(!area.is_empty(), "missing lateral tailwater area");
        for key in [
            "Lateral Weir Type=",
            "Lateral Weir Flap Gates=",
            "Lateral Weir TW Multiple XS=",
            "LW OverFlow Method 2D=",
            "LW OverFlow Use Velocity Into 2D=",
        ] {
            ensure!(required(lines, key)? == "0", "unqualified control {key}");
        }
        ensure!(
            required(lines, "Lateral Weir Hagers EQN=")?
                .split(',')
                .next()
                .map(str::trim)
                == Some("0")
                && required(lines, "LW Div RC=")?
                    .split(',')
                    .next()
                    .map(str::trim)
                    == Some("0")
                && !lines
                    .iter()
                    .any(|l| l.starts_with("Lateral Gate") || l.starts_with("Lateral Culvert")),
            "unqualified lateral rating or structure option"
        );
        let upstream_position = required(lines, "Lateral Weir Pos=")?.parse()?;
        ensure!(
            matches!(upstream_position, 0 | 3),
            "unqualified lateral headwater position"
        );
        let [downstream_position, downstream_distance] =
            fields(required(lines, "Lateral Weir Connection Pos and Dist=")?)?;
        let [positive, negative, invert] = fields(required(lines, "Lateral Weir SS=")?)?;
        let optional = |text: &str| {
            if text.is_empty() {
                Ok(None)
            } else {
                number(text).map(Some)
            }
        };
        let width = number(required(lines, "Lateral Weir WD=")?)?;
        let coefficient = number(required(lines, "Lateral Weir Coef=")?)?;
        let centerline = coords(lines, "Lateral Weir Centerline=", 2)?;
        let profile = fixed::<8>(lines, "Lateral Weir SE=", 2)?
            .as_chunks::<2>()
            .0
            .to_vec();
        ensure!(
            width > 0.0
                && coefficient > 0.0
                && profile.len() >= 2
                && profile[0][0] == 0.0
                && profile.windows(2).all(|p| p[0][0] < p[1][0]),
            "invalid lateral weir crest"
        );
        let station_rows = |key: &str| -> Result<Vec<(String, f32)>> {
            lines
                .iter()
                .filter_map(|l| l.strip_prefix(key))
                .map(|row| {
                    let [endpoint, station] = fields(row)?;
                    ensure!(!endpoint.is_empty(), "missing lateral station reference");
                    Ok((endpoint.to_owned(), number(station)?))
                })
                .collect()
        };
        let overrides = [
            flag(lines, "Lateral Weir HW RS User Defined=")?,
            flag(lines, "Lateral Weir TW RS User Defined=")?,
        ];
        let mut stations = [Vec::new(), Vec::new()];
        if overrides.iter().any(|b| *b) {
            stations = [
                station_rows("Lateral Weir HW RS Station=")?,
                station_rows("Lateral Weir TW RS Station=")?,
            ];
            for (&enabled, rows) in overrides.iter().zip(&stations) {
                ensure!(
                    !enabled || !rows.is_empty(),
                    "missing user-defined station chart"
                );
            }
        }
        Ok(Self {
            station: station.to_owned(),
            upstream: upstream.to_owned(),
            area: area.to_owned(),
            edited: native_date(required(lines, "Node Last Edited Time=")?)?,
            centerline,
            profile,
            width,
            coefficient,
            upstream_position,
            downstream_position: downstream_position.parse()?,
            upstream_distance: number(required(lines, "Lateral Weir Distance=")?)?,
            downstream_distance: optional(downstream_distance)?,
            linear_coefficients: [number(positive)?, number(negative)?],
            linear_elevation: optional(invert)?,
            water_surface: flag(lines, "Lateral Weir WSCriteria=")?,
            default_node,
            overrides,
            stations,
        })
    }
}

impl CrossSection {
    fn parse(lines: &[&str], station: &str, lengths: [&str; 3]) -> Result<Self> {
        ensure!(
            !lines.iter().any(|line| {
                ["#XS Levee=", "#XS Block=", "XS Lid=", "Pilot Channel="]
                    .iter()
                    .any(|key| line.starts_with(key))
            }),
            "unqualified cross-section controls"
        );
        let lengths = [
            number(lengths[0])?,
            number(lengths[1])?,
            number(lengths[2])?,
        ];
        let cut_line = coords(lines, "XS GIS Cut Line=", 2)?;
        let profile = fixed::<8>(lines, "#Sta/Elev=", 2)?
            .as_chunks::<2>()
            .0
            .to_vec();
        ensure!(
            profile.len() >= 2 && profile.windows(2).all(|p| p[0][0] <= p[1][0]),
            "invalid station-elevation profile"
        );
        ensure!(
            required(lines, "XS Rating Curve=")?
                .split(',')
                .all(|s| s.trim() == "0"),
            "authored cross-section rating curve is unqualified"
        );
        let roughness = parse_roughness(lines)?;
        let banks = super::csv::<f32, 2>(required(lines, "Bank Sta=")?)?;
        ensure!(
            banks[0].is_finite()
                && banks[1].is_finite()
                && profile[0][0] <= banks[0]
                && banks[0] < banks[1]
                && banks[1] <= profile[profile.len() - 1][0],
            "invalid bank stations"
        );
        let [start, step, count] = fields(required(lines, "XS HTab Starting El and Incr=")?)?;
        let elevation_count = count.parse::<i32>()?;
        let elevation_step = number(step)?;
        let slices = super::csv::<i32, 3>(required(lines, "XS HTab Horizontal Distribution=")?)?;
        ensure!(
            elevation_count > 0 && elevation_step > 0.0 && slices.iter().all(|&n| n > 0),
            "invalid cross-section hydraulic table grid"
        );
        let expansion_contraction = super::csv::<f32, 2>(required(lines, "Exp/Cntr=")?)?;
        ensure!(
            expansion_contraction.iter().all(|v| v.is_finite()),
            "invalid expansion or contraction"
        );
        Ok(Self {
            station: station.to_owned(),
            edited: native_date(required(lines, "Node Last Edited Time=")?)?,
            lengths,
            banks,
            cut_line,
            profile,
            roughness,
            ineffective: parse_ineffective(lines)?,
            expansion_contraction,
            elevation_start: number(start)?,
            elevation_step,
            elevation_count,
            slices,
        })
    }
}

fn header<'a>(lines: &'a [&'a str], key: &str) -> Option<(&'a str, &'a [&'a str])> {
    lines
        .iter()
        .enumerate()
        .find_map(|(i, line)| line.strip_prefix(key).map(|s| (s, &lines[i + 1..])))
}

fn parse_roughness(lines: &[&str]) -> Result<Vec<[f32; 2]>> {
    let (value, data) = header(lines, "#Mann=").context("missing #Mann")?;
    let [count, mode, formula] = fields(value)?;
    ensure!(
        mode == "0" && formula == "0",
        "unqualified cross-section friction mode"
    );
    let count = count.parse::<usize>()?;
    let fields = count.checked_mul(3).context("invalid Manning's n count")?;
    let values = fixed_data::<8>(data, fields)?;
    ensure!(
        count > 0
            && values
                .as_chunks::<3>()
                .0
                .iter()
                .all(|r| r[1] > 0.0 && r[2] == 0.0),
        "invalid basic Manning's n record"
    );
    Ok(values
        .as_chunks::<3>()
        .0
        .iter()
        .map(|&[s, n, _]| [s, n])
        .collect())
}

fn parse_ineffective(lines: &[&str]) -> Result<Vec<Ineffective>> {
    let Some((value, data)) = header(lines, "#XS Ineff=") else {
        return Ok(Vec::new());
    };
    let [count, block] = fields(value)?;
    ensure!(block == "-1", "unqualified ineffective-flow layout");
    let count = count.parse::<usize>()?;
    let size = count
        .checked_mul(3)
        .context("invalid ineffective-flow count")?;
    let values = fixed_data::<8>(data, size)?;
    let (_, flags) = header(data, "Permanent Ineff=").context("missing ineffective permanence")?;
    let flags = flags
        .iter()
        .take_while(|row| row.is_ascii() && row.chars().all(|c| matches!(c, 'T' | 'F' | ' ')))
        .flat_map(|row| row.chars().filter(|&c| c != ' '))
        .collect::<Vec<_>>();
    ensure!(
        flags.len() == count,
        "incorrect ineffective permanence count"
    );
    values
        .as_chunks::<3>()
        .0
        .iter()
        .zip(flags)
        .map(|(&[left, right, elevation], flag)| {
            ensure!(left <= right, "reversed ineffective-flow limits");
            Ok(Ineffective {
                left,
                right,
                elevation,
                permanent: flag == 'T',
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn two_sections(first: &str, second: &str) -> String {
        let xy = |x, y| format!("{:>16}{:>16}{x:>16}{y:>16}", 0, 0);
        let section = |station: &str| {
            format!(
                "Type RM Length L Ch R=1,{station},0,0,0\n\
             XS GIS Cut Line=2\n{}\n\
             #Sta/Elev=2\n{:>8}{:>8}{:>8}{:>8}\n\
             XS Rating Curve=0\n\
             #Mann=1,0,0\n{:>8}{:>8}{:>8}\n\
             Bank Sta=2,8\n\
             XS HTab Starting El and Incr=0,1,10\n\
             XS HTab Horizontal Distribution=1,1,1\n\
             Exp/Cntr=0.3,0.1\n\
             Node Last Edited Time=Dec/01/2026 12:00:00\n",
                xy(10, 0),
                0,
                0,
                10,
                0,
                0,
                "0.03",
                0
            )
        };
        format!(
            "River Reach=River,Reach\nReach XY=2\n{}\n{}{}",
            xy(0, 10),
            section(first),
            section(second)
        )
    }

    #[test]
    fn interpolated_stations_are_ordered_numerically_and_kept_verbatim() {
        for stations in [["120*", "90"], ["120", "90*"], ["120", "90"]] {
            let river = River::parse(&two_sections(stations[0], stations[1])).unwrap();
            assert_eq!(
                river
                    .sections
                    .iter()
                    .map(|xs| xs.station.as_str())
                    .collect::<Vec<_>>(),
                stations
            );
        }
        for stations in [["90*", "120"], ["120*", "120"]] {
            let error = River::parse(&two_sections(stations[0], stations[1])).unwrap_err();
            assert!(
                error.to_string().contains("strictly descending"),
                "{error:#}"
            );
        }
        for station in ["*120", "NaN*", "inf*", "*"] {
            let error = River::parse(&two_sections(station, "90")).unwrap_err();
            assert!(
                error
                    .to_string()
                    .contains("invalid cross-section river station"),
                "{error:#}"
            );
        }
    }

    #[test]
    fn basic_mannings_table_obeys_count_and_width() {
        let row = format!("{:>8}{:>8}{:>8}", 10, ".04", 0);
        assert_eq!(
            parse_roughness(&["#Mann=1,0,0", &row]).unwrap(),
            [[10.0, 0.04]]
        );
        assert!(parse_roughness(&["#Mann=2,0,0", &row]).is_err());
        assert!(parse_roughness(&["#Mann=1,1,0", &row]).is_err());
    }
}
