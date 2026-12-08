//! Authored cross sections and reach lines for the single-reach mixed layout.

use crate::hec702_text_double::parse_hec702_f64;
use anyhow::{Context, Result, ensure};

use super::connection::{GateGroup, fixed, fixed_data, fixed_data_with_end, native_date};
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
    pub description: String,
    pub edited: String,
    pub lengths: [f32; 3],
    pub banks: [f32; 2],
    pub cut_line: Vec<[f64; 2]>,
    pub profile: Vec<[f32; 2]>,
    pub roughness: Vec<[f32; 2]>,
    pub ineffective: Vec<Ineffective>,
    pub ineffective_block_mode: bool,
    pub levees: Option<[f32; 4]>,
    pub expansion_contraction: [f32; 2],
    pub unsteady_expansion_contraction: Option<[f32; 2]>,
    pub minor_loss: Option<f32>,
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
    pub hager: Option<[f32; 3]>,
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

#[derive(Debug)]
pub struct InlineWeir {
    pub upstream: usize,
    pub station: String,
    pub description: String,
    pub edited: String,
    pub centerline: Vec<[f64; 2]>,
    pub profile: Vec<[f32; 2]>,
    pub distance: f32,
    pub width: f32,
    pub coefficient: f32,
    pub maximum_submergence: f32,
    pub minimum_elevation: f32,
    pub design_height: f32,
    pub design_head: f32,
    pub slopes: [f32; 2],
    pub pilot_flow: f32,
    pub gate: GateGroup,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Layout {
    Mixed,
    Legacy,
    FreeLateral,
    Inline,
}

impl River {
    /// Read the authored reach and its cross sections. Lateral nodes are
    /// parsed separately when compiling their structure records.
    pub fn parse(text: &str) -> Result<Self> {
        Self::parse_reach(text, Layout::Mixed).map(|(river, _)| river)
    }

    /// Read a structure-free reach with older levee and ineffective-flow cards.
    pub fn parse_legacy_1d(text: &str) -> Result<Self> {
        Self::parse_reach(text, Layout::Legacy).map(|(river, _)| river)
    }

    /// Read the legacy single-reach layout with a free-outflow Hager weir.
    pub fn parse_free_lateral_1d(text: &str) -> Result<Self> {
        let (river, _) = Self::parse_reach(text, Layout::FreeLateral)?;
        ensure!(
            river.laterals.len() == 1,
            "expected one free-outflow lateral"
        );
        Ok(river)
    }

    /// Read an English-unit legacy reach with one gated inline weir.
    pub fn parse_inline_1d(text: &str) -> Result<(Self, InlineWeir)> {
        let (river, inline) = Self::parse_reach(text, Layout::Inline)?;
        Ok((river, inline.context("missing inline weir")?))
    }

    fn parse_reach(text: &str, layout: Layout) -> Result<(Self, Option<InlineWeir>)> {
        let free_lateral = layout == Layout::FreeLateral;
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
        let mut inline = None;
        let mut previous_station = f64::INFINITY;
        let mut node = if free_lateral { 1i32 } else { 2i32 };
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
                    let numeric =
                        parse_hec702_f64(station.trim_end_matches('*')).with_context(|| {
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
                        CrossSection::parse(&block[..end], station, [left, channel, right], layout)
                            .with_context(|| format!("cross section {station}"))?,
                    );
                }
                "5" if layout == Layout::Inline => {
                    ensure!(inline.is_none(), "multiple inline nodes are unqualified");
                    let upstream = sections
                        .len()
                        .checked_sub(1)
                        .context("inline weir has no upstream section")?;
                    inline = Some(InlineWeir::parse(&block[..end], station, upstream)?);
                }
                "6" if layout == Layout::Mixed || free_lateral => {
                    let upstream = sections.last().context("lateral has no upstream section")?;
                    laterals.push(
                        Lateral::parse(
                            &block[..end],
                            station,
                            &upstream.station,
                            node,
                            free_lateral,
                        )
                        .with_context(|| format!("lateral structure {station}"))?,
                    );
                }
                _ => anyhow::bail!("river node type {kind} is outside the mixed writer scope"),
            }
            node += 1;
        }
        ensure!(sections.len() >= 2, "expected at least two cross sections");
        if let Some(weir) = inline.as_mut() {
            let upstream = &sections[weir.upstream];
            let downstream = sections
                .get(weir.upstream + 1)
                .context("inline weir has no downstream section")?;
            let station = parse_hec702_f64(&weir.station)?;
            ensure!(
                parse_hec702_f64(upstream.station.trim_end_matches('*'))? > station
                    && station > parse_hec702_f64(downstream.station.trim_end_matches('*'))?,
                "inline station must lie between its bounding sections"
            );
            weir.set_centerline(upstream, downstream)?;
        }
        Ok((
            Self {
                names,
                centerline,
                sections,
                laterals,
            },
            inline,
        ))
    }
}

impl InlineWeir {
    fn parse(lines: &[&str], station: &str, upstream: usize) -> Result<Self> {
        const CREST: &str = "IW Dist,WD,Coef,Skew,MaxSub,Min_El,Is_Ogee,SpillHt,DesHd";
        const GATE: &str = "IW Gate Name Wd,H,Inv,GCoef,Exp_T,Exp_O,Exp_H,Type,WCoef,Is_Ogee,SpillHt,DesHd,#Openings";
        let after = |key: &str| -> Result<&[&str]> {
            let mut heads = lines.iter().enumerate().filter(|(_, line)| **line == key);
            let (at, _) = heads.next().with_context(|| format!("missing {key}"))?;
            ensure!(heads.next().is_none(), "duplicate {key}");
            let rows = &lines[at + 1..];
            ensure!(!rows.is_empty(), "missing record after {key}");
            Ok(rows)
        };
        ensure!(
            lines.iter().all(|line| !line.starts_with("IW ")
                || matches!(*line, CREST | GATE)
                || line.starts_with("IW Pilot Flow=")),
            "unqualified inline weir option"
        );
        let [
            distance,
            width,
            coefficient,
            "0",
            submergence,
            minimum,
            "0",
            height,
            head,
            us_slope,
            ds_slope,
            "",
        ] = fields(after(CREST)?[0])?
        else {
            anyhow::bail!("inline weir must be broad-crested with zero skew");
        };
        let width = number(width)?;
        let distance = number(distance)?;
        let coefficient = number(coefficient)?;
        let submergence = number(submergence)?;
        ensure!(
            width > 0.0
                && distance >= 0.0
                && coefficient > 0.0
                && (0.0..=1.0).contains(&submergence),
            "invalid inline crest controls"
        );
        let gate_rows = after(GATE)?;
        let [
            name,
            gate_width,
            gate_height,
            invert,
            sluice,
            trunc,
            opening,
            head_exponent,
            "0",
            gate_weir,
            "0",
            "",
            "",
            count,
            "0",
            orifice,
            "0",
            radial,
            "",
            "0",
            "0",
            "0",
            "0",
        ] = fields(gate_rows[0])?
        else {
            anyhow::bail!("unqualified inline gate controls");
        };
        let count: usize = count.parse()?;
        let gate_width = number(gate_width)?;
        let gate_height = number(gate_height)?;
        ensure!(
            !name.is_empty() && gate_width > 0.0 && gate_height > 0.0,
            "invalid inline gate dimensions"
        );
        ensure!(
            (1..=25).contains(&count),
            "inline gate opening count must be 1 to 25"
        );
        let sluice = number(sluice)?;
        ensure!(
            sluice > 0.0,
            "inline sluice discharge coefficient must be positive"
        );
        let profile = fixed::<8>(lines, "#Inline Weir SE=", 2)?
            .as_chunks::<2>()
            .0
            .to_vec();
        ensure!(
            profile.len() >= 2
                && profile[0][0] < profile[profile.len() - 1][0]
                && profile.windows(2).all(|p| p[0][0] <= p[1][0]),
            "invalid inline crest profile"
        );
        let rows = &gate_rows[1..];
        let (openings, used) = fixed_data_with_end::<8>(rows, count)?;
        let next = rows[used..]
            .iter()
            .map(|row| row.trim_start())
            .find(|row| !row.is_empty());
        ensure!(
            !next
                .is_some_and(|row| row
                    .starts_with(|c: char| c.is_ascii_digit() || matches!(c, '+' | '-' | '.'))),
            "extra inline gate station row"
        );
        ensure!(
            openings.windows(2).all(|v| v[0] < v[1])
                && openings
                    .iter()
                    .all(|&v| v >= profile[0][0] && v <= profile[profile.len() - 1][0]),
            "invalid inline gate stations"
        );
        Ok(Self {
            upstream,
            station: station.to_owned(),
            description: section_description(lines)?,
            edited: native_date(required(lines, "Node Last Edited Time=")?)?,
            centerline: Vec::new(),
            profile,
            distance,
            width,
            coefficient,
            maximum_submergence: submergence,
            minimum_elevation: number(minimum)?,
            design_height: number(height)?,
            design_head: number(head)?,
            slopes: [number(us_slope)?, number(ds_slope)?],
            pilot_flow: number(required(lines, "IW Pilot Flow=")?)?,
            gate: GateGroup {
                name: name.to_owned(),
                width: gate_width,
                height: gate_height,
                invert: number(invert)?,
                sluice,
                radial: number(radial)?,
                orifice: number(orifice)?,
                trunnion_exponent: number(trunc)?,
                open_exponent: number(opening)?,
                head_exponent: number(head_exponent)?,
                weir_coefficient: number(gate_weir)?,
                openings: openings
                    .into_iter()
                    .enumerate()
                    .map(|(i, v)| (format!("Opening #{}", i + 1), v))
                    .collect(),
            },
        })
    }

    fn set_centerline(&mut self, upstream: &CrossSection, downstream: &CrossSection) -> Result<()> {
        let [a, b, c] = *upstream.cut_line.as_slice() else {
            anyhow::bail!("inline weir requires a three-vertex upstream cut");
        };
        let [d, e] = *downstream.cut_line.as_slice() else {
            anyhow::bail!("inline weir requires a two-vertex downstream cut");
        };
        let length =
            |[x, y]: [f64; 2], [a, b]: [f64; 2]| ((x - a) * (x - a) + (y - b) * (y - b)).sqrt();
        let left = length(a, b);
        let right = length(b, c);
        let distance = f64::from(self.distance);
        let width = f64::from(self.width);
        let channel_length = f64::from(upstream.lengths[1]);
        ensure!(
            distance + width <= channel_length,
            "inline embankment extends past the downstream bounding cross section"
        );
        let ratio = (distance + 0.5 * width) / channel_length;
        ensure!(
            left > 0.0 && right > 0.0 && length(d, e) > 0.0 && ratio > 0.0 && ratio < 1.0,
            "invalid inline centerline interpolation"
        );
        let blend = |p: [f64; 2], q: [f64; 2], t: f64| {
            std::array::from_fn(|i| (1.0 - t).mul_add(p[i], t * q[i]))
        };
        let middle = blend(d, e, left / (left + right));
        self.centerline = [
            blend(a, d, ratio),
            blend(b, middle, ratio),
            blend(c, e, ratio),
        ]
        .to_vec();
        Ok(())
    }
}

impl Lateral {
    fn parse(
        lines: &[&str],
        station: &str,
        upstream: &str,
        default_node: i32,
        free_outflow: bool,
    ) -> Result<Self> {
        ensure!(parse_hec702_f64(station).is_ok(), "invalid lateral station");
        if !free_outflow {
            let mut singletons = std::collections::BTreeSet::new();
            for key in lines.iter().filter_map(|line| {
                line.trim_start()
                    .split_once('=')
                    .map(|(key, _)| key.trim_end())
            }) {
                if key.starts_with("Lateral ") || key.starts_with("LW ") {
                    ensure!(
                        matches!(
                            key,
                            "Lateral Weir Pos"
                                | "Lateral Weir End"
                                | "Lateral Weir Distance"
                                | "Lateral Weir TW Multiple XS"
                                | "Lateral Weir WD"
                                | "Lateral Weir Coef"
                                | "LW OverFlow Method 2D"
                                | "LW OverFlow Use Velocity Into 2D"
                                | "Lateral Weir WSCriteria"
                                | "Lateral Weir Flap Gates"
                                | "Lateral Weir Hagers EQN"
                                | "Lateral Weir SS"
                                | "Lateral Weir Type"
                                | "Lateral Weir Connection Pos and Dist"
                                | "Lateral Weir SE"
                                | "Lateral Weir Centerline"
                                | "Lateral Weir HW RS User Defined"
                                | "Lateral Weir HW RS Station"
                                | "Lateral Weir TW RS User Defined"
                                | "Lateral Weir TW RS Station"
                                | "LW Div RC"
                        ),
                        "unqualified lateral record {key}"
                    );
                    ensure!(
                        matches!(
                            key,
                            "Lateral Weir HW RS Station" | "Lateral Weir TW RS Station"
                        ) || singletons.insert(key),
                        "duplicate authored lateral record {key}"
                    );
                }
            }
        }
        let ["", "", "", area] = fields(required(lines, "Lateral Weir End=")?)? else {
            anyhow::bail!("lateral tailwater must name a 2D area");
        };
        ensure!(
            area.is_empty() == free_outflow,
            "unqualified lateral tailwater"
        );
        for key in [
            "Lateral Weir Type=",
            "Lateral Weir Flap Gates=",
            "Lateral Weir TW Multiple XS=",
        ] {
            ensure!(required(lines, key)? == "0", "unqualified control {key}");
        }
        if !free_outflow {
            for key in [
                "LW OverFlow Method 2D=",
                "LW OverFlow Use Velocity Into 2D=",
            ] {
                ensure!(required(lines, key)? == "0", "unqualified control {key}");
            }
        }
        ensure!(
            required(lines, "LW Div RC=")?
                .split(',')
                .next()
                .map(str::trim)
                == Some("0")
                && !lines
                    .iter()
                    .any(|l| l.starts_with("Lateral Gate") || l.starts_with("Lateral Culvert")),
            "unqualified lateral rating or structure option"
        );
        let hager_card = required(lines, "Lateral Weir Hagers EQN=")?;
        let hager = if free_outflow {
            let ["1", coefficient, height, slope, "", ""] = fields(hager_card)? else {
                anyhow::bail!("expected basic Hager weir controls");
            };
            let values = [number(coefficient)?, number(height)?, number(slope)?];
            ensure!(
                values.iter().all(|&v| v > 0.0) && flag(lines, "Lateral Weir Is Sharp=")?,
                "expected positive Hager coefficients on a sharp crest"
            );
            Some(values)
        } else {
            ensure!(
                hager_card.split(',').next().map(str::trim) == Some("0"),
                "unqualified Hager weir"
            );
            None
        };
        let upstream_position = required(lines, "Lateral Weir Pos=")?.parse()?;
        ensure!(
            if free_outflow {
                upstream_position == 2
            } else {
                matches!(upstream_position, 0 | 3)
            },
            "unqualified lateral headwater position"
        );
        let [downstream_position, downstream_distance] =
            fields(required(lines, "Lateral Weir Connection Pos and Dist=")?)?;
        ensure!(
            downstream_position == "0" && downstream_distance.is_empty(),
            "unqualified lateral tailwater position or distance"
        );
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
        let centerline = if free_outflow {
            ensure!(
                required(lines, "Lateral Weir Centerline=")? == "0"
                    && downstream_position == "0"
                    && downstream_distance.is_empty(),
                "expected an undrawn free-outflow weir"
            );
            Vec::new()
        } else {
            coords(lines, "Lateral Weir Centerline=", 2)?
        };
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
            "Lateral Weir HW RS User Defined=",
            "Lateral Weir TW RS User Defined=",
        ]
        .map(|key| {
            if free_outflow && super::field(lines, key).is_none() {
                Ok(false)
            } else {
                flag(lines, key)
            }
        });
        let [headwater_override, tailwater_override] = overrides;
        let overrides = [headwater_override?, tailwater_override?];
        ensure!(
            !free_outflow
                || (!overrides.into_iter().any(|enabled| enabled)
                    && !lines
                        .iter()
                        .any(|line| line.starts_with("Lateral Weir HW RS Station=")
                            || line.starts_with("Lateral Weir TW RS Station="))),
            "free-outflow weir overrides are unqualified"
        );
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
            hager,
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
    fn parse(lines: &[&str], station: &str, lengths: [&str; 3], layout: Layout) -> Result<Self> {
        let legacy_1d = layout != Layout::Mixed;
        let free_lateral = layout == Layout::FreeLateral;
        let inline = layout == Layout::Inline;
        let restricted_layout = match layout {
            Layout::Mixed => Some("mixed river"),
            Layout::FreeLateral => Some("free-outflow lateral"),
            _ => None,
        };
        if let Some(name) = restricted_layout {
            for (key, _) in lines.iter().filter_map(|line| line.split_once('=')) {
                ensure!(
                    !matches!(key.trim(), "Minor Loss Coefficient" | "Exp/Cntr(USF)"),
                    "{name} cross sections do not support {}",
                    key.trim()
                );
            }
        }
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
        let grid_key = "XS HTab Starting El and Incr=";
        let (elevation_start, elevation_step, elevation_count) = match super::field(lines, grid_key)
        {
            None if free_lateral => {
                let bed = profile.iter().map(|p| p[1]).fold(f32::INFINITY, f32::min);
                (bed + 0.5, 0.98, 20)
            }
            _ => {
                let [start, step, count] = fields(required(lines, grid_key)?)?;
                let start = number(start)?;
                let step = number(step)?;
                let count = count.parse::<i32>()?;
                if inline && count == 0 {
                    ensure!(step > 0.0, "unqualified inline hydraulic table default");
                    let (floor, ceiling) = profile
                        .iter()
                        .map(|p| p[1])
                        .fold((f32::INFINITY, f32::NEG_INFINITY), |(lo, hi), z| {
                            (lo.min(z), hi.max(z))
                        });
                    let span = (ceiling - floor) as i32;
                    (
                        start - 0.5,
                        if span <= 20 { 0.98 } else { 1.0 },
                        span.clamp(20, 100),
                    )
                } else {
                    (start, step, count)
                }
            }
        };
        let slices = match super::field(lines, "XS HTab Horizontal Distribution=") {
            None if legacy_1d => [5; 3],
            _ => super::csv::<i32, 3>(required(lines, "XS HTab Horizontal Distribution=")?)?,
        };
        ensure!(
            elevation_count > 0 && elevation_step > 0.0 && slices.iter().all(|&n| n > 0),
            "invalid cross-section hydraulic table grid"
        );
        let expansion_contraction = super::csv::<f32, 2>(required(lines, "Exp/Cntr=")?)?;
        ensure!(
            expansion_contraction.iter().all(|v| v.is_finite()),
            "invalid expansion or contraction"
        );
        let unsteady_expansion_contraction = if inline {
            super::field(lines, "Exp/Cntr(USF)=")
                .map(super::csv::<f32, 2>)
                .transpose()?
        } else {
            None
        };
        ensure!(
            unsteady_expansion_contraction
                .iter()
                .flatten()
                .all(|v| v.is_finite()),
            "invalid unsteady expansion or contraction"
        );
        let basic = legacy_1d
            && super::field(lines, "#XS Ineff=").is_some_and(|card| {
                card.split_once(',')
                    .is_some_and(|(_, mode)| mode.trim() == "0")
            });
        let ineffective = if basic {
            let bounds = [profile[0][0], profile[profile.len() - 1][0]];
            parse_basic_ineffective(lines, bounds)?
        } else {
            parse_ineffective(lines)?
        };
        let ineffective_block_mode = !basic && !ineffective.is_empty();
        Ok(Self {
            station: station.to_owned(),
            description: if free_lateral || inline {
                section_description(lines)?
            } else {
                String::new()
            },
            edited: native_date(required(lines, "Node Last Edited Time=")?)?,
            lengths,
            banks,
            cut_line,
            profile,
            roughness,
            ineffective,
            ineffective_block_mode,
            levees: if legacy_1d {
                parse_legacy_levees(lines)?
            } else {
                None
            },
            expansion_contraction,
            unsteady_expansion_contraction,
            minor_loss: if inline {
                super::field(lines, "Minor Loss Coefficient=")
                    .map(number)
                    .transpose()?
            } else {
                None
            },
            elevation_start,
            elevation_step,
            elevation_count,
            slices,
        })
    }
}

fn section_description(lines: &[&str]) -> Result<String> {
    let Some((i, _)) = lines
        .iter()
        .enumerate()
        .find(|(_, l)| *l == &"BEGIN DESCRIPTION:")
    else {
        return Ok(String::new());
    };
    let remaining = &lines[i + 1..];
    let end = remaining
        .iter()
        .position(|l| *l == "END DESCRIPTION:")
        .context("unterminated cross-section description")?;
    ensure!(
        end <= 1,
        "multiline cross-section description is unqualified"
    );
    Ok(remaining[..end]
        .first()
        .copied()
        .unwrap_or_default()
        .to_owned())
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

fn parse_legacy_levees(lines: &[&str]) -> Result<Option<[f32; 4]>> {
    let Some(card) = super::field(lines, "Levee=") else {
        return Ok(None);
    };
    let [left, ls, le, right, rs, re, lm, rm] = fields(card)?;
    ensure!(lm == "0" && rm == "0", "unqualified legacy levee mode");
    let decode = |flag, station: &str, elevation: &str| -> Result<[f32; 2]> {
        match flag {
            "0" if station.is_empty() && elevation.is_empty() => Ok([super::NET_NAN; 2]),
            "-1" => Ok([
                number(station)?,
                if elevation.is_empty() {
                    super::NET_NAN
                } else {
                    number(elevation)?
                },
            ]),
            _ => anyhow::bail!("invalid legacy levee side"),
        }
    };
    let [ls, le] = decode(left, ls, le)?;
    let [rs, re] = decode(right, rs, re)?;
    Ok(Some([ls, le, rs, re]))
}

fn parse_basic_ineffective(lines: &[&str], bounds: [f32; 2]) -> Result<Vec<Ineffective>> {
    let (card, data) = header(lines, "#XS Ineff=").context("missing ineffective-flow count")?;
    ensure!(
        fields::<2>(card)? == ["2", "0"] && data.len() >= 3,
        "unqualified basic ineffective-flow layout"
    );
    let row = data[0];
    ensure!(
        row.is_ascii() && row.len() == 48 && data[1] == "Permanent Ineff=",
        "malformed basic ineffective-flow row"
    );
    let values = row
        .as_bytes()
        .as_chunks::<8>()
        .0
        .iter()
        .map(|cell| std::str::from_utf8(cell).map(str::trim))
        .collect::<Result<Vec<_>, _>>()?;
    let flags = data[2].split_whitespace().collect::<Vec<_>>();
    let [a, b] = flags.as_slice() else {
        anyhow::bail!("malformed basic ineffective-flow flags");
    };
    let sides = [
        (values[0], values[1], values[2], *a),
        (values[4], values[3], values[5], *b),
    ];
    let mut blocked = Vec::new();
    for (side, (zero, station, elevation, flag)) in sides.into_iter().enumerate() {
        ensure!(
            zero == "0" && matches!(flag, "T" | "F"),
            "malformed basic ineffective-flow side"
        );
        if station.is_empty() && elevation.is_empty() {
            continue;
        }
        let station = number(station)?;
        let elevation = number(elevation)?;
        ensure!(
            bounds[0] <= station && station <= bounds[1],
            "basic ineffective-flow station outside profile"
        );
        let [left, right] = if side == 0 {
            [bounds[0], station]
        } else {
            [station, bounds[1]]
        };
        blocked.push(Ineffective {
            left,
            right,
            elevation,
            permanent: flag == "T",
        });
    }
    Ok(blocked)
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

    fn inline_cards(openings: usize, sluice: f32) -> String {
        let crest: String = [0, 12, 100, 12]
            .into_iter()
            .map(|n| format!("{n:>8}"))
            .collect();
        let mut cards = format!(
            "Node Last Edited Time=Jan/01/2000 00:00:00\n\
             IW Pilot Flow=0\n\
             #Inline Weir SE=2\n{crest}\n\
             IW Dist,WD,Coef,Skew,MaxSub,Min_El,Is_Ogee,SpillHt,DesHd\n\
             900,25,3.82,0,0.95,3,0,12,20,3,3,\n\
             IW Gate Name Wd,H,Inv,GCoef,Exp_T,Exp_O,Exp_H,Type,WCoef,Is_Ogee,SpillHt,DesHd,#Openings\n\
             Gate A,7,15,5,{sluice},0,1,0.5,0,3,0,,,{openings},0,0.8,0,0.65,,0,0,0,0\n"
        );
        for station in 1..=openings {
            cards.push_str(&format!("{station:>8}"));
            if station % 10 == 0 || station == openings {
                cards.push('\n');
            }
        }
        cards
    }

    fn parse_inline(cards: &str) -> Result<InlineWeir> {
        InlineWeir::parse(&cards.lines().collect::<Vec<_>>(), "1000", 0)
    }

    #[test]
    fn inline_gate_opening_count_allows_one_through_twenty_five() {
        for count in [1, 25] {
            let weir = parse_inline(&inline_cards(count, 0.65)).unwrap();
            assert_eq!(weir.gate.openings.len(), count);
        }
        for count in [0, 26] {
            let error = parse_inline(&inline_cards(count, 0.65)).unwrap_err();
            assert!(error.to_string().contains("inline gate opening count"));
        }
    }

    #[test]
    fn inline_gate_rejects_extra_station_rows_and_allows_a_next_card() {
        let cards = inline_cards(2, 0.65);
        assert_eq!(parse_inline(&cards).unwrap().gate.openings.len(), 2);
        assert_eq!(
            parse_inline(&format!("{cards}Node Photo=example.gif\n"))
                .unwrap()
                .gate
                .openings
                .len(),
            2
        );
        for gap in ["", "\n"] {
            let extra = format!("{cards}{gap}{:>8}\nNode Photo=example.gif\n", 3);
            let error = parse_inline(&extra).unwrap_err();
            assert!(error.to_string().contains("extra inline gate station row"));
        }
    }

    #[test]
    fn inline_gate_requires_a_positive_sluice_coefficient() {
        assert_eq!(
            parse_inline(&inline_cards(2, 0.65)).unwrap().gate.sluice,
            0.65
        );
        for coefficient in [-0.65, 0.0] {
            let error = parse_inline(&inline_cards(2, coefficient)).unwrap_err();
            assert!(
                error
                    .to_string()
                    .contains("sluice discharge coefficient must be positive")
            );
        }
    }

    #[test]
    fn inline_embankment_fits_within_its_bounding_cross_sections() {
        let [mut upstream, mut downstream]: [CrossSection; 2] =
            River::parse(&two_sections("2000", "100"))
                .unwrap()
                .sections
                .try_into()
                .unwrap();
        upstream.lengths[1] = 1900.0;
        upstream.cut_line = vec![[0.0, 0.0], [5.0, 0.0], [10.0, 0.0]];
        downstream.cut_line = vec![[0.0, -1900.0], [10.0, -1900.0]];

        let mut weir = parse_inline(&inline_cards(2, 0.65)).unwrap();
        weir.set_centerline(&upstream, &downstream).unwrap();
        assert!((weir.centerline[1][1] + 912.5).abs() < 1.0e-12);
        weir.distance = 1885.0;
        weir.width = 15.0;
        weir.set_centerline(&upstream, &downstream).unwrap();
        weir.distance = 1890.0;
        let error = weir.set_centerline(&upstream, &downstream).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("past the downstream bounding cross section")
        );
    }

    #[test]
    fn legacy_levees_preserve_missing_elevations_and_refuse_other_modes() {
        assert!(parse_legacy_levees(&[]).unwrap().is_none());
        let levees = parse_legacy_levees(&["Levee=-1,10,, -1,90,55,0,0"])
            .unwrap()
            .unwrap();
        assert_eq!(
            levees.map(f32::to_bits),
            [10.0, super::super::NET_NAN, 90.0, 55.0].map(f32::to_bits)
        );
        assert!(parse_legacy_levees(&["Levee=-1,10,,0,,,1,0"]).is_err());
        assert!(parse_legacy_levees(&["Levee=0,10,,0,,,0,0"]).is_err());
    }

    #[test]
    fn legacy_ineffective_sides_use_profile_limits_and_skip_an_inactive_side() {
        let row = format!("{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}", 0, "", "", 75, 0, 42);
        let cards = ["#XS Ineff=2,0", &row, "Permanent Ineff=", "F  T"];
        let blocks = parse_basic_ineffective(&cards, [-10.0, 110.0]).unwrap();
        assert_eq!(blocks.len(), 1);
        let side = &blocks[0];
        assert_eq!(
            (side.left, side.right, side.elevation, side.permanent),
            (75.0, 110.0, 42.0, true)
        );
        assert!(parse_basic_ineffective(&cards, [-10.0, 70.0]).is_err());
        assert!(parse_ineffective(&cards).is_err());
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
